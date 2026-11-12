"""============================================================
DinoKnot duplex interaction energy
------------------------------------------------------------
What  : Folds the gRNA against a target DNA strand, allowing
        pseudoknots, and returns the interaction free energy.
        DinoKnot is ALLELE-DEPENDENT.
Input : gRNA spacer (DNA or RNA alphabet), target DNA 20-mer
Output: dg_wt, dg_var, ddg  (kcal/mol; ddg = Var - WT)
------------------------------------------------------------
SM
============================================================"""

'''------------------------------------------------------------
Note: DinoKnot is implemented in C/C++ as a command-line (CLI) application, 
compiled for Linux, not a Python library. On Windows, Python uses a subprocess
to launch the DinoKnot executable through Windows Subsystem for Linux (WSL). 
WSL provides the Linux environment required to run DinoKnot, while Python 
handles execution and captures its output.
-------------------------------------------------------------'''
import pandas as pd
import os                   # read env variables
import platform             # detect Windows, to decide how to reach the binary
import re                   # regular expressions, to pull numbers out of text
import subprocess           # run DinoKnot as an external command-line program
from .structure import full_sgrna

# A Linux path, not a Windows one: DinoKnot lives inside WSL
DINOKNOT_DIR = os.environ.get("DINOKNOT_DIR", "~/DinoKnot")

# True when the project's Python is on Windows and the binary is not
ON_WINDOWS = platform.system() == "Windows"

# Check if the DinoKnot binary is available and executable
def is_available() -> bool:

    # test -x checks whether a path exists and is executable
    if ON_WINDOWS:
        # On Windows, check the executable inside WSL
        probe = ["wsl", "bash", "-lc", f"test -x {DINOKNOT_DIR}/build/DinoKnot"]
    else:
        # On Linux, check the executable directly in the filesystem
        probe = ["test", "-x", os.path.expanduser(f"{DINOKNOT_DIR}/build/DinoKnot")]

    try:
        # Exit code 0 means the check passed; anything else means it failed
        return subprocess.run(probe, capture_output=True).returncode == 0
    except FileNotFoundError:
        # The wsl command itself does not exist
        return False
    
'''------------------------------------------------------------
Why full_sgrna is needed but only the protospacer in DNA? 
Because of what each one is doing when Cas9 is working.

RNA: The scaffold is free. It's physically attached to the spacer (same molecule,
one continuous strand) and it's single-stranded. Nothing stops it folding back
and grabbing part of the spacer. That creates competition, so leaving it out 
produces a guide that looks more available than it is.

DNA: The flanking (neighbouring) DNA is busy. It's zipped to the other DNA strand.
Cas9 only unzips the 20-base protospacer; everything either side stays double-stranded. 
So the flanks can't reach out and pair with the guide (they're already occupied).
-------------------------------------------------------------'''

'''------------------------------------------------------------
Minimum interaction free energy of a gRNA-target duplex:
one guide against one target
------------------------------------------------------------'''
# Guards the shell string built for WSL
VALID_SEQUENCE = re.compile(r"^[ACGTU]+$")
# Extracts energy value from parentheses in DinoKnot output
ENERGY_IN_PARENS = re.compile(r"\(\s*(-?\d+\.?\d*)\s*\)")

def duplex_energy(grna: str, target_dna: str, use_scaffold: bool=True, debug: bool=False) -> float:

    # Determine the guide RNA sequence
    if use_scaffold:
        # Build the full sgRNA sequence (spacer + scaffold)
        guide_rna = full_sgrna(grna)
    else:
        # Normalize the spacer only and convert to RNA
        guide_rna = grna.upper().replace("T", "U")

    # Normalize the bare 20-nt protospacer
    target_dna = target_dna.upper()

    # Validate sequences; only ACGTU are allowed
    for sequence in (guide_rna, target_dna):
        if not VALID_SEQUENCE.match(sequence):
            raise ValueError(f"Not a nucleotide sequence: {sequence!r}")

    # Build the command to run DinoKnot with the given sequences and options
    dinoknot = ["./build/DinoKnot", # path to compiled DinoKnot executable
               "--s1", guide_rna,   # seq1: guide RNA sequence
               "--s2", target_dna,  # seq2: target DNA sequence 
               "--t2", "1"]         # seq2 type: RNA=omitted, DNA=1, PMO=2

    # DinoKnot loads simfold/params/ relative to the current directory
    if ON_WINDOWS:
        # The binary is in WSL, so hand the whole command line to a shell there
        command = ["wsl", "bash", "-lc", f"cd {DINOKNOT_DIR} && {' '.join(dinoknot)}"]
        working_dir = None
    else:
        # Already on Linux; run it directly, from that folder
        command = dinoknot
        working_dir = os.path.expanduser(DINOKNOT_DIR)

    # Debugger
    if debug:
        mode = "full sgRNA" if use_scaffold else "spacer only"
        print(f"[dino] mode: {mode}")
        print(f"[dino] guide: {guide_rna}  ({len(guide_rna)} nt)")
        print(f"[dino] target: {target_dna}  ({len(target_dna)} nt)")
        print(f"[dino] command: {' '.join(command)}")

    # Run DinoKnot as a subprocess
    # cwd: on Windows this is None, since the cd happens inside WSL;
    # on Linux it is DinoKnot's own folder, where simfold/params/ sits
    run = subprocess.run(command, cwd=working_dir, capture_output=True, text=True)

    # Debugger
    if debug:        
        print(f"[dino] exit {run.returncode}")
        if run.returncode != 0:
            print(f"[dino] {run.stderr.splitlines()[0]}")

    # Error handling
    if run.returncode != 0:
        raise RuntimeError(f"DinoKnot exited {run.returncode}:\n{run.stderr}")

    # Everything DinoKnot prints to stdout, as one string
    output = run.stdout

    # Extract all energy values from the output and convert them to floats
    energy_strings = ENERGY_IN_PARENS.findall(output)
    energies = [float(e) for e in energy_strings]

    # Error handling
    if not energies:
        raise RuntimeError(f"No interaction energies found in DinoKnot output:\n{output}")

    # Debugger
    if debug:
        print(f"[dino] {len(energies)} structures, best {min(energies):.2f}, worst {max(energies):.2f}")
    
    # Return the minimum energy
    return min(energies)

# Watson-Crick complement, for turning a protospacer-strand target into
# the target strand the guide RNA actually base-pairs with.
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}

def reverse_complement(seq: str) -> str:
    return "".join(COMPLEMENT[b] for b in reversed(seq.upper()))

'''------------------------------------------------------------
Allele discrimination: gRNA binding to wild-type vs variant target:
same guide against against two targets (both alleles)
------------------------------------------------------------'''
def allele_discrimination(grna: str, wt_target: str, var_target: str, debug: bool=False) -> dict:

    # Fold the same guide against the WT target
    dg_wt = duplex_energy(grna, wt_target, debug=debug)
    # Fold the same guide against the variant target
    dg_var = duplex_energy(grna, var_target, debug=debug)
    # Difference between the two (Var-WT)
    ddg = dg_var - dg_wt

    # Return the raw energies and the difference (ddg)
    return {"dg_wt": dg_wt, "dg_var": dg_var, "ddg": ddg}

'''------------------------------------------------------------
Add DinoKnot allele discrimination to a guide table
(allele-dependent, so two folds per row)
------------------------------------------------------------'''
def add_dinoknot(guides: pd.DataFrame) -> pd.DataFrame:

    # Print a message indicating the start of DinoKnot processing
    print(f"[dino] DinoKnot on {len(guides)} rows...")

    # Initialize a list to store the results for each row
    rows = []
    step = max(1, len(guides) // 20)

    # Iterate over each row and apply allele discrimination
    for i, row in enumerate(guides.itertuples(), 1):
        try:
            # Apply allele discrimination to the current row
            rows.append(allele_discrimination(row.Guide,
                                               reverse_complement(row.Ref_Target),
                                               reverse_complement(row.Alt_Target)))

        except Exception as err:
            # Bad sequence; record it, don't stop the run
            rows.append({"dg_wt": float("nan"),
                         "dg_var": float("nan"),
                         "ddg": float("nan")})
            print(f"[dino]   row {i} failed: {str(err).splitlines()[0]}")

        # Print progress every n rows
        if i % step == 0:
            print(f"[dino]   {i}/{len(guides)}")

    # Return the guides with the DinoKnot results appended
    return pd.concat([guides.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
