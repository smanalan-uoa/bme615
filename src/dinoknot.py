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
'''NOTE: DinoKnot is implemented in C/C++ as a command-line (CLI) app, 
compiled for Linux. On Windows, Python uses a subprocess to launch 
the DinoKnot executable through Windows Subsystem for Linux (WSL). 
WSL provides the Linux environment required to run DinoKnot, while 
Python code handles execution and captures its output.'''

import pandas as pd
import os                   # read env variables
import platform             # detect Windows, to decide how to reach the binary
import re                   # regular expressions, to pull numbers out of text
import subprocess           # run DinoKnot as an external command-line program
from .config import SPACER_LEN
from .structure import full_sgrna

# A Linux path, not a Windows one: DinoKnot lives inside WSL
DINOKNOT_DIR = os.environ.get("DINOKNOT_DIR", "~/DinoKnot")

# True when the project's Python is on Windows and the binary is not
ON_WINDOWS = platform.system() == "Windows"

'''------------------------------------------------------------
Is the DinoKnot binary built and reachable?
------------------------------------------------------------'''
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
Reading DinoKnot's output
------------------------------------------------------------'''
# DinoKnot joins the two molecules with this spacer in its output
LINKER = "XXXXX"
# "Seq: <guide>XXXXX<target>"
SEQ_LINE = re.compile(r"^Seq:\s+(\S+)\s*$")
# "Result_0: <dot-bracket> (MFE)"
RESULT_LINE = re.compile(r"^Result_\d+:\s+(\S+)\s+\((-?\d+\.?\d*)\)\s*$")
# Pseudoknots need pairs that cross; DinoKnot uses several bracket systems
BRACKETS = (("(", ")"), ("[", "]"), ("{", "}"), ("<", ">"))

'''Maps each position to the position it pairs with, or nothing'''
def pair_table(structure: str) -> dict:

    pairs = {}

    # Each bracket system is balanced on its own, so match them separately
    # Iterate over each type of bracket to find matching pairs
    for open_c, close_c in BRACKETS:
        stack = []
        for i, ch in enumerate(structure):
            # An opening bracket waits for its partner
            if ch == open_c:
                stack.append(i)
            # A closing bracket takes the most recent one still waiting
            elif ch == close_c:
                if not stack:
                    raise ValueError(f"unbalanced {close_c} in structure")
                j = stack.pop()
                pairs[i] = j
                pairs[j] = i
        # Anything still waiting means the structure was malformed
        if stack:
            raise ValueError(f"unbalanced {open_c} in structure")
    return pairs

'''Did the spacer open and bind the target, or did the scaffold keep hold of it?'''
def classify_spacer(structure: str, target_start: int) -> dict:

    pairs = pair_table(structure)
    counts = {"bound": 0, "scaffolded": 0, "self": 0, "free": 0}

    # Positions 0-19 are the spacer; the target starts after the linker
    # Iterate over each spacer position to classify its pairing status
    for i in range(SPACER_LEN):
        j = pairs.get(i)
        # No partner at all
        if j is None:
            counts["free"] += 1
        # Partner past the linker means it reached the target
        elif j >= target_start:
            counts["bound"] += 1
        # Partner inside the spacer means it folded onto itself
        elif j < SPACER_LEN:
            counts["self"] += 1
        # Anything else is the scaffold still holding it
        else:
            counts["scaffolded"] += 1

    # Return the counts of how each spacer base is classified
    return counts

'''Pulls the sequence line and every structure out of DinoKnot's stdout'''
def parse_output(output: str) -> dict:

    seq = None
    results = []

    # Iterate over each line of the output to extract sequence and structures
    for line in output.splitlines():
        # The Seq line tells us where the target starts
        match = SEQ_LINE.match(line)
        if match:
            seq = match.group(1)
            continue
        # Each Result line is one candidate structure and its energy
        match = RESULT_LINE.match(line)
        if match:
            results.append((match.group(1), float(match.group(2))))

    # Error handling
    if seq is None or LINKER not in seq:
        raise RuntimeError(f"No Seq line or linker in DinoKnot output:\n{output}")
    if not results:
        raise RuntimeError(f"No structures found in DinoKnot output:\n{output}")

    # Everything after the linker belongs to the target
    target_start = seq.index(LINKER) + len(LINKER)

    # DinoKnot seeds a run per hotspot, so keep the best of what came back
    structure, energy = min(results, key=lambda r: r[1])

    detail = {"energy": energy,             # minimum interaction free energy
              "structure": structure,       # best structure found
              "n_subopt": len(results),     # number of suboptimal structures found
              "subopt_range": max(e for _, e in results) - energy}  # energy difference between worst and best suboptimal structures

    # Adds bound, scaffolded, self, and free
    detail.update(classify_spacer(structure, target_start))
    return detail

'''------------------------------------------------------------
Minimum interaction free energy of a gRNA-target duplex
(one guide against one target)
------------------------------------------------------------'''
# Guards the shell string built for WSL
VALID_SEQUENCE = re.compile(r"^[ACGTU]+$")

def duplex_detail(grna: str, target_dna: str, use_scaffold: bool=True, debug: bool=False) -> dict:

    '''
    NOTE: Why full_sgrna is needed for RNA, but only the protospacer for DNA?
    Because of what each one is doing when Cas9 is working.

    RNA: The scaffold is free. It's attached to the spacer and it's single-stranded. 
    Nothing stops it folding back and grabbing part of the spacer. That creates competition, 
    so leaving it out produces a guide that looks more available than it is.

    DNA: The flanking (neighbouring) DNA is busy. It's zipped to the other DNA strand.
    Cas9 only unzips the 20-base protospacer; everything either side stays double-stranded. 
    So the flanks can't reach out and pair with the guide (they're already occupied).
    '''
    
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

    # Read the structures and energies out of everything DinoKnot printed
    detail = parse_output(run.stdout)

    # Debugger
    if debug:
        print(f"[dino] {detail['n_subopt']} structures, "
              f"best {detail['energy']:.2f}, range {detail['subopt_range']:.2f}")
        print(f"[dino] spacer in the best structure: "
              f"{detail['bound']} bound, {detail['scaffolded']} scaffolded, "
              f"{detail['self']} self-paired, {detail['free']} free")

    # Return the energy plus what the spacer actually did
    return detail

'''------------------------------------------------------------
Energy only
------------------------------------------------------------'''
def duplex_energy(grna: str, target_dna: str, use_scaffold: bool=True, debug: bool=False) -> float:
    # Return only the energy of the duplex
    return duplex_detail(grna, target_dna, use_scaffold, debug)["energy"]

'''------------------------------------------------------------
Strand helper
------------------------------------------------------------'''
# Watson-Crick complement, for turning a protospacer-strand target into
# the target strand the guide RNA actually base-pairs with
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}

def reverse_complement(seq: str) -> str:
    # Return the reverse complement of the input sequence
    return "".join(COMPLEMENT[b] for b in reversed(seq.upper()))

'''------------------------------------------------------------
Allele discrimination: gRNA binding to wild-type vs variant target
(same guide against two targets, i.e., both alleles)
------------------------------------------------------------'''
def allele_discrimination(grna: str, wt_target: str, var_target: str, debug: bool=False) -> dict:

    # Fold the same guide against the WT target
    wt = duplex_detail(grna, wt_target, debug=debug)
    # Fold the same guide against the variant target
    var = duplex_detail(grna, var_target, debug=debug)
    # Difference between the two (Var-WT)
    ddg = var["energy"] - wt["energy"]

    return {# The energies and their difference
            "dg_wt": wt["energy"], "dg_var": var["energy"], "ddg": ddg,
            # Of 20 spacer bases, how many reached the target. Below 20
            # against the variant means the scaffold won despite a perfect match
            "bound_wt": wt["bound"], "bound_var": var["bound"],
            # How many the scaffold was still holding
            "scaffolded_wt": wt["scaffolded"], "scaffolded_var": var["scaffolded"],
            # How many ended up paired within the spacer itself
            "self_wt": wt["self"], "self_var": var["self"],
            # How many ended up unpaired
            "free_wt": wt["free"], "free_var": var["free"],
            # Dot-bracket of the whole complex, for VARNA
            "structure_wt": wt["structure"], "structure_var": var["structure"],
            # How many alternatives DinoKnot returned, and their energy spread
            "n_subopt_wt": wt["n_subopt"], "n_subopt_var": var["n_subopt"],
            "subopt_range_wt": wt["subopt_range"], "subopt_range_var": var["subopt_range"]}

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
                                               reverse_complement(row.WT_Target),
                                               reverse_complement(row.Var_Target)))

        except Exception as err:
            # Bad sequence; record it, don't stop the run
            blank = {"dg_wt": float("nan"), "dg_var": float("nan"), "ddg": float("nan")}
            for side in ("wt", "var"):
                for col in ("bound", "scaffolded", "self", "free",
                            "n_subopt", "subopt_range"):
                    blank[f"{col}_{side}"] = float("nan")
                blank[f"structure_{side}"] = ""
            rows.append(blank)
            print(f"[dino]   row {i} failed: {str(err).splitlines()[0]}")

        # Print progress every n rows
        if i % step == 0:
            print(f"[dino]   {i}/{len(guides)}")

    # Return the guides with the DinoKnot results appended
    return pd.concat([guides.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
