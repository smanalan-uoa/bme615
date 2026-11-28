"""============================================================
DinoKnot Duplex Interaction Energy
------------------------------------------------------------
What  : Folds the gRNA against a target DNA strand, allowing
        pseudoknots, and returns the interaction free energy.
        DinoKnot is ALLELE-DEPENDENT.
Input : gRNA spacer (DNA or RNA alphabet), target DNA 20-mer
Output: dg_wt, dg_var, ddg  (kcal/mol; ddg = Var - WT)

https://github.com/TheCOBRALab/DinoKnot
------------------------------------------------------------
NOTE: DinoKnot is implemented in C/C++ as a command-line (CLI) app,
compiled for Linux. On Windows, Python uses a subprocess to launch
the DinoKnot executable through Windows Subsystem for Linux (WSL).
WSL provides the Linux environment required to run DinoKnot, while
Python code handles execution and captures its output.
============================================================"""


import pandas as pd
import os                   # read env variables
import platform             # detect Windows, to decide how to reach the binary
import re                   # regular expressions, to pull numbers out of text
import subprocess           # run DinoKnot as an external command-line program
from .config import SPACER_LEN
from .structure import full_sgrna

# A Linux path, not a Windows one: DinoKnot lives inside WSL
DINOKNOT_DIR = os.environ.get("DINOKNOT_DIR", "~/DinoKnot")

# True when the project's Python is on Windows
ON_WINDOWS = platform.system() == "Windows"


def is_available() -> bool:
    """Is the DinoKnot binary built and reachable?"""

    if ON_WINDOWS:
        # Run the executable check through WSL
        probe = ["wsl", "bash", "-lc", f"test -x {DINOKNOT_DIR}/build/DinoKnot"]
    else:
        # Check the executable directly on Linux/masOS
        probe = ["test", "-x", os.path.expanduser(f"{DINOKNOT_DIR}/build/DinoKnot")]

    try:
        # Return True if the binary exists and is executable
        return subprocess.run(probe, capture_output=True).returncode == 0
    except FileNotFoundError:
        # WSL or the test command could not be found
        return False


'''------------------------------------------------------------
Reading DinoKnot's Output
------------------------------------------------------------'''
# DinoKnot joins the two molecules with this spacer in its output
LINKER = "XXXXX"
# "Seq: <guide>XXXXX<target>"
SEQ_LINE = re.compile(r"^Seq:\s+(\S+)\s*$")
# "Result_0: <dot-bracket> (MFE)"
RESULT_LINE = re.compile(r"^Result_\d+:\s+(\S+)\s+\((-?\d+\.?\d*)\)\s*$")
# Pseudoknots need pairs that cross; DinoKnot uses several bracket systems
BRACKETS = (("(", ")"), ("[", "]"), ("{", "}"), ("<", ">"))


def pair_table(structure: str) -> dict:
    """Maps each position to the position it pairs with, or nothing."""

    # Process each bracket type independently
    pairs = {}
    for open_c, close_c in BRACKETS:
        stack = []
        for i, ch in enumerate(structure):
            # Store the position of each opening bracket until its partner is found
            if ch == open_c:
                stack.append(i)
            # Match each closing bracket to the most recent unmatched opening bracket
            elif ch == close_c:
                if not stack:
                    raise ValueError(f"unbalanced {close_c} in structure")
                j = stack.pop()
                pairs[i] = j
                pairs[j] = i
                
        # Check for unmatched opening brackets.
        if stack:
            raise ValueError(f"unbalanced {open_c} in structure")

    return pairs


def classify_spacer(structure: str, target_start: int) -> dict:
    """Classify spacer nucleotides by what they are paired with."""

    pairs = pair_table(structure)
    counts = {"bound": 0, "scaffolded": 0, "self": 0, "free": 0}

    # Examine each nucleotide in the spacer
    # (positions 0-19 are the spacer; the target starts after the linker)
    for i in range(SPACER_LEN):
        j = pairs.get(i)
        # No pairing partner: spacer is unpaired
        if j is None:
            counts["free"] += 1
        # Partner past the linker means: spacer is bound to the target
        elif j >= target_start:
            counts["bound"] += 1
        # Partner inside the spacer: spacer is paired with itself
        elif j < SPACER_LEN:
            counts["self"] += 1
        # Anything else: spacer is held by the scaffold
        else:
            counts["scaffolded"] += 1

    return counts


def parse_output(output: str) -> dict:
    """Extract the target sequence, predicted structures, and energies from DinoKnot output."""

    seq = None
    results = []

    for line in output.splitlines():
        # Extract the sequence used in the DinoKnot calculation
        match = SEQ_LINE.match(line)
        if match:
            seq = match.group(1)
            continue

        # Collect each predicted structure and its interaction energy
        match = RESULT_LINE.match(line)
        if match:
            results.append((match.group(1), float(match.group(2))))

    # Check that the output contains a valid sequence and at least one structure
    if seq is None or LINKER not in seq:
        raise RuntimeError(f"No Seq line or linker in DinoKnot output:\n{output}")
    if not results:
        raise RuntimeError(f"No structures found in DinoKnot output:\n{output}")

    # Locate the first nucleotide of the target sequence, after the linker
    target_start = seq.index(LINKER) + len(LINKER)

    # Select the structure with the lowest (most favourable) interaction energy
    structure, energy = min(results, key=lambda r: r[1])

    detail = {
        "energy": energy,                                   # lowest interaction free energy
        "structure": structure,                             # structure associated with the lowest energy
        "n_subopt": len(results),                           # total number of structures returned
        "subopt_range": max(e for _, e in results) - energy # energy range across returned structures
    }

    # Classify spacer nucleotides by their pairing partners
    detail.update(classify_spacer(structure, target_start))

    return detail


'''------------------------------------------------------------
Minimum Interaction Free Energy of a gRNA-Target Duplex
------------------------------------------------------------'''
# Guards the shell string built for WSL
VALID_SEQUENCE = re.compile(r"^[ACGTU]+$")


def duplex_detail(grna: str, target_dna: str) -> dict:
    """Predict guide-target structures and summarize spacer pairing."""

    """
    NOTE: Why full_sgrna is needed for RNA, but only the protospacer for DNA?
    Because of what each one is doing when Cas9 is working.

    RNA: The scaffold is free. It's attached to the spacer and it's single-stranded.
    Nothing stops it folding back and grabbing part of the spacer. That creates competition,
    so leaving it out produces a guide that looks more available than it is.

    DNA: The flanking (neighbouring) DNA is busy. It's zipped to the other DNA strand.
    Cas9 only unzips the 20-base protospacer; everything either side stays double-stranded.
    So the flanks can't reach out and pair with the guide (they're already occupied).
    """

    # The whole sgRNA is folded, not the spacer alone: the scaffold is attached
    # and competes with the target for the spacer (see the note above)
    guide_rna = full_sgrna(grna)
    target_dna = target_dna.upper()

    # Validate sequences; only ACGTU are allowed
    for sequence in (guide_rna, target_dna):
        if not VALID_SEQUENCE.match(sequence):
            raise ValueError(f"Not a nucleotide sequence: {sequence!r}")

    # Build the DinoKnot command: guide RNA as seq1 and target DNA as seq2
    dinoknot = ["./build/DinoKnot", # path to compiled DinoKnot executable
                "--s1", guide_rna,  # seq1: guide RNA sequence
                "--s2", target_dna, # seq2: target DNA sequence
                "--t2", "1"]        # seq2 type: RNA=omitted, DNA=1, PMO=2

    # DinoKnot loads simfold/params/ relative to the current directory
    if ON_WINDOWS:
        # Run DinoKnot through WSL, changing to its directory first
        command = ["wsl", "bash", "-lc", f"cd {DINOKNOT_DIR} && {' '.join(dinoknot)}"]
        working_dir = None
    else:
        # Run the executable directly from its directory
        command = dinoknot
        working_dir = os.path.expanduser(DINOKNOT_DIR)

    # Run DinoKnot and capture its standard output and error.
    run = subprocess.run(command, cwd=working_dir, capture_output=True, text=True)

    # Stop if DinoKnot failed; its output cannot be parsed reliably
    if run.returncode != 0:
        raise RuntimeError(f"DinoKnot exited {run.returncode}:\n{run.stderr}")

    # Extract the structures and energies from DinoKnot's output
    detail = parse_output(run.stdout)

    return detail


def duplex_energy(grna: str, target_dna: str) -> float:
    """Energy only."""

    # Extract the interaction energy from the duplex results
    detail = duplex_detail(grna, target_dna)

    return detail["energy"]


'''------------------------------------------------------------
Allele Discrimination
------------------------------------------------------------'''
# Watson-Crick base complements, used to convert the protospacer-strand sequence 
# into the complementary target strand recognized by the guide RNA
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a sequence."""

    # Reverse the sequence and replace each base with its Watson-Crick complement
    reverse = reversed(seq.upper())
    complement = "".join(COMPLEMENT[b] for b in reverse)

    return complement


def allele_discrimination(grna: str, wt_target: str, var_target: str) -> dict:
    """Compare guide-target binding energies and spacer pairing for WT and variant alleles."""

    # Fold the guide against each allele independently
    wt = duplex_detail(grna, wt_target)
    var = duplex_detail(grna, var_target)

    # Calculate the energy difference (variant minus WT)
    ddg = var["energy"] - wt["energy"]

    result = {
        # Interaction energies and their difference
        "dg_wt": wt["energy"],
        "dg_var": var["energy"],
        "ddg": ddg,

        # Number of spacer bases paired with the target
        "bound_wt": wt["bound"],
        "bound_var": var["bound"],

        # Number of spacer bases paired with the scaffold or linker
        "scaffolded_wt": wt["scaffolded"],
        "scaffolded_var": var["scaffolded"],

        # Number of spacer bases paired with another spacer base
        "self_wt": wt["self"],
        "self_var": var["self"],

        # Number of unpaired spacer bases
        "free_wt": wt["free"],
        "free_var": var["free"],

        # Predicted dot-bracket structures of the full complexes (for VARNA)
        "structure_wt": wt["structure"],
        "structure_var": var["structure"],

        # Number of predicted structures and their energy range
        "n_subopt_wt": wt["n_subopt"],
        "n_subopt_var": var["n_subopt"],
        "subopt_range_wt": wt["subopt_range"],
        "subopt_range_var": var["subopt_range"]
    }

    return result


'''------------------------------------------------------------
Table Assembly
------------------------------------------------------------'''


def add_dinoknot(guides: pd.DataFrame) -> pd.DataFrame:
    """Add DinoKnot allele-discrimination features to a guide table.

    Folds each guide against both the WT and variant targets to compare
    predicted interaction energies and spacer pairing. Unlike sgRNA-only
    structural features, these calculations depend on the target allele,
    requiring two folds per row.
    """

    print(f"[dino] DinoKnot on {len(guides)} rows...")

    rows = []
    step = max(1, len(guides) // 20)

    # Calculate allele-discrimination features for each guide–target pair
    for i, row in enumerate(guides.itertuples(), 1):
        try:
            # Add allele-discrimination energies and spacer pairing features
            rows.append(allele_discrimination(
                row.Guide,
                reverse_complement(row.WT_Target),
                reverse_complement(row.Var_Target)
            ))

        except Exception as err:
            # Preserve the row with placeholder values if folding fails
            blank = {
                "dg_wt": float("nan"),
                "dg_var": float("nan"),
                "ddg": float("nan")
            }
            for side in ("wt", "var"):
                for col in ("bound", "scaffolded", "self", "free",
                            "n_subopt", "subopt_range"):
                    blank[f"{col}_{side}"] = float("nan")
                blank[f"structure_{side}"] = ""

            rows.append(blank)
            print(f"[dino]   row {i} failed: {str(err).splitlines()[0]}")

        # Report progress at regular intervals
        if i % step == 0:
            print(f"[dino]   {i}/{len(guides)}")

    # Append the DinoKnot results to the original guide table
    result = pd.concat(
        [guides.reset_index(drop=True), pd.DataFrame(rows)],
        axis=1
    )

    return result
