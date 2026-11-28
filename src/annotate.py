"""============================================================
bpRNA Annotation of the Suboptimal Structures
------------------------------------------------------------
What  : Runs bpRNA over every structure written by export.py 
        and reads back what each spacer base sits in: a stem, 
        a hairpin loop, an internal loop, a bulge, a multiloop, 
        or an exterior region. The point is the pattern across 
        a guide's ensemble, not any single fold.
Input : data/derived/structures/subopt/<variant>_<guide>/*.dbn
Output: an .st file beside each .dbn, plus two tables in
        data/derived/analysis/
Run   : python -m src.annotate

https://github.com/hendrixlab/bpRNA
------------------------------------------------------------
NOTE: bpRNA is a Perl script needing Graph and Set::Object.
On Windows it is reached through WSL, like DinoKnot. Set BPRNA_DIR
if it is not at ~/bpRNA.

bpRNA writes <name>.st into the current directory, not
beside the input, so each call runs with its own folder as the
working directory and the .st lands next to its .dbn.
============================================================"""


import os
import platform
import subprocess
from collections import Counter
import pandas as pd
from .config import DERIVED, SPACER_LEN

# A Linux path, not a Windows one: bpRNA is accessed through WSL when running on Windows
BPRNA_DIR = os.environ.get("BPRNA_DIR", "~/bpRNA")

# True when the project's Python environment is running on Windows
ON_WINDOWS = platform.system() == "Windows"

# Output directories for suboptimal structures and analysis tables
STRUCTURES = DERIVED / "structures" / "subopt"
TABLES = DERIVED / "analysis"

# Last three spacer positions, corresponding to the PAM-proximal end
# (position 20 is PAM-proximal under this project's convention (see config.py))
PAM_PROXIMAL = slice(SPACER_LEN - 3, SPACER_LEN)


'''------------------------------------------------------------
Running bpRNA
------------------------------------------------------------'''


def run_bprna(folder, filename):
    """Run bpRNA on one file.

    Returns the sequence, dot-bracket structure, and per-base annotation,
    or None if bpRNA fails to produce a valid output file.
    """

    command = ["perl", f"{BPRNA_DIR}/bpRNA.pl", filename]

    if ON_WINDOWS:
        # Convert the output folder to a WSL-compatible path
        wsl_folder = subprocess.run(["wsl", "wslpath", "-a", str(folder)],
                                    capture_output=True, text=True).stdout.strip()

        # Run bpRNA through WSL, changing to the output folder first
        command = ["wsl", "bash", "-lc", f"cd {wsl_folder} && {' '.join(command)}"]
        working_dir = None
    else:
        # Run bpRNA directly from the output folder
        working_dir = str(folder)

    # Run bpRNA and capture its output
    subprocess.run(command, cwd=working_dir, capture_output=True, text=True)

    # Check whether bpRNA generated the expected .st output file
    st = (folder / filename).with_suffix(".st")
    if not st.exists():
        return None

    # Read the output file and remove blank lines and comments.
    lines = st.read_text().splitlines()
    body = []
    for line in lines:
        if line and not line.startswith("#"):
            body.append(line)

    # Extract the sequence, structure, and per-base annotation.
    if len(body) < 3:
        return None

    sequence = body[0]
    structure = body[1]
    annotation = body[2]

    return sequence, structure, annotation


def annotate_all() -> pd.DataFrame:
    """Annotate every exported structure."""

    rows = []
    folders = sorted(p for p in STRUCTURES.iterdir() if p.is_dir())
    print(f"[bprna] annotating {len(folders)} guides...")

    for folder in folders:

        # Separate the variant name and guide sequence using the last underscore
        variant, guide = folder.name.rsplit("_", 1)

        for dbn in sorted(folder.glob("*.dbn")):
            result = run_bprna(folder, dbn.name)
            if result is None:
                print(f"[bprna]   no output for {folder.name}/{dbn.name}")
                continue
            sequence, structure, annotation = result

            # Skip structures if the annotation length does not match the sequence
            if len(annotation) != len(sequence):
                print(f"[bprna]   length mismatch in {dbn.name}, skipped")
                continue

            # Extract the annotation corresponding to the 20-nt spacer
            spacer = annotation[:SPACER_LEN]

            row = {"Variant": variant, "Guide": guide, "rank": int(dbn.stem[1:]),
                   "spacer_context": spacer,
                   "pam_proximal": annotation[PAM_PROXIMAL]}

            # Calculate the fraction of spacer positions assigned to each structural element
            for letter, n in Counter(spacer).items():
                row[f"frac_{letter}"] = n / SPACER_LEN
            rows.append(row)

    return pd.DataFrame(rows).fillna(0.0)


'''------------------------------------------------------------
Per-Guide Summary
------------------------------------------------------------'''


def summarise(per_structure: pd.DataFrame) -> pd.DataFrame:
    """Summarise each guide across its ensemble.

    Reports the average fraction of spacer positions assigned to each
    structural element, and how often the PAM-proximal end is not part 
    of a stem.
    """

    # Identify columns containing the fraction of spacer positions in each element
    frac_cols = [c for c in per_structure.columns if c.startswith("frac_")]

    # Calculate the mean fraction for each structural element across structures
    summary = (
        per_structure.groupby(["Variant", "Guide"])[frac_cols]
        .mean()
        .round(3)
        .reset_index()
    )

    # Identify structures where the PAM-proximal end is not annotated as a stem ('S')
    free_end = (
        per_structure.assign(
            open_end=~per_structure.pam_proximal.str.contains("S")
        )
        .groupby(["Variant", "Guide"]).open_end
        .mean()
        .round(3)
    )

    # Add the fraction of structures with a stem-free PAM-proximal end to the summary
    summary = summary.merge(
        free_end.rename("pam_end_stem_free").reset_index(),
        on=["Variant", "Guide"]
    )

    return summary


'''------------------------------------------------------------
Entry Point
------------------------------------------------------------'''


def main():
    """Annotate exported structures with bpRNA and generate summary tables."""
    
    TABLES.mkdir(parents=True, exist_ok=True)

    # Stop if no structures were successfully annotated
    per_structure = annotate_all()
    if per_structure.empty:
        print("[bprna] nothing annotated; is bpRNA installed and on BPRNA_DIR?")
        return

    # Save the per-structure annotations and per-guide summary
    per_structure.to_csv(TABLES / "bprna_per_structure.csv", index=False)

    summary = summarise(per_structure)
    summary.to_csv(TABLES / "bprna_per_guide.csv", index=False)

    # Report the number of structures and guides processed, and where the tables were saved
    print(f"[bprna] {len(per_structure)} structures over {len(summary)} guides")
    print(f"[bprna] 2 tables to {TABLES.name}/")


if __name__ == "__main__":
    main()
