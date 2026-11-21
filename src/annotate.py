"""============================================================
bpRNA annotation of the suboptimal ensemble
------------------------------------------------------------
What  : Runs bpRNA over every structure written by export.py and
        reads back what each spacer base sits in: a stem, a
        hairpin loop, an internal loop, a bulge, a multiloop, or
        an exterior region. The point is the pattern across a
        guide's ensemble, not any single fold.
Input : data/derived/structures/subopt/<variant>_<guide>/*.dbn
Output: an .st file beside each .dbn, plus two tables in
        data/derived/analysis/
Run   : python -m src.annotate

https://github.com/hendrixlab/bpRNA
============================================================"""
'''NOTE: bpRNA is a Perl script needing Graph and Set::Object.
On Windows it is reached through WSL, like DinoKnot. Set BPRNA_DIR 
if it is not at ~/bpRNA.
        
bpRNA writes <name>.st into the current directory, not
beside the input, so each call runs with its own folder as the
working directory and the .st lands next to its .dbn.'''

import os
import platform
import subprocess
from collections import Counter
import pandas as pd
from .config import DERIVED, SPACER_LEN

# Directory for bpRNA Perl script
BPRNA_DIR = os.environ.get("BPRNA_DIR", "~/bpRNA")

# Platform-specific flag for Windows environment detection
ON_WINDOWS = platform.system() == "Windows"

# Directory for suboptimal structure files from export.py
STRUCTURES = DERIVED / "structures" / "subopt"
TABLES = DERIVED / "analysis"

# The PAM-proximal end, which is where WU-CRISPR found accessibility mattered
# Position 20 is PAM-proximal under this project's convention, see config.py
PAM_PROXIMAL = slice(SPACER_LEN - 3, SPACER_LEN)

'''------------------------------------------------------------
Run bpRNA on one file
------------------------------------------------------------
Returns the sequence, the dot-bracket, and the per-base
annotation string, or None when bpRNA produced nothing.
------------------------------------------------------------'''
def run_bprna(folder, filename):

    # Build the bpRNA command with the Perl script and input filename
    command = ["perl", f"{BPRNA_DIR}/bpRNA.pl", filename]

    # Adjust the command and working directory depending on the platform
    if ON_WINDOWS:
        # On Windows, convert the folder path to a WSL-compatible absolute path
        wsl_folder = subprocess.run(["wsl", "wslpath", "-a", str(folder)],
                                    capture_output=True, text=True).stdout.strip()
        # Build a WSL command that changes to the converted path and runs bpRNA
        command = ["wsl", "bash", "-lc", f"cd {wsl_folder} && {' '.join(command)}"]
        working_dir = None
    else:
        # On Linux, run the command directly in the folder
        working_dir = str(folder)

    # Execute the bpRNA command with the appropriate working directory
    subprocess.run(command, cwd=working_dir, capture_output=True, text=True)

    # The .st file should now be present next to the .dbn file
    st = (folder / filename).with_suffix(".st")
    if not st.exists():
        return None

    # Read the annotation file and skip comment lines (those starting with #)
    body = [l for l in st.read_text().splitlines() if l and not l.startswith("#")]
    if len(body) < 3:
        return None
    
    # Return sequence, structure, and per-base annotation from the first valid structure
    return body[0], body[1], body[2]

'''------------------------------------------------------------
Annotate every exported structure
------------------------------------------------------------'''
def annotate_all() -> pd.DataFrame:

    rows = []
    # Get all guide-specific folders in the suboptimal structures directory
    folders = sorted(p for p in STRUCTURES.iterdir() if p.is_dir())
    print(f"[bprna] annotating {len(folders)} guides...")

    # Iterate over each guide's folder and process all its structures
    for folder in folders:

        # Extract variant and guide name from folder name (format: variant_guide)
        variant, guide = folder.name.rsplit("_", 1)

        # Process each .dbn file for this guide
        for dbn in sorted(folder.glob("*.dbn")):
            result = run_bprna(folder, dbn.name)
            if result is None:
                print(f"[bprna]   no output for {folder.name}/{dbn.name}")
                continue
            sequence, structure, annotation = result
            if len(annotation) != len(sequence):
                print(f"[bprna]   length mismatch in {dbn.name}, skipped")
                continue

            # Extract the spacer region from the annotation
            spacer = annotation[:SPACER_LEN]
            
            # Build a row with variant, guide, rank, and annotation data
            row = {"Variant": variant, "Guide": guide, "rank": int(dbn.stem[1:]),
                   "spacer_context": spacer,
                   "pam_proximal": annotation[PAM_PROXIMAL]}
            
            # Count each structural element in the spacer and store as a fraction
            for letter, n in Counter(spacer).items():
                row[f"frac_{letter}"] = n / SPACER_LEN
            rows.append(row)

    return pd.DataFrame(rows).fillna(0.0)

'''------------------------------------------------------------
Summarise each guide across its ensemble
------------------------------------------------------------
The per-guide answer to what the spacer is doing: the average
share of the spacer in each element, and how often the
PAM-proximal end is unpaired rather than in a stem.
------------------------------------------------------------'''
def summarise(per_structure: pd.DataFrame) -> pd.DataFrame:

    # Get all fraction columns (one per structural element)
    frac_cols = [c for c in per_structure.columns if c.startswith("frac_")]

    # Group by variant and guide, compute mean fractions, and round to 3 decimals
    summary = (per_structure.groupby(["Variant", "Guide"])[frac_cols]
               .mean().round(3).reset_index())

    # Determine when the PAM-proximal end is NOT in a stem (marked by 'S')
    free_end = (per_structure.assign(open_end=~per_structure.pam_proximal.str.contains("S"))
                .groupby(["Variant", "Guide"]).open_end.mean().round(3))
    
    # Merge the PAM-end accessibility back into the summary table
    summary = summary.merge(free_end.rename("pam_end_stem_free").reset_index(),
                            on=["Variant", "Guide"])
    return summary

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():

    # Ensure the output directory exists before writing any tables
    TABLES.mkdir(parents=True, exist_ok=True)

    # Annotate all structures using bpRNA to get per-structure annotations
    per_structure = annotate_all()
    if per_structure.empty:
        print("[bprna] nothing annotated; is bpRNA installed and on BPRNA_DIR?")
        return

    # Write the per-structure annotations (each rank of each guide) to a CSV file
    per_structure.to_csv(TABLES / "bprna_per_structure.csv", index=False)
    
    # Summarize across the ensemble and write per-guide results to a CSV file
    summary = summarise(per_structure)
    summary.to_csv(TABLES / "bprna_per_guide.csv", index=False)
    print(f"[bprna] {len(per_structure)} structures over {len(summary)} guides")
    print(f"[bprna] 2 tables to {TABLES.name}/")

# Run the annotation pipeline if this script is executed directly
if __name__ == "__main__":
    main()
