"""============================================================
Pipeline entry point
------------------------------------------------------------
What  : Runs the whole analysis end to end. Each step is a function; 
        main() calls them in order.
Input : data/derived/guide_comparison.csv (from R/02_generate_guides.R)
Output: data/derived/guides_full.csv
Run   : python -m src.main
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
from .config import DERIVED
from .dinoknot import add_dinoknot
from .elevation import add_elevation
from .export import export_structures
from .structure import add_structure

'''------------------------------------------------------------
Load the candidate guides 
(MIT / CFD / CCTop already scored by R/02_generate_guides.R)
------------------------------------------------------------'''
def load_guides() -> pd.DataFrame:

    # Read the raw guide comparison CSV
    path = DERIVED / "guide_comparison.csv"
    guides = pd.read_csv(path)

    # Print a summary of the loaded guides
    print(f"[main] loaded {len(guides)} rows, "
          f"{guides['Guide'].nunique()} unique guides from {path.name}")

    # Return the loaded guides
    return guides

'''------------------------------------------------------------
Cross-check the R scoring against Elevation (reproducibility)
------------------------------------------------------------
R and Elevation implement the same published formulas independently,
so the two should agree. MIT is reported 0-100 by R and 0-1 by Elevation, 
hence the scale factor. CFD has no Elevation counterpart here 
(STable 19 is missing from the archive), so it is checked against
Doench's table in tests/test_scoring_reference.py instead.
------------------------------------------------------------'''
CROSS_CHECKS = [
    ("MIT",   "MIT_WT",   "mit_elev",   100.0),
    ("CCTop", "CCTop_WT", "cctop_elev",   1.0),
]

def check_scoring(guides: pd.DataFrame, tolerance: float = 1e-6) -> None:

    print("[main] cross-checking R scoring against Elevation:")

    # Iterate over each scoring method to perform the cross-checks
    for method, r_column, elev_column, scale in CROSS_CHECKS:

        # The Elevation columns are absent when the container has not run
        if elev_column not in guides.columns:
            print(f"[main]   {method:6} skipped, {elev_column} not in table")
            continue

        # Compare only rows where both implementations produced a score
        pair = guides[[r_column, elev_column]].dropna()
        if pair.empty:
            print(f"[main]   {method:6} skipped, no rows scored by both")
            continue

        # Worst disagreement between the two implementations
        diff = (pair[r_column] - pair[elev_column] * scale).abs().max()
        status = "OK" if diff < tolerance else "MISMATCH"
        print(f"[main]   {method:6} {len(pair):3d}/{len(guides)} rows, "
              f"max difference {diff:.2e}  [{status}]")

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():

    # Load the candidate guides from the raw CSV
    guides = load_guides()
    # Step 2: ViennaRNA structure features (fast)
    guides = add_structure(guides)
    # Step 3: DinoKnot allele discrimination (slow)
    guides = add_dinoknot(guides)
    # Step 4: Elevation scores (runs the container if needed)
    guides = add_elevation(guides)
    # Step 5: check the R scoring against Elevation
    check_scoring(guides)

    # Write the final guides with all annotations to the derived CSV
    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")

    # Step 6: dot-bracket files for VARNA and bpRNA. Fast, nothing refolds here,
    # so a full run always leaves the structure files beside the CSV
    export_structures(guides)

# Run the main function if this script is executed directly
if __name__ == "__main__":
    main()
