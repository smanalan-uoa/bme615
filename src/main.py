"""============================================================
Pipeline entry point
------------------------------------------------------------
What  : Runs the whole analysis end to end. Each step is a
        function; main() calls them in order.
Input : data/raw/guide_comparison.csv  (from R/02_generate_guides.R)
Output: data/derived/guides_full.csv
Run   : python -m src.main
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
from . import scoring
from .config import RAW, DERIVED
from .structure import add_structure
from .dinoknot import add_dinoknot
from .elevation import add_elevation

'''------------------------------------------------------------
Load the candidate guides 
(MIT / CFD / CCTop already scored by R/02_generate_guides.R)
------------------------------------------------------------'''
def load_guides() -> pd.DataFrame:

    # Read the raw guide comparison CSV
    path = RAW / "guide_comparison.csv"
    guides = pd.read_csv(path)

    # Print a summary of the loaded guides
    print(f"[main] loaded {len(guides)} rows, "
          f"{guides['Guide'].nunique()} unique guides from {path.name}")

    # Return the loaded guides
    return guides


'''------------------------------------------------------------
Cross-check the Python scoring port against R
(reproducibility)
------------------------------------------------------------'''
def check_scoring(guides: pd.DataFrame, tolerance: float = 1e-6) -> None:

    # Skip the check if scoring.py is not implemented
    SCORERS = ("mismatch_positions", "mit", "cctop", "cfd")
    if not all(hasattr(scoring, s) for s in SCORERS):
        print("[main] scoring.py not implemented. Skipping cross-check.")
        return

    # Initialize the worst-case difference for each scoring method
    worst = {"MIT": 0.0, "CFD": 0.0, "CCTop": 0.0}
    compared = 0

    # Iterate over each guide and compare Python scoring to R reference scores
    for row in guides.itertuples():

        # PAM-selective guides have no reference score to compare against
        if pd.isna(row.MIT_Ref):
            continue

        # Compute the mismatch positions for the current guide and reference target
        positions = scoring.mismatch_positions(row.Guide, row.Ref_Target)

        # Update the worst-case difference for the MIT score
        worst["MIT"] = max(worst["MIT"], abs(scoring.mit(positions) - row.MIT_Ref))
        # Update the worst-case difference for the CFD score
        worst["CFD"] = max(worst["CFD"], abs(scoring.cfd(row.Guide, row.Ref_Target, row.Ref_PAM) - row.CFD_Ref))
        # Update the worst-case difference for the CCTop score
        worst["CCTop"] = max(worst["CCTop"], abs(scoring.cctop(positions) - row.CCTop_Ref))

        # Increment the count of compared rows
        compared += 1

    # Report the results of the cross-check
    print(f"[main] Python vs R scoring, {compared}/{len(guides)} rows compared:")

    # Print the worst-case difference for each scoring method
    for method, diff in worst.items():
        # Determine the status based on whether the difference is within the tolerance
        status = "OK" if diff < tolerance else "MISMATCH"
        # Print the status for the current scoring method
        print(f"[main]   {method:6} max difference {diff:.2e}  [{status}]")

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
    # Step 5: check the Python scoring port against R
    check_scoring(guides)

    # Write the final guides with all annotations to the derived CSV
    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")

# Run the main function if this script is executed directly
if __name__ == "__main__":
    main()
