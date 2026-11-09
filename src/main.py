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

from .config import RAW, DERIVED
from .merge import add_structure
from .dinoknot import allele_discrimination

'''------------------------------------------------------------
Step 1: Load the candidate guides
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
Step 2: DinoKnot allele discrimination (slow: ~10 s per row)
------------------------------------------------------------'''
def add_dinoknot(guides: pd.DataFrame) -> pd.DataFrame:

    # Print a message indicating the start of DinoKnot processing
    print(f"[main] DinoKnot on {len(guides)} rows...")

    # Initialize a list to store the results for each row
    # Iterate over each row and apply allele discrimination
    rows = []
    for i, row in enumerate(guides.itertuples(), 1):
        try:
            # Apply allele discrimination to the current row
            rows.append(allele_discrimination(row.Guide, row.Ref_Target, row.Alt_Target))
        except RuntimeError as err:
            # No favourable structure; record it, don't stop the run
            rows.append({"dg_wt": float("nan"),
                         "dg_var": float("nan"),
                         "ddg": float("nan")})
            print(f"[main]   row {i} failed: {err.args[0].splitlines()[0]}")

        # Print progress every 10 rows
        if i % 10 == 0:
            print(f"[main]   {i}/{len(guides)}")

    # Return the guides with the DinoKnot results appended
    return pd.concat([guides.reset_index(drop=True), pd.DataFrame(rows)], axis=1)

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():

    # Load the candidate guides from the raw CSV
    guides = load_guides()
    # Add ViennaRNA structure information (fast)
    guides = add_structure(guides)
    # Add DinoKnot allele discrimination (slow)
    guides = add_dinoknot(guides)

    # Write the final guides with all annotations to the derived CSV
    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")

# Run the main function if this script is executed directly
if __name__ == "__main__":
    main()
    