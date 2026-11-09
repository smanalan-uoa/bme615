"""============================================================
Join structure features onto the guide table
------------------------------------------------------------
What  : Adds ViennaRNA columns to the candidate guide table.
        One fold per unique guide. ViennaRNA is allele-independent.
Input : data/raw/guide_comparison.csv (from R/02_generate_guides.R)
Output: data/derived/guides_with_structure.csv
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
from .structure import fold_sgrna, spacer_accessibility
from .config import RAW, DERIVED

'''Add ViennaRNA structure features to the guide table.'''
def add_structure(guides: pd.DataFrame) -> pd.DataFrame:

    # Extract unique guides to avoid redundant folding calculations
    unique = guides["Guide"].unique()
    print(f"[merge] folding {len(unique)} unique guides...")

    # Prepare a list to store the computed structure information for each guide
    # Iterate over each unique guide and compute its structure information
    rows = []
    for i, g in enumerate(unique, 1):
        rows.append({
            "Guide": g,
            "mfe_sgrna": fold_sgrna(g)["mfe"],
            "spacer_unpaired": spacer_accessibility(g),
        })
        # Print progress for every 50 guides to monitor long-running computations
        if i % 50 == 0:
            print(f"[merge]   {i}/{len(unique)}")

    # Merge the computed structure information with the original guide data
    merged = guides.merge(pd.DataFrame(rows), on="Guide", how="left")

    # Return the merged DataFrame containing both the original guide information and the computed structure features
    return merged

'''Run as a script: python -m src.merge'''
if __name__ == "__main__":

    guides = pd.read_csv(RAW / "guide_comparison.csv")
    print(f"[merge] loaded {len(guides)} rows, {guides['Guide'].nunique()} unique guides")

    merged = add_structure(guides)

    out = DERIVED / "guides_with_structure.csv"
    merged.to_csv(out, index=False)
    print(f"[merge] wrote {out}")
