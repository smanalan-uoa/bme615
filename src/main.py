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
    path = RAW / "guide_comparison.csv"
    guides = pd.read_csv(path)

    print(f"[main] loaded {len(guides)} rows, "
          f"{guides['Guide'].nunique()} unique guides from {path.name}")
    return guides

'''------------------------------------------------------------
Step 2: DinoKnot allele discrimination (slow: ~10 s per row)
------------------------------------------------------------'''
def add_dinoknot(guides: pd.DataFrame) -> pd.DataFrame:
    print(f"[main] DinoKnot on {len(guides)} rows...")

    rows = []
    for i, row in enumerate(guides.itertuples(), 1):
        try:
            rows.append(allele_discrimination(row.Guide,
                                              row.Ref_Target,
                                              row.Alt_Target))
        except RuntimeError as err:
            # No favourable structure — record it, don't stop the run
            rows.append({"dg_wt": float("nan"),
                         "dg_var": float("nan"),
                         "ddg": float("nan")})
            print(f"[main]   row {i} failed: {err.args[0].splitlines()[0]}")

        if i % 10 == 0:
            print(f"[main]   {i}/{len(guides)}")

    return pd.concat([guides.reset_index(drop=True),
                      pd.DataFrame(rows)], axis=1)

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():
    guides = load_guides()
    guides = add_structure(guides)     # ViennaRNA — fast
    guides = add_dinoknot(guides)      # DinoKnot  — slow

    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")


if __name__ == "__main__":
    main()
