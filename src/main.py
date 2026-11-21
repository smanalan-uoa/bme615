"""============================================================
Pipeline entry point
------------------------------------------------------------
What  : Runs the whole analysis end to end. Each step is a function; 
        main() calls them in order.
Input : data/derived/guide_comparison.csv (from R/02_generate_guides.R)
Output: data/derived/guides_full.csv
Run   : python -m src.main
============================================================"""
import pandas as pd
from .config import DERIVED, RAW
from .dinoknot import add_dinoknot
from .elevation import add_elevation
from .export import export_structures, export_subopt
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
Cross-check the R scoring against independent implementations
------------------------------------------------------------
Two families, because the three scorers have different counterparts.

MIT and CCTop are checked against Elevation, which implements the same
published formulas, over the candidate guides. MIT is reported 0-100 by R
and 0-1 by Elevation, hence the scale factor.

CFD has no Elevation counterpart here, since STable 19 is missing from the archive. 
It is checked against CRISPOR's own published scores over the whole off-target
benchmark instead, which is 24,522 sites rather than 17, making it the stronger of 
the two results.

Each check reports its worst disagreement and whether it passed. main() puts
its output on disk before acting on them, so a failure can stop the run
without discarding it.
------------------------------------------------------------'''
# Scorers with an Elevation counterpart: name, R column, Elevation column, scale
ELEVATION_CHECKS = [
    ("MIT",   "MIT_WT",   "mit_elev",   100.0),
    ("CCTop", "CCTop_WT", "cctop_elev",   1.0),
]

# R's CFD against CRISPOR's, over the off-target benchmark
BENCHMARK = RAW / "original_crispor_guide_mapping.csv"
PAIRED = DERIVED / "paired_scores.csv"

# A site is identified by the pair of sequences, not by the guide alone
SITE_KEY = ["otSeq", "guideSeq"]

'''Outcome dictionary for a check result'''
def outcome(method, source, rows, worst, tolerance, note=""):

    # Construct the outcome dictionary with the provided information
    # ok is None for a check that could not run, which is not the same as one that failed
    return {"method": method, "source": source, "rows": rows, "worst": worst,
             "ok": None if worst is None else worst < tolerance, "note": note}

'''Check R scoring against Elevation'''
def check_against_elevation(guides: pd.DataFrame, tolerance: float) -> list:

    results = []
    for method, r_column, elev_column, scale in ELEVATION_CHECKS:

        # The Elevation columns are absent when the container has not run
        if elev_column not in guides.columns:
            results.append(outcome(method, "Elevation", 0, None, tolerance,
                                   f"{elev_column} not in table"))
            continue

        # Compare only rows where both implementations produced a score
        pair = guides[[r_column, elev_column]].dropna()
        if pair.empty:
            results.append(outcome(method, "Elevation", 0, None, tolerance,
                                   "no rows scored by both"))
            continue

        # Worst disagreement between the two implementations
        worst = float((pair[r_column] - pair[elev_column] * scale).abs().max())
        results.append(outcome(method, "Elevation", len(pair), worst, tolerance))

    return results

'''Check CFD scoring against the CRISPOR benchmark'''
def check_cfd_against_benchmark(tolerance: float) -> dict:

    # paired_scores.csv is R/01's output, so it is missing until that has run
    if not (BENCHMARK.exists() and PAIRED.exists()):
        return outcome("CFD", "CRISPOR", 0, None, tolerance,
                       f"{PAIRED.name} not present; run R/01_benchmark_offtargets.R")

    published = (pd.read_csv(BENCHMARK, usecols=SITE_KEY + ["cfdScore"])
                   .drop_duplicates(SITE_KEY))
    scored = pd.read_csv(PAIRED, usecols=SITE_KEY + ["CFD"])

    # Inner join: the benchmark holds sites R/01 filtered out
    pair = (scored.merge(published, on=SITE_KEY, how="inner")
                  .dropna(subset=["CFD", "cfdScore"]))
    if pair.empty:
        return outcome("CFD", "CRISPOR", 0, None, tolerance, "no sites matched")

    worst = float((pair["CFD"] - pair["cfdScore"]).abs().max())
    return outcome("CFD", "CRISPOR", len(pair), worst, tolerance)

'''Check all scoring methods against their respective benchmarks'''
def check_scoring(guides: pd.DataFrame, tolerance: float = 1e-6) -> list:

    print("[main] cross-checking the R scoring:")

    results = check_against_elevation(guides, tolerance)
    results.append(check_cfd_against_benchmark(tolerance))

    for r in results:
        # A check that could not run is reported differently from one that failed
        if r["ok"] is None:
            print(f"[main]   {r['method']:6} skipped, {r['note']}")
        else:
            status = "OK" if r["ok"] else "MISMATCH"
            print(f"[main]   {r['method']:6} vs {r['source']:9} "
                  f"{r['rows']:6d} rows, max difference {r['worst']:.2e}  [{status}]")

    return results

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
    # Step 5: check the R scoring against Elevation and CRISPOR
    results = check_scoring(guides)

    # Write the final guides with all annotations to the derived CSV
    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")

    # Step 6: dot-bracket files for VARNA and bpRNA. Fast, nothing refolds here,
    # so a full run always leaves the structure files beside the CSV
    export_structures(guides)
    export_subopt(guides)

    # Everything is on disk now, so a failed cross-check stops the run with a
    # non-zero exit code without throwing away the work that produced it
    failed = [r["method"] for r in results if r["ok"] is False]
    if failed:
        raise SystemExit(f"[main] scoring cross-check FAILED for {', '.join(failed)}")

# Run the main function if this script is executed directly
if __name__ == "__main__":
    main()
