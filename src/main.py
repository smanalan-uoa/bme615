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
from .export import export_structures, export_subopt
from .structure import add_structure


def load_guides() -> pd.DataFrame:
    """Load the candidate guides.

    MIT, CFD, and CCTop are already scored by R/02_generate_guides.R.
    """

    path = DERIVED / "guide_comparison.csv"
    guides = pd.read_csv(path)

    print(f"[main] loaded {len(guides)} rows, "
          f"{guides['Guide'].nunique()} unique guides from {path.name}")

    return guides


'''------------------------------------------------------------
Cross-check the R scoring against an independent source
------------------------------------------------------------
CFD is checked against CRISPOR's own published scores over the whole
off-target benchmark, 24,522 sites rather than 17. Both derive from the
Doench weight table, so the check establishes that the sequence handling,
mismatch extraction, PAM extraction and record join are correct, rather
than that the formula has been independently rederived.

MIT and CCTop have no counterpart to check against. The benchmark ships
only cfdScore, and the Elevation container that previously supplied
independent implementations of both formulas has been removed from the
project. Neither is cross-checked here.

The check reports its worst disagreement and whether it passed. main()
puts its output on disk before acting on it, so a failure can stop the
run without discarding it.
------------------------------------------------------------'''


# R's CFD against CRISPOR's, over the off-target benchmark
BENCHMARK = RAW / "original_crispor_guide_mapping.csv"
PAIRED = DERIVED / "paired_scores.csv"

# A site is identified by the pair of sequences, not by the guide alone
SITE_KEY = ["otSeq", "guideSeq"]


def outcome(method, source, rows, worst, tolerance, note=""):
    """Build the result record for one check."""

    # ok is None for a check that could not run, which is not the same as one that failed
    return {"method": method, "source": source, "rows": rows, "worst": worst,
            "ok": None if worst is None else worst < tolerance, "note": note}


def check_cfd_against_benchmark(tolerance: float) -> dict:
    """Compare CFD against CRISPOR's published scores over the benchmark."""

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


def check_scoring(tolerance: float = 1e-6) -> list:
    """Check all scoring methods against their respective benchmarks."""

    print("[main] cross-checking the R scoring:")

    results = [check_cfd_against_benchmark(tolerance)]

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
    """Run the pipeline end to end and write its output."""

    guides = load_guides()
    # Step 2: ViennaRNA structure features (fast)
    guides = add_structure(guides)
    # Step 3: DinoKnot allele discrimination (slow)
    guides = add_dinoknot(guides)
    # Step 4: check the R scoring against CRISPOR's published scores
    results = check_scoring()

    out = DERIVED / "guides_full.csv"
    guides.to_csv(out, index=False)
    print(f"[main] wrote {out}  ({len(guides)} rows, {len(guides.columns)} columns)")

    # Step 5: dot-bracket files for VARNA and bpRNA. Fast, nothing refolds here,
    # so a full run always leaves the structure files beside the CSV
    export_structures(guides)
    export_subopt(guides)

    # Everything is on disk now, so a failed cross-check stops the run with a
    # non-zero exit code without throwing away the work that produced it
    failed = [r["method"] for r in results if r["ok"] is False]
    if failed:
        raise SystemExit(f"[main] scoring cross-check FAILED for {', '.join(failed)}")


if __name__ == "__main__":
    main()
