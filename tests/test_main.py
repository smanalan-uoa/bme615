"""============================================================
Tests for the scoring cross-checks
------------------------------------------------------------
What  : Checks that a disagreement between two implementations is
        detected and reported as a failure rather than printed and
        forgotten, and that the CFD benchmark comparison the report
        cites actually holds.
Run   : pytest tests/test_main.py -v
============================================================"""
import pandas as pd
import pytest
from src import main as M
from src.main import check_cfd_against_benchmark, check_scoring, SITE_KEY

# Tolerance for floating-point comparisons
TOL = 1e-6


# R reports MIT on 0-100 and Elevation on 0-1, so a correct pair differs by 100x
@pytest.fixture
def agreeing():
    return pd.DataFrame({"MIT_WT": [55.0, 20.0], "mit_elev": [0.55, 0.20],
                         "CCTop_WT": [1.5, 2.5], "cctop_elev": [1.5, 2.5]})


'''------------------------------------------------------------
CFD against the CRISPOR benchmark
------------------------------------------------------------'''


# Writes a stand-in for R/01's output and the raw benchmark beside it
def plant(tmp_path, monkeypatch, r_scores, published):
    sites = [("AAAA", "GGGG"), ("CCCC", "TTTT")]
    paired = pd.DataFrame(sites, columns=SITE_KEY).assign(CFD=r_scores)
    raw = pd.DataFrame(sites, columns=SITE_KEY).assign(cfdScore=published)

    paired_path, raw_path = tmp_path / "paired.csv", tmp_path / "raw.csv"
    paired.to_csv(paired_path, index=False)
    raw.to_csv(raw_path, index=False)

    monkeypatch.setattr(M, "PAIRED", paired_path)
    monkeypatch.setattr(M, "BENCHMARK", raw_path)


# Agreement across the benchmark is the reproducibility result for CFD
def test_matching_cfd_scores_pass(tmp_path, monkeypatch):
    plant(tmp_path, monkeypatch, [0.25, 0.70], [0.25, 0.70])
    r = check_cfd_against_benchmark(TOL)
    assert r["ok"] is True
    assert r["rows"] == 2
    assert r["source"] == "CRISPOR"


# A diverging CFD implementation must fail rather than be reported as a note
def test_diverging_cfd_scores_fail(tmp_path, monkeypatch):
    plant(tmp_path, monkeypatch, [0.25, 0.70], [0.25, 0.65])
    r = check_cfd_against_benchmark(TOL)
    assert r["ok"] is False
    assert r["worst"] == pytest.approx(0.05)


# Before R/01 has run there is nothing to compare, which is not a failure
def test_a_missing_benchmark_is_skipped(tmp_path, monkeypatch):
    monkeypatch.setattr(M, "PAIRED", tmp_path / "absent.csv")
    monkeypatch.setattr(M, "BENCHMARK", tmp_path / "absent.csv")
    r = check_cfd_against_benchmark(TOL)
    assert r["ok"] is None
    assert "R/01" in r["note"]


'''------------------------------------------------------------
The real benchmark
------------------------------------------------------------'''


# The number the report cites. Pinned here so a change to the R scoring, the
# crisprScore version, or the benchmark file cannot pass unnoticed
@pytest.mark.skipif(not (M.BENCHMARK.exists() and M.PAIRED.exists()),
                    reason="paired_scores.csv not present; run R/01_benchmark_offtargets.R")
def test_r_cfd_matches_crispor_across_the_whole_benchmark():
    r = check_cfd_against_benchmark(TOL)
    assert r["ok"] is True, f"worst CFD difference {r['worst']:.3e}"
    assert r["rows"] == 24522


'''------------------------------------------------------------
The scoring cross-check as a whole
------------------------------------------------------------'''


# CFD is the only scorer with a counterpart to check against, so it is the only
# verdict the cross-check can return. MIT and CCTop are reported unchecked
def test_the_cfd_check_gets_a_verdict():
    methods = {r["method"] for r in check_scoring()}
    assert methods == {"CFD"}


# The results carry enough for main() to decide whether to stop
def test_each_result_carries_a_verdict_and_a_count():
    for r in check_scoring():
        assert set(r) == {"method", "source", "rows", "worst", "ok", "note"}
        assert r["ok"] in (True, False, None)
