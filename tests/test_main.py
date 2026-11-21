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
from src.main import (check_against_elevation, check_cfd_against_benchmark,
                      check_scoring, ELEVATION_CHECKS, SITE_KEY)

# Tolerance for floating-point comparisons
TOL = 1e-6

# R reports MIT on 0-100 and Elevation on 0-1, so a correct pair differs by 100x
@pytest.fixture
def agreeing():
    return pd.DataFrame({"MIT_WT": [55.0, 20.0], "mit_elev": [0.55, 0.20],
                         "CCTop_WT": [1.5, 2.5], "cctop_elev": [1.5, 2.5]})

'''------------------------------------------------------------
Against Elevation
------------------------------------------------------------'''
# Two implementations of the same published formula should agree exactly
def test_matching_scores_pass(agreeing):
    for r in check_against_elevation(agreeing, TOL):
        assert r["ok"] is True, r
        assert r["rows"] == 2

# The scale factor is the thing most likely to be got wrong, so an unscaled
# MIT column must be caught rather than silently accepted
def test_an_unscaled_column_is_caught(agreeing):
    wrong = agreeing.assign(mit_elev=agreeing.MIT_WT)
    results = {r["method"]: r for r in check_against_elevation(wrong, TOL)}
    assert results["MIT"]["ok"] is False
    assert results["CCTop"]["ok"] is True

# A real disagreement reports its size, not just its existence
def test_a_disagreement_reports_how_large_it_is(agreeing):
    wrong = agreeing.assign(cctop_elev=[1.5, 2.9])
    results = {r["method"]: r for r in check_against_elevation(wrong, TOL)}
    assert results["CCTop"]["ok"] is False
    assert results["CCTop"]["worst"] == pytest.approx(0.4)

# A check that could not run is not a check that failed, and the difference
# decides whether the pipeline stops
def test_missing_columns_are_skipped_not_failed():
    for r in check_against_elevation(pd.DataFrame({"MIT_WT": [1.0]}), TOL):
        assert r["ok"] is None
        assert r["rows"] == 0
        assert "not in table" in r["note"]

# Rows only one implementation scored carry no information about agreement
def test_rows_missing_either_score_are_dropped(agreeing):
    partial = agreeing.copy()
    partial.loc[1, "mit_elev"] = float("nan")
    results = {r["method"]: r for r in check_against_elevation(partial, TOL)}
    assert results["MIT"]["rows"] == 1
    assert results["MIT"]["ok"] is True

# Every scorer with a counterpart is listed once
def test_every_elevation_check_is_distinct():
    methods = [m for m, *_ in ELEVATION_CHECKS]
    assert len(methods) == len(set(methods))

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
All three scorers together
------------------------------------------------------------'''
# A scorer the project reports but never checks is the hole these tests exist
# to close, so every one of the three must come back with a verdict
def test_all_three_scorers_get_a_verdict(agreeing):
    methods = {r["method"] for r in check_scoring(agreeing)}
    assert methods == {"MIT", "CCTop", "CFD"}

# The results carry enough for main() to decide whether to stop
def test_each_result_carries_a_verdict_and_a_count(agreeing):
    for r in check_scoring(agreeing):
        assert set(r) == {"method", "source", "rows", "worst", "ok", "note"}
        assert r["ok"] in (True, False, None)
