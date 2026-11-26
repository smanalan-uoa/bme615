"""============================================================
Tests for the Elevation join
------------------------------------------------------------
What  : Checks the merge that brings the container's scores onto
        the guide table. No Docker involved: the container's
        output is a CSV, so a temporary one stands in for it.
Run   : pytest archive/tests/test_elevation.py -v
============================================================"""
import pandas as pd
import pytest
from archive import elevation
from archive.elevation import add_elevation, KEY_COLUMNS, SCORE_COLUMNS

GUIDE = "GGAGATCTCTGAAGTGAATC"
OTHER = "AAGGATGCCCCGCCGACGCC"

# Two rows sharing a guide but aimed at different targets, which is the case
# the key columns exist for
@pytest.fixture
def frame():
    return pd.DataFrame([
        {"Guide": GUIDE, "WT_Target": OTHER, "WT_PAM": "AGG", "CFD_WT": 1.0},
        {"Guide": GUIDE, "WT_Target": GUIDE, "WT_PAM": "TGG", "CFD_WT": 0.5}])

# Writes a stand-in for the container's output and points the module at it
@pytest.fixture
def scores(tmp_path, monkeypatch, frame):
    path = tmp_path / "elevation_scores.csv"
    table = frame.copy()
    for i, column in enumerate(SCORE_COLUMNS):
        table[column] = [0.1 * (i + 1), 0.2 * (i + 1)]
    table.to_csv(path, index=False)
    monkeypatch.setattr(elevation, "SCORES", path)
    return path

'''------------------------------------------------------------
When the container has not run
------------------------------------------------------------'''
# auto_run=False is how the rest of the pipeline is iterated on without
# paying for Docker, so it must hand the table straight back
def test_returns_the_table_untouched_when_scores_are_missing(tmp_path, monkeypatch, frame):
    monkeypatch.setattr(elevation, "SCORES", tmp_path / "absent.csv")
    out = add_elevation(frame, auto_run=False)
    assert list(out.columns) == list(frame.columns)
    assert len(out) == len(frame)

# A container that fails must not discard the ViennaRNA and DinoKnot work
# already done, so the run continues without the columns
def test_continues_when_the_container_fails(tmp_path, monkeypatch, frame):
    monkeypatch.setattr(elevation, "SCORES", tmp_path / "absent.csv")
    monkeypatch.setattr(elevation, "run_container", lambda: False)
    out = add_elevation(frame)
    assert list(out.columns) == list(frame.columns)

'''------------------------------------------------------------
The join
------------------------------------------------------------'''
# All three score columns arrive, and nothing else does
def test_adds_exactly_the_three_score_columns(frame, scores):
    out = add_elevation(frame)
    assert set(out.columns) - set(frame.columns) == set(SCORE_COLUMNS)

# Guide alone is not a key: one guide against two targets would double the
# table if the merge were on Guide only
def test_a_repeated_guide_does_not_multiply_rows(frame, scores):
    out = add_elevation(frame)
    assert len(out) == len(frame)

# The score must land on the row it belongs to, not on whichever matched first
def test_scores_land_on_the_right_row(frame, scores):
    out = add_elevation(frame).set_index("WT_PAM")
    expected = pd.read_csv(scores).set_index("WT_PAM")
    for pam in ("AGG", "TGG"):
        for column in SCORE_COLUMNS:
            assert out.loc[pam, column] == pytest.approx(expected.loc[pam, column])

# The columns both tables share must not come back suffixed
def test_shared_columns_are_not_duplicated(frame, scores):
    out = add_elevation(frame)
    assert "CFD_WT" in out.columns
    assert not [c for c in out.columns if c.endswith(("_x", "_y"))]
