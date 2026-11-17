"""============================================================
Smoke tests for the analysis module
------------------------------------------------------------
What  : Runs every figure and table against the real guide table
        and checks the outputs appear. Deliberately not assertions
        about how a figure looks; the point is to catch a module
        that has stopped running at all, which is how a NameError
        inside one figure went unnoticed for days.
        Needs no ViennaRNA: analysis only reads the CSV.
Run   : pytest tests/test_analysis.py -v
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
import pytest
from pathlib import Path
from src import analysis as A

# Root path and guide CSV location for the tests
ROOT = Path(__file__).resolve().parents[1]
GUIDES = ROOT / "data" / "derived" / "guides_full.csv"

# Skip the whole file if the guide CSV is not present
pytestmark = pytest.mark.skipif(
    not GUIDES.exists(),
    reason="data/derived/guides_full.csv not present; run python -m src.main")

# Fixture to load the guide table
@pytest.fixture(scope="module")
def guides():
    return pd.read_csv(GUIDES)

# Fixture to redirect output directories for figures and tables,
# so nothing is written into data/derived
@pytest.fixture
def out(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "FIGURES", tmp_path / "figures")
    monkeypatch.setattr(A, "TABLES", tmp_path / "analysis")
    A.style()
    return tmp_path

'''------------------------------------------------------------
Figures
------------------------------------------------------------'''
# Does every figure still run to completion and leave a file?
@pytest.mark.parametrize("draw,name", [
    (A.figure_decision_test, "01_decision_test"),
    (A.figure_two_axes, "02_two_axes_by_variant"),
    (A.figure_correlations, "03_correlation_matrix")])
def test_figure_writes_a_png(guides, out, draw, name):
    draw(guides)
    assert (out / "figures" / f"{name}.png").exists()

# PNG only was a deliberate choice; vector buys nothing at 300 dpi
def test_no_pdf_is_written(guides, out):
    A.figure_decision_test(guides)
    assert not list((out / "figures").glob("*.pdf"))

'''------------------------------------------------------------
Summary tables
------------------------------------------------------------'''
# All four, since the report quotes numbers out of them
def test_writes_four_tables(guides, out):
    A.write_tables(guides)
    written = {p.name for p in (out / "analysis").glob("*.csv")}
    assert written == {"correlations_pooled.csv", "correlations_within_variant.csv",
                       "guide_ranking.csv", "ensemble_vs_mfe.csv"}

# A correlation on one or two guides is meaningless, so those variants are dropped
def test_within_variant_table_drops_variants_with_too_few_guides(guides, out):
    A.write_tables(guides)
    table = pd.read_csv(out / "analysis" / "correlations_within_variant.csv")
    assert table.n.min() >= 3
    big = {v for v, n in guides.Variant.value_counts().items() if n >= 3}
    assert set(table.Variant) == big

# Correlations are only meaningful as numbers; a constant column gives none
def test_within_variant_correlations_are_finite(guides, out):
    A.write_tables(guides)
    table = pd.read_csv(out / "analysis" / "correlations_within_variant.csv")
    assert table.r_with_ddg.between(-1, 1).all()

# Every guide must appear in the ranking, ranked inside its own variant
def test_ranking_covers_every_guide(guides, out):
    A.write_tables(guides)
    rank = pd.read_csv(out / "analysis" / "guide_ranking.csv")
    assert len(rank) == len(guides)
    assert set(rank.Guide) == set(guides.Guide)
    assert (rank.groupby("Variant").ddg_rank.min() == 1).all()
