"""============================================================
Reference check for the R scoring output
------------------------------------------------------------
What  : Recomputes MIT and CCTop from the published constants and
        CFD from Elevation's weight table, then checks that the R
        output in guide_comparison.csv matches. This is the
        reproducibility result for the report, not a unit test of
        project code: there is no Python scoring module.
Run   : pytest tests/test_scoring_reference.py -v
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
import pytest
from pathlib import Path

# Path to the repository root
ROOT = Path(__file__).resolve().parents[1]
# Paths to input data files
GUIDES = ROOT / "data" / "derived" / "guide_comparison.csv"
# Path to the CFD weights file
CFD_WEIGHTS = ROOT / "data" / "raw" / "cfd_weights.csv"

# data/derived is gitignored, so a fresh clone has no guide table yet
pytestmark = pytest.mark.skipif(
    not GUIDES.exists(),
    reason="data/derived/guide_comparison.csv not present; run R/02_generate_guides.R")

# Hsu 2013 position weights: index 0 is position 1 = PAM-distal (see config.py for the convention)
MIT_WEIGHTS = [0.000, 0.000, 0.014, 0.000, 0.000, 0.395, 0.317, 0.000, 0.389, 0.079,
               0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583]

# Watson-Crick pairs, used to turn a protospacer base into a target-strand base
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# Float comparison threshold; the real agreement is nearer 1e-9
TOLERANCE = 1e-6

'''------------------------------------------------------------
Note: A fixture supplies input to a test. A test that names it as
a parameter gets the return value. scope="module" means it runs
once for the whole file instead of once per test.
------------------------------------------------------------'''
# Fixtures for the guide tables
@pytest.fixture(scope="module")
def guides():
    # The R output under test
    return pd.read_csv(GUIDES)

# Fixture for the CFD table
@pytest.fixture(scope="module")
def cfd_table():
    # index_col=0 is required: the file has two unnamed leading columns,
    # and a plain DictReader would let the second overwrite the first
    table = pd.read_csv(CFD_WEIGHTS, index_col=0)
    # Position -1 marks PAM rows; only protospacer positions are scored here
    table = table[table["Position"] > 0]
    # Flatten to {("rX:dY", position): weight} so lookup is one operation
    return {(str(k), int(r["Position"])): float(r["Percent-Active"])
            for k, r in table.iterrows()}

'''------------------------------------------------------------
The published formulas, implemented independently of src/
------------------------------------------------------------'''
# Extract mismatch positions from a CSV row
def positions(row):
    # "17" or "19,20" in the CSV becomes [17] or [19, 20]
    return [int(p) for p in str(row.Mismatch_Positions).split(",")]

# MIT score for a set of mismatch positions
def mit(pos):

    # No mismatches means a perfect match
    if not pos:
        return 100.0

    # Term 1: each mismatch multiplies activity by (1 - its position weight)
    term1 = 1.0
    for p in pos:
        term1 *= 1.0 - MIT_WEIGHTS[p - 1]

    # Term 2: mismatches spread far apart cost more than clustered ones;
    # for a sorted list, mean(diff(p)) in the R equals (max - min) / (n - 1)
    n = len(pos)
    term2 = 1.0 if n == 1 else 1.0 / (((19.0 - (max(pos) - min(pos)) / (n - 1.0)) / 19.0) * 4 + 1)

    # Term 3: 1/n^2 penalty for the number of mismatches, then scaled to 0-100
    return term1 * term2 / n ** 2 * 100

# CFD score for a set of mismatch positions
def cfd(guide, target, pos, table):

    # Loop over each mismatch position to update the CFD score
    score = 1.0
    for p in pos:

        # RNA base: the guide base, with T written as U
        rna = guide[p - 1].replace("T", "U")
        
        # DNA base: the COMPLEMENT of the stored base; the guide pairs with 
        # the target strand, but Ref_Target stores the protospacer strand, 
        # which runs in the same sense as the guide
        dna = COMPLEMENT[target[p - 1]]

        # CFD is the product of the per-mismatch weights
        score *= table[(f"r{rna}:d{dna}", p)]

    # Return the final CFD score after considering all mismatches
    return score

# CCTop score for a set of mismatch positions
def cctop(pos):
    # Each mismatch costs 1.2^position, so PAM-proximal ones dominate
    return -sum(1.2 ** p for p in pos)

'''------------------------------------------------------------
The annotation columns describe the sequences they came from
Without these, the score tests could feed a wrong column into both
sides of the comparison and still agree.
------------------------------------------------------------'''
# Mismatch_Positions must match a direct comparison of the two sequences
def test_mismatch_positions_match_the_sequences(guides):

    # Loop over each guide and check that the mismatch positions match the sequences
    for _, r in guides.iterrows():
        # Find the positions where the guide and reference target differ
        found = [i + 1 for i in range(20) if r.Guide[i] != r.Ref_Target[i]]
        # The message is the guide, so a failure says which row broke
        assert found == positions(r), r.Guide

# Mismatch_Identity is written by R as bases(rt)>bases(at), reference first
def test_mismatch_identity_is_reference_then_variant(guides):

    # Loop over each guide and check that the mismatch identity matches the reference then variant format
    for _, r in guides.iterrows():
        # Construct the expected mismatch identity string in the format reference>variant
        expect = ",".join("%s>%s" % (r.Ref_Target[p - 1], r.Alt_Target[p - 1])
                          for p in positions(r))
        # The expected string should match the Mismatch_Identity column in the guide DataFrame
        assert expect == r.Mismatch_Identity, r.Guide

'''------------------------------------------------------------
The scores match the published formulas
Each reports the worst disagreement across all rows, since for a
numeric check the magnitude is more useful than the row number.
------------------------------------------------------------'''
# MIT: position weights, spacing, and mismatch count (Hsu 2013)
def test_mit_matches_hsu_zhang(guides):
    worst = max(abs(mit(positions(r)) - r.MIT_Ref) for _, r in guides.iterrows())
    assert worst < TOLERANCE, "worst MIT difference %.3e" % worst

# CFD: product of measured per-mismatch activity weights (Doench 2016)
def test_cfd_matches_doench_table(guides, cfd_table):
    worst = max(abs(cfd(r.Guide, r.Ref_Target, positions(r), cfd_table) - r.CFD_Ref)
                for _, r in guides.iterrows())
    assert worst < TOLERANCE, "worst CFD difference %.3e" % worst

# CCTop: -sum(1.2^position) (Stemmer 2015)
def test_cctop_matches_stemmer(guides):
    worst = max(abs(cctop(positions(r)) - r.CCTop_Ref) for _, r in guides.iterrows())
    assert worst < TOLERANCE, "worst CCTop difference %.3e" % worst
