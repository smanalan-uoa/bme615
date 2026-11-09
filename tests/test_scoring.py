"""============================================================
Property tests for the mismatch scoring methods
------------------------------------------------------------
What  : Defines the expected behaviour of MIT, CFD, and CCTop.
        Skips until src/scoring.py implements them.
Run   : pytest tests/test_scoring.py -v
------------------------------------------------------------
SM
============================================================"""
import pytest
from src import scoring

# Skip the whole file rather than fail when scoring isn't built
SCORERS = ("mismatch_positions", "mit", "cctop", "cfd")
pytestmark = pytest.mark.skipif(not all(hasattr(scoring, s) for s in SCORERS), reason="scoring.py not implemented yet.")

# Test guide sequence
GUIDE = "GGAGATCTCTGAAGTGAATC"
# Test PAM sequence
PAM = "AGG"

'''------------------------------------------------------------
Mismatch positions
------------------------------------------------------------'''
# Identical sequences have no mismatches
def test_identical_sequences_have_no_mismatches():
    assert scoring.mismatch_positions(GUIDE, GUIDE) == []

# Mismatch positions are one-indexed
def test_positions_are_one_indexed():
    # Convention: 1 = PAM-distal, 20 = PAM-proximal (see config.py)
    changed = "T" + GUIDE[1:]
    assert scoring.mismatch_positions(GUIDE, changed) == [1]

# PAM-proximal end must be position 20, not position 0
def test_last_base_is_position_twenty():
    changed = GUIDE[:19] + ("A" if GUIDE[19] != "A" else "G")
    assert scoring.mismatch_positions(GUIDE, changed) == [20]

'''------------------------------------------------------------
MIT (Hsu 2013)
------------------------------------------------------------'''
# A perfect match should give 100
def test_mit_perfect_match_is_100():
    assert scoring.mit([]) == 100

# Score must stay within the valid range (0-100)
def test_mit_stays_in_range():
    for positions in ([], [1], [20], [3, 11, 19]):
        assert 0 <= scoring.mit(positions) <= 100

# Penalises PAM-proximal mismatches more than distal ones
def test_mit_penalises_pam_proximal_more():
    # Hsu's weights rise toward the PAM, so a mismatch at 20 should cost
    # more than one at 3.
    assert scoring.mit([20]) < scoring.mit([3])

# More mismatches should lower the MIT score
def test_mit_falls_with_more_mismatches():
    assert scoring.mit([3, 11, 19]) < scoring.mit([3])

'''------------------------------------------------------------
CFD (Doench 2016)
------------------------------------------------------------'''
# Score must stay within the valid range (0-1)
def test_cfd_stays_in_range():
    changed = GUIDE[:9] + ("A" if GUIDE[9] != "A" else "G") + GUIDE[10:]
    assert 0.0 <= scoring.cfd(GUIDE, changed, PAM) <= 1.0

# A perfect match must score at least as high as any mismatched one.
def test_cfd_perfect_match_scores_highest():
    changed = GUIDE[:9] + ("A" if GUIDE[9] != "A" else "G") + GUIDE[10:]
    assert scoring.cfd(GUIDE, GUIDE, PAM) >= scoring.cfd(GUIDE, changed, PAM)

# Distinguishes between different substitutions at the same position (CFD sees nucleotide identity)
def test_cfd_distinguishes_substitution_identity():
    bases = [b for b in "ACGT" if b != GUIDE[9]]
    scores = {b: scoring.cfd(GUIDE, GUIDE[:9] + b + GUIDE[10:], PAM)
              for b in bases}
    assert len(set(scores.values())) > 1

'''------------------------------------------------------------
CCTop (Stemmer 2015)
------------------------------------------------------------'''
# A perfect match should give 0
def test_cctop_perfect_match_is_zero():
    assert scoring.cctop([]) == 0

# Penalises PAM-proximal mismatches more than distal ones
def test_cctop_penalises_pam_proximal_more():
    assert scoring.cctop([20]) < scoring.cctop([3])

# Every mismatch adds a penalty (unlike MIT, CCTop has no zero weights)
def test_cctop_falls_with_any_mismatch():
    assert scoring.cctop([1]) < scoring.cctop([])

'''------------------------------------------------------------
Cross-check against the R implementation
------------------------------------------------------------'''
# Check that the Python implementation produces the same scores as the R implementation for the same guides
@pytest.mark.skip(reason="needs results/paired_scores.csv from R/01")
def test_python_matches_r():
    # The reproducibility result for the report: the Python port and 
    # R original must agree on the same guides
    pass
