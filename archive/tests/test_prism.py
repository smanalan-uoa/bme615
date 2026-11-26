"""============================================================
Tests for the PRISM pseudoknot control
------------------------------------------------------------
What  : Checks the output parsing and the conditioning logic.
        PRISM itself is never invoked: its output is text, so a
        fixture stands in for it, and the three-run comparison
        is tested by substituting run_prism.
Run   : pytest archive/tests/test_prism.py -v
        Needs ViennaRNA for the cross-model check, which re-folds
        each guide on PRISM's own core.
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
import pytest

from archive import prism
from archive.prism import (compare_structures, pair_table, parse_output,
                            pseudoknot_cost, run_prism, split_line)

GUIDE = "GGAGATCTCTGAAGTGAATC"

# PRISM prints the sequence, the conditioning core, the MFE, the ensemble, the
# MEA, the centroid, the shape, then a summary. Only the first four are read.
# The MEA value is a score rather than an energy, and reading it as one is what
# produced an impossible positive ensemble energy before the lines were indexed
OUTPUT = """GAUCUCUUUAACC
.....((...)).
((((.....)))) (-16.47)
{{{(..,..))}}} (-19.4279)
((((.....)))) (79.471)
((((.....)))) (9.38)
()()()\t(0.3860)

frequency of MFE structure in ensemble: 0.0130; ensemble diversity 15.3158
"""

# Same shape, but with the knotted structure on the MFE line instead
KNOTTED_MFE = """GAUCUCUUUAACC
.....((...)).
{{{(..,..))}}} (-16.47)
{{{(..,..))}}} (-19.4279)
((((.....)))) (79.471)
((((.....)))) (9.38)
"""


'''------------------------------------------------------------
split_line
------------------------------------------------------------'''


# A structure line carries its value in trailing parentheses
def test_separates_a_structure_from_its_value():
    structure, value = split_line("((((.....)))) (-16.47)")
    assert structure == "((((.....))))"
    assert value == pytest.approx(-16.47)


# The sequence and the core lines carry no value
def test_returns_no_value_when_a_line_has_none():
    structure, value = split_line(".....((...)).")
    assert structure == ".....((...))."
    assert value is None


'''------------------------------------------------------------
parse_output
------------------------------------------------------------'''


# The ensemble energy sits one line below the MFE. Reading the MEA line
# instead yields a positive number, which is thermodynamically impossible
def test_reads_the_ensemble_energy_and_not_the_mea_score():
    result = parse_output(OUTPUT)
    assert result["mfe"] == pytest.approx(-16.47)
    assert result["ensemble"] == pytest.approx(-19.4279)
    assert result["ensemble"] < 0


# The core is what both comparison runs must condition on
def test_reads_the_conditioning_core():
    assert parse_output(OUTPUT)["core"] == ".....((...))."


# A nested MFE has no crossing pairs
def test_a_nested_mfe_is_not_knotted():
    assert parse_output(OUTPUT)["mfe_has_pseudoknot"] is False


# Non-round brackets in the MFE mean pairs that cross
def test_a_knotted_mfe_is_detected():
    assert parse_output(KNOTTED_MFE)["mfe_has_pseudoknot"] is True


# A truncated run must raise rather than return partial energies
def test_rejects_output_that_is_too_short():
    with pytest.raises(RuntimeError):
        parse_output("GAUCUCUUUAACC\n.....((...)).\n")


'''------------------------------------------------------------
Input guards
------------------------------------------------------------'''


# Both arguments are interpolated into a shell string, so both are checked
def test_rejects_a_non_nucleotide_sequence():
    with pytest.raises(ValueError):
        run_prism("ACGU; rm -rf /")


def test_rejects_a_structure_prism_cannot_read():
    with pytest.raises(ValueError):
        run_prism("ACGUACGU", core="(((<>)))")


'''------------------------------------------------------------
The three-run comparison
------------------------------------------------------------'''


# Records what each call was asked to fold, so the conditioning can be checked
@pytest.fixture
def calls(monkeypatch):
    seen = []

    def fake(sequence, core=None, pk_free=False):
        seen.append({"core": core, "pk_free": pk_free})
        return {
            "sequence": sequence,
            "core": ".....((...)).",
            "mfe_structure": "((((.....))))",
            "mfe": -16.47,
            # Permitting pseudoknots must not raise the free energy
            "ensemble": -19.20 if pk_free else -19.43,
            "mfe_has_pseudoknot": False,
        }

    monkeypatch.setattr(prism, "run_prism", fake)
    return seen


# PRISM picks its own core when none is given, and that choice is not stable
# between runs, so comparing two independently-cored runs compares nothing.
# Both comparison runs must be handed the same explicit core
def test_both_comparison_runs_share_one_explicit_core(calls):
    pseudoknot_cost(GUIDE)

    assert len(calls) == 3
    assert calls[0]["core"] is None
    assert calls[1]["core"] == calls[2]["core"] == ".....((...))."
    assert [c["pk_free"] for c in calls] == [False, False, True]


# Adding structures to an ensemble cannot raise its free energy, so the gain
# is negative or zero and never positive
def test_pk_gain_is_permitted_minus_forbidden(calls):
    result = pseudoknot_cost(GUIDE)
    assert result["pk_gain"] == pytest.approx(-19.43 - -19.20)
    assert result["pk_gain"] < 0


'''------------------------------------------------------------
Comparing the two predictions
------------------------------------------------------------'''


# Nested pairs match innermost first, the ordinary case
def test_reads_back_nested_pairs():
    assert pair_table("((..))") == [5, 4, None, None, 1, 0]


# The reason each bracket type needs its own stack: here 1-4 crosses 0-3, which
# a single-stack reader cannot represent and would mispair
def test_reads_back_a_crossing_pair():
    assert pair_table("([.).]") == [3, 5, None, 0, None, 1]


# An unpaired molecule has no partners at all
def test_an_unpaired_structure_has_no_partners():
    assert pair_table("....") == [None] * 4


# A closer with nothing open, and an opener never closed, are both malformed
def test_rejects_unbalanced_brackets():
    with pytest.raises(ValueError, match="Unbalanced"):
        pair_table("())")

    with pytest.raises(ValueError, match="Unclosed"):
        pair_table("(((")


# A structure compared against itself must differ nowhere
def test_identical_structures_differ_nowhere():
    structure = "((((....))))" + "." * 84
    result = compare_structures(structure, structure)
    assert result["positions_differ"] == 0
    assert result["spacer_positions_differ"] == 0
    assert result["spacer_paired_pk"] == result["spacer_paired_pk_free"] == 8


# A difference confined to the scaffold must not be counted against the spacer,
# which is what makes the spacer column answer the question we care about
def test_a_scaffold_difference_is_not_a_spacer_difference():
    result = compare_structures("." * 84 + "((((....))))", "." * 96)
    assert result["positions_differ"] == 8
    assert result["spacer_positions_differ"] == 0
    assert result["spacer_paired_pk"] == 0


# The same change inside the spacer is counted
def test_a_spacer_difference_is_counted():
    result = compare_structures("((((....))))" + "." * 84, "." * 96)
    assert result["positions_differ"] == 8
    assert result["spacer_positions_differ"] == 8
    assert result["spacer_paired_pk"] == 8
    assert result["spacer_paired_pk_free"] == 0


# Two structures of different lengths are not two foldings of one molecule
def test_rejects_structures_of_different_lengths():
    with pytest.raises(ValueError, match="different molecules"):
        compare_structures("((..))", "((..)).")


# The comparison must reach the output table, not just exist
def test_the_comparison_is_carried_into_the_result(calls):
    result = pseudoknot_cost(GUIDE)
    assert result["structure_pk"] == result["structure_pk_free"]
    assert result["positions_differ"] == 0
    assert result["spacer_positions_differ"] == 0


'''------------------------------------------------------------
Table assembly
------------------------------------------------------------'''


# A guide that fails is dropped with a message rather than stopping the run
def test_a_failing_guide_does_not_abandon_the_rest(monkeypatch):
    def boom(spacer):
        raise RuntimeError("forced failure")

    monkeypatch.setattr(prism, "pseudoknot_cost", boom)
    frame = pd.DataFrame([{"Variant": "v", "Guide": GUIDE}])

    assert prism.add_prism(frame).empty


@pytest.fixture
def out(tmp_path, monkeypatch):
    monkeypatch.setattr(prism, "TABLES", tmp_path / "analysis")
    return tmp_path


'''------------------------------------------------------------
PRISM against ViennaRNA
------------------------------------------------------------'''


# The comparison is optional: PRISM needs WSL, so a machine without it must
# still be able to run the rest of the analysis
def test_the_cross_model_check_skips_when_prism_has_not_run(out):
    assert prism.prism_cross_model() is None
    assert not (out / "analysis" / "prism_vs_vienna.csv").exists()


# With a PRISM table present, one row per guide with both energies side by side
def test_the_cross_model_check_writes_a_row_per_guide(out):
    (out / "analysis").mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{
        "Variant": "APP_Swedish",
        "Guide": "GGAGATCTCTGAAGTGAATC",
        "core": "." * 81 + "((((((...))))))",
        "ensemble_pk_free": -18.9402,
        "structure_pk_free": "." * 81 + "((((((...))))))",
    }]).to_csv(out / "analysis" / "prism_pseudoknot.csv", index=False)

    result = prism.prism_cross_model()

    assert len(result) == 1
    assert (out / "analysis" / "prism_vs_vienna.csv").exists()
    assert set(result.columns) == {"Variant", "Guide", "core_pairs",
                                   "vienna_on_core", "prism_pk_free", "difference",
                                   "structures_differ", "spacer_differ"}

    row = result.iloc[0]
    assert row.core_pairs == 6
    assert row.difference == pytest.approx(row.prism_pk_free - row.vienna_on_core, abs=1e-4)
