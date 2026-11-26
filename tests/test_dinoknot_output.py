"""============================================================
Reading DinoKnot's output, and assembling the guide table
------------------------------------------------------------
What  : Tests the parsing and table-building that surround
        DinoKnot, with no binary involved. Kept out of
        test_dinoknot.py because that file skips entirely when
        DinoKnot is not built, and none of this needs it.
Run   : pytest tests/test_dinoknot_output.py -v
============================================================"""
import pandas as pd
import pytest
from src import dinoknot
from src.config import SPACER_LEN
from src.dinoknot import LINKER, pair_table, parse_output, allele_discrimination

GUIDE = "GGAGATCTCTGAAGTGAATC"
WT = "AAGGATGCCCCGCCGACGCC"
VAR = "AAGGATGCCCCGCCGACGCA"

# A guide, the linker, then the target: the layout DinoKnot prints
SEQ = "A" * 96 + LINKER + "T" * SPACER_LEN
# Every spacer base reaches past the linker into the target
BOUND = "(" * SPACER_LEN + "." * 76 + "." * len(LINKER) + ")" * SPACER_LEN


# Raises whatever it is handed, to drive the failure branches
def boom(*args, **kwargs):
    raise RuntimeError("forced failure")


# Helper to format DinoKnot output for testing
def output(*results):
    lines = [f"Seq: {SEQ}"]
    lines += [f"Result_{i}: {s} ({e})" for i, (s, e) in enumerate(results)]
    return "\n".join(lines) + "\n"


'''------------------------------------------------------------
parse_output
------------------------------------------------------------'''


# DinoKnot seeds one run per hotspot and prints them all, so
# reported energy must be the best of them rather than the first
def test_takes_the_lowest_energy_of_every_result_line():
    detail = parse_output(output((BOUND, -5.0), (BOUND, -12.5), (BOUND, -8.0)))
    assert detail["energy"] == pytest.approx(-12.5)
    assert detail["n_subopt"] == 3
    assert detail["subopt_range"] == pytest.approx(7.5)


# The target begins after the linker, and every spacer classification
# is relative to that offset
def test_classifies_the_spacer_against_the_target():
    detail = parse_output(output((BOUND, -20.0)))
    assert detail["bound"] == SPACER_LEN
    assert detail["scaffolded"] == 0 and detail["self"] == 0 and detail["free"] == 0


# A spacer left wholly unpaired is free, not bound
def test_an_unpaired_spacer_is_free():
    detail = parse_output(output(("." * len(SEQ), -1.0)))
    assert detail["free"] == SPACER_LEN
    assert detail["bound"] == 0


# Without the Seq line the offset is unknown, so guessing would be worse
# than failing
def test_rejects_output_with_no_sequence():
    with pytest.raises(RuntimeError):
        parse_output("Result_0: ... (-1.0)\n")


# A sequence with no linker is not a two-molecule complex
def test_rejects_a_sequence_without_the_linker():
    with pytest.raises(RuntimeError):
        parse_output("Seq: AAAA\nResult_0: .... (-1.0)\n")


# No structures means DinoKnot found nothing, which must not pass silently
def test_rejects_output_with_no_structures():
    with pytest.raises(RuntimeError):
        parse_output(f"Seq: {SEQ}\n")


'''------------------------------------------------------------
allele_discrimination
------------------------------------------------------------'''


# Stands in for DinoKnot: one energy against the wild type, another
# against the variant
def fake_detail(grna, target, *args, **kwargs):
    return {"energy": -10.0 if target == WT else -13.0,
            "structure": "." * 10, "n_subopt": 2, "subopt_range": 1.0,
            "bound": SPACER_LEN, "scaffolded": 0, "self": 0, "free": 0}


# The convention is Var minus WT, and the sign carries the whole finding
def test_ddg_is_variant_minus_wild_type(monkeypatch):
    monkeypatch.setattr(dinoknot, "duplex_detail", fake_detail)
    result = allele_discrimination(GUIDE, WT, VAR)
    assert result["dg_wt"] == pytest.approx(-10.0)
    assert result["dg_var"] == pytest.approx(-13.0)
    assert result["ddg"] == pytest.approx(-3.0)


# Negative means it prefers the variant, which is what the design needs
def test_a_tighter_variant_gives_a_negative_ddg(monkeypatch):
    monkeypatch.setattr(dinoknot, "duplex_detail", fake_detail)
    assert allele_discrimination(GUIDE, WT, VAR)["ddg"] < 0


'''------------------------------------------------------------
add_dinoknot
------------------------------------------------------------'''


@pytest.fixture
def frame():
    return pd.DataFrame([{"Guide": GUIDE, "WT_Target": WT, "Var_Target": VAR}])


# A guide that fails is written as a blank row so the column set stays the
# same for every row. If a key is added to allele_discrimination and not to
# that blank, the failed row silently lacks columns and the concat fills NaN
# for the whole table
def test_a_failed_row_carries_every_column_a_real_row_does(monkeypatch, frame):
    monkeypatch.setattr(dinoknot, "duplex_detail", fake_detail)
    real = set(allele_discrimination(GUIDE, WT, VAR))

    monkeypatch.setattr(dinoknot, "allele_discrimination", boom)
    out = dinoknot.add_dinoknot(frame)

    assert set(out.columns) - set(frame.columns) == real


# One failure must not abandon the rest of the run
def test_a_failure_does_not_lose_the_row(monkeypatch, frame):
    monkeypatch.setattr(dinoknot, "allele_discrimination", boom)
    out = dinoknot.add_dinoknot(frame)
    assert len(out) == 1
    assert pd.isna(out.ddg.iloc[0])


# Brackets of different kinds cross in a pseudoknot, which is the point
def test_pair_table_handles_crossing_brackets():
    pairs = pair_table("((([[[)))]]]")
    assert pairs[0] == 8 and pairs[3] == 11


# Unbalanced input is a parsing failure, not a silent wrong answer
def test_pair_table_rejects_unbalanced_structures():
    with pytest.raises(ValueError):
        pair_table("(((")
