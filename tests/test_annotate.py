"""============================================================
Tests for the bpRNA annotation
------------------------------------------------------------
What  : Checks the .st parsing and the per-guide summary.
        bpRNA itself is not needed: the parse is exercised by
        placing an .st beside its .dbn, which is the branch
        that breaks silently when bpRNA changes its output.
Run   : pytest tests/test_annotate.py -v
============================================================"""
import pandas as pd
import pytest
from pathlib import Path
from src import annotate
from src.annotate import run_bprna, summarise, PAM_PROXIMAL
from src.config import SPACER_LEN

# Path to the repository root and input data files
ROOT = Path(__file__).resolve().parents[1]
SUBOPT = ROOT / "data" / "derived" / "structures" / "subopt"

# The letters bpRNA uses for structural context
# S stem, H hairpin, B bulge, I internal loop, M multiloop, X exterior, E end
CONTEXT = set("SHBIMXE")

# Skips the tests that read real output; the rest run on a fresh clone
needs_output = pytest.mark.skipif(
    not SUBOPT.exists(),
    reason="no annotated structures; run python -m src.export then python -m src.annotate")


'''------------------------------------------------------------
The PAM-proximal window
------------------------------------------------------------'''


# Position 20 is PAM-proximal under this project's convention, so
# window is the last three characters of the spacer, not the first three
def test_pam_proximal_is_the_last_three_positions():
    spacer = "ABCDEFGHIJKLMNOPQRST"
    assert len(spacer) == SPACER_LEN
    assert spacer[PAM_PROXIMAL] == "RST"


'''------------------------------------------------------------
Reading an .st file
------------------------------------------------------------'''


# Three lines in a fixed order, after the # header. Everything downstream slices
# the third one, so a shift by a line would corrupt every fraction
@needs_output
def test_parses_sequence_structure_and_annotation(tmp_path):
    source = next(SUBOPT.glob("*/r00.st"))

    # bpRNA need not be installed: run_bprna reads the .st if one is there
    (tmp_path / "r00.dbn").write_bytes(source.with_suffix(".dbn").read_bytes())
    (tmp_path / "r00.st").write_bytes(source.read_bytes())

    sequence, structure, annotation = run_bprna(tmp_path, "r00.dbn")
    assert len(sequence) == len(structure) == len(annotation)
    assert set(annotation) <= CONTEXT


# No .st means bpRNA produced nothing, which must not raise
def test_returns_none_when_bprna_wrote_nothing(tmp_path):
    assert run_bprna(tmp_path, "absent.dbn") is None


# A half-written .st has fewer than three body lines
def test_returns_none_on_a_truncated_file(tmp_path):
    (tmp_path / "short.st").write_text("#Name: short\nACGU\n")
    assert run_bprna(tmp_path, "short.dbn") is None


'''------------------------------------------------------------
Per-guide summary
------------------------------------------------------------'''


# One row per structure in, one row per guide out, with the fractions averaged
def test_averages_the_fractions_over_a_guides_ensemble():
    per_structure = pd.DataFrame([
        {"Variant": "v", "Guide": "G", "pam_proximal": "SSS", "frac_S": 0.4},
        {"Variant": "v", "Guide": "G", "pam_proximal": "EEE", "frac_S": 0.8}])

    summary = summarise(per_structure)
    assert len(summary) == 1
    assert summary.frac_S.iloc[0] == pytest.approx(0.6)


# The PAM end counts as free only when no stem touches it, so two structures
# that disagree give a half
def test_counts_the_structures_whose_pam_end_is_out_of_a_stem():
    per_structure = pd.DataFrame([
        {"Variant": "v", "Guide": "G", "pam_proximal": "SSS", "frac_S": 0.0},
        {"Variant": "v", "Guide": "G", "pam_proximal": "EEE", "frac_S": 0.0}])

    summary = summarise(per_structure)
    assert summary.pam_end_stem_free.iloc[0] == pytest.approx(0.5)


'''------------------------------------------------------------
The annotated output on disk
------------------------------------------------------------'''


# annotate_all drops any structure whose annotation is the wrong length, so a
# silent mismatch would thin the ensemble without failing anything
@needs_output
def test_every_annotation_on_disk_covers_its_whole_sequence():
    checked = 0
    for path in sorted(SUBOPT.glob("*/*.st")):
        lines = [line for line in path.read_text().splitlines() if line and not line.startswith("#")]
        assert len(lines) >= 3, path.name
        sequence, structure, annotation = lines[0], lines[1], lines[2]
        assert len(annotation) == len(sequence) == len(structure), str(path)
        assert set(annotation) <= CONTEXT, str(path)
        checked += 1
    assert checked > 0


'''------------------------------------------------------------
annotate_all
------------------------------------------------------------'''


# Builds a folder of exported structures, so the walk can be tested without
# bpRNA or the real output tree
@pytest.fixture
def exported(tmp_path, monkeypatch):
    folder = tmp_path / "testvar_GGAGATCTCTGAAGTGAATC"
    folder.mkdir()
    for rank in range(3):
        (folder / f"r{rank:02d}.dbn").write_text(">x\n" + "A" * 96 + "\n" + "." * 96 + "\n")
    monkeypatch.setattr(annotate, "STRUCTURES", tmp_path)
    return folder


# The folder name carries both fields, split on the last underscore because a
# variant name can contain one
def test_splits_the_variant_and_guide_out_of_the_folder_name(exported, monkeypatch):
    monkeypatch.setattr(annotate, "run_bprna", lambda f, n: ("A" * 96, "." * 96, "E" * 96))
    out = annotate.annotate_all()

    assert len(out) == 3
    assert set(out.Variant) == {"testvar"}
    assert set(out.Guide) == {"GGAGATCTCTGAAGTGAATC"}
    assert sorted(out["rank"]) == [0, 1, 2]


# One column per element, as a fraction of the spacer, so a wholly exterior
# spacer is frac_E of 1
def test_turns_the_context_string_into_fractions(exported, monkeypatch):
    monkeypatch.setattr(annotate, "run_bprna", lambda f, n: ("A" * 96, "." * 96, "E" * 96))
    out = annotate.annotate_all()
    assert out.frac_E.iloc[0] == pytest.approx(1.0)


# An annotation that does not line up with its sequence would corrupt every
# fraction, so those structures are dropped rather than used
def test_drops_a_structure_whose_annotation_is_the_wrong_length(exported, monkeypatch):
    monkeypatch.setattr(annotate, "run_bprna", lambda f, n: ("A" * 96, "." * 96, "E" * 40))
    assert annotate.annotate_all().empty


# bpRNA producing nothing for a file must skip that file, not the run
def test_skips_a_file_bprna_could_not_read(exported, monkeypatch):
    seen = []

    def sometimes(folder, name):
        seen.append(name)
        return None if name == "r01.dbn" else ("A" * 96, "." * 96, "E" * 96)

    monkeypatch.setattr(annotate, "run_bprna", sometimes)
    out = annotate.annotate_all()

    assert len(seen) == 3
    assert len(out) == 2
