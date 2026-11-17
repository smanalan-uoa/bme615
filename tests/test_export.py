"""============================================================
Tests for the dot-bracket export
------------------------------------------------------------
What  : Checks that every .dbn file is well formed and that 
        each complex is rebuilt exactly as DinoKnot folded it. 
        Pure string work, but importing export reaches structure, 
        which imports ViennaRNA, so the venv is still required.
Run   : pytest tests/test_export.py -v
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
import pytest
from src import export
from src.config import SCAFFOLD, SPACER_LEN
from src.dinoknot import LINKER, reverse_complement
from src.export import write_dbn, export_structures
from src.structure import full_sgrna

GUIDE = "GGAGATCTCTGAAGTGAATC"
TARGET = "AAGGATGCCCCGCCGACGCC"
SGRNA_LEN = SPACER_LEN + len(SCAFFOLD)
COMPLEX_LEN = SGRNA_LEN + len(LINKER) + SPACER_LEN

# One row carrying dot-bracket strings of the right length, so these tests
# never fold anything and never need DinoKnot
@pytest.fixture
def frame():
    return pd.DataFrame([{"Variant": "testvar", "Guide": GUIDE,
                          "sgrna_structure": "." * SGRNA_LEN,
                          "WT_Target": TARGET, "Var_Target": TARGET,
                          "structure_wt": "." * COMPLEX_LEN,
                          "structure_var": "." * COMPLEX_LEN}])

# Redirect the output directory, so nothing is written into data/derived
@pytest.fixture
def structures(tmp_path, monkeypatch):
    monkeypatch.setattr(export, "STRUCTURES", tmp_path)
    return tmp_path

'''------------------------------------------------------------
write_dbn
------------------------------------------------------------'''
# Is the file the three lines both VARNA and bpRNA expect?
def test_writes_name_sequence_and_structure(tmp_path):
    path = tmp_path / "one.dbn"
    assert write_dbn(path, "a_name", "ACGU", "(..)") is True
    assert path.read_text().splitlines() == [">a_name", "ACGU", "(..)"]

# A guide that failed to fold must be skipped, not written malformed
@pytest.mark.parametrize("missing", ["", None, float("nan")])
def test_skips_a_missing_structure(tmp_path, missing):
    path = tmp_path / "none.dbn"
    assert write_dbn(path, "a_name", "ACGU", missing) is False
    assert not path.exists()

'''------------------------------------------------------------
export_structures
------------------------------------------------------------'''
# Three per guide: the sgRNA alone, and one complex per allele
def test_three_files_per_guide(frame, structures):
    assert export_structures(frame) == 3
    assert (structures / "sgrna" / f"testvar_{GUIDE}.dbn").exists()
    assert (structures / "complex" / f"testvar_{GUIDE}_wt.dbn").exists()
    assert (structures / "complex" / f"testvar_{GUIDE}_var.dbn").exists()

# The guide pairs with the other strand, so the target must be flipped.
# (this is the bug that was real once)
def test_complex_is_sgrna_then_linker_then_flipped_target(frame, structures):
    export_structures(frame)
    sequence = (structures / "complex" / f"testvar_{GUIDE}_wt.dbn").read_text().splitlines()[1]
    assert sequence == full_sgrna(GUIDE) + LINKER + reverse_complement(TARGET)

# A dot-bracket record is unreadable if its two lines disagree. Walks every file 
# including the batch ones, which hold several records each
def test_sequence_and_structure_agree_in_length(frame, structures):
    export_structures(frame)
    for path in sorted(structures.rglob("*.dbn")):
        lines = path.read_text().splitlines()
        assert len(lines) % 3 == 0, path.name
        for i in range(0, len(lines), 3):
            name, sequence, structure = lines[i:i + 3]
            assert name.startswith(">"), path.name
            assert len(sequence) == len(structure), f"{path.name} {name}"

# Single molecules and two-molecule complexes are annotated differently,
# so one batch file must never hold both
def test_batch_files_are_split_by_molecule(frame, structures):
    export_structures(frame)
    sgrna = (structures / "all_sgrna.dbn").read_text()
    complexes = (structures / "all_complex.dbn").read_text()
    assert sgrna.count(">") == 1 and LINKER not in sgrna
    assert complexes.count(">") == 2 and complexes.count(LINKER) == 2
