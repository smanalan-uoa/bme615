"""============================================================
Tests for the dot-bracket export
------------------------------------------------------------
What  : Checks that every .dbn file is well formed and that
        each complex is rebuilt exactly as DinoKnot folded it.
        Pure string work, but importing export reaches structure,
        which imports ViennaRNA, so the venv is still required.
Run   : pytest tests/test_export.py -v
============================================================"""
import pandas as pd
import pytest
from src import export
from src.config import SCAFFOLD, SPACER_LEN, SUBOPT_KEEP
from src.dinoknot import LINKER, reverse_complement
from src.export import write_dbn, export_structures, export_subopt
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


'''------------------------------------------------------------
export_subopt
------------------------------------------------------------'''


# bpRNA annotates one structure per file, so the ensemble is a folder per
# guide. These tests fold for real, which is why they are the slow ones here
@pytest.fixture
def subopt(frame, structures):
    export_subopt(frame)
    return structures / "subopt" / f"testvar_{GUIDE}"


# One folder per guide, named the way annotate.py splits it back apart
def test_writes_one_folder_per_guide(subopt):
    assert subopt.is_dir()
    variant, guide = subopt.name.rsplit("_", 1)
    assert (variant, guide) == ("testvar", GUIDE)


# annotate.py reads the rank out of the stem with int(dbn.stem[1:]), so a
# different naming scheme would make it fail on every file
def test_filenames_are_the_rank_annotate_expects(subopt):
    names = sorted(p.name for p in subopt.glob("*.dbn"))
    assert names
    assert names == [f"r{rank:02d}.dbn" for rank in range(len(names))]


# The window can return hundreds of structures; only SUBOPT_KEEP are written
def test_keeps_no_more_than_the_configured_number(subopt):
    assert 0 < len(list(subopt.glob("*.dbn"))) <= SUBOPT_KEEP


# Rank 00 must be the MFE, because every downstream comparison is against it
def test_rank_zero_is_the_lowest_energy(subopt):
    # The energy rides in the name line, as the last underscore-separated field
    energies = {}
    for path in sorted(subopt.glob("*.dbn")):
        name = path.read_text().splitlines()[0]
        energies[int(path.stem[1:])] = float(name.rsplit("_", 1)[1])

    by_rank = [energies[rank] for rank in sorted(energies)]
    assert by_rank[0] == min(by_rank)
    assert by_rank == sorted(by_rank)


# The sgRNA folds alone here, so no linker may appear in these files
def test_subopt_files_hold_the_sgrna_alone(subopt):
    for path in sorted(subopt.glob("*.dbn")):
        name, sequence, structure = path.read_text().splitlines()
        assert LINKER not in sequence
        assert len(sequence) == len(structure) == SGRNA_LEN


# The combined file must sit beside the per-guide folder, never inside it:
# annotate.py globs *.dbn in the folder and reads the rank out of the stem,
# so a file named rALL.dbn would make int(dbn.stem[1:]) fail on every guide
def test_combined_file_is_beside_the_folder_not_inside_it(subopt):
    assert not list(subopt.glob("*ALL*"))
    assert (subopt.parent / f"{subopt.name}_all.dbn").is_file()


# Every rank written on its own must appear exactly once in the combined file
def test_combined_file_holds_every_rank(subopt):
    lines = (subopt.parent / f"{subopt.name}_all.dbn").read_text().splitlines()
    names = [line[1:] for line in lines if line.startswith(">")]
    ranks = sorted(int(name.rsplit("_", 2)[1][1:]) for name in names)

    assert ranks == list(range(len(list(subopt.glob("*.dbn")))))


# Three lines per record, so the combined file is still readable as dot-bracket
def test_combined_file_keeps_three_lines_per_record(subopt):
    lines = (subopt.parent / f"{subopt.name}_all.dbn").read_text().splitlines()
    names = [line for line in lines if line.startswith(">")]

    assert len(lines) == 3 * len(names)
    for sequence, structure in zip(lines[1::3], lines[2::3]):
        assert LINKER not in sequence
        assert len(sequence) == len(structure) == SGRNA_LEN
