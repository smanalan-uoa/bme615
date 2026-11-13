"""============================================================
Property tests for the DinoKnot wrapper
------------------------------------------------------------
What  : Checks relationships that must hold regardless of
        DinoKnot version or energy parameters.
Run   : pytest tests/test_dinoknot.py -v
------------------------------------------------------------
SM
============================================================"""
import pytest
from src.config import SPACER_LEN
from src.dinoknot import (is_available, duplex_energy, duplex_detail,
                         allele_discrimination, pair_table, classify_spacer)

# Skip the whole file rather than fail when DinoKnot isn't built
pytestmark = pytest.mark.skipif(not is_available(), reason="DinoKnot not built.")

# Complement dictionary for DNA bases
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# Helper function: reverse complement of a DNA sequence
def reverse_complement(seq):
    return "".join(COMPLEMENT[b] for b in reversed(seq))

# Helper function: introduce a single mismatch at a given position
def mutate(seq, pos):
    # Flip one base to its complement, creating a mismatch
    return seq[:pos] + COMPLEMENT[seq[pos]] + seq[pos + 1:]

'''------------------------------------------------------------
Minimum interaction free energy of a gRNA-target duplex:
one guide against one target
------------------------------------------------------------'''
# Test protospacer sequence
PROTOSPACER = "GGAGATCTCTGAAGTGAATC"

# Fold once, share across tests
@pytest.fixture(scope="module")
def energies():
    perfect = reverse_complement(PROTOSPACER)           # 0 mismatches
    one = mutate(perfect, 9)                            # 1 mismatch
    three = mutate(mutate(mutate(perfect, 3), 9), 15)   # 3 mismatches

    return {"perfect": duplex_energy(PROTOSPACER, perfect),
            "one": duplex_energy(PROTOSPACER, one),
            "three": duplex_energy(PROTOSPACER, three)}

# Does the perfect match have a negative energy?
def test_perfect_match_is_favourable(energies):
    assert energies["perfect"] < 0

# Does the measured energy increase with mismatches?
def test_mismatches_weaken_binding(energies):
    # more mismatches = less stable = less negative energy;
    # this catches swapped arguments or bad parsing
    assert energies["perfect"] < energies["one"] < energies["three"]

# Same input, same answer?
def test_deterministic():
    target = reverse_complement(PROTOSPACER)
    assert duplex_energy(PROTOSPACER, target) == duplex_energy(PROTOSPACER, target)

# A guide DNA or RNA is the same molecule
def test_dna_and_rna_input_are_the_same_molecule():
    target = reverse_complement(PROTOSPACER)
    assert (duplex_energy(PROTOSPACER, target)
            == duplex_energy(PROTOSPACER.replace("T", "U"), target))

# The scaffold contributes to the energy in a non-trivial way
def test_scaffold_is_not_a_constant_offset():
    """Documents why use_scaffold defaults to True — omitting the scaffold
    is not a harmless simplification. See exp_dinoknot_inputs.py."""
    target = reverse_complement(PROTOSPACER)

    assert (duplex_energy(PROTOSPACER, target, use_scaffold=True)
            != duplex_energy(PROTOSPACER, target, use_scaffold=False))

'''------------------------------------------------------------
Allele discrimination: gRNA binding to wild-type vs variant target:
same guide against against two targets (both alleles)
------------------------------------------------------------'''
WT_PROTOSPACER = "GGAGATCTCTGAAGTGAATC"          # wild-type allele
VAR_PROTOSPACER = mutate(WT_PROTOSPACER, 9)      # variant allele, 1 SNV
VARIANT_GUIDE = VAR_PROTOSPACER                  # guide designed on the variant

WT_TARGET = reverse_complement(WT_PROTOSPACER)   # 1 mismatch vs the guide
VAR_TARGET = reverse_complement(VAR_PROTOSPACER) # perfect match

# Compute the allele discrimination once and reuse across tests
@pytest.fixture(scope="module")
def discrimination():
    return allele_discrimination(VARIANT_GUIDE, WT_TARGET, VAR_TARGET)

# Are the energies and the delta returned?
def test_returns_both_energies_and_the_delta(discrimination):
    assert {"dg_wt", "dg_var", "ddg"} <= set(discrimination)


# Is the structure reported for both alleles?
def test_returns_a_structure_per_allele(discrimination):
    for side in ("wt", "var"):
        assert discrimination[f"structure_{side}"]
        assert discrimination[f"n_subopt_{side}"] >= 1

# Is the delta Var - WT?
def test_ddg_follows_the_readme_convention(discrimination):
    assert discrimination["ddg"] == discrimination["dg_var"] - discrimination["dg_wt"]

# The variant guide should prefer the variant target over the wild-type target
def test_variant_guide_prefers_the_variant(discrimination):
    assert discrimination["dg_var"] < discrimination["dg_wt"]
    assert discrimination["ddg"] < 0


'''------------------------------------------------------------
Reading the structures out of DinoKnot's output
------------------------------------------------------------'''
# Every spacer base does exactly one of four things, so they must total 20
def test_spacer_classification_accounts_for_every_base(discrimination):
    for side in ("wt", "var"):
        total = sum(discrimination[f"{col}_{side}"]
                    for col in ("bound", "scaffolded", "self", "free"))
        assert total == SPACER_LEN


# A perfect match should open the spacer and bind it all
def test_perfect_match_binds_the_whole_spacer(discrimination):
    assert discrimination["bound_var"] == SPACER_LEN


# Brackets of different kinds cross in a pseudoknot, which is the point
def test_pair_table_handles_crossing_brackets():
    pairs = pair_table("((([[[)))]]]")
    assert pairs[0] == 8 and pairs[3] == 11


# Unbalanced input is a parsing failure, not a silent wrong answer
def test_pair_table_rejects_unbalanced_structures():
    with pytest.raises(ValueError):
        pair_table("(((")
