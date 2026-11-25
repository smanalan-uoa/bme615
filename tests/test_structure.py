"""============================================================
Property tests for the ViennaRNA structure module
------------------------------------------------------------
What  : Checks relationships that must hold regardless of
        ViennaRNA version or energy parameters.
Run   : pytest tests/test_structure.py -v
============================================================"""
import pandas as pd
import pytest
import RNA
from src import structure
from src.config import SCAFFOLD, SPACER_LEN, SUBOPT_KEEP
from src.structure import (full_sgrna, fold_sgrna, spacer_accessibility, pairing_partners,
                           opening_energy, subopt_spread, subopt_structures,
                           add_structure, core_fold)

# Test guide sequence for the spacer region
SPACER = "GGAGATCTCTGAAGTGAATC"
# Reverse complement of scaffold's first 20 bases
STICKY = "GCTATTTCTAGCTCTAAAAC"
# Poly-A cannot pair with itself and pairs poorly with the scaffold
FREE = "A" * SPACER_LEN


'''------------------------------------------------------------
Sequence builder
------------------------------------------------------------'''


# Is the molecule the right size?
def test_length_is_spacer_plus_scaffold():
    assert len(full_sgrna(SPACER)) == SPACER_LEN + len(SCAFFOLD)


# Did lowercase input change anything?
def test_case_does_not_matter():
    assert full_sgrna(SPACER) == full_sgrna(SPACER.lower())


# Did the DNA-RNA conversion work?
def test_output_is_rna():
    # No T may survive into the folded molecule
    assert "T" not in full_sgrna(SPACER)


# Is the spacer at the 5' end?
def test_spacer_sits_at_the_five_prime_end():
    # Order matters: spacer first, scaffold second
    assert full_sgrna(SPACER).startswith(SPACER.replace("T", "U"))
    assert full_sgrna(SPACER).endswith(SCAFFOLD)


# Same molecule written two ways must give same result
def test_dna_and_rna_input_are_the_same_molecule():
    assert full_sgrna(SPACER) == full_sgrna(SPACER.replace("T", "U"))


'''------------------------------------------------------------
MFE and folded structure
------------------------------------------------------------'''


# Is the dot-brack one character per base? (every slice depends on this)
def test_structure_has_one_character_per_base():
    folded = fold_sgrna(SPACER)
    assert len(folded["structure"]) == len(full_sgrna(SPACER))


# Is the dot-bracket valid?
def test_brackets_are_balanced():
    # Every ( must have a matching ) or the dot-bracket is invalid
    structure = fold_sgrna(SPACER)["structure"]
    assert structure.count("(") == structure.count(")")


# Does the molecule fold into a structure with negative free energy? (+ MFE is non-sense)
def test_folding_releases_energy():
    # A 96-nt RNA always finds some favourable structure
    assert fold_sgrna(SPACER)["mfe"] < 0


'''------------------------------------------------------------
Spacer accessibility
------------------------------------------------------------'''


# Is the output a valid probability? (between 0 and 1)
# double counting -> <0, missing direction -> >1
def test_accessibility_is_a_probability():
    for spacer in (SPACER, STICKY, FREE):
        assert 0.0 <= spacer_accessibility(spacer) <= 1.0


# Does the same input always give the same accessibility?
def test_accessibility_is_deterministic():
    assert spacer_accessibility(SPACER) == spacer_accessibility(SPACER)


# Does the measure actually respond to structure. in the right direction?
def test_sequestered_spacer_is_less_accessible():
    # A spacer complementary to the scaffold folds into it and must
    # come out less available than one that cannot pair
    assert spacer_accessibility(STICKY) < spacer_accessibility(SPACER)
    assert spacer_accessibility(SPACER) < spacer_accessibility(FREE)


'''------------------------------------------------------------
Pairing partners, opening energy, and the suboptimal ensemble
------------------------------------------------------------'''


# Every base is either unpaired, held by the spacer, or held by the scaffold,
# so the three must account for all of it. Cross-checks the two functions
def test_pairing_fractions_account_for_every_base():
    partners = pairing_partners(SPACER)
    total = (partners["paired_to_spacer"] + partners["paired_to_scaffold"]
             + spacer_accessibility(SPACER))
    assert abs(total - 1.0) < 1e-6


# Taking structures away can only raise the free energy, never lower it
def test_opening_energy_is_positive():
    for spacer in (SPACER, STICKY, FREE):
        assert opening_energy(spacer) > 0


# A spacer complementary to the scaffold is held harder, so costs more to free
def test_sequestered_spacer_costs_more_to_open():
    assert opening_energy(STICKY) > opening_energy(FREE)


# The spread between the freest and most buried structure cannot be negative
def test_subopt_spread_is_a_valid_range():
    spread = subopt_spread(SPACER)
    assert spread["acc_spread"] >= 0
    assert 0.0 <= spread["acc_mfe_structure"] <= 1.0
    assert 0.0 <= spread["acc_better_than_mfe"] <= 1.0


'''------------------------------------------------------------
The suboptimal ensemble: the range and the structures themselves
------------------------------------------------------------'''


# acc_spread is the width of the range, so it must be the distance between its
# ends. Reporting a width that does not match its own ends is a real failure mode
def test_the_range_brackets_the_mfe_and_matches_its_width():
    spread = subopt_spread(SPACER)
    assert spread["acc_min"] <= spread["acc_mfe_structure"] <= spread["acc_max"]
    assert spread["acc_max"] - spread["acc_min"] == pytest.approx(spread["acc_spread"])


# export.py numbers its files by position in this list and annotate.py reads
# rank 0 as the MFE, so the ordering is a contract between three modules
def test_structures_are_energy_sorted_and_capped():
    solutions = subopt_structures(SPACER)
    assert 0 < len(solutions) <= SUBOPT_KEEP

    energies = [energy for _, energy in solutions]
    assert energies == sorted(energies)
    assert energies[0] == pytest.approx(fold_sgrna(SPACER)["mfe"], abs=0.01)


# A dot-bracket shorter than its molecule makes every spacer slice wrong
def test_every_structure_is_the_length_of_the_molecule():
    expected = len(full_sgrna(SPACER))
    assert all(len(structure) == expected for structure, _ in subopt_structures(SPACER))


'''------------------------------------------------------------
The constants everything else is measured against
------------------------------------------------------------'''


# Every slice in the project assumes a 20-nt spacer followed by a 76-nt
# scaffold. A corrupted constant would shift every position silently
def test_the_scaffold_is_the_76_nt_constant_region():
    assert len(SCAFFOLD) == 76
    assert set(SCAFFOLD) <= set("ACGU"), "the scaffold must be RNA, not DNA"


def test_the_spacer_is_twenty_nucleotides():
    assert SPACER_LEN == 20


'''------------------------------------------------------------
A fold with a core held in place
------------------------------------------------------------'''


# A core of only dots constrains nothing, so it must reproduce the free fold.
# Absolute energies differ between ViennaRNA builds, so these assert relationships
def test_an_empty_core_matches_the_unconstrained_ensemble():
    seq = full_sgrna(SPACER)
    _, free = RNA.fold_compound(seq).pf()
    assert core_fold(SPACER, "." * len(seq))["ensemble"] == pytest.approx(free, abs=1e-4)


# Removing structures from an ensemble cannot lower its free energy, so holding
# pairs in place can only raise it. This is the invariant that makes a
# comparison against a conditional partition function meaningful
def test_holding_a_core_never_lowers_the_free_energy():
    seq = full_sgrna(SPACER)
    free = core_fold(SPACER, "." * len(seq))["ensemble"]

    # The scaffold hairpin PRISM selects for most guides
    core = "." * 81 + "((((((...))))))"
    assert len(core) == len(seq)
    assert core_fold(SPACER, core)["ensemble"] >= free - 1e-6


# An x forces a base to stay unpaired, so a molecule held fully open is at
# least as costly as one left free
def test_a_fully_unpaired_core_is_no_cheaper_than_a_free_fold():
    seq = full_sgrna(SPACER)
    free = core_fold(SPACER, "." * len(seq))["ensemble"]
    assert core_fold(SPACER, "x" * len(seq))["ensemble"] >= free - 1e-6


# The returned structure must actually contain the pairs that were enforced,
# which is what lets it be compared against another program's prediction
def test_the_returned_structure_contains_the_enforced_core():
    core = "." * 81 + "((((((...))))))"
    structure = core_fold(SPACER, core)["structure"]

    assert len(structure) == len(core)
    for i, ch in enumerate(core):
        if ch in "()":
            assert structure[i] == ch, f"position {i + 1} lost its enforced pair"


# A core of the wrong length describes a different molecule
def test_rejects_a_core_of_the_wrong_length():
    with pytest.raises(ValueError, match="nt but the sgRNA is"):
        core_fold(SPACER, "....")


'''------------------------------------------------------------
add_structure
------------------------------------------------------------'''


# A guide that fails to fold is written as a blank row so the column set is
# the same for every row. If a key is added to one of the functions above and
# not to that blank, the failed row quietly lacks columns and the merge fills
# NaN across the whole table
def test_a_failed_fold_carries_every_column_a_real_one_does(monkeypatch):
    frame = pd.DataFrame([{"Guide": SPACER}])
    good = add_structure(frame)

    def boom(*args, **kwargs):
        raise RuntimeError("forced failure")

    monkeypatch.setattr(structure, "fold_sgrna", boom)
    bad = add_structure(frame)

    assert set(good.columns) == set(bad.columns)


# One bad sequence must not abandon the rest of the run
def test_a_failed_fold_keeps_the_row_with_nan_values(monkeypatch):
    def boom(*args, **kwargs):
        raise RuntimeError("forced failure")

    monkeypatch.setattr(structure, "fold_sgrna", boom)
    out = add_structure(pd.DataFrame([{"Guide": SPACER}]))

    assert len(out) == 1
    assert pd.isna(out.dG_open.iloc[0])
    assert out.sgrna_structure.iloc[0] == ""


# The sgRNA is the same molecule whichever allele it is aimed at, so a guide
# repeated across rows is folded once and joined back onto all of them
def test_a_repeated_guide_is_folded_once_and_joined_to_every_row():
    frame = pd.DataFrame([{"Guide": SPACER, "Variant": "a"},
                          {"Guide": SPACER, "Variant": "b"}])
    out = add_structure(frame)

    assert len(out) == 2
    assert out.dG_open.nunique() == 1


'''------------------------------------------------------------
Accessibility, checked a second way
------------------------------------------------------------'''


# spacer_unpaired is derived by arithmetic from the base-pair probability
# matrix, which stores each pair once under the smaller index. Finding
# everything base i does therefore means reading bpp[i][j] and bpp[j][i],
# and missing one direction gives a confidently wrong number that the
# other tests cannot catch, because they sum the same traversal
# and so hold by construction.
#
# Boltzmann sampling reaches the same quantity by a different route:
# structures are drawn in proportion to their probability and the unpaired
# bases counted. It never touches the matrix, so agreement confirms the
# traversal. Tolerance is 0.02, about four times the largest deviation
# seen across all 17 project guides at this sample size.
@pytest.mark.parametrize("spacer", [SPACER, STICKY])
def test_accessibility_agrees_with_boltzmann_sampling(spacer):
    sequence = full_sgrna(spacer)

    # uniq_ML is required for stochastic backtracking; without it
    # pbacktrack returns nothing at all
    model = RNA.md()
    model.uniq_ML = 1

    fc = RNA.fold_compound(sequence, model)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    fc.pf()

    drawn = [s for s in fc.pbacktrack(2000)
             if isinstance(s, str) and len(s) == len(sequence)]
    assert len(drawn) > 1000, "stochastic backtracking returned too few structures"

    sampled = sum(s[:SPACER_LEN].count(".") for s in drawn) / (len(drawn) * SPACER_LEN)
    assert abs(sampled - spacer_accessibility(spacer)) < 0.02
