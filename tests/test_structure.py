"""============================================================
Property tests for the ViennaRNA structure module
------------------------------------------------------------
What  : Checks relationships that must hold regardless of
        ViennaRNA version or energy parameters.
Run   : pytest tests/test_structure.py -v
------------------------------------------------------------
SM
============================================================"""
from src.config import SCAFFOLD, SPACER_LEN
from src.structure import (full_sgrna, fold_sgrna, spacer_accessibility,
                           pairing_partners, opening_energy, subopt_spread)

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
