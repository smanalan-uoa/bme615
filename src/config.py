"""============================================================
Project paths and constants
------------------------------------------------------------
What  : Single source of paths and constants (SpCas9 scaffold,
        spacer length, and the position convention).
Input : none
Output: none (importable constants)
------------------------------------------------------------
SM
============================================================"""
from pathlib import Path

# Project root directory
ROOT = Path(__file__).resolve().parents[1]

# Raw data directory
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

# Derived data directory
DERIVED = ROOT / "data" / "derived"
DERIVED.mkdir(parents=True, exist_ok=True)

'''------------------------------------------------------------
The sgRNA is one RNA molecule with two functional halves:

5'-[ 20-nt spacer ]--[ ~76-nt scaffold ]-3'

Spacer: The first 20 bases, the targeting half.
- Design a different one for every target.
- Matches the protospacer in the target DNA (20 bases of DNA next to NGG PAM).
- Base pairs with the target strand, which is what puts Cas9 at that spot.
- Where mismatches live, and all MIT, CFD, and Elevation ever see.

Scaffold: The remaining ~76 bases, the structural half.
- Identical in every SpCas9 experiment; never changed.
- Folds into the hairpins Cas9 recognizes and binds to.
- Carries no targeting information and never touches the target DNA.
- Derived from bacterial tracrRNA; referenced from Hsu et al.

spacer (20-nt target-specific) + scaffold (Cas-binding constant region)
-------------------------------------------------------------'''

# The spacer is 20-nt long
SPACER_LEN = 20

# Standard SpCas9 sgRNA scaffold, 76 nt (Hsu et al.)
SCAFFOLD = ("GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGG"
            "CUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC")

# Position convention: 1 = PAM-DISTAL, 20 = PAM-PROXIMAL.
# Every module (.py file) uses this. Do not flip it.
