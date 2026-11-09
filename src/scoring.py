"""============================================================
Mismatch scoring methods
------------------------------------------------------------
What  : MIT (Hsu 2013), CFD (Doench 2016), CCTop (Stemmer 2015).
        Python port of the R scoring functions.
Input : guide and target 20-mers, 3-nt PAM
Output: mismatch_positions(), mit(), cctop(), cfd()
------------------------------------------------------------
QA
============================================================"""

# Position convention: 1 = PAM-DISTAL, 20 = PAM-PROXIMAL (see config.py)
#
# Planned interface:
#     mismatch_positions(guide, target) -> list[int]
#     mit(positions)                    -> float   # 0-100
#     cctop(positions)                  -> float   # negative, higher = better
#     cfd(guide, target, pam)           -> float   # 0-1
