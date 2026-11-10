"""============================================================
ViennaRNA structure features
------------------------------------------------------------
What  : Folds the full sgRNA (spacer + scaffold) and measures
        how stably it folds and whether the spacer is free.
        ViennaRNA is ALLELE-INDEPENDENT.
Input : 20-nt spacer sequence (DNA or RNA alphabet)
Output: mfe_sgrna (kcal/mol), spacer_unpaired (0-1)
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
import RNA
from .config import SCAFFOLD, SPACER_LEN

'''------------------------------------------------------------
Sequence builder
------------------------------------------------------------'''
def full_sgrna(spacer: str, debug: bool=False) -> str:

    # Normalize the case so any input is treated as uppercase and convert to RNA
    spacer_rna = spacer.upper().replace("T", "U")
    # Append the scaffold to the spacer
    sgrna = spacer_rna + SCAFFOLD

    # Debugger
    if debug:
        print(f"[full_sgrna] input: {spacer}")
        print(f"[full_sgrna] spacer_RNA: {spacer_rna}")
        print(f"[full_sgrna] scaffold: {SCAFFOLD}")
        print(f"[full_sgrna] sgrna: {sgrna}")
        print(f"[full_sgrna] length: {len(sgrna)}  (expect {SPACER_LEN + len(SCAFFOLD)})")

    # Return the full sgRNA sequence
    return sgrna

'''------------------------------------------------------------
MFE and folded structure
------------------------------------------------------------'''
def fold_sgrna(spacer: str, debug: bool=False) -> dict:

    # Get the full sgRNA sequence
    seq = full_sgrna(spacer)
    # ViennaRNA's main object; holds the sequence and thermodynamic model
    fc = RNA.fold_compound(seq)
    # .mfe() returns two things: structure in dot-bracket notation and MFE
    structure, mfe = fc.mfe()

    # Debugger
    if debug:
        print(f"[fold] len(seq): {len(seq)}  len(structure): {len(structure)}  (must match)")
        print(f"[fold] MFE: {mfe:.2f} kcal/mol")
        print(f"[fold] pairs: {structure.count('(')}")
        print(f"[fold] seq: {seq}")
        print(f"[fold] structure: {structure}")
        print(f"[fold] spacer: {structure[:SPACER_LEN]}  ({structure[:SPACER_LEN].count('.')}/{SPACER_LEN} unpaired)")

    # Return the structure and MFE as a dictionary
    return {"structure": structure, "mfe": float(mfe)}

'''------------------------------------------------------------
Spacer accessibility (mean prob that each spacer base is unpaired)
------------------------------------------------------------'''
def spacer_accessibility(spacer: str, debug: bool=False) -> float:

    # Get the full sgRNA sequence
    seq = full_sgrna(spacer)
    n = len(seq)

    # ViennaRNA's main object; holds the sequence and thermodynamic model
    fc = RNA.fold_compound(seq)
    # Discard the structure and keep only the MFE for rescaling
    _, mfe = fc.mfe()
    # Rescale to avoid numerical overflow
    fc.exp_params_rescale(mfe)

    # Compute the partition function: sums Boltzmann factors (e^(-ΔG/RT)) over every possible secondary structure
    fc.pf()
    # Compute the base-pairing probabilities matrix (1-indexed)
    bpp = fc.bpp()

    # Initialize a list to store the probability that each base is unpaired
    # bpp[i][j] is the probability that base i is paired with base j, across all possible secondary structures
    # bpp only stores each pair once, so finding everything base i does requires looking in two places: i < j and j < i
    unpaired = []
    for i in range(1, n + 1):
        paired = sum(bpp[i][j] for j in range(i + 1, n + 1))    # paired with bases after i
        paired += sum(bpp[j][i] for j in range(1, i))           # paired with bases before i
        unpaired.append(1.0 - paired)                           # probability that base i is unpaired

    # Compute the mean accessibility of the spacer region (first SPACER_LEN bases)
    mean_accessibility = sum(unpaired[:SPACER_LEN]) / SPACER_LEN

    # Debugger
    if debug:
        print(f"[acc] n: {n}")
        print(f"[acc] MFE: {mfe:.2f} kcal/mol")
        print(f"[acc] unpaired range: min {min(unpaired):.4f}  max {max(unpaired):.4f}")

        print(f"[acc] per-base unpaired probability (spacer):")
        for pos in range(SPACER_LEN):
            print(f"[acc] pos {pos+1}: {unpaired[pos]:.4f}")

    # Return the mean accessibility of the spacer region
    return mean_accessibility

'''------------------------------------------------------------
Add ViennaRNA structure features to a guide table
(allele-independent, so one fold per unique guide)
------------------------------------------------------------'''
def add_structure(guides: pd.DataFrame) -> pd.DataFrame:

    # Extract unique guides to avoid redundant folding calculations
    unique = guides["Guide"].dropna().unique()
    print(f"[struct] folding {len(unique)} unique guides...")

    # Prepare a list to store the computed structure information for each guide
    rows = []
    step = max(1, len(unique) // 20)

    # Iterate over each unique guide and compute its structure information
    for i, guide in enumerate(unique, 1):
        try:
            # Compute the structure information for the current guide
            rows.append({"Guide": guide,
                         "mfe_sgrna": fold_sgrna(guide)["mfe"],
                         "spacer_unpaired": spacer_accessibility(guide)})
            
        except Exception as err:
            # Bad sequence; record it, don't stop the run
            rows.append({"Guide": guide,
                         "mfe_sgrna": float("nan"),
                         "spacer_unpaired": float("nan")})
            print(f"[struct]   {guide} failed: {err}")

        # Print progress every n rows
        if i % step == 0:
            print(f"[struct]   {i}/{len(unique)}")

    # Merge the computed structure information with the original guide data
    merged = guides.merge(pd.DataFrame(rows), on="Guide", how="left")

    # Return the merged DataFrame containing both the original guide information and the computed structure features
    return merged
