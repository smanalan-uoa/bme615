"""============================================================
ViennaRNA structure features
------------------------------------------------------------
What  : Folds the full sgRNA (spacer + scaffold) and measures
        whether the spacer is free, what is holding it if not,
        and what it costs to open. ViennaRNA is ALLELE-INDEPENDENT.
Input : 20-nt spacer sequence (DNA or RNA alphabet)
Output: mfe_sgrna, sgrna_structure, spacer_unpaired,
        paired_to_scaffold, paired_to_spacer, dG_open,
        acc_mfe_structure, acc_spread, acc_better_than_mfe
============================================================"""
import pandas as pd
import RNA
from .config import SCAFFOLD, SPACER_LEN, SUBOPT_WINDOW, SUBOPT_KEEP

'''------------------------------------------------------------
Sequence builder
------------------------------------------------------------
Builds the molecule everything else works on. Takes the 20-nt guide, 
converts it to RNA, and glues the 76-nt scaffold on the end. 
------------------------------------------------------------'''
def full_sgrna(spacer: str, debug: bool=False) -> str:

    # Capitalize and convert to RNA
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
------------------------------------------------------------
Folds the sgRNA and returns the single lowest-energy structure,
as dot-bracket, plus its energy. Feeds sgrna_structure and mfe_sgrna. 
Use this for drawing the molecule (VARNA, bpRNA), not for ranking: 
subopt_spread() shows this structure is never the most accessible one 
in the ensemble.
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
------------------------------------------------------------
Asks how often each spacer base is free, averaged over every structure 
the molecule can adopt rather than just the best one. Returns a single 
0-1 number. Kept as a secondary measure: it is less reliable than dG_open.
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

    # Compute the partition function: consider all possible allowed structures
    # but don't treat every structure equally (use Boltzmann weighting: w=e^(-dG/RT))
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
Pairing partners (who is holding the spacer)
------------------------------------------------------------
Same calculation as above, but splits the pairing by partner instead of 
totalling it. Returns two numbers: how much of the spacer the scaffold holds, 
and how much it holds itself. A spacer folded back into the scaffold is 
a different situation from one forming a short hairpin with itself, and 
one number cannot tell them apart.
------------------------------------------------------------'''
def pairing_partners(spacer: str, debug: bool=False) -> dict:

    # Get the full sgRNA sequence
    seq = full_sgrna(spacer)
    n = len(seq)

    # ViennaRNA's main object; holds the sequence and thermodynamic model
    fc = RNA.fold_compound(seq)
    # Discard the structure and keep only the MFE for rescaling
    _, mfe = fc.mfe()
    # Rescale to avoid numerical overflow
    fc.exp_params_rescale(mfe)

    # Compute the partition function: consider all possible allowed structures
    # but don't treat every structure equally (use Boltzmann weighting: w=e^(-dG/RT))    
    fc.pf()
    # Compute the base-pairing probabilities matrix (1-indexed)
    bpp = fc.bpp()

    # Running totals, one per kind of partner
    to_spacer = 0.0
    to_scaffold = 0.0

    # Only the spacer is of interest, so stop at SPACER_LEN
    for i in range(1, SPACER_LEN + 1):
        # Every other base in the molecule is a possible partner
        for j in range(1, n + 1):
            # A base cannot pair with itself
            if i == j:
                continue
            # bpp holds each pair once, under the smaller index
            p = bpp[i][j] if i < j else bpp[j][i]
            # Skip pairs that never form
            if p <= 0:
                continue
            # Partner within the first 20 bases means the spacer holds itself
            if j <= SPACER_LEN:
                to_spacer += p
            # Anything beyond that is the scaffold holding it
            else:
                to_scaffold += p

    # Divide by length so both are per-base, directly comparable to spacer_unpaired
    result = {"paired_to_spacer": to_spacer / SPACER_LEN,
              "paired_to_scaffold": to_scaffold / SPACER_LEN}

    # Debugger
    if debug:
        # The three should sum to 1 per base
        print(f"[acc] paired to scaffold: {result['paired_to_scaffold']:.4f}")
        print(f"[acc] paired to spacer: {result['paired_to_spacer']:.4f}")
        print(f"[acc] unpaired (balance): "
              f"{1 - result['paired_to_spacer'] - result['paired_to_scaffold']:.4f}")

    # Return the dictionary of partner probabilities per base
    return result

'''------------------------------------------------------------
Opening energy (what it costs to free the spacer)
------------------------------------------------------------
Folds the molecule twice, once normally and once with the spacer forbidden 
from pairing, and returns the energy difference. That difference is the work 
needed to make the spacer available, in kcal/mol. RNAup and RNAplfold use this, 
and it is the primary structural measure here: unlike accessibility, it accounts 
for HOW strongly the spacer is held, not just how often. This helps determine
whether the guide's own RNA structure could interfere with target recognition,
even when its spacer sequence is otherwise well designed.
------------------------------------------------------------'''
def opening_energy(spacer: str, debug: bool=False) -> float:

    # Get the full sgRNA sequence
    seq = full_sgrna(spacer)

    # Fold 1: let the RNA molecule fold naturally
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    # pf() returns the ensemble free energy, not one structure's energy
    _, g_free = fc.pf()

    # Fold 2: force the spacer to remain unpaired
    fc_open = RNA.fold_compound(seq)
    for i in range(1, SPACER_LEN + 1):
        # Hard constraint: base i is not allowed to pair with anything
        fc_open.hc_add_up(i)
    _, mfe_open = fc_open.mfe()
    fc_open.exp_params_rescale(mfe_open)
    _, g_constrained = fc_open.pf()

    # The cost of opening is the gap between the two; always positive,
    # since taking structures away can only raise the free energy
    dg_open = g_constrained - g_free

    # Debugger
    if debug:
        print(f"[acc] ensemble free energy: {g_free:.2f} kcal/mol")
        print(f"[acc] with spacer forced open: {g_constrained:.2f} kcal/mol")
        print(f"[acc] cost to open the spacer: {dg_open:.2f} kcal/mol")

    # Return the cost of opening the spacer
    return float(dg_open)

'''------------------------------------------------------------
Suboptimal spread (how much the chosen structure matters)
------------------------------------------------------------
Generates the lowest-energy structures within a few kcal/mol of
the MFE and checks how much accessibility varies between them. Returns 
what the MFE structure alone would have said, how wide the range is, 
and how often some other structure leaves the spacer freer. 
The point is that a single structure is not representative.
------------------------------------------------------------'''
def subopt_spread(spacer: str, debug: bool=False) -> dict:

    # Get the full sgRNA sequence
    seq = full_sgrna(spacer)
    fc = RNA.fold_compound(seq)

    # subopt takes its window in dacal/mol, so 5 kcal/mol is 500
    solutions = fc.subopt(int(SUBOPT_WINDOW * 100))
    # Keep only the lowest-energy ones, since subopt can return hundreds
    solutions = sorted(solutions, key=lambda s: s.energy)[:SUBOPT_KEEP]

    # Fraction of the spacer left unpaired in each structure
    # (a yes/no per base, NOT the ensemble probability that spacer_accessibility() returns)
    accs = [s.structure[:SPACER_LEN].count(".") / SPACER_LEN for s in solutions]

    # The list is energy-sorted, so the first entry is the MFE structure
    mfe_acc = accs[0]

    result = {# What relying on the MFE structure alone would have told us
              "acc_mfe_structure": mfe_acc,
              # The ends of the range, not just its width. Where the range sits
              # cannot be recovered from the width alone, since the MFE is not
              # centred in it
              "acc_min": min(accs),
              "acc_max": max(accs),
              # Distance between the freest and the most buried structure
              "acc_spread": max(accs) - min(accs),
              # Share of the ensemble that leaves the spacer freer than the MFE does
              "acc_better_than_mfe": sum(a > mfe_acc for a in accs) / len(accs)}

    # Debugger
    if debug:
        print(f"[acc] {len(solutions)} structures within {SUBOPT_WINDOW} kcal/mol")
        print(f"[acc] accessibility in the MFE structure: {mfe_acc:.3f}")
        print(f"[acc] range across the ensemble: {min(accs):.3f} to {max(accs):.3f}")
        print(f"[acc] fraction MORE accessible than the MFE one: "
              f"{result['acc_better_than_mfe']:.2f}")

    # Return the computed structure information for this guide
    return result

'''------------------------------------------------------------
The suboptimal structures themselves
------------------------------------------------------------
subopt_spread measures the ensemble and returns numbers. This
returns the structures, for writing out and annotating. Same
window and same count, so the two describe the same set.
------------------------------------------------------------'''
def subopt_structures(spacer: str) -> list:

    seq = full_sgrna(spacer)
    solutions = RNA.fold_compound(seq).subopt(int(SUBOPT_WINDOW * 100))
    solutions = sorted(solutions, key=lambda s: s.energy)[:SUBOPT_KEEP]

    # Rank 0 is the MFE, since the list is energy-sorted
    return [(s.structure, float(s.energy)) for s in solutions]

'''------------------------------------------------------------
Add ViennaRNA structure features to a guide table
------------------------------------------------------------
Runs every function above once per unique guide and attaches nine columns.
Folds unique guides only, since the sgRNA is the same molecule whichever 
allele it is aimed at, then joins the results back.
------------------------------------------------------------'''
def add_structure(guides: pd.DataFrame) -> pd.DataFrame:

    # Extract unique guides to avoid redundant folding calculations
    unique = guides["Guide"].dropna().unique()
    print(f"[struct] folding {len(unique)} unique guides...")

    # Prepare a list to store the computed structure information for each guide
    rows = []
    step = max(1, len(unique) // 20)

    # Written instead of real values when a guide fails to fold, so the column set stays the same for every row
    blank = {"mfe_sgrna": float("nan"), "sgrna_structure": "",                      # MFE and predicted structure
             "spacer_unpaired": float("nan"), "dG_open": float("nan"),              # spacer accessibility and opening energy
             "paired_to_scaffold": float("nan"), "paired_to_spacer": float("nan"),  # pairing information to scaffold and spacer
             "acc_mfe_structure": float("nan"), "acc_spread": float("nan"),         # spacer accessibility across the MFE and suboptimal structures
             "acc_min": float("nan"), "acc_max": float("nan"),                      # the ends of that range
             "acc_better_than_mfe": float("nan")}                                   # accessibility compared with the MFE structure

    # Iterate over each unique guide and compute its structure information
    for i, guide in enumerate(unique, 1):
        try:
            # One fold, two values taken from it
            folded = fold_sgrna(guide)

            row = {"Guide": guide,
                   # One structure out of an ensemble; kept for VARNA and bpRNA
                   "sgrna_structure": folded["structure"],
                   # Energy of that single structure
                   "mfe_sgrna": folded["mfe"],
                   # How often the spacer is free, across all structures
                   "spacer_unpaired": spacer_accessibility(guide),
                   # What it costs to free it, the primary measure
                   "dG_open": opening_energy(guide)}

            # Adds paired_to_spacer and paired_to_scaffold
            row.update(pairing_partners(guide))
            # Adds acc_mfe_structure, acc_spread, and acc_better_than_mfe
            row.update(subopt_spread(guide))

            rows.append(row)

        except Exception as err:
            # Bad sequence; record it, don't stop the run
            rows.append({"Guide": guide, **blank})
            print(f"[struct]   {guide} failed: {err}")

        # Print progress every n rows
        if i % step == 0:
            print(f"[struct]   {i}/{len(unique)}")

    # Join back onto the full table, so repeated guides all get their values
    merged = guides.merge(pd.DataFrame(rows), on="Guide", how="left")

    # Return the merged DataFrame containing both the original guide information and the computed structure features
    return merged
