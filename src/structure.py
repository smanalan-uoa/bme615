"""============================================================
ViennaRNA Structure Features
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
Sequence and Folding
------------------------------------------------------------'''


def full_sgrna(spacer: str) -> str:
    """Sequence builder.

    Builds the molecule everything else works on. Takes the 20-nt guide,
    converts it to RNA, and glues the 76-nt scaffold on the end.
    """

    # Convert the spacer to RNA and append the scaffold to form the full sgRNA
    spacer_rna = spacer.upper().replace("T", "U")
    sgrna = spacer_rna + SCAFFOLD

    return sgrna


def fold_sgrna(spacer: str) -> dict:
    """MFE and folded structure.

    Folds the sgRNA and returns the single lowest-energy structure,
    as dot-bracket, plus its energy. Feeds sgrna_structure and mfe_sgrna.
    Use this for drawing the molecule (VARNA, bpRNA), not for ranking:
    subopt_spread() shows this structure is never the most accessible one
    in the ensemble.
    """

    seq = full_sgrna(spacer)
    
    # .fold_compount() initializes the sequence for folding and thermodynamic calculations
    fc = RNA.fold_compound(seq)
    # .mfe() returns two things: structure in dot-bracket notation and MFE
    structure, mfe = fc.mfe()

    return {"structure": structure, "mfe": float(mfe)}


'''------------------------------------------------------------
Ensemble Measures
------------------------------------------------------------'''


def spacer_accessibility(spacer: str) -> float:
    """Spacer accessibility (mean prob that each spacer base is unpaired).

    Asks how often each spacer base is free, averaged over every structure
    the molecule can adopt rather than just the best one. Returns a single
    0-1 number. Kept as a secondary measure: it is less reliable than dG_open.
    """

    seq = full_sgrna(spacer)
    n = len(seq)

    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()

    # Adjust partition-function scaling using the MFE to improve numerical stability
    fc.exp_params_rescale(mfe)
    # Calculate the partition function over all allowed structures, but don't treat them equally
    # (use Boltzmann weighting); .pf() returns the ensemble free energy, not one structure's energy
    fc.pf()
    # Calculate base-pairing probabilities across the Boltzmann-weighted structural ensemble
    bpp = fc.bpp()

    # bpp[i][j] is the probability that base i is paired with base j, across all possible secondary structures
    # bpp only stores each pair once, so finding everything base i does requires looking in two places: i < j and j < i
    unpaired = []
    for i in range(1, n + 1):
        paired = sum(bpp[i][j] for j in range(i + 1, n + 1))    # paired with bases after i
        paired += sum(bpp[j][i] for j in range(1, i))           # paired with bases before i
        unpaired.append(1.0 - paired)                           # probability that base i is unpaired

    # Calculate the mean accessibility of the spacer region by averaging the unpaired probabilities of its bases
    mean_accessibility = sum(unpaired[:SPACER_LEN]) / SPACER_LEN

    return mean_accessibility


def pairing_partners(spacer: str) -> dict:
    """Pairing partners (who is holding the spacer).

    Same calculation as above, but splits the pairing by partner instead of
    totalling it. Returns two numbers: how much of the spacer the scaffold holds,
    and how much it holds itself. A spacer folded back into the scaffold is
    a different situation from one forming a short hairpin with itself, and
    one number cannot tell them apart.
    """

    seq = full_sgrna(spacer)
    n = len(seq)

    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    fc.pf()
    bpp = fc.bpp()

    # Running totals, one per kind of partner
    to_spacer = 0.0
    to_scaffold = 0.0

    # Examine pairing probabilities for spacer nucleotides only
    for i in range(1, SPACER_LEN + 1):
        for j in range(1, n + 1):
            if i == j:
                continue
            # bpp holds each pair once, under the smaller index
            p = bpp[i][j] if i < j else bpp[j][i]
            if p <= 0:
                continue
            # Partner within the first 20 bases means the spacer holds itself
            if j <= SPACER_LEN:
                to_spacer += p
            # Anything beyond that is the scaffold holding it
            else:
                to_scaffold += p

    # Fraction of spacer nucleotides paired to the spacer or scaffold
    result = {"paired_to_spacer": to_spacer / SPACER_LEN,
              "paired_to_scaffold": to_scaffold / SPACER_LEN}

    return result


def opening_energy(spacer: str) -> float:
    """Opening energy (what it costs to free the spacer).

    Folds the molecule twice, once normally and once with the spacer forbidden
    from pairing, and returns the energy difference. That difference is the work
    needed to make the spacer available, in kcal/mol. RNAup and RNAplfold use this,
    and it is the primary structural measure here: unlike accessibility, it accounts
    for HOW strongly the spacer is held, not just how often. This helps determine
    whether the guide's own RNA structure could interfere with target recognition,
    even when its spacer sequence is otherwise well designed.
    """

    seq = full_sgrna(spacer)

    # Fold 1: let the RNA molecule fold naturally
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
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

    return float(dg_open)


'''------------------------------------------------------------
Suboptimal Structures
------------------------------------------------------------'''


def subopt_structures(spacer: str) -> list:
    """The suboptimal structures themselves.

    subopt_spread measures the ensemble and returns numbers. 
    This returns the structures, for writing out and annotating. 
    Same window and same count, so the two describe the same set.
    """

    seq = full_sgrna(spacer)

    fc = RNA.fold_compound(seq)

    # .subopt() takes the energy window in 0.01kcal/mol increments, so 5kcal/mol is 500
    solutions = fc.subopt(int(SUBOPT_WINDOW * 100))
    # Sort by free energy and keep the SUBOPT_KEEP lowest-energy structures.
    solutions = sorted(solutions, key=lambda s: s.energy)[:SUBOPT_KEEP]

    # Store each structure and its energy in a list, ordered from lowest to highest energy
    results = []
    for s in solutions:
        structure = s.structure
        energy = float(s.energy)
        results.append((structure, energy))

    return results


def subopt_spread(spacer: str) -> dict:
    """Suboptimal spread (how much the chosen structure matters).

    Generates the lowest-energy structures within a few kcal/mol of
    the MFE and checks how much accessibility varies between them. Returns
    what the MFE structure alone would have said, how wide the range is,
    and how often some other structure leaves the spacer freer.
    The point is that a single structure is not representative.
    """

    seq = full_sgrna(spacer)

    fc = RNA.fold_compound(seq)

    solutions = fc.subopt(int(SUBOPT_WINDOW * 100))
    solutions = sorted(solutions, key=lambda s: s.energy)[:SUBOPT_KEEP]

    # Store spacer accessibility (fraction of spacer nucleotides unpaired) for each structure
    # (binary paired/unpaired status, not ensemble pairing probabilities)
    accs = []
    for s in solutions:
        spacer = s.structure[:SPACER_LEN]
        unpaired = spacer.count(".")
        accessibility = unpaired / SPACER_LEN
        accs.append(accessibility)

    # Suboptimal list is energy-sorted; the first entry is the MFE structure
    mfe_acc = accs[0]

    # Summarize spacer accessibility across the suboptimal structures
    result = {"acc_mfe_structure": mfe_acc,                                         # accessibility in the MFE structure
              "acc_min": min(accs),                                                 # lowest accessibility in the list
              "acc_max": max(accs),                                                 # highest accessibility in the list
              "acc_spread": max(accs) - min(accs),                                  # range of accessibility across structures
              "acc_better_than_mfe": sum(a > mfe_acc for a in accs) / len(accs)}    # fraction of structures with greater accessibility than the MFE

    return result


def core_fold(spacer: str, core: str) -> dict:
    """Fold with a core held in place.

    Folds the sgRNA with the base pairs of core enforced, so every structure 
    in the ensemble contains them. This is what makes a ViennaRNA number comparable 
    with a conditional partition function computed on the same core, since the two 
    then describe the same restricted set of structures. Returns the best structure 
    under that constraint as well as its energy, so the two programs can be compared on 
    what they predict and not only on what they score it. Dots are left unconstrained 
    rather than forced unpaired, and an x forces a base to stay unpaired, which is 
    the same notation PRISM uses for its input.
    """

    seq = full_sgrna(spacer)

    # A core of a different length describes a different molecule
    if len(core) != len(seq):
        raise ValueError(f"Core is {len(core)} nt but the sgRNA is {len(seq)} nt")

    # Fold once, with the core held in place
    fc = RNA.fold_compound(seq)

    # Hard constraint: every bracket in the core must pair as written, while a dot
    # is left free and an x is forbidden from pairing, the notation PRISM also uses
    fc.hc_add_from_db(core, RNA.CONSTRAINT_DB_DEFAULT | RNA.CONSTRAINT_DB_ENFORCE_BP)

    structure, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, g_core = fc.pf()

    return {"structure": structure, "mfe": mfe, "ensemble": g_core}


'''------------------------------------------------------------
Table Assembly
------------------------------------------------------------'''


def add_structure(guides: pd.DataFrame) -> pd.DataFrame:
    """Add ViennaRNA structural features to a guide table.

    Calculates structural features once per unique guide, then joins 
    the results back to the original table. Each guide is folded only once
    because its sgRNA structure is independent of the target allele.
    """

    # Get unique guide sequences, excluding missing values
    unique = guides["Guide"].dropna().unique()
    print(f"[struct] folding {len(unique)} unique guides...")

    rows = []
    step = max(1, len(unique) // 20)

    # Default values for failed folds, preserving a consistent set of columns
    blank = {"mfe_sgrna": float("nan"), "sgrna_structure": "",                      # MFE and predicted structure
             "spacer_unpaired": float("nan"), "dG_open": float("nan"),              # spacer accessibility and opening energy
             "paired_to_scaffold": float("nan"), "paired_to_spacer": float("nan"),  # pairing information to scaffold and spacer
             "acc_mfe_structure": float("nan"), "acc_spread": float("nan"),         # spacer accessibility across the MFE and suboptimal structures
             "acc_min": float("nan"), "acc_max": float("nan"),                      # the ends of that range
             "acc_better_than_mfe": float("nan")}                                   # accessibility compared with the MFE structure

    # Calculate MFE structure and associated structural features per unique guide
    for i, guide in enumerate(unique, 1):
        try:
            folded = fold_sgrna(guide)
            row = {"Guide": guide,
                   "sgrna_structure": folded["structure"],
                   "mfe_sgrna": folded["mfe"],
                   "spacer_unpaired": spacer_accessibility(guide),
                   "dG_open": opening_energy(guide)}

            # Add spacer pairing and suboptimal structure accessibility features
            row.update(pairing_partners(guide))
            row.update(subopt_spread(guide))
            rows.append(row)

        except Exception as err:
            # Preserve the row with placeholder values if folding fails
            rows.append({"Guide": guide, **blank})
            print(f"[struct]   {guide} failed: {err}")

        # Report progress at regular intervals
        if i % step == 0:
            print(f"[struct]   {i}/{len(unique)}")

    # Merge structural features back into the original table by guide sequence
    merged = guides.merge(pd.DataFrame(rows), on="Guide", how="left")

    return merged
