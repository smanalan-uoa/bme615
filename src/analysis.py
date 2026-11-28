"""============================================================
Analysis: Figures and Summary Tables
------------------------------------------------------------
What  : Reads the finished guide table and produces everything
        the report needs. Separate from main.py because the pipeline
        is slow (DinoKnot); this is fast and re-run often.
Input : data/derived/guides_full.csv  (from python -m src.main)
Output: data/derived/figures/
        data/derived/analysis/
Run   : python -m src.analysis
============================================================"""

import matplotlib
# Render to file, never to a window
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from .config import DERIVED, SPACER_LEN

# Colour scheme for figures
INK = "#2a78d6"     # ordinary points
FLAG = "#e34948"    # points worth attention
GREY = "#52514e"    # tick labels
RULE = "#d0d0d0"    # axes and grid
BAND = "#e8e4dd"    # shaded span behind the PAM-proximal window

# Spacer structural context: the seven bpRNA elements, grouped for the figure
# - stem is the only element in which the spacer is paired; the others are unpaired
# - bulge, multiloop, and exterior are pooled because each has a median of =<0.032 across candidates
CONTEXT_GROUPS = [("stem", ["frac_S"], "#4a9b4a"),
                  ("hairpin loop", ["frac_H"], "#4c8fd0"),
                  ("internal loop", ["frac_I"], "#d4a72c"),
                  ("bulge, multiloop, exterior", ["frac_B", "frac_M", "frac_X"], "#e0564a"),
                  ("end region", ["frac_E"], "#8a62c8")]

# Output directories for generated figures and analysis tables
FIGURES = DERIVED / "figures"
TABLES = DERIVED / "analysis"

# Sequence-based mismatch scores calculated against the WT allele
SCORERS = ["MIT_WT", "CFD_WT", "CCTop_WT"]

# Structural features: sgRNA accessibility, pairing type, and predicted guide–target interactions with each allele
STRUCTURAL = ["dG_open", "spacer_unpaired", "paired_to_scaffold", "paired_to_spacer", "bound_wt", "bound_var", "ddg"]


'''------------------------------------------------------------
Figure Setup
------------------------------------------------------------'''


def style():
    """Apply consistent formatting to all figures."""

    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.edgecolor": RULE,
        "axes.linewidth": 0.8,
        # Only the top and right spines go; the axes still need a frame
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": RULE,
        "grid.linewidth": 0.5,
        "grid.alpha": 0.6,
        "legend.frameon": False,
        "xtick.color": GREY,
        "ytick.color": GREY,
    })


def save(fig, name):
    """Save one figure."""

    FIGURES.mkdir(parents=True, exist_ok=True)

    fig.savefig(FIGURES / f"{name}.png")
    plt.close(fig)

    print(f"[fig] {name}.png")


'''------------------------------------------------------------
Figures
------------------------------------------------------------'''


def figure_decision_test(d):
    """Figure 1: Does structure distinguish guides the scorers cannot?

    Analyses: Plots ddG against CFD, highlighting guides with identical
              CFD scores and connecting them to show their differences.
    Shows   : Guides assigned the same CFD score can still differ in
              predicted structural preference, with the energy gap
              labelled in kcal/mol. This motivates including ddG.
    """

    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    # Identify guides with a CFD score shared by at least one other guide
    shared = d.CFD_WT.round(6).duplicated(keep=False)

    ax.scatter(d.loc[~shared, "CFD_WT"], d.loc[~shared, "ddg"], s=34, color=INK, linewidth=0, alpha=0.85, label="unique CFD score")
    ax.scatter(d.loc[shared, "CFD_WT"], d.loc[shared, "ddg"], s=54, color=FLAG, linewidth=0, label="same CFD score as another guide")

    # Connect guides with the same CFD score and annotate their ddG range
    for _, pair in d[shared].groupby(d.CFD_WT.round(6)):
        ax.plot(pair.CFD_WT, pair.ddg, color=FLAG, linewidth=1.2, alpha=0.5, zorder=0)

        gap = pair.ddg.max() - pair.ddg.min()

        # Position the energy-gap label at the group's mean ddG
        ax.annotate(f"{gap:.1f} kcal/mol apart", (pair.CFD_WT.iloc[0], pair.ddg.mean()),
                    xytext=(7, 0), textcoords="offset points",
                    fontsize=7.5, color=FLAG, va="center")

    ax.set_xlabel("CFD score against the WT allele")
    ax.set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")
    ax.set_title("Guides the scorers cannot separate still differ structurally")
    ax.legend(loc="lower right", fontsize=8)

    save(fig, "01_decision_test")


def figure_two_axes(d):
    """Figure 2: Opening cost against discrimination, by variant.

    Analyses: Plots dG_open against ddG in separate panels for each variant, 
              highlighting guides predicted to pair across the full WT-target spacer.
    Shows   : Whether a higher opening cost is associated with stronger
              allele discrimination. Separate panels preserve variant-specific 
              differences rather than averaging across variants.
    """

    # Get the unique variant names in sorted order
    variants = sorted(d.Variant.unique())

    fig, axes = plt.subplots(1, len(variants), figsize=(2.6 * len(variants), 3.0), sharex=True, sharey=True)
    axes = np.atleast_1d(axes)

    for ax, v in zip(axes, variants):

        # Select guides belonging to the current variant
        g = d[d.Variant == v]

        # Flag guides predicted to pair with all 20 spacer bases on the WT target
        wt_fully_bound = g.bound_wt >= SPACER_LEN

        ax.scatter(g.loc[~wt_fully_bound, "dG_open"], g.loc[~wt_fully_bound, "ddg"], s=38, color=INK, linewidth=0, alpha=0.85)
        ax.scatter(g.loc[wt_fully_bound, "dG_open"], g.loc[wt_fully_bound, "ddg"], s=52, color=FLAG, linewidth=0)

        ax.set_title(f"{v}  (n={len(g)})", fontsize=9)
        ax.set_xlabel("cost to open (kcal/mol)")

    # Label the shared y-axis on the first panel only
    axes[0].set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")

    # Define legend markers for the two guide categories
    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=6, color=INK, label="discriminates"),
               plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=FLAG, label=f"all {SPACER_LEN} bases still bind the wild type")]

    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.09))
    fig.suptitle("Opening cost against allele discrimination, by variant", fontsize=10, y=1.04)
    fig.tight_layout()

    save(fig, "02_two_axes_by_variant")


def figure_correlations(d):
    """Figure 3: What carries information the scorers do not.

    Analyses: Calculates pairwise Pearson correlations among 
              the available mismatch scores and structural measures.
    Shows   : Which structural measures are less correlated with
              the mismatch scores, and which structural measures
              may capture overlapping information. Diverging colours 
              distinguish positive and negative correlations.
    """

    # Include only scoring and structural features present in the table
    cols = [c for c in SCORERS + STRUCTURAL if c in d.columns]

    # Calculate pairwise Pearson correlation coefficients
    corr = d[cols].corr()

    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "signed", [INK, "#f2f1ee", FLAG])

    fig, ax = plt.subplots(figsize=(0.46 * len(cols) + 2.4, 0.46 * len(cols) + 1.8))
    im = ax.imshow(corr, cmap=cmap, vmin=-1, vmax=1)

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(cols)))
    ax.set_yticklabels(cols, fontsize=7)
    ax.grid(visible=False)

    # Display each correlation coefficient within its matrix cell
    for i in range(len(cols)):
        for j in range(len(cols)):
            v = corr.iloc[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="#0b0b0b" if abs(v) < 0.6 else "#ffffff")

    # Separate mismatch scores from structural measures along both axes
    split = len([c for c in SCORERS if c in d.columns]) - 0.5
    ax.axhline(split, color="#0b0b0b", linewidth=1.1)
    ax.axvline(split, color="#0b0b0b", linewidth=1.1)

    # Add a colour scale showing the direction and strength of correlation
    fig.colorbar(im, ax=ax, shrink=0.7, label="Pearson r")
    ax.set_title("Scorers (upper left) against structural measures (lower right)", fontsize=9)

    save(fig, "03_correlation_matrix")


def figure_spacer_context(per_guide):
    """Figure 4: What the spacer actually sits in.

    Analyses: Shows the mean fraction of spacer nucleotides assigned
              to each bpRNA structural element across a guide's 20
              retained structures, with one stacked bar per guide.
              Guides are ordered by stem fraction.
    Shows   : The proportion of the spacer occupying each structural element, 
              highlighting the predominance of stems and the distribution of 
              the remaining spacer positions.
    """

    labels = [name for name, _, _ in CONTEXT_GROUPS]
    colours = [colour for _, _, colour in CONTEXT_GROUPS]

    # Combine bpRNA element fractions into the broader structural categories
    # (the column order determines the stacking order in the bars)
    grouped = pd.DataFrame({name: per_guide[cols].sum(axis=1)
                            for name, cols, _ in CONTEXT_GROUPS})
    grouped["Variant"] = per_guide.Variant
    grouped["Guide"] = per_guide.Guide

    # Sort by stem fraction so guides with the highest stem occupancy appear at the top
    grouped = grouped.sort_values("stem", ascending=True).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    y = np.arange(len(grouped))
    left = np.zeros(len(grouped))

    # Stack each structural category horizontally, using white edges to distinguish segments
    for name, colour in zip(labels, colours):
        width = grouped[name].to_numpy()
        ax.barh(y, width, left=left, height=0.72, color=colour, label=name, edgecolor="#ffffff", linewidth=1.1)
        left = left + width

    # Label each bar with its stem fraction
    for i, value in enumerate(grouped["stem"]):
        ax.text(value / 2, i, f"{value:.2f}", ha="center", va="center", fontsize=6.5, color="#ffffff")

    ax.set_yticks(y)
    ax.set_yticklabels([f"{row.Variant}  {row.Guide}" for row in grouped.itertuples()], fontsize=6, fontfamily="monospace")
    ax.set_xlim(0, 1)
    ax.set_xlabel("Mean fraction of the 20 spacer nucleotides")
    ax.set_title("Spacer structural context across the 20 retained structures")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=5, fontsize=7.5)

    save(fig, "04_spacer_context")


def figure_spacer_position(per_structure):
    """Figure 5: Where along the spacer each kind of context falls.

    Analyses: Calculates the share of retained structures assigning
              each of the 20 spacer positions to each bpRNA element,
              pooled across all candidates. The PAM-proximal window
              is highlighted.
    Shows   : How structural context varies along the spacer, including
              the distribution of paired and unpaired positions from
              the PAM-distal to PAM-proximal end.
    """

    labels = [name for name, _, _ in CONTEXT_GROUPS]
    colours = [colour for _, _, colour in CONTEXT_GROUPS]

    # Map each bpRNA annotation letter to its corresponding structural category
    group_of = {}
    for name, columns, _ in CONTEXT_GROUPS:
        for column in columns:
            group_of[column.replace("frac_", "")] = name

    # Count how often each spacer position is assigned to each structural category
    # (each annotation string contains one bpRNA letter per spacer nucleotide)
    counts = {name: np.zeros(SPACER_LEN) for name in labels}
    for context in per_structure.spacer_context:
        for position, letter in enumerate(context):
            counts[group_of[letter]][position] += 1

    # Convert position-wise counts to the fraction of structures in each category
    shares = {name: counts[name] / len(per_structure) for name in labels}

    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    x = np.arange(1, SPACER_LEN + 1)
    bottom = np.zeros(SPACER_LEN)

    # Highlight positions 18–20, corresponding to the PAM-proximal window
    ax.axvspan(SPACER_LEN - 2.5, SPACER_LEN + 0.6, color=BAND, zorder=0)
    ax.annotate("PAM-proximal\nwindow", (SPACER_LEN - 1, 1.02), ha="center", va="bottom", fontsize=7, color=GREY, linespacing=0.95)

    # Stack the structural categories at each position, using white edges to distinguish segments
    for name, colour in zip(labels, colours):
        ax.bar(x, shares[name], bottom=bottom, width=0.82, color=colour, label=name, edgecolor="#ffffff", linewidth=0.8, zorder=2)
        bottom = bottom + shares[name]

    ax.set_xticks(x)
    ax.set_xlim(0.4, SPACER_LEN + 0.6)

    # Extend the y-axis above the bars to accommodate the window annotation
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Spacer position (1 = PAM-distal, 20 = PAM-proximal)")
    ax.set_ylabel("Share of the retained structures")
    ax.set_title("Spacer structural context by position")
    ax.grid(axis="x", visible=False)

    # Create legend entries for the structural categories and highlighted window
    handles = [plt.Rectangle((0, 0), 1, 1, color=colour) for colour in colours]
    handles.append(plt.Rectangle((0, 0), 1, 1, color=BAND))
    ax.legend(handles, labels + ["positions 18 to 20, the PAM-proximal window"],
              loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.5)

    save(fig, "05_spacer_position")


'''------------------------------------------------------------
Summary Tables
------------------------------------------------------------'''


def write_tables(d):
    """Generate the summary tables cited in the report.

    Writes four CSVs: pooled correlations, correlations within each variant,
    guides ranked by ddG within their variant, and ensemble accessibility
    compared with the MFE structure.
    """

    TABLES.mkdir(parents=True, exist_ok=True)

    # Calculate pooled pairwise correlations across all available scoring and structural measures.
    cols = [c for c in SCORERS + STRUCTURAL if c in d.columns]
    d[cols].corr().round(3).to_csv(TABLES / "correlations_pooled.csv")

    '''
    NOTE: Why is there a second correlation table in addition to the pooled one?

    Guides targeting the same variant overlap heavily because they span the same
    genomic site. As a result, pooled correlations across all 17 guides can partly
    reflect differences between variants rather than relationships among guides
    within a variant. These pooled correlations may therefore differ from, or even
    run opposite to, the within-variant correlations. The two tables should be
    interpreted together; the pooled results alone can be misleading.
    '''

    rows = []
    for v, g in d.groupby("Variant"):

        # Skip variants with fewer than three guides, which provide too few observations for a meaningful correlation
        if len(g) < 3:
            continue

        for c in STRUCTURAL:
            # Exclude ddG itself, unavailable measures, and measures with no variation within the variant
            if c == "ddg" or c not in g.columns or g[c].std() == 0:
                continue
            rows.append({"Variant": v, "n": len(g), "measure": c,
                         "r_with_ddg": round(float(np.corrcoef(g[c], g.ddg)[0, 1]), 3)})

    # Save correlations between each structural measure and ddG, calculated separately for each variant
    pd.DataFrame(rows).to_csv(TABLES / "correlations_within_variant.csv", index=False)

    rank = d.copy()

    # Round ddG before ranking so values differing only by floating-point precision share a rank
    rank["ddg_rank"] = rank.ddg.round(2).groupby(rank.Variant).rank(method="min")
    rank["binds_wt_fully"] = rank.bound_wt >= SPACER_LEN

    # Select the guide-level scores and structural measures for the ranking table
    keep = ["Variant", "Guide", "ddg", "ddg_rank", "dG_open", "bound_wt", "bound_var",
            "binds_wt_fully", "spacer_unpaired", "CFD_WT", "MIT_WT"]

    (rank[[c for c in keep if c in rank.columns]]
        .sort_values(["Variant", "ddg_rank"])
        .to_csv(TABLES / "guide_ranking.csv", index=False))

    # Record how ensemble accessibility compares with the accessibility of the MFE structure
    # (accessibility range and whether any ensemble structure leaves the spacer more accessible than the MFE structure; 
    ens = ["Variant", "Guide", "acc_mfe_structure", "acc_spread", "acc_better_than_mfe"]
    ens = [c for c in ens if c in d.columns]
    spread = d[ens].copy()
    # A positive value indicates that at least part of the low-energy ensemble leaves the spacer more accessible than the MFE structure
    spread["ensemble_beats_mfe"] = d.acc_better_than_mfe > 0
    spread.sort_values("acc_better_than_mfe", ascending=False).to_csv(TABLES / "ensemble_vs_mfe.csv", index=False)

    # Count guides for which the ensemble includes a structure more accessible than the MFE structure
    beats = int((d.acc_better_than_mfe > 0).sum())

    # Report the number of tables written and how often the ensemble exceeds the MFE accessibility
    print(f"[tbl] 4 tables to {TABLES.name}/ "
          f"(ensemble beats the MFE in {beats} of {len(d)} guides)")


'''------------------------------------------------------------
Structural Context from bpRNA
------------------------------------------------------------'''
# Written by src.annotate, so this step is skipped when bpRNA has not run
PER_STRUCTURE = TABLES / "bprna_per_structure.csv"
PER_GUIDE = TABLES / "bprna_per_guide.csv"


def bprna_context():
    """Summarise spacer context across bpRNA-annotated structures.

    Combines the per-structure and per-guide annotations to describe
    how often a guide's PAM-proximal end is free of a stem, how many
    distinct spacer contexts it adopts, and how often those contexts
    match its MFE structure. Also summarises the distribution of
    structural elements across the spacer and along its positions.
    These summaries describe the structural context of the spacer;
    they do not assess allele preference.
    """

    # bpRNA annotations are optional; report the missing files and exit if unavailable
    if not (PER_STRUCTURE.exists() and PER_GUIDE.exists()):
        print(f"[ctx] {PER_STRUCTURE.name} not present; run python -m src.annotate")
        return 0

    per_structure = pd.read_csv(PER_STRUCTURE)
    per_guide = pd.read_csv(PER_GUIDE)
    key = ["Variant", "Guide"]

    # Retrieve each guide's MFE context (rank 0) for comparison with its other structures
    mfe = (per_structure[per_structure["rank"] == 0][key + ["spacer_context"]]
           .rename(columns={"spacer_context": "mfe_context"}))
    joined = per_structure.merge(mfe, on=key, how="left")
    joined["matches_mfe"] = joined.spacer_context == joined.mfe_context

    # Summarise the number of structures and distinct contexts per guide,
    # along with the fraction of structures matching that guide's MFE context
    counted = (joined.groupby(key)
               .agg(n_structures=("rank", "size"),
                    n_contexts=("spacer_context", "nunique"),
                    frac_matching_mfe=("matches_mfe", "mean"))
               .round(3).reset_index())

    # Combine the per-guide PAM-proximal measure with the ensemble summaries
    context = (per_guide[key + ["pam_end_stem_free"]]
               .merge(counted, on=key)
               .sort_values(key))
    context.to_csv(TABLES / "bprna_context_per_guide.csv", index=False)

    # Quantify the distribution of PAM-proximal stem-free fractions across guides
    # The widest adjacent gap helps assess whether the values form distinct groups
    pam = context.pam_end_stem_free.sort_values().to_numpy()
    widest = int((pam[1:] - pam[:-1]).argmax())

    # Collect guide-level and ensemble-wide statistics for the summary table
    rows = [("guides", len(context)),
            ("PAM-proximal end never free", int((pam == 0).sum())),
            ("PAM-proximal end free in 30% of structures or fewer", int((pam <= 0.30).sum())),
            ("PAM-proximal end free in 80% of structures or more", int((pam >= 0.80).sum())),
            ("widest gap, lower edge", pam[widest]),
            ("widest gap, upper edge", pam[widest + 1]),
            ("distinct spacer contexts per guide, fewest", int(context.n_contexts.min())),
            ("distinct spacer contexts per guide, most", int(context.n_contexts.max())),
            ("structures sharing their own MFE context", round(float(joined.matches_mfe.mean()), 3))]

    # Sum bpRNA element fractions into the broader structural categories
    grouped = pd.DataFrame({name: per_guide[cols].sum(axis=1)
                            for name, cols, _ in CONTEXT_GROUPS})
    biggest = grouped.idxmax(axis=1)

    rows += [("spacer in a stem, median fraction", round(float(grouped["stem"].median()), 3)),
             ("spacer in an end region, median fraction", round(float(grouped["end region"].median()), 3)),
             ("spacer in an internal loop, median fraction", round(float(grouped["internal loop"].median()), 3)),
             ("guides whose largest element is the stem", int((biggest == "stem").sum())),
             ("guides with no hairpin anywhere in the spacer", int((grouped["hairpin loop"] == 0).sum())),
             ("largest hairpin fraction in the set", round(float(grouped["hairpin loop"].max()), 3))]

    # Calculate the fraction of structures assigning each spacer position
    # to a stem, plus the end-region and internal-loop fractions at the termini
    contexts = per_structure.spacer_context
    by_position = np.array([sum(1 for c in contexts if c[i] == "S") / len(contexts)
                            for i in range(SPACER_LEN)])
    end_at_1 = sum(1 for c in contexts if c[0] == "E") / len(contexts)
    internal_at_20 = sum(1 for c in contexts if c[-1] == "I") / len(contexts)

    # Add position-specific statistics used in the spacer-position figure
    rows += [("positions 1 to 10 in a stem, mean share", round(float(by_position[:10].mean()), 3)),
             ("positions 11 to 20 in a stem, mean share", round(float(by_position[10:].mean()), 3)),
             ("position 18 in a stem, share", round(float(by_position[17]), 3)),
             ("position 19 in a stem, share", round(float(by_position[18]), 3)),
             ("position 20 in a stem, share", round(float(by_position[19]), 3)),
             ("position 1 in an end region, share", round(end_at_1, 3)),
             ("position 20 in an internal loop, share", round(internal_at_20, 3))]

    # Save the combined statistics in a separate summary table
    pd.DataFrame(rows, columns=["statistic", "value"]).to_csv(
        TABLES / "bprna_context_summary.csv", index=False)

    # Report the number of guides, context diversity, and agreement with MFE contexts
    print(f"[ctx] 2 tables to {TABLES.name}/ "
          f"({context.n_contexts.min()} to {context.n_contexts.max()} contexts per guide, "
          f"{joined.matches_mfe.mean():.1%} match their MFE)")

    # Generate figures showing overall spacer composition and position-specific context
    figure_spacer_context(per_guide)
    figure_spacer_position(per_structure)

    return len(context)


'''------------------------------------------------------------
Entry Point
------------------------------------------------------------'''


def main():
    """Run the analysis and generate figures and summary tables."""

    # Load the generated guide table
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)
    print(f"[analysis] {len(d)} guides, {d.Variant.nunique()} variants from {path.name}")

    # Apply consistent formatting across all figures
    style()

    # Generate figures and summary tables from the guide-level data
    figure_decision_test(d)
    figure_two_axes(d)
    figure_correlations(d)
    write_tables(d)

    # Generate summary tables from the separately annotated bpRNA structures
    bprna_context()


if __name__ == "__main__":
    main()
