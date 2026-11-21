"""============================================================
Analysis: figures and summary tables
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

# Directories for storing figures and analysis tables
FIGURES = DERIVED / "figures"
TABLES = DERIVED / "analysis"

# Scorers for evaluating guide performance
SCORERS = ["MIT_WT", "CFD_WT", "CCTop_WT", "elevation"]

# Structural measures for guides
# mfe_sgrna is left out on purpose: it correlates with dG_open at -0.98, so
# including both reports one signal twice. It stays in the guide table as 
# the energy of the structure we export for drawing. acc_spread is left out too:
# it measures how wide a guide's ensemble is, which is a property of the molecule 
# rather than a predictor of discrimination, and it is reported per guide in 
# ensemble_vs_mfe.csv where that is what it is for
STRUCTURAL = ["dG_open", "spacer_unpaired", "paired_to_scaffold", "paired_to_spacer",
              "bound_wt", "bound_var", "ddg"]

'''------------------------------------------------------------
Figure setup
------------------------------------------------------------'''
'''Apply the house style to all figures'''
def style():

    # Update matplotlib's rcParams to apply the house style to all figures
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

'''Save one figure'''
def save(fig, name):

    # Ensure the figures directory exists before saving
    FIGURES.mkdir(parents=True, exist_ok=True)

    # Save the figure as a PNG file in the figures directory
    fig.savefig(FIGURES / f"{name}.png")
    plt.close(fig)

    print(f"[fig] {name}.png")

'''------------------------------------------------------------
Figure 1: Does structure separate guides the scorers cannot
------------------------------------------------------------
Analyses: ddG against CFD, with guides sharing a CFD score
          flagged and joined, so ties sit on one vertical line.
Shows   : The guides the mismatch scorers rate identically can
          still differ structurally, labelled with the gap in
          kcal/mol. This is the argument for adding ddG at all.
------------------------------------------------------------'''
def figure_decision_test(d):

    # Create a new figure and axis for the decision test plot
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    # Guides whose CFD score is shared with at least one other guide
    shared = d.CFD_WT.round(6).duplicated(keep=False)

    # Plot the guides with unique CFD scores
    ax.scatter(d.loc[~shared, "CFD_WT"], d.loc[~shared, "ddg"], s=34, color=INK, linewidth=0, alpha=0.85, label="unique CFD score")
    # Plot the guides with shared CFD scores
    ax.scatter(d.loc[shared, "CFD_WT"], d.loc[shared, "ddg"], s=54, color=FLAG, linewidth=0, label="same CFD score as another guide")

    # Loop over each group of guides with the same CFD score and connect them with a line
    for _, pair in d[shared].groupby(d.CFD_WT.round(6)):
        ax.plot(pair.CFD_WT, pair.ddg, color=FLAG, linewidth=1.2, alpha=0.5, zorder=0)
        gap = pair.ddg.max() - pair.ddg.min()
        ax.annotate(f"{gap:.1f} kcal/mol apart",
                    (pair.CFD_WT.iloc[0], pair.ddg.mean()),
                    xytext=(7, 0), textcoords="offset points",
                    fontsize=7.5, color=FLAG, va="center")

    # Set axis labels, title, and legend for the decision test plot
    ax.set_xlabel("CFD score against the WT allele")
    ax.set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")
    ax.set_title("Guides the scorers cannot separate still differ structurally")
    ax.legend(loc="lower right", fontsize=8)

    # Save the decision test figure
    save(fig, "01_decision_test")

'''------------------------------------------------------------
Figure 2: Opening cost against discrimination, by variant
------------------------------------------------------------
Analyses: dG_open against ddG, one panel per variant, with
          guides whose WT target still fully pairs flagged.
Shows   : Whether harder-to-open guides discriminate better.
          Faceted because variant identity is a confound, not a
          nuisance to average over.
------------------------------------------------------------'''
def figure_two_axes(d):

    # Get the list of unique variants in the dataset
    variants = sorted(d.Variant.unique())

    # Create a figure with one subplot per variant
    fig, axes = plt.subplots(1, len(variants), figsize=(2.6 * len(variants), 3.0), sharex=True, sharey=True)
    axes = np.atleast_1d(axes)

    # Loop over each variant and plot its data on the corresponding axis
    for ax, v in zip(axes, variants):

        # Subset the data for the current variant
        g = d[d.Variant == v]
        
        # Identify guides where the WT target is fully bound across all spacer bases
        # A WT target still pairing across every spacer base goes with much weaker discrimination (a one-way rule, not a trend)
        wt_fully_bound = g.bound_wt >= SPACER_LEN

        # Plot the guides that do not fully bind the WT target
        ax.scatter(g.loc[~wt_fully_bound, "dG_open"], g.loc[~wt_fully_bound, "ddg"], s=38, color=INK, linewidth=0, alpha=0.85)
        # Plot the guides that fully bind the WT target with a different style
        ax.scatter(g.loc[wt_fully_bound, "dG_open"], g.loc[wt_fully_bound, "ddg"], s=52, color=FLAG, linewidth=0)

        # Set the title and x-axis label for the current subplot
        ax.set_title(f"{v}  (n={len(g)})", fontsize=9)
        ax.set_xlabel("cost to open (kcal/mol)")

    # Set the y-axis label for the first subplot only, as it applies to all
    axes[0].set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")

    # One legend for the whole row, below the panels so it covers no data
    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=6, color=INK, label="discriminates"),
               plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=FLAG, label=f"all {SPACER_LEN} bases still bind the wild type")]

    # Add a legend for the whole figure, below the panels
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.09))

    # Set the overall figure title and adjust layout
    fig.suptitle("Opening cost against allele discrimination, by variant", fontsize=10, y=1.04)
    fig.tight_layout()

    # Save the figure to the specified file
    save(fig, "02_two_axes_by_variant")

'''------------------------------------------------------------
Figure 3: What carries information the scorers do not
------------------------------------------------------------
Analyses: Pooled Pearson r among the four mismatch scorers and
          the nine structural measures, as a matrix.
Shows   : Which structural measures are independent of the scorers, 
          and which duplicate each other. Diverging colours,
          because the sign carries meaning.
------------------------------------------------------------'''
def figure_correlations(d):

    # Select columns corresponding to the scorers and structural measures present in the data
    cols = [c for c in SCORERS + STRUCTURAL if c in d.columns]
    corr = d[cols].corr()

    # Create a diverging colormap for the correlation matrix
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "signed", [INK, "#f2f1ee", FLAG])

    # Create the figure and axis for the correlation matrix
    fig, ax = plt.subplots(figsize=(0.46 * len(cols) + 2.4, 0.46 * len(cols) + 1.8))
    im = ax.imshow(corr, cmap=cmap, vmin=-1, vmax=1)

    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels(cols, fontsize=7)
    ax.grid(visible=False)

    # Loop over every cell in the correlation matrix and add the numeric value
    for i in range(len(cols)):
        for j in range(len(cols)):
            v = corr.iloc[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="#0b0b0b" if abs(v) < 0.6 else "#ffffff")

    # Separate the scorers from the structural measures
    split = len([c for c in SCORERS if c in d.columns]) - 0.5
    ax.axhline(split, color="#0b0b0b", linewidth=1.1)
    ax.axvline(split, color="#0b0b0b", linewidth=1.1)

    # Add a colorbar to indicate the scale of Pearson r values
    fig.colorbar(im, ax=ax, shrink=0.7, label="Pearson r")
    ax.set_title("Scorers (upper left) against structural measures (lower right)", fontsize=9)

    # Save the figure to the designated location
    save(fig, "03_correlation_matrix")

'''------------------------------------------------------------
Summary tables: the numbers the report cites
------------------------------------------------------------
Writes four CSVs: pooled correlations, correlations within each variant, 
guides ranked by ddG inside their variant, and the ensemble compared 
with the MFE structure.
------------------------------------------------------------'''
def write_tables(d):

    # Ensure the directory for summary tables exists before writing any files
    TABLES.mkdir(parents=True, exist_ok=True)

    # Everything against everything, pooled
    cols = [c for c in SCORERS + STRUCTURAL if c in d.columns]
    d[cols].corr().round(3).to_csv(TABLES / "correlations_pooled.csv")

    '''
    NOTE: Why is there a second correlation table in addition to the pooled one?

    Guides for one variant all span the same site, so they overlap heavily and
    resemble each other. A correlation over all 17 guides therefore partly reflects 
    which variant a guide belongs to rather than the guide itself, and it can run 
    the opposite way from the correlation inside a variant. Read the two tables together; 
    the pooled one on its own can mislead.
    '''

    rows = []
    # Loop over each variant to calculate correlations within the variant
    for v, g in d.groupby("Variant"):

        # Skip variants with fewer than 3 guides, as correlation is not meaningful
        if len(g) < 3:
            continue
        
        # Loop over each structural measure to calculate its correlation with ddG within the variant
        for c in STRUCTURAL:
            # Skip if the measure is ddG itself, not present in the data, or has zero variance within the variant
            if c == "ddg" or c not in g.columns or g[c].std() == 0:
                continue
            # Calculate and store the correlation with ddG for this measure within the variant
            rows.append({"Variant": v, "n": len(g), "measure": c,
                         "r_with_ddg": round(float(np.corrcoef(g[c], g.ddg)[0, 1]), 3)})

    # Convert the list of correlation rows into a DataFrame and save it to a CSV file
    pd.DataFrame(rows).to_csv(TABLES / "correlations_within_variant.csv", index=False)

    rank = d.copy()
    # Rank guides within each variant based on their ddG values
    rank["ddg_rank"] = rank.groupby("Variant").ddg.rank(method="min")
    # Determine whether each guide binds the wild-type fully based on the spacer length
    rank["binds_wt_fully"] = rank.bound_wt >= SPACER_LEN
    
    # Keep only the relevant columns for the guide ranking table
    keep = ["Variant", "Guide", "ddg", "ddg_rank", "dG_open", "bound_wt", "bound_var",
            "binds_wt_fully", "spacer_unpaired", "CFD_WT", "MIT_WT", "elevation"]

    # Save the guide ranking table to a CSV file, sorted by variant and ddG rank
    (rank[[c for c in keep if c in rank.columns]]
        .sort_values(["Variant", "ddg_rank"])
        .to_csv(TABLES / "guide_ranking.csv", index=False))

    # What relying on the MFE structure alone would have cost, per guide. Recorded rather 
    # than plotted: the CSV stores the width of each guide's accessibility range but not 
    # its ends, so the informative picture is not available without re-folding, and 
    # re-folding here would duplicate the pipeline's own calculation
    ens = ["Variant", "Guide", "acc_mfe_structure", "acc_spread", "acc_better_than_mfe"]
    ens = [c for c in ens if c in d.columns]
    spread = d[ens].copy()
    # Above zero means part of the low-energy ensemble leaves the spacer freer than 
    # the single most stable structure does
    spread["ensemble_beats_mfe"] = d.acc_better_than_mfe > 0
    spread.sort_values("acc_better_than_mfe", ascending=False).to_csv(TABLES / "ensemble_vs_mfe.csv", index=False)

    # Count how many guides have an ensemble that beats the MFE structure
    beats = int((d.acc_better_than_mfe > 0).sum())

    print(f"[tbl] 4 tables to {TABLES.name}/ "
          f"(ensemble beats the MFE in {beats} of {len(d)} guides)")

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():

    # Read the full guide CSV file
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)
    print(f"[analysis] {len(d)} guides, {d.Variant.nunique()} variants from {path.name}")

    # Apply the analysis functions to the guide DataFrame
    style()
    figure_decision_test(d)
    figure_two_axes(d)
    figure_correlations(d)
    write_tables(d)

# Run the analysis if this script is executed directly  
if __name__ == "__main__":
    main()
