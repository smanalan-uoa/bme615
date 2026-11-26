"""============================================================
Analysis: figures and summary tables
------------------------------------------------------------
What  : Reads the finished guide table and produces everything
        the report needs. Separate from main.py because the pipeline
        is slow (DinoKnot); this is fast and re-run often.
Input : data/derived/guides_full.csv  (from python -m src.main)
Output: data/derived/figures/
        data/derived/analysis/
Note  : the PRISM pseudoknot control and its cross-model comparison
        live outside the pipeline, in appendix/prism.py
Run   : python -m src.analysis
============================================================"""
import matplotlib
# Render to file, never to a window
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from .config import DERIVED, SPACER_LEN  # noqa: E402

# Colour scheme for figures
INK = "#2a78d6"     # ordinary points
FLAG = "#e34948"    # points worth attention
GREY = "#52514e"    # tick labels
RULE = "#d0d0d0"    # axes and grid

FIGURES = DERIVED / "figures"
TABLES = DERIVED / "analysis"

SCORERS = ["MIT_WT", "CFD_WT", "CCTop_WT"]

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


def style():
    """Apply the house style to all figures."""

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
    """Figure 1: Does structure separate guides the scorers cannot.

    Analyses: ddG against CFD, with guides sharing a CFD score
    flagged and joined, so ties sit on one vertical line.
    Shows   : The guides the mismatch scorers rate identically can
    still differ structurally, labelled with the gap in
    kcal/mol. This is the argument for adding ddG at all.
    """

    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    # Guides whose CFD score is shared with at least one other guide
    shared = d.CFD_WT.round(6).duplicated(keep=False)

    ax.scatter(d.loc[~shared, "CFD_WT"], d.loc[~shared, "ddg"], s=34, color=INK, linewidth=0, alpha=0.85, label="unique CFD score")
    ax.scatter(d.loc[shared, "CFD_WT"], d.loc[shared, "ddg"], s=54, color=FLAG, linewidth=0, label="same CFD score as another guide")

    for _, pair in d[shared].groupby(d.CFD_WT.round(6)):
        ax.plot(pair.CFD_WT, pair.ddg, color=FLAG, linewidth=1.2, alpha=0.5, zorder=0)
        gap = pair.ddg.max() - pair.ddg.min()
        ax.annotate(f"{gap:.1f} kcal/mol apart",
                    (pair.CFD_WT.iloc[0], pair.ddg.mean()),
                    xytext=(7, 0), textcoords="offset points",
                    fontsize=7.5, color=FLAG, va="center")

    ax.set_xlabel("CFD score against the WT allele")
    ax.set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")
    ax.set_title("Guides the scorers cannot separate still differ structurally")
    ax.legend(loc="lower right", fontsize=8)

    save(fig, "01_decision_test")


def figure_two_axes(d):
    """Figure 2: Opening cost against discrimination, by variant.

    Analyses: dG_open against ddG, one panel per variant, with
    guides whose WT target still fully pairs flagged.
    Shows   : Whether harder-to-open guides discriminate better.
    Faceted because variant identity is a confound, not a
    nuisance to average over.
    """

    variants = sorted(d.Variant.unique())

    fig, axes = plt.subplots(1, len(variants), figsize=(2.6 * len(variants), 3.0), sharex=True, sharey=True)
    axes = np.atleast_1d(axes)

    for ax, v in zip(axes, variants):

        g = d[d.Variant == v]

        # A WT target still pairing across every spacer base goes with much weaker discrimination (a one-way rule, not a trend)
        wt_fully_bound = g.bound_wt >= SPACER_LEN

        ax.scatter(g.loc[~wt_fully_bound, "dG_open"], g.loc[~wt_fully_bound, "ddg"], s=38, color=INK, linewidth=0, alpha=0.85)
        ax.scatter(g.loc[wt_fully_bound, "dG_open"], g.loc[wt_fully_bound, "ddg"], s=52, color=FLAG, linewidth=0)

        ax.set_title(f"{v}  (n={len(g)})", fontsize=9)
        ax.set_xlabel("cost to open (kcal/mol)")

    # Set the y-axis label for the first subplot only, as it applies to all
    axes[0].set_ylabel("$\\Delta\\Delta$G  (kcal/mol)")

    # One legend for the whole row, below the panels so it covers no data
    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=6, color=INK, label="discriminates"),
               plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=FLAG, label=f"all {SPACER_LEN} bases still bind the wild type")]

    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.09))

    fig.suptitle("Opening cost against allele discrimination, by variant", fontsize=10, y=1.04)
    fig.tight_layout()

    save(fig, "02_two_axes_by_variant")


def figure_correlations(d):
    """Figure 3: What carries information the scorers do not.

    Analyses: Pooled Pearson r among the four mismatch scorers and
    the nine structural measures, as a matrix.
    Shows   : Which structural measures are independent of the scorers,
    and which duplicate each other. Diverging colours,
    because the sign carries meaning.
    """

    cols = [c for c in SCORERS + STRUCTURAL if c in d.columns]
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

    for i in range(len(cols)):
        for j in range(len(cols)):
            v = corr.iloc[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="#0b0b0b" if abs(v) < 0.6 else "#ffffff")

    # Separate the scorers from the structural measures
    split = len([c for c in SCORERS if c in d.columns]) - 0.5
    ax.axhline(split, color="#0b0b0b", linewidth=1.1)
    ax.axvline(split, color="#0b0b0b", linewidth=1.1)

    fig.colorbar(im, ax=ax, shrink=0.7, label="Pearson r")
    ax.set_title("Scorers (upper left) against structural measures (lower right)", fontsize=9)

    save(fig, "03_correlation_matrix")


'''------------------------------------------------------------
Summary tables
------------------------------------------------------------'''


def write_tables(d):
    """Summary tables: the numbers the report cites.

    Writes four CSVs: pooled correlations, correlations within each variant,
    guides ranked by ddG inside their variant, and the ensemble compared
    with the MFE structure.
    """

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
    for v, g in d.groupby("Variant"):

        # Skip variants with fewer than 3 guides, as correlation is not meaningful
        if len(g) < 3:
            continue

        for c in STRUCTURAL:
            # Skip if the measure is ddG itself, not present in the data, or has zero variance within the variant
            if c == "ddg" or c not in g.columns or g[c].std() == 0:
                continue
            rows.append({"Variant": v, "n": len(g), "measure": c,
                         "r_with_ddg": round(float(np.corrcoef(g[c], g.ddg)[0, 1]), 3)})

    pd.DataFrame(rows).to_csv(TABLES / "correlations_within_variant.csv", index=False)

    rank = d.copy()

    # Round before ranking, so candidates that differ only by float noise at the
    # fifteenth decimal share a rank instead of being split into separate ones
    rank["ddg_rank"] = rank.ddg.round(2).groupby(rank.Variant).rank(method="min")
    rank["binds_wt_fully"] = rank.bound_wt >= SPACER_LEN

    keep = ["Variant", "Guide", "ddg", "ddg_rank", "dG_open", "bound_wt", "bound_var",
            "binds_wt_fully", "spacer_unpaired", "CFD_WT", "MIT_WT"]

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

    beats = int((d.acc_better_than_mfe > 0).sum())

    print(f"[tbl] 4 tables to {TABLES.name}/ "
          f"(ensemble beats the MFE in {beats} of {len(d)} guides)")


'''------------------------------------------------------------
Structural context from bpRNA
------------------------------------------------------------'''
# Written by src.annotate, so this step is skipped when bpRNA has not run
PER_STRUCTURE = TABLES / "bprna_per_structure.csv"
PER_GUIDE = TABLES / "bprna_per_guide.csv"


def bprna_context():
    """Descriptive summaries of the bpRNA annotation.

    Reduces the two tables src.annotate wrote to the figures the report
    cites: how often a guide's PAM-proximal end is free of a stem, how many
    distinct spacer contexts it adopts across its retained structures, and
    how often a structure shares the context of its own MFE structure. No
    correlations are computed here, because bpRNA is used to describe what
    the spacer sits in rather than to predict allele preference.
    """

    # bpRNA is optional, so say why nothing was written rather than failing
    if not (PER_STRUCTURE.exists() and PER_GUIDE.exists()):
        print(f"[ctx] {PER_STRUCTURE.name} not present; run python -m src.annotate")
        return 0

    per_structure = pd.read_csv(PER_STRUCTURE)
    per_guide = pd.read_csv(PER_GUIDE)
    key = ["Variant", "Guide"]

    # Rank 0 is the MFE structure, so its context is the one the others are compared with
    mfe = (per_structure[per_structure["rank"] == 0][key + ["spacer_context"]]
           .rename(columns={"spacer_context": "mfe_context"}))
    joined = per_structure.merge(mfe, on=key, how="left")
    joined["matches_mfe"] = joined.spacer_context == joined.mfe_context

    # Per guide: how varied its contexts are, and how often they match the MFE one
    counted = (joined.groupby(key)
               .agg(n_structures=("rank", "size"),
                    n_contexts=("spacer_context", "nunique"),
                    frac_matching_mfe=("matches_mfe", "mean"))
               .round(3).reset_index())

    context = (per_guide[key + ["pam_end_stem_free"]]
               .merge(counted, on=key)
               .sort_values(key))
    context.to_csv(TABLES / "bprna_context_per_guide.csv", index=False)

    # The report calls the PAM-proximal measure near-binary, so record the gap
    # that claim rests on rather than asserting it
    pam = context.pam_end_stem_free.sort_values().to_numpy()
    widest = int((pam[1:] - pam[:-1]).argmax())

    rows = [("guides", len(context)),
            ("PAM-proximal end never free", int((pam == 0).sum())),
            ("PAM-proximal end free in 30% of structures or fewer", int((pam <= 0.30).sum())),
            ("PAM-proximal end free in 80% of structures or more", int((pam >= 0.80).sum())),
            ("widest gap, lower edge", pam[widest]),
            ("widest gap, upper edge", pam[widest + 1]),
            ("distinct spacer contexts per guide, fewest", int(context.n_contexts.min())),
            ("distinct spacer contexts per guide, most", int(context.n_contexts.max())),
            ("structures sharing their own MFE context", round(float(joined.matches_mfe.mean()), 3))]
    pd.DataFrame(rows, columns=["statistic", "value"]).to_csv(
        TABLES / "bprna_context_summary.csv", index=False)

    print(f"[ctx] 2 tables to {TABLES.name}/ "
          f"({context.n_contexts.min()} to {context.n_contexts.max()} contexts per guide, "
          f"{joined.matches_mfe.mean():.1%} match their MFE)")

    return len(context)

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''


def main():
    """Entry point."""

    # Load the guide table the rest of the pipeline wrote
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)
    print(f"[analysis] {len(d)} guides, {d.Variant.nunique()} variants from {path.name}")

    # One shared look for every figure
    style()

    # Figures, then the summary tables
    figure_decision_test(d)
    figure_two_axes(d)
    figure_correlations(d)
    write_tables(d)

    # bpRNA is annotated separately, so its summaries are written last
    bprna_context()


if __name__ == "__main__":
    main()
