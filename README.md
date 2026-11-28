# BME615 - Mismatch Scoring and RNA Structure for Allele-Specific CRISPR Guide Design

S. Manalang, Q. Alsharif

## Conventions
- Mismatch position: 1 = PAM-distal, 20 = PAM-proximal
- Delta score: always Var - WT
- Genome build: GRCh37 / hg19
- Guides stored as protospacer-matching sequence, DNA alphabet
- DinoKnot inputs: full 96-nt sgRNA vs. bare 20-nt protospacer

## Files
- `data/raw/`     : external inputs, tracked (see below)
- `data/derived/` : everything the scripts generate, tracked so the tables
                    and figures cited in the report travel with the repo
- `src/`          : Python: ViennaRNA, DinoKnot, pipeline (SM)
- `R/`            : R: MIT / CFD / CCTop scoring, guide generation (QA)
- `docs/`         : setup guides
- `tests/`        : pytest, pipeline only
- `archive/`      : methods run and then left out, with their own results
                    and tests; nothing in `src/` or `R/` imports it
- `docker/`       : build context for the Elevation container (`archive/`)

Both R scripts and the Python pipeline use paths relative to the repository root, 
so run everything from there.

### Inputs in `data/raw/`
- `original_crispor_guide_mapping.csv`: CRISPOR off-target benchmark,
  the experimental data behind `R/01`
- `cfd_weights.csv`: Doench 2016 per-mismatch weights, a fixed parameter of
  the CFD method, used by the test suite

## Setup

```bash
python -m venv .venv
source .venv/Scripts/activate    # Windows (Git Bash)
source .venv/bin/activate        # Linux / macOS
pip install -r requirements.txt
```

### R (for the scripts in `R/`)

Install R, then add it to PATH. The Windows installer does not do this:

```bash
export PATH="/c/Program Files/R/R-4.6.2/bin/x64:$PATH"   # adjust the version
```

Then the one dependency, which takes a while:

```r
install.packages("BiocManager")
BiocManager::install("crisprScore")
```

DinoKnot and bpRNA are both optional. The pipeline skips either one that is
not available and still writes the rest, which is convenient while iterating
and a trap otherwise: a missing tool shows up as absent columns rather than an
error.

### DinoKnot (Linux or WSL)

Build from source, then tell the code where it is:

```bash
git clone https://github.com/HosnaJabbari/DinoKnot.git
cd DinoKnot && cmake -H. -Bbuild -DCMAKE_POLICY_VERSION_MINIMUM=3.5 && cmake --build build
export DINOKNOT_DIR=$PWD
```

### bpRNA (Linux or WSL)

A Perl script, so its dependencies are Perl modules rather than Python ones.
They are packaged by Debian and Ubuntu, so apt is enough:

```bash
sudo apt install -y libgraph-perl libset-object-perl
git clone https://github.com/hendrixlab/bpRNA.git ~/bpRNA
```

`src/annotate.py` looks in `~/bpRNA` by default; override with `BPRNA_DIR`.

### What is pinned, and what is not

Only the Python half is reproducible from this repository. `requirements.txt`
pins every Python package to an exact version, ViennaRNA included, because
ViennaRNA ships as a PyPI wheel with Python bindings and installs into `.venv`
like any other dependency.

DinoKnot and bpRNA have no Python interface. They are a C++ binary and a Perl
script, each called through `subprocess` and located by `DINOKNOT_DIR` and
`BPRNA_DIR`. Nothing here pins
their versions, so a result that depends on them depends on whatever is
installed on the machine that produced it.

### Checking the tools are present

Nothing in the pipeline reports a missing external tool up front, so check
before a full run:

```powershell
.\.venv\Scripts\python.exe -c "import RNA; print('ViennaRNA', RNA.__version__)"
wsl bash -lc "test -x ~/DinoKnot/build/DinoKnot && echo 'DinoKnot OK' || echo 'DinoKnot MISSING'"
wsl bash -lc "test -f ~/bpRNA/bpRNA.pl && echo 'bpRNA OK' || echo 'bpRNA MISSING'"
```

## Run

In order, from the repository root:

```bash
Rscript R/02_generate_guides.R      # -> data/derived/guide_comparison.csv
Rscript R/01_benchmark_offtargets.R # -> AUC and stratified comparisons
python -m src.main                  # -> data/derived/guides_full.csv
python -m src.annotate              # -> bpRNA annotation of the ensemble
python -m src.analysis              # -> figures and summary tables
python -m pytest                    # pipeline test suite
```

`pytest.ini` sets `testpaths = tests`, so the default run covers the pipeline
only. The archived methods have their own tests, run with `python -m pytest
archive`. See `archive/README.md`.

`src/main.py` loads the guide table, adds ViennaRNA structure and DinoKnot
allele discrimination, then cross-checks the R scoring. It
also writes the dot-bracket files as its last step, so `src/export.py` does not
need running separately after a full pipeline run.

The cross-check runs CFD against CRISPOR's own published scores over the whole
off-target benchmark, 24,522 sites rather than 17. A disagreement beyond 1e-6
exits non-zero, after the output is written, so a failure reports without
discarding the run. All three scorers are checked a second way, in
`tests/test_scoring_reference.py`, which reimplements MIT, CFD, and CCTop in
Python from the constants in their source papers and compares them against the
R output. That is the only independent check MIT and CCTop have.

## Output

`data/derived/guides_full.csv` is the table the analysis runs on: one row per
candidate guide, with every method's score on it.

Columns 1-26 come from `R/02_generate_guides.R`, the guide, both targets, 
the mismatch annotation, and MIT, CFD, and CCTop against each allele.

### Added by ViennaRNA (`src/structure.py`)

Allele-independent: the sgRNA is the same molecule whichever allele it is
aimed at, so these are one value per guide.

| column | meaning |
| --- | --- |
| `mfe_sgrna` | energy of the single lowest-energy structure |
| `sgrna_structure` | that structure in dot-bracket, for VARNA and bpRNA |
| `spacer_unpaired` | how often a spacer base is unpaired, averaged over the ensemble |
| `dG_open` | kcal/mol needed to free the spacer (*the primary structural measure) |
| `paired_to_scaffold` | how much of the spacer the scaffold holds |
| `paired_to_spacer` | how much the spacer holds itself |
| `acc_mfe_structure` | accessibility in that one structure |
| `acc_min`, `acc_max` | the least and most accessible of the 20 lowest-energy structures |
| `acc_spread` | how far accessibility varies across the 20 lowest-energy structures |
| `acc_better_than_mfe` | share of those 20 leaving the spacer freer than the MFE one |

The MFE structure is never the most accessible one in this dataset, so
`mfe_sgrna` and `sgrna_structure` are for drawing the molecule rather than
for ranking guides. `dG_open` is preferred over `spacer_unpaired` because 
it accounts for how strongly the spacer is held, not just how often.

### Added by DinoKnot (`src/dinoknot.py`)

Allele-dependent: two folds per guide, one against each allele.

| column | meaning |
| --- | --- |
| `dg_wt` | guide bound to the wild-type target |
| `dg_var` | guide bound to the variant target |
| `ddg` | `dg_var - dg_wt`; negative means the guide prefers the variant |
| `bound_wt`, `bound_var` | spacer bases paired to the target, out of 20 |
| `scaffolded_wt`, `scaffolded_var` | spacer bases the scaffold held instead |
| `self_wt`, `self_var` | spacer bases paired inside the spacer |
| `free_wt`, `free_var` | spacer bases left with no partner |
| `structure_wt`, `structure_var` | the two complexes in dot-bracket, for drawing |
| `n_subopt_wt`, `n_subopt_var` | how many structures the search returned |
| `subopt_range_wt`, `subopt_range_var` | energy spread of that returned set |

The four counts sum to 20 for each allele. `bound_var` below 20 means the
spacer failed to pair fully even against a perfectly matched target, which is
a structural failure the mismatch scorers cannot see.

Targets are reverse-complemented before folding, since the table stores them
on the protospacer strand but the guide pairs with the other strand.

### Written by `src/export.py`

Run as the last step of `src/main.py`, not separately.

```
data/derived/structures/
  sgrna/                       17 folded sgRNAs, one .dbn each
  complex/                     34 DinoKnot complexes, one .dbn per guide per allele
  subopt/<variant>_<guide>/    r00.dbn to r19.dbn, the 20 structures behind acc_*
  <variant>_<guide>_all.dbn    the same 20 records in one file
```

Nothing refolds here. The suboptimal files are the exact structures
`subopt_spread()` already measured, which is what lets the bpRNA stage
describe the same ensemble the `acc_*` columns summarise.

### Written by `src/annotate.py` (bpRNA)

Runs bpRNA over the 340 suboptimal structures above, so every number here is
a pattern across a guide's 20 structures rather than a property of one fold.

| file | contents |
| --- | --- |
| `analysis/bprna_per_structure.csv` | 340 rows, one per structure |
| `analysis/bprna_per_guide.csv` | 17 rows, the per-structure values averaged |

| column | meaning |
| --- | --- |
| `spacer_context` | bpRNA's 20-letter annotation of the spacer |
| `pam_proximal` | the same for spacer positions 18 to 20 |
| `frac_S` | share of the spacer in a stem, the only paired class |
| `frac_E`, `frac_H`, `frac_I`, `frac_B`, `frac_M`, `frac_X` | the unpaired classes |
| `pam_end_stem_free` | share of the 20 structures leaving positions 18 to 20 out of a stem |

The `frac_*` columns are named after whatever letters bpRNA emits, not after
names chosen here, so check them against bpRNA's own documentation before
quoting them. `S` and `E` carry nearly all the weight in this dataset; `M` and
`X` never exceed 0.05.

`pam_end_stem_free` is the one with a functional reading, since Cas9 needs the
PAM-proximal end free to initiate.

### Written by `src/analysis.py`

| file | contents |
| --- | --- |
| `analysis/correlations_pooled.csv` | every measure against every other, all 17 guides |
| `analysis/correlations_within_variant.csv` | the same inside each variant, skipping variants with fewer than 3 guides |
| `analysis/guide_ranking.csv` | guides ranked by `ddg` within their variant, with `binds_wt_fully` |
| `analysis/ensemble_vs_mfe.csv` | what relying on the MFE structure alone would have cost per guide |
| `analysis/bprna_context_per_guide.csv` | distinct spacer contexts per guide, and the share matching its own MFE |
| `analysis/bprna_context_summary.csv` | the same summarised across the set, plus the spacer context and per-position shares behind figures 04 and 05 |
| `figures/01_decision_test.png` | `ddg` against CFD, guides sharing a CFD score joined and labelled |
| `figures/02_two_axes_by_variant.png` | `dG_open` against `ddg`, one panel per variant |
| `figures/03_correlation_matrix.png` | pooled Pearson r across scorers and structural measures |
| `figures/04_spacer_context.png` | what the spacer sits in, per guide: the bpRNA elements stacked, ordered by stem fraction |
| `figures/05_spacer_position.png` | the same elements by spacer position, pooled across the 340 structures, with the PAM-proximal window shaded |

The two bpRNA context files and figures 04 and 05 are written only when
`src/annotate.py` has run; the stage prints a message and skips rather than failing.

`ddg` is rounded before ranking, so guides differing only by float noise share
a rank instead of being split into separate ones.

### A note on analysis

Guides from the same variant resemble each other, so a correlation pooled
across all four variants is partly measuring variant identity rather than
anything about the guides. Analyses should be within-variant or
variant-adjusted.
