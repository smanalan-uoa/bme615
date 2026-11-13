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
- `src/`          : Python: ViennaRNA, DinoKnot, Elevation, pipeline (SM)
- `R/`            : R: MIT / CFD / CCTop scoring, guide generation (QA)
- `docker/`       : Elevation container and its runner
- `docs/`         : setup guides
- `tests/`        : pytest

Both R scripts and the Python pipeline use paths relative to the repository root, 
so run everything from there.

### Inputs in `data/raw/`
- `original_crispor_guide_mapping.csv`: CRISPOR off-target benchmark,
  the experimental data behind `R/01`
- `cfd_weights.csv`: Doench 2016 per-mismatch weights as packaged with
  Elevation; a fixed parameter of the CFD method, used by the test suite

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

### DinoKnot (Linux or WSL)

Build from source, then tell the code where it is:

```bash
git clone https://github.com/HosnaJabbari/DinoKnot.git
cd DinoKnot && cmake -H. -Bbuild -DCMAKE_POLICY_VERSION_MINIMUM=3.5 && cmake --build build
export DINOKNOT_DIR=$PWD
```

### Elevation (Docker)

Archived in 2024 and pinned to Python 2.7, so it runs in a container.
See `docs/Elevation_Setup_Guide.pdf` for the full build, including the six patches it needs.

```bash
docker build -t elevation -f docker/Dockerfile.elevation .
```

Elevation itself is cloned outside this repo. `docker/run_elevation.sh`looks in 
`~/Elevation` by default; override with `ELEVATION_DIR`.

Both DinoKnot and Elevation are optional. The pipeline skips either one if it is 
not available and still writes the rest.

## Run

In order, from the repository root:

```bash
Rscript R/02_generate_guides.R      # -> data/derived/guide_comparison.csv
Rscript R/01_benchmark_offtargets.R # -> AUC and stratified comparisons
bash docker/run_elevation.sh        # -> data/derived/elevation_scores.csv
python -m src.main                  # -> data/derived/guides_full.csv
pytest -v                           # test suite
```

`src/main.py` loads the guide table, adds ViennaRNA structure, DinoKnot
allele discrimination, and Elevation scores, then cross-checks the R scoring 
against Elevation's independent implementations.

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

Targets are reverse-complemented before folding, since the table stores them
on the protospacer strand but the guide pairs with the other strand.

### Added by Elevation (`src/elevation.py`)

| column | meaning |
| --- | --- |
| `elevation` | the trained model's off-target score |
| `mit_elev` | MIT computed independently by Elevation, 0-1 rather than 0-100 |
| `cctop_elev` | CCTop computed independently by Elevation |

The last two are what `check_scoring` compares the R output against.

### A note on analysis

Guides from the same variant resemble each other, so a correlation pooled
across all four variants is partly measuring variant identity rather than
anything about the guides. Analyses should be within-variant or
variant-adjusted.
