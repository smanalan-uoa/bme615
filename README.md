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
- `appendix/`     : PRISM pseudoknot control and its cross-model
                    comparison. Outside the pipeline on purpose; nothing
                    in `src/` imports it (SM)
- `R/`            : R: MIT / CFD / CCTop scoring, guide generation (QA)
- `docs/`         : setup guides
- `tests/`        : pytest

Both R scripts and the Python pipeline use paths relative to the repository root, 
so run everything from there.

### Inputs in `data/raw/`
- `original_crispor_guide_mapping.csv`: CRISPOR off-target benchmark,
  the experimental data behind `R/01`
- `cfd_weights.csv`: Doench 2016 per-mismatch weights, as packaged with
  Elevation; a fixed parameter of the CFD method, used by the test suite.
  Elevation itself is no longer part of this project; only this table remains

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

DinoKnot and bpRNA are optional, and PRISM is needed only for the appendix
step. The pipeline skips any that are not available and still writes the rest, which is convenient while iterating and a
trap otherwise: a missing tool shows up as absent columns rather than an error.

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

### PRISM (Linux or WSL, optional)

Used once, to test whether pseudoknots matter for these sgRNAs. Not part of
the pipeline. Builds with no extra flags:

```bash
git clone https://github.com/TheCOBRALab/PRISM.git ~/PRISM
cd ~/PRISM && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
```

### What is pinned, and what is not

Only the Python half is reproducible from this repository. `requirements.txt`
pins every Python package to an exact version, ViennaRNA included, because
ViennaRNA ships as a PyPI wheel with Python bindings and installs into `.venv`
like any other dependency.

DinoKnot, bpRNA, and PRISM have no Python interface. They are a C++ binary, a
Perl script, and a second C++ binary, each called through `subprocess` and
located by `DINOKNOT_DIR`, `BPRNA_DIR`, and `PRISM_DIR`. Nothing here pins
their versions, so a result that depends on them depends on whatever is
installed on the machine that produced it.

### Checking the tools are present

Nothing in the pipeline reports a missing external tool up front, so check
before a full run:

```powershell
.\.venv\Scripts\python.exe -c "import RNA; print('ViennaRNA', RNA.__version__)"
wsl bash -lc "test -x ~/DinoKnot/build/DinoKnot && echo 'DinoKnot OK' || echo 'DinoKnot MISSING'"
wsl bash -lc "test -f ~/bpRNA/bpRNA.pl && echo 'bpRNA OK' || echo 'bpRNA MISSING'"
wsl bash -lc "test -x ~/PRISM/build/PRISM && echo 'PRISM OK' || echo 'PRISM MISSING'"
```

## Run

In order, from the repository root:

```bash
Rscript R/02_generate_guides.R      # -> data/derived/guide_comparison.csv
Rscript R/01_benchmark_offtargets.R # -> AUC and stratified comparisons
python -m src.main                  # -> data/derived/guides_full.csv
python -m src.annotate              # -> bpRNA annotation of the ensemble
python -m src.analysis              # -> figures and summary tables
pytest -v                           # test suite
```

The PRISM pseudoknot control is reported in the appendix of the write-up
rather than the main analysis, and it sits outside the pipeline to match.
Run it on its own, after `src.main` has written the guide table:

```bash
python -m appendix.prism            # -> prism_pseudoknot.csv, prism_vs_vienna.csv
```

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
R output. That is the only check MIT and CCTop now have: Elevation, which used
to supply third-party implementations of both, has been removed.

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

### A note on analysis

Guides from the same variant resemble each other, so a correlation pooled
across all four variants is partly measuring variant identity rather than
anything about the guides. Analyses should be within-variant or
variant-adjusted.
