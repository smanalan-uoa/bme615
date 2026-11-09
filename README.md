# BME 615 — Mismatch Scoring and RNA Structure for Allele-Specific CRISPR Guide Design

S. Manalang, Q. Alsharif

## Conventions
- Mismatch position: 1 = PAM-distal, 20 = PAM-proximal
- Delta score: always Var - WT
- Genome build: GRCh37 / hg19
- Guides stored as protospacer-matching sequence, DNA alphabet
- DinoKnot inputs: full 96-nt sgRNA vs bare 20-nt protospacer

## Files
- `data/raw/`     : inputs (gitignored, not ours to redistribute)
- `data/derived/` : intermediates, regenerable (gitignored)
- `results/`      : final tables and figures cited in the report (committed)
- `src/`          : Python: ViennaRNA, DinoKnot, merging, pipeline (SM)
- `R/`            : R: MIT / CFD / CCTop scoring, guide generation (QA)
- `tests/`        : pytest

## Setup

```bash
python -m venv .venv
.venv\Scripts\activate          # Windows
source .venv/bin/activate       # Linux / macOS
pip install -r requirements.txt
```

### DinoKnot (optional, Linux/WSL only)

Not on PyPI — build from source, then point the code at it:

```bash
git clone https://github.com/HosnaJabbari/DinoKnot.git
cd DinoKnot && cmake -H. -Bbuild && cmake --build build
export DINOKNOT_DIR=$PWD
```

Without this, `src.dinoknot` raises and its tests skip. Everything else works.

### R (QA's scripts only)

```r
install.packages("BiocManager")
BiocManager::install("crisprScore")
```

## Run

```bash
pytest -v                       # test suite
python -m src.main              # full pipeline: load → ViennaRNA → DinoKnot
```

Inputs expected in `data/raw/`:
- `guide_comparison.csv` — from `R/02_generate_guides.R`
- `original_crispor_guide_mapping.csv` — CRISPOR off-target benchmark
