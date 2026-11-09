# BME 615 — Mismatch Scoring and RNA Structure for Allele-Specific CRISPR Guide Design

S. Manalang, Q. Alsharif

## Conventions
- Mismatch position: 1 = PAM-distal, 20 = PAM-proximal
- Delta score: always Var − WT
- Genome build: GRCh37 / hg19
- Guides stored as protospacer-matching sequence, DNA alphabet

## Files
- `data/raw/`     : inputs (gitignored, not ours to redistribute)
- `data/derived/` : intermediates, regenerable (gitignored)
- `results/`      : final tables and figures cited in the report (committed)
- `src/`          : Python — ViennaRNA structure features, merging  (SM)
- `R/`            : R — MIT / CFD / CCTop scoring, guide generation (QA)
- `tests/`        : pytest

## Setup
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt

## Run
python -m src.structure         # smoke test
python -m src.merge             # join structure features onto guide table