# archive

Methods that were implemented, run, and then left out of the final analysis.

Nothing here is part of the pipeline. No module in `src/` or `R/` imports
anything in this folder, nothing in the pipeline reads these results, and
`data/derived/guides_full.csv` contains no column produced here. The
dependency runs one way only: `archive/` reads from `src/` and from the
pipeline's output, never the reverse. Deleting this folder would not change
a single number in the report.

Results stay in `archive/results/`, not in `data/derived/`, so the pipeline's
output folder holds only what the pipeline produced.

## Elevation (`elevation.py`)

A trained off-target model, run over all 17 candidate guides inside a Docker
container holding the Python 2.7 environment it needs.

Excluded for comparability rather than failure. Elevation is a learned model
whose training data comes from the same literature the CRISPOR benchmark
aggregates, so scoring it against three fixed published formulas on that
benchmark would not be a like-for-like comparison.

```bash
bash docker/run_elevation.sh     # -> archive/results/elevation_scores.csv
```

The container writes a copy of the guide table plus three columns:
`elevation`, `mit_elev`, and `cctop_elev`. `add_elevation()` joins those onto
a guide table in memory. The pipeline never calls it.

Setup: `docs/Elevation_Setup_Guide.pdf`. Build context: `docker/`.

## PRISM (`prism.py`)

The pseudoknot control. ViennaRNA cannot represent pseudoknots, which are
base pairs that cross one another when a structure is drawn. PRISM can, so
each sgRNA was folded three ways on the same conditioning core: once
unrestricted to learn the core, once permitting pseudoknots, and once
pseudoknot-free. ViennaRNA was then re-folded on PRISM's own core, so the
two programs could be compared under the same constraint.

```bash
python -m archive.prism          # -> archive/results/prism_pseudoknot.csv
                                 #    archive/results/prism_vs_vienna.csv
```

Reads `data/derived/guides_full.csv`, so run `python -m src.main` first.
Needs PRISM built under WSL; set `PRISM_DIR` if it is not at `~/PRISM`.

This one justified a modelling choice rather than producing a result.
Allowing pseudoknots changed nothing for 16 of the 17 candidates, with
energy gains below thermal energy at 37 degrees Celsius, which is why the
main analysis uses a program that cannot model them. The cross-program
comparison was weaker: even on a fixed core, PRISM returned ensemble free
energies 2.03 to 4.57 kcal/mol less negative than ViennaRNA and agreed on
structure for only 10 of 17, so that gap cannot be read as an error bar on
ViennaRNA.

## Tests

Not collected by the default run. `pytest.ini` sets `testpaths = tests`, so
`python -m pytest` covers the pipeline only. Run these explicitly:

```bash
python -m pytest archive          # 29 tests
```

PRISM itself is never invoked by its tests; a fixture stands in for its
output. The Elevation tests need neither Docker nor the container.
