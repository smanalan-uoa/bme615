"""============================================================
Elevation scores
------------------------------------------------------------
What  : Joins the scores produced by the Elevation container onto
        the guide table. Runs the container first if its output
        is missing, since that step is slow and Docker-dependent.
Input : archive/results/elevation_scores.csv
Output: elevation, mit_elev, and cctop_elev columns
Run   : python -m archive.elevation
Needs : Docker running; see docs/Elevation_Setup_Guide.docx
Note  : Not part of the pipeline. Elevation was evaluated and then
        excluded, so nothing in src/ imports this module and its
        columns are never joined into data/derived/guides_full.csv.
============================================================"""
'''NOTE: Elevation is a Python package, but it targets Python 2.7 
and older2016 library versions that cannot coexist with this project's 
Python 3 environment. Rather than importing it, Python writes 
the guide table to disk and launches a Docker container holding that 
older environment, which runs the scoring and writes a CSV back. 
This module starts that container and joins its output onto the table; 
it never imports Elevation itself.'''

import pathlib
import subprocess

import pandas as pd

from src.config import ROOT

# Where the container writes its results, and what runs it. The scores stay
# beside this module rather than in data/derived, which holds pipeline output
SCORES = pathlib.Path(__file__).resolve().parent / "results" / "elevation_scores.csv"
RUN_SCRIPT = ROOT / "docker" / "run_elevation.sh"

# The three columns Elevation adds
SCORE_COLUMNS = ["elevation", "mit_elev", "cctop_elev"]

# The columns that identify a row. Guide alone is not enough, since one
# guide can appear against several targets, which would multiply rows
KEY_COLUMNS = ["Guide", "WT_Target", "WT_PAM"]

'''------------------------------------------------------------
Run the Elevation container
(slow, so only called when its output is missing)
------------------------------------------------------------'''
def run_container() -> bool:

    print("[elev] running the Elevation container (a few minutes)...")

    # Not check=True: a container failure must not discard the ViennaRNA
    # and DinoKnot work already done in steps 2 and 3
    run = subprocess.run(["bash", str(RUN_SCRIPT)])

    if run.returncode != 0:
        print(f"[elev] container failed, exit {run.returncode}")
        return False
    return True

'''------------------------------------------------------------
Join Elevation's scores onto the guide table
------------------------------------------------------------'''
def add_elevation(guides: pd.DataFrame, auto_run: bool = True) -> pd.DataFrame:

    # The container writes a copy of its input CSV plus three columns
    if not SCORES.exists():
        # auto_run = False skips the slow step while iterating on the rest
        if not auto_run:
            print(f"[elev] {SCORES.name} not found. Run bash docker/run_elevation.sh")
            return guides
        # Carry on without the Elevation columns if the container fails;
        # check_scoring reports them as skipped rather than crashing
        if not run_container() or not SCORES.exists():
            print("[elev] no scores produced, continuing without them")
            return guides

    scored = pd.read_csv(SCORES)

    # Take only the key and the new columns, so the columns both tables
    # share are not duplicated by the merge
    scores = scored[KEY_COLUMNS + SCORE_COLUMNS]

    print(f"[elev] joining {len(scores)} scored rows")
    return guides.merge(scores, on=KEY_COLUMNS, how="left")
