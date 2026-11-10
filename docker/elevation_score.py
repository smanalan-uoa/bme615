# ============================================================
# Elevation scoring
# ------------------------------------------------------------
# What  : Scores guide/target pairs with Elevation (Listgarten
#         2018). Runs INSIDE the Python 2.7 container, not in
#         the project venv, so the syntax below is Python 2.
# Input : a CSV with Guide, Alt_PAM, Ref_Target, Ref_PAM
# Output: the same CSV plus elevation, cctop_elev, and mit_elev
# Run   : via docker/run_elevation.sh, not directly
# ------------------------------------------------------------
# SM
# ============================================================
# type: ignore
import sys
import pandas as pd
from elevation.cmds.predict import Predict

# Parse input and output CSV file paths from command-line arguments
in_csv = sys.argv[1]
out_csv = sys.argv[2]

# Load the input CSV into a pandas DataFrame
guides = pd.read_csv(in_csv)
print "[elev] loaded %d rows from %s" % (len(guides), in_csv)

# Elevation wants 23-mers: 20-nt protospacer + 3-nt PAM

# Guide: the spacer plus any 3 nt. A guide has no PAM, and the scorer
# discards positions 21-23 of this argument, so Alt_PAM is just padding
guide_23 = (guides["Guide"] + guides["Alt_PAM"]).tolist()

# Target: the reference allele plus its real PAM. This one IS used;
# Elevation annotates a non-NGG PAM rather than refusing to score
target_23 = (guides["Ref_Target"] + guides["Ref_PAM"]).tolist()

# Initialize the Elevation predictor and execute the prediction
predictor = Predict()
preds = predictor.execute(guide_23, target_23)

# Elevation score from the linear-raw-stacker model
guides["elevation"] = preds["linear-raw-stacker"]
# MIT score from Elevation's HsuZhang implementation
guides["mit_elev"] = preds["HsuZhang"]
# CCTOP score from Elevation's CCTop implementation
guides["cctop_elev"] = preds["CCTOP"]

# Write the scored guides to the output CSV
guides.to_csv(out_csv, index=False)
print "[elev] wrote %s" % out_csv
