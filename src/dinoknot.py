"""============================================================
DinoKnot duplex interaction energy
------------------------------------------------------------
What  : Folds the gRNA against a target DNA strand, allowing
        pseudoknots, and returns the interaction free energy.
        DinoKnot is ALLELE-DEPENDENT.
Input : gRNA spacer (DNA or RNA alphabet), target DNA 20-mer
Output: dg_wt, dg_var, ddg  (kcal/mol; ddg = Var - WT)
------------------------------------------------------------
SM
============================================================"""

# Note: DinoKnot is implemented in C/C++. It is a CLI with no Python interface. 
# Python isn't calling it; it is running it as a subprocess (executable, not a library).

import os                   # read env variables
import re                   # regular expressions, to pull numbers out of text
import subprocess           # run DinoKnot as an external command-line program
from pathlib import Path
from .structure import full_sgrna

# Machine-specific (comes from environment variable DINOKNOT_DIR)
DINOKNOT_DIR = Path(os.environ.get("DINOKNOT_DIR", Path.home() / "DinoKnot"))
DINOKNOT_BIN = DINOKNOT_DIR / "build" / "DinoKnot"

# Matches an energy printed in parentheses, e.g. "(-23.59)"
ENERGY_IN_PARENS = re.compile(r"\(\s*(-?\d+\.?\d*)\s*\)")

'''------------------------------------------------------------
Why full_sgrna is needed but only the protospacer in DNA? 
Because of what each one is doing when Cas9 is working.

RNA: The scaffold is free. It's physically attached to the spacer (same molecule,
one continuous strand) and it's single-stranded. Nothing stops it folding back
and grabbing part of the spacer. That creates competition, so leaving it out 
produces a guide that looks more available than it is.

DNA: The flanking (neighbouring) DNA is busy. It's zipped to the other DNA strand.
Cas9 only unzips the 20-base protospacer; everything either side stays double-stranded. 
So the flanks can't reach out and pair with the guide (they're already occupied).
-------------------------------------------------------------'''

'''------------------------------------------------------------
Minimum interaction free energy of a gRNA-target duplex:
one guide against one target
------------------------------------------------------------'''
def duplex_energy(grna: str, target_dna: str, use_scaffold: bool=True, debug: bool=False) -> float:

    # Determine the guide RNA sequence
    if use_scaffold:
        # Build the full sgRNA sequence (spacer + scaffold)
        guide_rna = full_sgrna(grna)
    else:
        # Normalize the spacer only and convert to RNA
        guide_rna = grna.upper().replace("T", "U")

    # Normalize the bare 20-nt protospacer
    target_dna = target_dna.upper()

    # Build the command to run DinoKnot (same as in terminal)
    command = [str(DINOKNOT_BIN),   # path to compiled DinoKnot executable
               "--s1", guide_rna,   # seq1: guide RNA sequence
               "--s2", target_dna,  # seq2: target DNA sequence 
               "--t2", "1"]         # seq2 type: RNA=omitted, DNA=1, PMO=2

    # Debugger
    if debug:
        mode = "full sgRNA" if use_scaffold else "spacer only"
        print(f"[dino] mode: {mode}")
        print(f"[dino] guide: {guide_rna}  ({len(guide_rna)} nt)")
        print(f"[dino] target: {target_dna}  ({len(target_dna)} nt)")
        print(f"[dino] command: {' '.join(command)}")

    # Run DinoKnot as a subprocess
    # cwd: DinoKnot loads simfold/params/ relative to the current directory
    run = subprocess.run(command, cwd=DINOKNOT_DIR, capture_output=True, text=True)

    # Debugger
    if debug:        
        print(f"[dino] exit {run.returncode}")
        if run.returncode != 0:
            print(f"[dino] {run.stderr.splitlines()[0]}")

    # Error handling
    if run.returncode != 0:
        raise RuntimeError(f"DinoKnot exited {run.returncode}:\n{run.stderr}")

    # Everything DinoKnot prints to stdout, as one string
    output = run.stdout

    # Extract all energy values from the output
    energy_strings = ENERGY_IN_PARENS.findall(output)
    # Convert the extracted strings to numbers
    energies = [float(e) for e in energy_strings]

    # Error handling
    if not energies:
        raise RuntimeError(f"No interaction energies found in DinoKnot output:\n{output}")

    # Debugger
    if debug:
        print(f"[dino] {len(energies)} structures, best {min(energies):.2f}, worst {max(energies):.2f}")
    
    # Return the minimum energy
    return min(energies)

'''------------------------------------------------------------
Allele discrimination: gRNA binding to wild-type vs variant target:
same guide against against two targets (both alleles)
------------------------------------------------------------'''
def allele_discrimination(grna: str, wt_target: str, var_target: str, debug: bool=False) -> dict:

    # Fold the same guide against the WT target
    dg_wt = duplex_energy(grna, wt_target, debug=debug)
    # Fold the same guide against the variant target
    dg_var = duplex_energy(grna, var_target, debug=debug)
    # Difference between the two (Var-WT)
    ddg = dg_var - dg_wt

    # Return the raw energies and the difference (ddg)
    return {"dg_wt": dg_wt, "dg_var": dg_var, "ddg": ddg}
