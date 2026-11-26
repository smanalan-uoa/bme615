"""============================================================
PRISM pseudoknot control
------------------------------------------------------------
What  : Measures what ViennaRNA's inability to represent
        pseudoknots costs. PRISM computes the conditional
        partition function for density-2 RNA pseudoknots, so
        each sgRNA is folded three ways on the same
        conditioning core: once unrestricted to learn the core,
        once permitting pseudoknots, and once pseudoknot-free.
        The gap between the last two is what pseudoknots are
        worth for that guide.
Input : data/derived/guides_full.csv
Output: archive/results/prism_pseudoknot.csv
        archive/results/prism_vs_vienna.csv
Run   : python -m archive.prism

https://github.com/TheCOBRALab/PRISM
------------------------------------------------------------
SM
------------------------------------------------------------
NOTE: PRISM is C++ and builds only on Linux, so on Windows it is
reached through WSL exactly as DinoKnot is. Set PRISM_DIR if it is
not at ~/PRISM.

PRISM loads its energy parameters relative to the working directory,
so every call runs from the build folder.

The core matters. Given no input structure, PRISM picks an
energetically favourable stem as its conditioning core, and that
choice is not guaranteed to be the same between runs. Comparing a
pseudoknot-permitting run against a pseudoknot-free one is only
meaningful when both condition on the same core, so the core is read
off an unrestricted run and then supplied explicitly to both.
============================================================"""


import os
import pathlib
import platform
import re
import subprocess

import pandas as pd

from src.config import DERIVED, SPACER_LEN
from src.structure import core_fold, full_sgrna

# A Linux path, not a Windows one: PRISM lives inside WSL
PRISM_DIR = os.environ.get("PRISM_DIR", "~/PRISM")

# True when the project's Python is on Windows and the binary is not
ON_WINDOWS = platform.system() == "Windows"

# Archive results stay beside this module, never in data/derived, so the
# pipeline's own output folder holds only what the pipeline produced
TABLES = pathlib.Path(__file__).resolve().parent / "results"

# Guards the shell string built for WSL
VALID_SEQUENCE = re.compile(r"^[ACGUT]+$")

# PRISM accepts only these characters in an input structure
VALID_STRUCTURE = re.compile(r"^[.x()]+$")

# Brackets other than round ones mark pairs that cross, i.e. a pseudoknot
CROSSING = set("[]{}<>")

# Each bracket type pairs with its own kind, which is how a crossing pair
# survives being read back into a pair table
BRACKETS = {"(": ")", "[": "]", "{": "}", "<": ">"}

# An energy or score in parentheses at the end of a line
TRAILING_VALUE = re.compile(r"\((-?\d+\.?\d*)\)\s*$")

# PRISM prints one structure per line in a fixed order. The MEA line carries
# a score rather than an energy, which is why these are read by position
# instead of by searching for the first parenthesised number
SEQUENCE_LINE = 0
CORE_LINE = 1
MFE_LINE = 2
ENSEMBLE_LINE = 3


'''------------------------------------------------------------
Reading PRISM's output
------------------------------------------------------------'''


def split_line(line):
    """Read one structure line.

    Splits a PRISM output line into its dot-bracket and its trailing
    value. Returns the structure and None when the line carries no
    value, which is the case for the sequence and the core.
    """

    match = TRAILING_VALUE.search(line)
    if match is None:
        return line.strip(), None

    return line[:match.start()].strip(), float(match.group(1))


def parse_output(output):
    """Reading PRISM's output.

    Takes the conditioning core, the MFE structure and its energy, and
    the ensemble free energy. The ensemble energy is the one that
    matters here, and it is on the line after the MFE.
    """

    lines = [line for line in output.splitlines() if line.strip()]
    if len(lines) <= ENSEMBLE_LINE:
        raise RuntimeError(f"PRISM output too short to parse:\n{output}")

    core, _ = split_line(lines[CORE_LINE])
    mfe_structure, mfe = split_line(lines[MFE_LINE])
    _, ensemble = split_line(lines[ENSEMBLE_LINE])

    if mfe is None or ensemble is None:
        raise RuntimeError(f"No energies in PRISM output:\n{output}")

    return {
        "sequence": lines[SEQUENCE_LINE].strip(),
        "core": core,
        "mfe_structure": mfe_structure,
        "mfe": mfe,
        "ensemble": ensemble,
        # Any non-round bracket in the best structure means it is knotted
        "mfe_has_pseudoknot": bool(CROSSING & set(mfe_structure)),
    }


def pair_table(structure):
    """Map each base to its partner.

    Returns one entry per base holding the index of its partner, or
    None where the base is unpaired. Each bracket type gets its own
    stack, which is what allows a crossing pair to be read back.
    """

    closers = {close: open_ for open_, close in BRACKETS.items()}
    stacks = {open_: [] for open_ in BRACKETS}
    table = [None] * len(structure)

    for i, char in enumerate(structure):
        if char in BRACKETS:
            stacks[char].append(i)
        elif char in closers:
            if not stacks[closers[char]]:
                raise ValueError(f"Unbalanced {char!r} at position {i + 1}")
            j = stacks[closers[char]].pop()
            table[i], table[j] = j, i

    unclosed = sorted(i + 1 for stack in stacks.values() for i in stack)
    if unclosed:
        raise ValueError(f"Unclosed brackets at positions {unclosed}")

    return table


def compare_structures(permitted, forbidden):
    """How far apart the two predictions are.

    Counts the positions whose partner differs between the
    pseudoknot-permitting and pseudoknot-free structures, over the whole
    molecule and over the spacer alone, and records how much of the
    spacer each prediction leaves paired. A position counts as differing
    if it gains a partner, loses one, or changes partner, so a single
    moved pair registers at more than one position.
    """

    if len(permitted) != len(forbidden):
        raise ValueError("The two structures describe different molecules")

    pk, pk_free = pair_table(permitted), pair_table(forbidden)
    differ = [i for i, (a, b) in enumerate(zip(pk, pk_free)) if a != b]

    return {
        "positions_differ": len(differ),
        "spacer_positions_differ": sum(1 for i in differ if i < SPACER_LEN),
        "spacer_paired_pk": sum(1 for j in pk[:SPACER_LEN] if j is not None),
        "spacer_paired_pk_free": sum(1 for j in pk_free[:SPACER_LEN] if j is not None),
    }


'''------------------------------------------------------------
Running PRISM
------------------------------------------------------------'''


def run_prism(sequence, core=None, pk_free=False):
    """Run PRISM once.

    core is the structure both comparison runs condition on; pk_free
    restricts the result to structures without crossing pairs.
    """

    if not VALID_SEQUENCE.match(sequence):
        raise ValueError(f"Not a nucleotide sequence: {sequence!r}")
    if core is not None and not VALID_STRUCTURE.match(core):
        raise ValueError(f"Not a PRISM input structure: {core!r}")

    # --noPS suppresses the PostScript dot plot PRISM writes by default
    prism = ["./PRISM", "--noPS"]
    if core is not None:
        prism += ["-r", f'"{core}"']
    if pk_free:
        prism += ["-p"]
    prism += [f'"{sequence}"']

    build = f"{PRISM_DIR}/build"
    if ON_WINDOWS:
        # The binary is in WSL, so hand the whole command line to a shell there
        command = ["wsl", "bash", "-lc", f"cd {build} && {' '.join(prism)}"]
        working_dir = None
    else:
        command = ["bash", "-lc", " ".join(prism)]
        working_dir = os.path.expanduser(build)

    run = subprocess.run(command, cwd=working_dir, capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"PRISM exited {run.returncode}:\n{run.stderr}")

    return parse_output(run.stdout)


def pseudoknot_cost(spacer):
    """What pseudoknots are worth for one guide.

    Three runs on one sequence. The first is only there to learn which
    core PRISM chooses; the comparison is between the second and third,
    which share that core and differ only in whether crossing pairs are
    allowed. A negative gain means permitting pseudoknots lowers the
    ensemble free energy, which is the only direction possible: adding
    structures to an ensemble cannot raise its free energy.
    """

    sequence = full_sgrna(spacer)

    # The first run exists only to learn which core PRISM chooses for itself
    unrestricted = run_prism(sequence)
    core = unrestricted["core"]

    # Same core for both, so the only difference is whether pairs may cross
    permitted = run_prism(sequence, core=core)
    forbidden = run_prism(sequence, core=core, pk_free=True)

    return {
        "core": core,
        "mfe_has_pseudoknot": unrestricted["mfe_has_pseudoknot"],
        "mfe_unrestricted": unrestricted["mfe"],
        "ensemble_pk": permitted["ensemble"],
        "ensemble_pk_free": forbidden["ensemble"],
        # Negative means pseudoknots lower the free energy
        "pk_gain": permitted["ensemble"] - forbidden["ensemble"],
        "structure_pk": permitted["mfe_structure"],
        "structure_pk_free": forbidden["mfe_structure"],
        **compare_structures(permitted["mfe_structure"],
                             forbidden["mfe_structure"]),
    }


'''------------------------------------------------------------
Table assembly
------------------------------------------------------------'''


def add_prism(guides):
    """Run the control over every guide."""

    unique = guides["Guide"].dropna().unique()
    print(f"[prism] three folds each for {len(unique)} guides...")

    rows = []
    for i, guide in enumerate(unique, 1):
        variant = guides.loc[guides.Guide == guide, "Variant"].iloc[0]
        try:
            rows.append({
                "Variant": variant,
                "Guide": guide,
                **pseudoknot_cost(guide),
            })
        except Exception as err:
            # One failure must not abandon the rest of the run
            print(f"[prism]   {guide} failed: {str(err).splitlines()[0]}")
        print(f"[prism]   {i}/{len(unique)}")

    return pd.DataFrame(rows)


def prism_cross_model():
    """PRISM against ViennaRNA on equal footing.

    Every PRISM energy is conditional on a core and every ViennaRNA
    energy elsewhere in the pipeline is not, so the two cannot be
    compared as they stand. Re-folding each guide with ViennaRNA while
    holding PRISM's own core in place puts both on the same restricted
    set of structures. Without this, a PRISM result cannot be read as a
    statement about the ViennaRNA numbers it is meant to vouch for.
    """

    # PRISM runs through WSL, so its table can legitimately be absent
    path = TABLES / "prism_pseudoknot.csv"
    if not path.exists():
        print(f"[analysis] no {path.name}, skipping the cross-model comparison")
        return None

    # One ViennaRNA fold per guide, each held to that guide's own PRISM core
    rows = []
    for guide in pd.read_csv(path).itertuples():
        vienna = core_fold(guide.Guide, guide.core)

        # Do the two programs predict the same fold, not merely score it alike?
        # The energies carry a model offset; a structure comparison does not
        here = pair_table(vienna["structure"])
        there = pair_table(guide.structure_pk_free)
        differ = [i for i, (a, b) in enumerate(zip(here, there)) if a != b]

        rows.append({
            "Variant": guide.Variant,
            "Guide": guide.Guide,
            "core_pairs": guide.core.count("("),
            "vienna_on_core": round(vienna["ensemble"], 4),
            "prism_pk_free": guide.ensemble_pk_free,
            # Negative means PRISM reports the more stable ensemble of the two
            "difference": round(guide.ensemble_pk_free - vienna["ensemble"], 4),
            "structures_differ": len(differ),
            "spacer_differ": sum(1 for i in differ if i < SPACER_LEN),
        })

    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "prism_vs_vienna.csv", index=False)

    # How far apart the two programs are once the conditioning is equalised
    gap = out.difference.abs()
    print(f"[analysis] PRISM against ViennaRNA on a shared core: mean difference "
          f"{gap.mean():.3f}, max {gap.max():.3f} kcal/mol over {len(out)} guides")
    agree = int((out.structures_differ == 0).sum())
    print(f"[analysis] the two predict an identical fold for {agree} of {len(out)} guides; "
          f"spacer differs in {int((out.spacer_differ > 0).sum())}")

    return out


'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''


def main():
    """Entry point."""

    # Load the guide table the rest of the pipeline wrote
    path = DERIVED / "guides_full.csv"
    guides = pd.read_csv(path)
    print(f"[prism] {len(guides)} guides from {path.name}")

    # Nothing to write if PRISM never ran, so say why rather than leave an empty file
    table = add_prism(guides)
    if table.empty:
        print("[prism] nothing computed; is PRISM built and on PRISM_DIR?")
        return

    # Write the table beside the other derived output
    TABLES.mkdir(parents=True, exist_ok=True)
    out = TABLES / "prism_pseudoknot.csv"
    table.to_csv(out, index=False)

    # Report what was produced, so a run is self-describing
    knotted = int(table.mfe_has_pseudoknot.sum())
    print(f"[prism] wrote {out.name} ({len(table)} guides)")
    print(f"[prism] pseudoknot in the MFE for {knotted} of {len(table)}")
    print(f"[prism] mean pk_gain {table.pk_gain.mean():.3f} kcal/mol")

    # The cross-model comparison reads the table just written, so it runs last
    prism_cross_model()


if __name__ == "__main__":
    main()
