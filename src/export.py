"""============================================================
Structure export: dot-bracket files for VARNA and bpRNA
------------------------------------------------------------
What  : Turns the dot-bracket columns of the finished guide table
        into .dbn files. No folding and no thermodynamics happen here.
        Every structure was already computed by structure.py and
        dinoknot.py; this module only changes the container.
Input : data/derived/guides_full.csv        (from python -m src.main)
Output: data/derived/structures/sgrna/      one file per guide
        data/derived/structures/complex/    _wt and _var per guide
        data/derived/structures/all_structures.dbn  (bpRNA batch)
Run   : python -m src.export
        main.py also calls export_structures() after writing the CSV,
        so a full pipeline run drops these files as well.

https://github.com/yannponty/VARNA
https://github.com/hendrixlab/bpRNA
============================================================"""
import pandas as pd
from .config import DERIVED
from .dinoknot import LINKER, reverse_complement
from .structure import full_sgrna, subopt_structures

STRUCTURES = DERIVED / "structures"


'''------------------------------------------------------------
Writing dot-bracket files
------------------------------------------------------------'''


def write_dbn(path, name, sequence, structure):
    """Write a single dot-bracket file.

    A name line, the sequence, then the structure. Returns False when
    there is no structure to write, so a guide with a missing fold is
    skipped rather than producing a malformed file.
    """

    if not isinstance(structure, str) or not structure:
        return False
    with open(path, "w") as handle:
        handle.write(f">{name}\n{sequence}\n{structure}\n")

    return True


def export_structures(d):
    """Export every structure in the table.

    Three per guide: the sgRNA on its own, and the two DinoKnot complexes,
    against the wild-type and the variant allele.
    """

    sgrna_dir = STRUCTURES / "sgrna"
    complex_dir = STRUCTURES / "complex"

    for folder in (sgrna_dir, complex_dir):
        folder.mkdir(parents=True, exist_ok=True)

    written = 0
    batch_sgrna = []
    batch_complex = []

    for _, r in d.iterrows():

        stem = f"{r.Variant}_{r.Guide}"

        # The sgRNA folded on its own: 96 nt, no linker, reads cleanly anywhere
        sgrna = full_sgrna(r.Guide)
        if write_dbn(sgrna_dir / f"{stem}.dbn", f"{stem}_sgrna", sgrna, r.sgrna_structure):
            batch_sgrna.append((f"{stem}_sgrna", sgrna, r.sgrna_structure))
            written += 1

        # The two complexes: guide, linker, then the strand the guide binds
        for side, target in (("wt", r.WT_Target), ("var", r.Var_Target)):
            structure = r.get(f"structure_{side}")
            sequence = sgrna + LINKER + reverse_complement(target)
            if write_dbn(complex_dir / f"{stem}_{side}.dbn",
                         f"{stem}_{side}", sequence, structure):
                batch_complex.append((f"{stem}_{side}", sequence, structure))
                written += 1

    # Write the combined files for all sgRNA and complex structures
    for filename, records in (("all_sgrna.dbn", batch_sgrna),
                              ("all_complex.dbn", batch_complex)):
        with open(STRUCTURES / filename, "w") as handle:
            for name, sequence, structure in records:
                handle.write(f">{name}\n{sequence}\n{structure}\n")

    print(f"[dbn] {written} structures to {STRUCTURES.name}/ "
          f"({len(batch_sgrna)} sgRNA, {len(batch_complex)} complexes)")

    return written


def export_subopt(d):
    """Export the suboptimal ensemble, one file per structure.

    bpRNA annotates one structure per file, so the low-energy ensemble
    is written as a folder per guide with a numbered file per structure,
    rank 00 being the MFE. The point is the pattern across the set: a
    spacer that sits in a hairpin loop in 18 of 20 structures says
    something a single fold cannot. The whole ensemble is also written
    as one combined file per guide, placed beside that folder rather
    than inside it so the per-rank glob is unaffected.
    """

    root = STRUCTURES / "subopt"
    root.mkdir(parents=True, exist_ok=True)

    written = 0
    combined = 0

    for guide in d.Guide.dropna().unique():

        variant = d.loc[d.Guide == guide, "Variant"].iloc[0]
        stem = f"{variant}_{guide}"
        folder = root / stem
        folder.mkdir(parents=True, exist_ok=True)

        sgrna = full_sgrna(guide)
        records = []

        # One file per structure, with the same records kept back for the combined file
        for rank, (structure, energy) in enumerate(subopt_structures(guide)):
            # The energy rides in the name, so the file keeps bpRNA's three lines
            name = f"{stem}_r{rank:02d}_{energy:.2f}"
            if write_dbn(folder / f"r{rank:02d}.dbn", name, sgrna, structure):
                records.append((name, sgrna, structure))
                written += 1

        # The whole ensemble in one file, beside the folder rather than inside it,
        # so the per-rank glob that annotate.py runs still sees ranks alone
        if records:
            with open(root / f"{stem}_all.dbn", "w") as handle:
                for name, sequence, structure in records:
                    handle.write(f">{name}\n{sequence}\n{structure}\n")
            combined += 1

    print(f"[dbn] {written} suboptimal structures to {STRUCTURES.name}/subopt/ "
          f"({combined} combined files)")

    return written


'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''


def main():
    """Entry point."""

    # Load the guide table the rest of the pipeline wrote
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)
    print(f"[export] {len(d)} guides from {path.name}")

    # Export guide/complex structures and suboptimal ensembles
    # (individual structures plus a combined rALL.dbn per guide)
    export_structures(d)
    export_subopt(d)


if __name__ == "__main__":
    main()
