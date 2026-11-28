"""============================================================
Structure Export: Dot-Bracket Files for bpRNA
------------------------------------------------------------
What  : Turns the dot-bracket columns of the finished guide table
        into .dbn files. No folding and no thermodynamics happen here.
        Every structure has been computed by structure.py and dinoknot.py.
Input : data/derived/guides_full.csv        (from python -m src.main)
Output: data/derived/structures/sgrna/      one file per guide
        data/derived/structures/complex/    _wt and _var per guide
        data/derived/structures/all_structures.dbn  (bpRNA batch)
Run   : python -m src.export
        main.py also calls export_structures() after writing the CSV,
        so a full pipeline run drops these files as well.

https://github.com/hendrixlab/bpRNA
============================================================"""


import pandas as pd
from .config import DERIVED
from .dinoknot import LINKER, reverse_complement
from .structure import full_sgrna, subopt_structures

# Output directories for exported structures
STRUCTURES = DERIVED / "structures"


'''------------------------------------------------------------
Writing Dot-Bracket Files
------------------------------------------------------------'''


def write_dbn(path, name, sequence, structure):
    """Write a single dot-bracket file.

    A name line, the sequence, then the structure. Returns False when
    there is no structure to write, so a guide with a missing fold is
    skipped rather than producing a malformed file.
    """

    # Skip missing or invalid structures rather than writing an incomplete file
    if not isinstance(structure, str) or not structure:
        return False

    # Write the record in FASTA-style format: name, sequence, and dot-bracket structure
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

        # Export the full sgRNA folded independently, without a target or linker
        sgrna = full_sgrna(r.Guide)
        if write_dbn(
            sgrna_dir / f"{stem}.dbn",
            f"{stem}_sgrna",
            sgrna,
            r.sgrna_structure
        ):
            batch_sgrna.append((f"{stem}_sgrna", sgrna, r.sgrna_structure))
            written += 1

        # Export the WT and variant complexes using the full sgRNA and complementary target strand
        for side, target in (("wt", r.WT_Target), ("var", r.Var_Target)):
            structure = r.get(f"structure_{side}")
            sequence = sgrna + LINKER + reverse_complement(target)

            if write_dbn(
                complex_dir / f"{stem}_{side}.dbn",
                f"{stem}_{side}",
                sequence,
                structure
            ):
                batch_complex.append((f"{stem}_{side}", sequence, structure))
                written += 1

    # Combine individual structures into one file for each structure type
    for filename, records in (
        ("all_sgrna.dbn", batch_sgrna),
        ("all_complex.dbn", batch_complex)
    ):
        with open(STRUCTURES / filename, "w") as handle:
            for name, sequence, structure in records:
                handle.write(f">{name}\n{sequence}\n{structure}\n")

    # Report the total number of structures exported by type
    print(f"[dbn] {written} structures to {STRUCTURES.name}/ "
          f"({len(batch_sgrna)} sgRNA, {len(batch_complex)} complexes)")

    return written


def export_subopt(d):
    """Export the suboptimal ensemble, one file per structure.

    bpRNA annotates one structure per file, so each guide's low-energy
    ensemble is exported to a separate folder with one numbered file
    per structure (rank 00 is the MFE). Annotating multiple structures
    helps reveal recurring structural patterns that may not be apparent
    from a single fold.

    The complete ensemble is also written to a combined file beside
    the folder, keeping it separate from the per-structure files.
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

        # Export each structure separately and retain its record for the combined file
        for rank, (structure, energy) in enumerate(subopt_structures(guide)):

            # Include the structure's energy in its name without adding a fourth DBN line
            name = f"{stem}_r{rank:02d}_{energy:.2f}"

            if write_dbn(
                folder / f"r{rank:02d}.dbn",
                name,
                sgrna,
                structure
            ):
                records.append((name, sgrna, structure))
                written += 1

        # Write the complete ensemble beside the folder so it is excluded
        # from the per-structure file glob used by annotate.py
        if records:
            with open(root / f"{stem}_all.dbn", "w") as handle:
                for name, sequence, structure in records:
                    handle.write(f">{name}\n{sequence}\n{structure}\n")

            combined += 1

    # Report the number of individual structures and combined ensemble files exported
    print(
        f"[dbn] {written} suboptimal structures to "
        f"{STRUCTURES.name}/subopt/ ({combined} combined files)"
    )

    return written


'''------------------------------------------------------------
Entry Point
------------------------------------------------------------'''


def main():
    """Export guide, complex, and suboptimal RNA structures."""
    
    # Load the guide table generated by the preceding pipeline steps
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)

    print(f"[export] {len(d)} guides from {path.name}")

    # Export individual guide and complex structures, followed by
    # the suboptimal ensemble (individual and combined files)
    export_structures(d)
    export_subopt(d)


if __name__ == "__main__":
    main()
