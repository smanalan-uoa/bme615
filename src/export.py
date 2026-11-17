"""============================================================
Structure export: dot-bracket files for VARNA and bpRNA
------------------------------------------------------------
What  : Turns the dot-bracket columns of the finished guide table
        into .dbn files. No folding and no thermodynamics happen
        here. Every structure was already computed by structure.py
        and dinoknot.py; this module only changes the container.
Input : data/derived/guides_full.csv  (from python -m src.main)
Output: data/derived/structures/sgrna/    one file per guide
        data/derived/structures/complex/  _wt and _var per guide
        data/derived/structures/all_structures.dbn  (bpRNA batch)
Run   : python -m src.export
        main.py also calls export_structures() after writing the
        CSV, so a full pipeline run drops these files as well.

https://github.com/yannponty/VARNA
https://github.com/hendrixlab/bpRNA
------------------------------------------------------------
SM
============================================================"""
import pandas as pd
from .config import DERIVED
from .dinoknot import LINKER, reverse_complement
from .structure import full_sgrna

# Directory for storing exported structure files
STRUCTURES = DERIVED / "structures"

'''------------------------------------------------------------
Write a single dot-bracket file
------------------------------------------------------------
A name line, the sequence, then the structure. Returns False when
there is no structure to write, so a guide with a missing fold is
skipped rather than producing a malformed file.
------------------------------------------------------------'''
def write_dbn(path, name, sequence, structure):

    # Skip writing if the structure is missing or invalid
    if not isinstance(structure, str) or not structure:
        return False
    # Write the structure to the file
    with open(path, "w") as handle:
        handle.write(f">{name}\n{sequence}\n{structure}\n")
    return True

'''------------------------------------------------------------
Export every structure in the table
------------------------------------------------------------
Three per guide: the sgRNA on its own, and the two DinoKnot complexes, 
against the wild-type and the variant allele.
------------------------------------------------------------'''
def export_structures(d):

    # Directories for individual sgRNA and complex structures
    sgrna_dir = STRUCTURES / "sgrna"
    complex_dir = STRUCTURES / "complex"

    # Create the directories if they do not exist
    for folder in (sgrna_dir, complex_dir):
        folder.mkdir(parents=True, exist_ok=True)

    # Counters and batch lists for tracking written structures
    written = 0
    batch_sgrna = []
    batch_complex = []

    # Iterate over each guide in the DataFrame and export its structures
    for _, r in d.iterrows():

        # Construct a unique stem for the guide and variant combination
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

    # Write the batch files for all sgRNA and complex structures
    for filename, records in (("all_sgrna.dbn", batch_sgrna),
                              ("all_complex.dbn", batch_complex)):
        with open(STRUCTURES / filename, "w") as handle:
            for name, sequence, structure in records:
                handle.write(f">{name}\n{sequence}\n{structure}\n")

    print(f"[dbn] {written} structures to {STRUCTURES.name}/ "
          f"({len(batch_sgrna)} sgRNA, {len(batch_complex)} complexes)")
    return written

'''------------------------------------------------------------
Entry point
------------------------------------------------------------'''
def main():

    # Read the full guide CSV file
    path = DERIVED / "guides_full.csv"
    d = pd.read_csv(path)
    print(f"[export] {len(d)} guides from {path.name}")

    # Export the structures for all guides in the DataFrame
    export_structures(d)

# Run the main function if this script is executed directly
if __name__ == "__main__":
    main()
