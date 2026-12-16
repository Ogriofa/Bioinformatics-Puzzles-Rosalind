"""
Rosalind PRTM: Calculating Protein Mass  (https://rosalind.info/problems/prtm/)

Given a protein string, print its total weight: the sum of the monoisotopic masses of its
residues (in daltons), using the table in data/monoisotopic_mass_table.txt.

    python prtm.py                        # uses data/rosalind_prtm.txt
    python prtm.py my_dataset.txt
"""
import argparse
from pathlib import Path

DATA = Path(__file__).parent / "data"


def read_mass_table(path=DATA / "monoisotopic_mass_table.txt"):
    """Map each amino acid letter to its monoisotopic mass."""
    table = {}
    for line in Path(path).read_text().splitlines():
        amino_acid, mass = line.split()
        table[amino_acid] = float(mass)
    return table


def protein_mass(protein, mass_table):
    return sum(mass_table[amino_acid] for amino_acid in protein)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("dataset", nargs="?", default=DATA / "rosalind_prtm.txt")
    args = parser.parse_args()
    protein = Path(args.dataset).read_text().strip()
    print(f"{protein_mass(protein, read_mass_table()):.3f}")


if __name__ == "__main__":
    main()
