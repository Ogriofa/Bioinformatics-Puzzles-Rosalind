"""
Rosalind ORF: Open Reading Frames  (https://rosalind.info/problems/orf/)

Given a DNA string in FASTA format, print every distinct protein string that can be
translated from an open reading frame: a start codon (AUG) followed in the same frame by a
stop codon, read on the string itself or on its reverse complement. Reading frames that never
reach a stop codon are not counted.

    python orf.py                         # uses data/rosalind_orf.txt
    python orf.py my_dataset.txt
"""
import argparse
from pathlib import Path

DATA = Path(__file__).parent / "data"


def read_fasta(path):
    """Concatenate the sequence lines of a single-record FASTA file."""
    lines = Path(path).read_text().split()
    return "".join(line for line in lines if not line.startswith(">"))


def read_codon_table(path=DATA / "rna_codon_table.txt"):
    """Map each RNA codon to its amino acid letter, or 'Stop'."""
    table = {}
    for line in Path(path).read_text().splitlines():
        codon, amino_acid = line.split()
        table[codon] = amino_acid
    return table


def reverse_complement(dna):
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


def open_reading_frames(dna, codon_table):
    """Distinct proteins translated from open reading frames of dna and its reverse complement."""
    proteins = set()
    for strand in (dna, reverse_complement(dna)):
        rna = strand.replace("T", "U")
        for start in range(len(rna) - 2):
            if rna[start:start + 3] != "AUG":
                continue
            protein = []
            for i in range(start, len(rna) - 2, 3):
                amino_acid = codon_table[rna[i:i + 3]]
                if amino_acid == "Stop":
                    proteins.add("".join(protein))
                    break
                protein.append(amino_acid)
    return proteins


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("fasta", nargs="?", default=DATA / "rosalind_orf.txt")
    args = parser.parse_args()
    for protein in sorted(open_reading_frames(read_fasta(args.fasta), read_codon_table())):
        print(protein)


if __name__ == "__main__":
    main()
