# Bioinformatics

Python solutions to problems from the [Rosalind](https://rosalind.info) bioinformatics platform, and a library of functions for finding hidden messages in DNA from the UC San Diego *Bioinformatics* course on Coursera (Compeau and Pevzner, *Bioinformatics Algorithms*, Chapter 1).

Everything uses only the Python standard library (Python 3.8 or later).

## Contents

```
rosalind/
    orf.py                           Open Reading Frames (ORF)
    prtm.py                          Calculating Protein Mass (PRTM)
    perm.py                          Enumerating Gene Orders (PERM)
    data/
        rna_codon_table.txt          RNA codon -> amino acid (or Stop)
        monoisotopic_mass_table.txt  amino acid -> monoisotopic mass (Da)
        rosalind_orf.txt             an ORF dataset
        rosalind_prtm.txt            a PRTM dataset
bioinformatics_algorithms/
    bioinfo_functions.py             frequent words, clumps, mismatches, reverse complements
tests/
    test_all.py                      sample datasets and randomized checks
```

## Rosalind problems

| Problem | Script | Task |
| --- | --- | --- |
| [ORF](https://rosalind.info/problems/orf/) | `rosalind/orf.py` | Every distinct protein translated from an open reading frame of a DNA string or its reverse complement |
| [PRTM](https://rosalind.info/problems/prtm/) | `rosalind/prtm.py` | Total monoisotopic mass of a protein |
| [PERM](https://rosalind.info/problems/perm/) | `rosalind/perm.py` | All permutations of 1, ..., n |

Each script takes a dataset file as an argument, and uses the dataset in `rosalind/data` if none is given:

```bash
cd rosalind
python orf.py                    # proteins from data/rosalind_orf.txt
python orf.py rosalind_orf.txt   # proteins from a dataset downloaded from Rosalind
python prtm.py                   # 108837.723
python perm.py 3                 # 6, then the 6 permutations of 1 2 3
python perm.py 6 -o answer.txt   # write the answer to a file
```

## Bioinformatics Algorithms functions

`bioinformatics_algorithms/bioinfo_functions.py` collects the algorithms from Chapter 1, "Where in the Genome Does DNA Replication Begin?":

| Function | What it does |
| --- | --- |
| `RevComp(s)` | Reverse complement of a DNA string |
| `Hamming(s1, s2)` | Hamming distance |
| `HamCount(text, pattern, d)` | Occurrences of a pattern with at most d mismatches |
| `PatToNum(pattern)`, `NumToPat(index, k)` | Convert between k-mers and their lexicographic index |
| `CompFreq(text, k)` | Frequency array of all k-mers |
| `FreqWord(text, k)` | Most frequent k-mers |
| `Neighbors(pattern, d)` | All strings within Hamming distance d |
| `FreqPatMisMat(text, k, d)` | Most frequent k-mers with up to d mismatches |
| `FreqWordSort(text, k, d)` | The same, computed by sorting |
| `FreqPatRevComp(text, k, d)` | Most frequent k-mers with mismatches and reverse complements |
| `ClumpFind(text, k, L, t)` | k-mers forming (L, t)-clumps |
| `BetterClumpFind(text, k, L, t)` | The same, with a sliding window |

```python
import sys
sys.path.insert(0, "bioinformatics_algorithms")
from bioinfo_functions import FreqPatRevComp, BetterClumpFind

FreqPatRevComp("ACGTTGCATGTCGCATGATGCATGAGAGCT", 4, 1)
# ['ACAT', 'ATGT']

BetterClumpFind("CGGACTCGACAGATGTGAAGAACGACAATGTGAAGACTCGACACGACAGAGTGAAGAGAAGAGGAAACATTGTAA", 5, 50, 4)
# ['CGACA', 'GAAGA']
```

## Tests

```bash
python tests/test_all.py
```

The tests run every Rosalind and textbook sample dataset, check `Neighbors` against a brute-force enumeration, and cross-check `BetterClumpFind` against `ClumpFind` and `FreqWordSort` against `FreqPatMisMat` on random sequences.

## Changes

See [CHANGES.md](CHANGES.md) for the December 2026 clean-up, including the bugs that were fixed.

## Author

Murphy Conn Griffin (mugriffi@gmail.com)
