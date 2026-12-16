"""
Tests against the sample datasets of the Rosalind problems and of Chapter 1 of
Bioinformatics Algorithms, plus randomized cross-checks between equivalent functions.

    python tests/test_all.py        # or: python -m pytest tests
"""
import random
import sys
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "rosalind"))
sys.path.insert(0, str(ROOT / "bioinformatics_algorithms"))

import orf
import perm
import prtm
from bioinfo_functions import (BetterClumpFind, ClumpFind, FreqPatMisMat, FreqPatRevComp,
                               FreqWord, FreqWordSort, Hamming, Neighbors, NumToPat, PatToNum,
                               RevComp)


# --- Rosalind sample datasets ------------------------------------------------

def test_orf_sample():
    dna = ("AGCCATGTAGCTAACTCAGGTTACATGGGGATGACCCCGCGACTTGGATTAGAGTCTCTTTTGGAATAAGCCTGAATGATCCG"
           "AGTAGCATCTCAG")
    assert orf.open_reading_frames(dna, orf.read_codon_table()) == {
        "MLLGSFRLIPKETLIQVAGSSPCNLS", "M", "MGMTPRLGLESLLE", "MTPRLGLESLLE"}


def test_orf_edge_cases():
    table = orf.read_codon_table()
    assert orf.open_reading_frames("ATGTAA", table) == {"M"}              # stop is the last codon
    assert orf.open_reading_frames("ATGCCCCATGGGATAGTT", table) == {"MG"}  # frame with no stop is skipped
    assert orf.open_reading_frames("CCCGGG", table) == set()


def test_prtm_sample():
    assert round(prtm.protein_mass("SKADYEK", prtm.read_mass_table()), 3) == 821.392


def test_perm_sample():
    assert perm.gene_orders(3) == ["6", "1 2 3", "1 3 2", "2 1 3", "2 3 1", "3 1 2", "3 2 1"]
    assert len(perm.gene_orders(6)) == 721


# --- Bioinformatics Algorithms, Chapter 1 sample datasets ----------------------

def test_basic_operations():
    assert RevComp("AAAACCCGGT") == "ACCGGGTTTT"
    assert Hamming("GGGCCGTTGGT", "GGACCGTTGAC") == 3
    assert PatToNum("AGT") == 11
    assert NumToPat(45, 4) == "AGTC"


def test_frequent_words():
    assert sorted(FreqWord("ACGTTGCATGTCGCATGATGCATGAGAGCT", 4)) == ["CATG", "GCAT"]


def test_neighbors():
    assert sorted(Neighbors("ACG", 1)) == sorted(
        ["CCG", "TCG", "GCG", "AAG", "ATG", "AGG", "ACA", "ACC", "ACT", "ACG"])
    assert Neighbors("ACG", 0) == ["ACG"]
    for pat in ["ACGT", "GATTACA"]:
        for d in range(4):
            brute = {"".join(p) for p in product("ACGT", repeat=len(pat)) if Hamming(pat, p) <= d}
            assert set(Neighbors(pat, d)) == brute, (pat, d)


def test_frequent_words_with_mismatches():
    text = "ACGTTGCATGTCGCATGATGCATGAGAGCT"
    assert FreqPatMisMat(text, 4, 1) == ["ATGC", "ATGT", "GATG"]
    assert FreqWordSort(text, 4, 1) == ["ATGC", "ATGT", "GATG"]
    assert FreqPatRevComp(text, 4, 1) == ["ACAT", "ATGT"]


def test_clump_finding():
    text = "CGGACTCGACAGATGTGAAGAACGACAATGTGAAGACTCGACACGACAGAGTGAAGAGAAGAGGAAACATTGTAA"
    assert ClumpFind(text, 5, 50, 4) == ["CGACA", "GAAGA"]
    assert BetterClumpFind(text, 5, 50, 4) == ["CGACA", "GAAGA"]


# --- Randomized cross-checks -----------------------------------------------------

def test_random_cross_checks():
    rng = random.Random(0)
    for _ in range(200):
        text = "".join(rng.choice("ACGT") for _ in range(rng.randint(30, 80)))
        k, L, t = rng.randint(2, 4), rng.randint(10, 25), rng.randint(2, 3)
        assert BetterClumpFind(text, k, L, t) == ClumpFind(text, k, L, t)
        k, d = rng.randint(3, 5), rng.randint(1, 2)
        assert FreqWordSort(text, k, d) == FreqPatMisMat(text, k, d)


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, f in tests:
        f()
        print("passed", name)
    print(f"all {len(tests)} tests passed")
