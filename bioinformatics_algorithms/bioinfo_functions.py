"""
Functions for finding hidden messages in DNA (frequent words, clumps, mismatches and reverse
complements), following Chapter 1 of Compeau and Pevzner, *Bioinformatics Algorithms*
("Where in the Genome Does DNA Replication Begin?"), as taught in the UC San Diego
Bioinformatics course on Coursera.

All functions work on DNA strings over the alphabet A, C, G, T.
"""
NUCLEOTIDES = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_SYMBOL_TO_NUMBER = {"A": 0, "C": 1, "G": 2, "T": 3}


# ---------------------------------------------------------------------------
# Basic string operations
# ---------------------------------------------------------------------------

def RevComp(string):
    """Reverse complement of a DNA string, e.g. 'AAAACCCGGT' -> 'ACCGGGTTTT'."""
    return string[::-1].translate(_COMPLEMENT)


def Hamming(s1, s2):
    """Number of positions at which two strings of equal length differ."""
    return sum(1 for a, b in zip(s1, s2) if a != b)


def HamCount(string, pat, k):
    """Number of occurrences of pat in string with at most k mismatches."""
    n = len(pat)
    return sum(1 for i in range(len(string) - n + 1) if Hamming(string[i:i + n], pat) <= k)


# ---------------------------------------------------------------------------
# Converting between k-mers and numbers (lexicographic order A < C < G < T)
# ---------------------------------------------------------------------------

def SymToNum(sym):
    return _SYMBOL_TO_NUMBER[sym]


def NumToSym(num):
    return NUCLEOTIDES[num]


def PatToNum(pat):
    """Index of a k-mer in lexicographic order, e.g. 'AGT' -> 11."""
    if len(pat) == 0:
        return 0
    return 4 * PatToNum(pat[:-1]) + SymToNum(pat[-1])


def NumToPat(index, k):
    """Inverse of PatToNum: the k-mer with the given index, e.g. (11, 3) -> 'AGT'."""
    if k == 1:
        return NumToSym(index)
    prefix_index, last = divmod(index, 4)
    return NumToPat(prefix_index, k - 1) + NumToSym(last)


# ---------------------------------------------------------------------------
# Frequent words
# ---------------------------------------------------------------------------

def CompFreq(text, k):
    """Frequency array: entry i counts occurrences of the k-mer NumToPat(i, k) in text."""
    freq = [0] * (4 ** k)
    for i in range(len(text) - k + 1):
        freq[PatToNum(text[i:i + k])] += 1
    return freq


def FreqWord(text, k):
    """Most frequent k-mers in text."""
    freq = CompFreq(text, k)
    most = max(freq)
    return [NumToPat(i, k) for i in range(4 ** k) if freq[i] == most]


# ---------------------------------------------------------------------------
# Neighbourhoods (strings within a given Hamming distance)
# ---------------------------------------------------------------------------

def Neighbor1(s):
    """All strings at Hamming distance at most 1 from s (including s)."""
    neighbors = {s}
    for j, sym in enumerate(s):
        for nucleotide in NUCLEOTIDES:
            if nucleotide != sym:
                neighbors.add(s[:j] + nucleotide + s[j + 1:])
    return list(neighbors)


def Neighbors(pat, d):
    """All strings at Hamming distance at most d from pat (including pat)."""
    if d == 0:
        return [pat]
    if d == 1:
        return Neighbor1(pat)
    if len(pat) == 1:
        return list(NUCLEOTIDES)
    neighborhood = set()
    suffix = pat[1:]
    for string in Neighbors(suffix, d):
        if Hamming(suffix, string) < d:
            for nucleotide in NUCLEOTIDES:
                neighborhood.add(nucleotide + string)
        else:
            neighborhood.add(pat[0] + string)
    return list(neighborhood)


# ---------------------------------------------------------------------------
# Frequent words with mismatches (and reverse complements)
# ---------------------------------------------------------------------------

def FreqPatMisMat(text, k, d):
    """Most frequent k-mers in text, counting occurrences with at most d mismatches."""
    candidates = {pat for i in range(len(text) - k + 1) for pat in Neighbors(text[i:i + k], d)}
    counts = {pat: HamCount(text, pat, d) for pat in candidates}
    most = max(counts.values())
    return sorted(pat for pat, c in counts.items() if c == most)


def FreqWordSort(text, k, d):
    """Same result as FreqPatMisMat, computed by sorting the indices of all neighbours."""
    indices = sorted(PatToNum(pat)
                     for i in range(len(text) - k + 1)
                     for pat in Neighbors(text[i:i + k], d))
    count = [1] * len(indices)
    for i in range(len(indices) - 1):
        if indices[i] == indices[i + 1]:
            count[i + 1] = count[i] + 1
    most = max(count)
    return sorted(NumToPat(indices[i], k) for i in range(len(indices)) if count[i] == most)


def FreqPatRevComp(text, k, d):
    """Most frequent k-mers counting mismatches (at most d) and reverse complements."""
    candidates = {pat for i in range(len(text) - k + 1) for pat in Neighbors(text[i:i + k], d)}
    candidates |= {RevComp(pat) for pat in candidates}
    counts = {pat: HamCount(text, pat, d) + HamCount(text, RevComp(pat), d) for pat in candidates}
    most = max(counts.values())
    return sorted(pat for pat, c in counts.items() if c == most)


# ---------------------------------------------------------------------------
# Clump finding: k-mers forming (L, t)-clumps
# ---------------------------------------------------------------------------

def ClumpFind(text, k, L, t):
    """k-mers that appear at least t times in some window of length L (direct version)."""
    clump = [False] * (4 ** k)
    for i in range(len(text) - L + 1):
        freq = CompFreq(text[i:i + L], k)
        for j in range(4 ** k):
            if freq[j] >= t:
                clump[j] = True
    return [NumToPat(j, k) for j in range(4 ** k) if clump[j]]


def BetterClumpFind(text, k, L, t):
    """Same result as ClumpFind, sliding the window and updating the frequency array."""
    clump = [False] * (4 ** k)
    freq = CompFreq(text[:L], k)
    for j in range(4 ** k):
        if freq[j] >= t:
            clump[j] = True
    for i in range(1, len(text) - L + 1):
        freq[PatToNum(text[i - 1:i - 1 + k])] -= 1          # k-mer leaving the window
        entering = PatToNum(text[i + L - k:i + L])          # k-mer entering the window
        freq[entering] += 1
        if freq[entering] >= t:
            clump[entering] = True
    return [NumToPat(j, k) for j in range(4 ** k) if clump[j]]
