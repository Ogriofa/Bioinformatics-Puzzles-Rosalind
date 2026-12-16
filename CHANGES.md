# Changes in the December 2026 clean-up

## Layout

- Rosalind solutions moved to `rosalind/` and renamed after their problem IDs
  (`OpenFrameRead.py` -> `orf.py`, `WeightSum.py` -> `prtm.py`,
  `Enumerating Gene Orders.py` -> `perm.py`); data tables moved to `rosalind/data/`.
- `Bioinfor_Functions.py` moved to `bioinformatics_algorithms/bioinfo_functions.py`.
- Generated output files (`Protein.txt`, `permutations.txt`) removed; the scripts print their
  answers or write them with `-o`.
- Data files converted from Windows to Unix line endings.
- Hard-coded inputs replaced by command-line arguments; the original datasets are kept in
  `rosalind/data/`.

## Bug fixes

| File | Problem | Effect |
| --- | --- | --- |
| `orf.py` | The last codon of a strand was never read | Crashed (IndexError) whenever a stop codon was the final codon |
| `orf.py` | Residues of a start codon with no downstream stop were kept in the protein list | Crashed (IndexError) when such a frame came before a complete one |
| `prtm.py` | The last character of every table line was dropped, assuming a newline | The final entry lost a digit (tyrosine 163.06333 -> 163.0633); the dataset's mass was 0.0013 too low |
| `perm.py` | Output file opened in append mode | Running twice duplicated the answer |
| `bioinfo_functions.py` | `Neighbors`: an `else` belonged to the inner `for` loop instead of the `if` | Neighbourhoods for d >= 2 were incomplete (40 strings instead of 67 for ACGT, d = 2), affecting the mismatch functions for d >= 2 |
| `bioinfo_functions.py` | `Neighbors(pattern, 0)` returned a string, not a list | Callers iterated over its characters |
| `bioinfo_functions.py` | `BetterClumpFind`: `return` inside the loop, and the first window was the whole text | Wrong results on 166 of 200 random tests |
| `bioinfo_functions.py` | `FreqPatRevComp` only considered neighbours of k-mers in the text, not their reverse complements | Could omit a pattern whose reverse complement was reported |

On the original datasets the new `orf.py` and `perm.py` give exactly the original answers.
