"""
Rosalind PERM: Enumerating Gene Orders  (https://rosalind.info/problems/perm/)

Given a positive integer n <= 7, print the number of permutations of 1, ..., n, followed by
the permutations themselves, one per line.

    python perm.py 6                      # prints to the screen
    python perm.py 6 -o permutations.txt  # writes to a file
"""
import argparse
from itertools import permutations
from math import factorial


def gene_orders(n):
    """Lines of the Rosalind answer: the count, then each permutation of 1..n."""
    lines = [str(factorial(n))]
    lines += [" ".join(map(str, p)) for p in permutations(range(1, n + 1))]
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("n", type=int)
    parser.add_argument("-o", "--output", help="write the answer to this file")
    args = parser.parse_args()
    answer = "\n".join(gene_orders(args.n)) + "\n"
    if args.output:
        with open(args.output, "w") as f:
            f.write(answer)
    else:
        print(answer, end="")


if __name__ == "__main__":
    main()
