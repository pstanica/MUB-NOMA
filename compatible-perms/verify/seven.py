"""Verify the compatible set of 28 permutations in S_7 (Corollary cor:uniform15).

The set consists of the seven translates under g = (1 2 3 4 5 6 7) of four representatives.
For odd n, compatibility means rank(A_p + A_q) = n - 1 over F_2 (near-bent sum).
Checks: the 28 permutations are distinct, all 378 pairs are compatible, and the
orbit reduction to 6*7 + 4*3 = 54 comparisons agrees with the full check."""
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import compatible

REPS = [[1, 6, 7, 2, 5, 3, 4], [1, 4, 5, 7, 2, 3, 6], [1, 2, 7, 4, 6, 5, 3], [1, 2, 5, 4, 3, 6, 7]]

def g(p):
    return [v % 7 + 1 for v in p]

def power(p, h):
    for _ in range(h):
        p = g(p)
    return p

def main():
    family = [power(r, h) for r in REPS for h in range(7)]
    distinct = len({tuple(p) for p in family}) == 28
    full = all(compatible(p, q) for p, q in itertools.combinations(family, 2))
    reduced = [compatible(REPS[i], power(REPS[j], h)) for i, j in itertools.combinations(range(4), 2) for h in range(7)]
    reduced += [compatible(r, power(r, h)) for r in REPS for h in (1, 2, 3)]
    print(f"n=7: 28 distinct permutations: {distinct}")
    print(f"     all {28 * 27 // 2} pairs compatible (rank 6): {full}")
    print(f"     orbit reduction: {len(reduced)} comparisons, all pass: {all(reduced)}")
    return distinct and full and all(reduced)

if __name__ == "__main__":
    sys.exit(0 if main() else 1)
