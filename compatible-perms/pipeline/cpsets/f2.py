"""Exact linear algebra over F_2.

A square matrix of size n is stored as a list of n Python ints: bit j of row i is the entry (i, j).
This bit packing makes Gaussian elimination fast enough for the exhaustive searches (n <= 24).
"""


def inverse(rows):
    """Inverse of a square F_2 matrix given as bit-packed rows, or None if it is singular."""
    n = len(rows)
    # augment [M | I]: the identity occupies bits n..2n-1
    aug = [rows[i] | (1 << (n + i)) for i in range(n)]
    for col in range(n):
        piv = next((i for i in range(col, n) if aug[i] >> col & 1), None)
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        for i in range(n):
            if i != col and aug[i] >> col & 1:
                aug[i] ^= aug[col]
    return [r >> n for r in aug]


def rank(rows, ncols):
    """Rank of an F_2 matrix with the given number of columns."""
    m = list(rows)
    r = 0
    for col in range(ncols):
        piv = next((i for i in range(r, len(m)) if m[i] >> col & 1), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        for i in range(len(m)):
            if i != r and m[i] >> col & 1:
                m[i] ^= m[r]
        r += 1
    return r


def entry(rows, i, j):
    """Entry (i, j) of a bit-packed matrix (0-based indices)."""
    return rows[i] >> j & 1
