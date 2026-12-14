"""Paths (permutations), their adjacency matrices, compatibility and extensions.

Vertices are 1-based (as in the paper); internally row/column v-1 stores vertex v.
"""
from . import f2


def adjacency(p):
    """Bit-packed adjacency matrix A_p of the path p(1)-p(2)-...-p(n)."""
    rows = [0] * len(p)
    for x, y in zip(p, p[1:]):
        rows[x - 1] |= 1 << (y - 1)
        rows[y - 1] |= 1 << (x - 1)
    return rows


def sum_matrix(p, q):
    """A_p + A_q over F_2."""
    return [x ^ y for x, y in zip(adjacency(p), adjacency(q))]


def compatible(p, q):
    """p ~ q: Q_p + Q_q is bent (n even: full rank) or near-bent (n odd: rank n-1)."""
    n = len(p)
    r = f2.rank(sum_matrix(p, q), n)
    return r == n if n % 2 == 0 else r == n - 1


def is_compatible_set(paths):
    """All pairs of distinct members are compatible."""
    return all(compatible(paths[i], paths[j])
               for i in range(len(paths)) for j in range(i + 1, len(paths)))


def endpoint_entries(p, q):
    """For compatible p, q of even length: (first, last) = entries of (A_p + A_q)^{-1} at the two
    first vertices and at the two last vertices; None if p and q are not compatible.

    For blocks these are (b, c); for seeds the second one is a.  In Theorem `thm:self-family`
    they are called (g, h)."""
    G = f2.inverse(sum_matrix(p, q))
    if G is None:
        return None
    return f2.entry(G, p[0] - 1, q[0] - 1), f2.entry(G, p[-1] - 1, q[-1] - 1)


def admissible(p, q):
    """(p, q) is admissible: compatible and g*h = 0 (needed for self-extendable block sets)."""
    e = endpoint_entries(p, q)
    return e is not None and e[0] * e[1] == 0


def translate(p, shift):
    return [x + shift for x in p]


def extend(seed, block, ell):
    """seed || (block + d) || (block + d + t) || ... with ell copies of the block (Section 4)."""
    out, d, t = list(seed), len(seed), len(block)
    for j in range(ell):
        out += translate(block, d + j * t)
    return out


def lift(p):
    """Attach the new vertex n+1 at the end of p (odd-dimensional lift, Proposition `prop:oddlift`)."""
    return list(p) + [len(p) + 1]
