"""Verify the three repeated-block constructions over GF(2). Run with Python 3."""
from itertools import combinations

# Each row contains the oriented seed path and its repeated eight-vertex block.
FAMILIES = {6: [([6, 5, 4, 3, 2, 1], [1, 2, 3, 4, 5, 6, 7, 8]),
     ([4, 6, 5, 2, 3, 1], [1, 3, 2, 6, 8, 4, 5, 7]),
     ([6, 3, 5, 4, 1, 2], [2, 8, 5, 7, 1, 3, 4, 6]),
     ([5, 6, 3, 1, 4, 2], [1, 4, 2, 8, 3, 7, 5, 6]),
     ([2, 5, 4, 6, 1, 3], [4, 3, 5, 2, 6, 1, 8, 7]),
     ([3, 2, 6, 5, 1, 4], [6, 1, 5, 2, 3, 8, 4, 7]),
     ([5, 1, 6, 2, 4, 3], [3, 2, 4, 7, 1, 6, 5, 8]),
     ([3, 5, 1, 2, 4, 6], [7, 3, 1, 5, 4, 6, 2, 8]),
     ([5, 2, 1, 6, 3, 4], [1, 5, 7, 2, 8, 4, 6, 3])],
 10: [([10, 9, 8, 7, 6, 5, 4, 3, 2, 1], [1, 2, 3, 4, 5, 6, 7, 8]),
      ([1, 3, 2, 5, 6, 4, 8, 7, 10, 9], [1, 3, 2, 6, 8, 4, 5, 7]),
      ([6, 3, 5, 4, 1, 2, 9, 10, 8, 7], [2, 5, 4, 1, 6, 8, 7, 3]),
      ([9, 7, 8, 2, 4, 1, 3, 6, 5, 10], [6, 3, 5, 4, 2, 7, 1, 8]),
      ([3, 1, 6, 4, 5, 2, 10, 7, 9, 8], [3, 2, 4, 7, 1, 6, 5, 8]),
      ([7, 10, 3, 2, 6, 5, 1, 4, 8, 9], [4, 3, 5, 2, 6, 1, 8, 7]),
      ([8, 3, 4, 2, 6, 1, 5, 10, 9, 7], [1, 5, 7, 2, 8, 4, 6, 3]),
      ([10, 8, 9, 3, 5, 1, 2, 4, 6, 7], [1, 4, 2, 8, 3, 7, 5, 6]),
      ([8, 10, 7, 5, 2, 1, 6, 3, 4, 9], [2, 8, 5, 7, 1, 3, 4, 6])],
 12: [([9, 10, 11, 12, 1, 4, 2, 8, 3, 7, 5, 6], [1, 5, 7, 2, 8, 4, 6, 3]),
      ([10, 11, 1, 3, 2, 6, 8, 4, 5, 7, 12, 9], [2, 5, 4, 1, 6, 8, 7, 3]),
      ([11, 12, 9, 10, 1, 5, 7, 2, 8, 4, 6, 3], [1, 4, 2, 8, 3, 7, 5, 6]),
      ([10, 9, 2, 8, 5, 7, 1, 3, 4, 6, 11, 12], [2, 8, 5, 7, 1, 3, 4, 6]),
      ([2, 5, 4, 1, 6, 8, 7, 3, 10, 11, 9, 12], [6, 1, 5, 2, 3, 8, 4, 7]),
      ([12, 10, 4, 3, 5, 2, 6, 1, 8, 7, 11, 9], [6, 3, 5, 4, 2, 7, 1, 8]),
      ([11, 9, 10, 6, 3, 5, 4, 2, 7, 1, 8, 12], [1, 2, 3, 4, 5, 6, 7, 8]),
      ([10, 12, 11, 9, 6, 1, 5, 2, 3, 8, 4, 7], [7, 3, 1, 5, 4, 6, 2, 8]),
      ([11, 10, 12, 7, 3, 1, 5, 4, 6, 2, 8, 9], [1, 3, 2, 6, 8, 4, 5, 7])]}


def adjacency(path):
    n = len(path)
    if sorted(path) != list(range(1, n + 1)):
        raise ValueError("Invalid path")
    matrix = [[0] * n for _ in path]
    for u, v in zip(path, path[1:]):
        matrix[u-1][v-1] = matrix[v-1][u-1] = 1
    return matrix


def add(A, B):
    return [[x ^ y for x, y in zip(a, b)] for a, b in zip(A, B)]


def inverse(A):
    n = len(A)
    rows = [a + [int(i == j) for j in range(n)] for i, a in enumerate(A)]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            raise ValueError("Singular matrix")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for j in range(n):
            if j != i and rows[j][i]:
                rows[j] = [x ^ y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def verify(n, family):
    if len(family) != 9:
        raise ValueError("Expected nine paths")
    marked = []
    for i, j in combinations(range(9), 2):
        p, r = family[i]
        q, s = family[j]
        Ainv = inverse(add(adjacency(p), adjacency(q)))
        B = add(adjacency(r), adjacency(s))
        Binv = inverse(B)
        a = Ainv[p[-1]-1][q[-1]-1]
        u, v = r[0]-1, s[0]-1
        b = Binv[r[-1]-1][s[-1]-1]
        g = Binv[u][v]
        C = [row[:] for row in B]
        C[u][v] ^= a
        C[v][u] ^= a
        Cinv = inverse(C)
        if n in (6, 10):
            # These are the only potentially nonzero entries of the two corrections.
            if u != v and Cinv[r[-1]-1][s[-1]-1] != a:
                raise ValueError((n, i+1, j+1, "fixed Schur complement failed"))
        elif g:
            marked.append((i+1, j+1))
            if a or b:
                raise ValueError((n, i+1, j+1, "scalar criterion failed"))
    if n == 12 and marked != [(1,2),(1,5),(2,6),(3,4),(4,6),(5,9),(6,7),(6,8),(7,8)]:
        raise ValueError("Dimension-12 marked pairs differ from the paper")
    print(f"Dimension {n}: all 36 pairs passed")


if __name__ == "__main__":
    for dimension, pairs in FAMILIES.items():
        verify(dimension, pairs)
