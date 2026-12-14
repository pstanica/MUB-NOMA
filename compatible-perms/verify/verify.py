"""Verification script for 'Compatible permutations via Schur-complement extensions'.
All arithmetic is exact over F_2."""
import itertools
import numpy as np

def adj(p):
    t = len(p); A = np.zeros((t, t), dtype=np.uint8)
    for i in range(t - 1):
        a, b = p[i] - 1, p[i + 1] - 1; A[a, b] = A[b, a] = 1
    return A

def rank2(M):
    M = M.copy() % 2; n, m = M.shape; r = 0
    for c in range(m):
        piv = [i for i in range(r, n) if M[i, c]]
        if not piv: continue
        M[[r, piv[0]]] = M[[piv[0], r]]
        for i in range(n):
            if i != r and M[i, c]: M[i] ^= M[r]
        r += 1
    return r

def inv2(M):
    n = len(M); X = np.concatenate([M % 2, np.eye(n, dtype=np.uint8)], 1); r = 0
    for c in range(n):
        piv = [i for i in range(r, n) if X[i, c]]
        if not piv: return None
        X[[r, piv[0]]] = X[[piv[0], r]]
        for i in range(n):
            if i != r and X[i, c]: X[i] ^= X[r]
        r += 1
    return X[:, n:]

def compatible(p, q):
    n = len(p); r = rank2(adj(p) ^ adj(q))
    return r == n if n % 2 == 0 else r == n - 1

def is_compatible_set(S):
    return all(compatible(p, q) for p, q in itertools.combinations(S, 2))

def entries(p, q):
    """(first-endpoint entry, last-endpoint entry) of (A_p+A_q)^{-1}."""
    G = inv2(adj(p) ^ adj(q))
    return int(G[p[0] - 1, q[0] - 1]), int(G[p[-1] - 1, q[-1] - 1])

def concat(p, q):  # p || (q + len(p))
    return list(p) + [x + len(p) for x in q]

def mixed(p, rho, k):
    out = list(p)
    for _ in range(k): out = concat(out, rho)
    return out

def test_family(seeds, blocks):
    """Test of Theorem (mixed extension): returns list of pairs with b=1 and whether a=c=0 on them."""
    bad, b1 = [], []
    for i, j in itertools.combinations(range(len(seeds)), 2):
        a = entries(seeds[i], seeds[j])[1]
        b, c = entries(blocks[i], blocks[j])
        if b:
            b1.append((i + 1, j + 1))
            if a or c: bad.append((i + 1, j + 1))
    return b1, bad

if __name__ == "__main__":
    T4 = [[1,2,3,4],[1,3,4,2],[1,4,2,3],[2,1,4,3],[2,3,1,4],[3,1,2,4]]
    S6a = [[1,2,3,4,5,6],[1,5,3,2,6,4],[2,1,6,4,3,5],[5,4,2,1,3,6],
           [1,4,5,3,6,2],[2,5,6,1,4,3],[4,2,3,6,1,5],[3,2,5,1,4,6]]
    S6b = [[1,2,3,4,5,6],[1,3,6,2,5,4],[4,3,6,1,2,5],[1,4,6,5,3,2],
           [3,1,5,4,2,6],[2,6,1,4,5,3],[2,4,3,1,6,5],[5,1,4,2,3,6]]
    T8 = [[1,2,3,4,5,6,7,8],[1,4,2,8,3,7,5,6],[1,3,2,6,8,4,5,7],[1,5,7,2,8,4,6,3],
          [2,8,5,7,1,3,4,6],[2,5,4,1,6,8,7,3],[3,2,4,7,1,6,5,8],[4,3,5,2,6,1,8,7],
          [6,3,5,4,2,7,1,8],[6,1,5,2,3,8,4,7],[7,3,1,5,4,6,2,8]]
    print("== self-extension families: counts of (b,c) over pairs; need b*c=0")
    for name, S in [("t=4", T4), ("t=6 S1", S6a), ("t=6 S2", S6b), ("t=8", T8)]:
        assert is_compatible_set(S)
        cnt = {}
        for p, q in itertools.combinations(S, 2):
            cnt[entries(p, q)] = cnt.get(entries(p, q), 0) + 1
        print(name, dict(sorted(cnt.items())))
        for k in (2, 3):
            assert is_compatible_set([mixed(p, p, k - 1) for p in S]), (name, k)

    print("== worked example (dimension 6 seeds, length-4 blocks)")
    S = [[4,1,3,2,6,5],[1,3,6,5,2,4],[1,5,4,2,6,3],[3,4,6,2,1,5],[2,3,5,4,1,6],[2,6,1,5,3,4]]
    T = [[1,2,3,4],[3,1,2,4],[1,4,2,3],[2,3,1,4],[1,3,4,2],[2,1,4,3]]
    assert is_compatible_set(S) and is_compatible_set(T)
    for i, j in itertools.combinations(range(6), 2):
        a = entries(S[i], S[j])[1]; b, c = entries(T[i], T[j])
        print((i+1, j+1), (a, b, c), end="; ")
    print()
    print(test_family(S, T))

    print("== size-9 families")
    D6 = [[6,5,4,3,2,1],[4,6,5,2,3,1],[6,3,5,4,1,2],[5,6,3,1,4,2],[2,5,4,6,1,3],
          [3,2,6,5,1,4],[5,1,6,2,4,3],[3,5,1,2,4,6],[5,2,1,6,3,4]]
    B6 = [T8[i-1] for i in (1,3,5,2,8,10,7,11,4)]
    D10 = [[10,9,8,7,6,5,4,3,2,1],[1,3,2,5,6,4,8,7,10,9],[6,3,5,4,1,2,9,10,8,7],
           [9,7,8,2,4,1,3,6,5,10],[3,1,6,4,5,2,10,7,9,8],[7,10,3,2,6,5,1,4,8,9],
           [8,3,4,2,6,1,5,10,9,7],[10,8,9,3,5,1,2,4,6,7],[8,10,7,5,2,1,6,3,4,9]]
    B10 = [T8[i-1] for i in (1,3,6,9,7,8,4,2,5)]
    def pat(pi, p):
        rho = list(itertools.permutations([1,2,3,4]))[p // 5]; r = p % 5; n = len(pi)
        return [n + x for x in rho[:r]] + list(pi) + [n + x for x in rho[r:]]
    D12 = [pat(T8[s-1], p) for s, p in zip((2,3,4,5,6,8,9,10,11),(4,47,84,32,40,107,63,59,78))]
    B12 = [T8[i-1] for i in (4,6,2,5,10,9,1,11,3)]
    print("D12 =", D12)
    # dimension-10 seed = patterns applied to the dimension-6 seed (orientation check)
    O6 = [[1,2,3,4,5,6],[1,3,2,5,6,4],[2,1,4,5,3,6],[2,4,1,3,6,5],[2,5,4,6,1,3],
          [3,2,6,5,1,4],[3,4,2,6,1,5],[3,5,1,2,4,6],[4,3,6,1,2,5]]
    P10 = [pat(p, q) for p, q in zip(O6, (0,35,9,63,44,22,56,108,66))]
    print("D10 equals patterns up to reversal:",
          all(x == y or x == y[::-1] for x, y in zip(P10, D10)))
    for name, D, Bk in [("6", D6, B6), ("10", D10, B10), ("12", D12, B12)]:
        assert is_compatible_set(D) and is_compatible_set(Bk)
        b1, bad = test_family(D, Bk)
        print("seed dim", name, "b=1 pairs:", b1, "violations:", bad)
        for k in (1, 2, 3):
            assert is_compatible_set([mixed(p, r, k) for p, r in zip(D, Bk)]), (name, k)
        print("   direct rank check OK for k=1,2,3")
