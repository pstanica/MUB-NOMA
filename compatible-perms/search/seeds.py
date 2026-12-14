"""Find orbit seeds in S_d compatible with a given orbit block set in S_8.
Blocks: reps B[0..r-1] under gamma8 (order m). Seeds: reps under gamma_d (same order m).
Need: seeds pairwise compatible, and a=0 (last-endpoint entry) wherever the blocks have b=1."""
import itertools, random, sys, time
from core import *

def powers(m, order, t):
    P = [{i: i for i in range(1, t+1)}]
    for _ in range(order-1): P.append({i: m[P[-1][i]] for i in P[-1]})
    return P

def block_b(B, P8, order):
    """bmat[(i,j,s)] = b-entry for block pair (B_i, gamma^s B_j)."""
    out = {}
    for i, j in itertools.product(range(len(B)), repeat=2):
        for s in range(order):
            if i == j and s == 0: continue
            r = pair(B[i], act(P8[s], B[j])); assert r is not None and r[0]*r[1] == 0
            out[(i, j, s)] = r[0]
    return out

def ok_pair(p, q, need_a0):
    R = [x ^ y for x, y in zip(adjrows(p), adjrows(q))]
    G = inverse(R)
    if G is None: return False
    return not (need_a0 and (G[p[-1]-1] >> (q[-1]-1) & 1))

def search(B, cyc8, cycd, d, tries=200000, seed=1):
    rng = random.Random(seed); order = len(B and powers(perm_from_cycles(8, cyc8), 1, 8)) or 0
    m8 = perm_from_cycles(8, cyc8); md = perm_from_cycles(d, cycd)
    order = 1; x = act(m8, tuple(range(1, 9)))
    while x != tuple(range(1, 9)): x = act(m8, x); order += 1
    P8, Pd = powers(m8, order, 8), powers(md, order, d)
    bm = block_b(B, P8, order); r = len(B)
    def internal(i, p):
        orb = [act(Pd[s], p) for s in range(order)]
        if len(set(orb)) < order: return False
        return all(ok_pair(p, orb[s], bm[(i, i, s)]) for s in range(1, order))
    def cross(i, p, j, q):  # seed reps p (class i), q (class j)
        return all(ok_pair(p, act(Pd[s], q), bm[(i, j, s)]) for s in range(order))
    T0 = time.time(); labels = list(range(1, d+1))
    pools = [[] for _ in range(r)]
    for it in range(tries):
        p = labels[:]; rng.shuffle(p); p = tuple(p)
        for i in range(r):
            if internal(i, p): pools[i].append(p)
    print(f"d={d}: pool sizes {[len(x) for x in pools]} ({time.time()-T0:.0f}s)", flush=True)
    # backtracking over classes
    def bt(k, chosen):
        if k == r: return chosen
        for q in pools[k]:
            if all(cross(i, chosen[i], k, q) for i in range(k)):
                res = bt(k+1, chosen + [q])
                if res: return res
        return None
    res = bt(0, [])
    print(f"d={d}: {'FOUND ' + str(res) if res else 'none'} ({time.time()-T0:.0f}s)", flush=True)
    return res, Pd, P8, order
