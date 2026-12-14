"""Seed search for the 18-path block set in S_10 (two 9-cycle orbits).
Seeds in S_d: two orbits under the 9-cycle (1..9) on d labels; seed orbit i is matched to block orbit i
with the same exponent.  Conditions: seeds pairwise compatible, and a = 0 wherever the blocks have b = 1.
Usage: seeds9.py d seconds rngseed"""
import sys, json, random, time
from core import adjrows, inverse, act
d, SECS, rs = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); CYC = json.loads(sys.argv[4])
def cyc(n):
    m = {i: i for i in range(1, n+1)}
    for c in (CYC if n == d else [list(range(1, 10))]):
        for a, b in zip(c, c[1:] + c[:1]): m[a] = b
    return m
def powers(n):
    m = cyc(n); P = [{i: i for i in range(1, n+1)}]
    for _ in range(8): P.append({i: m[P[-1][i]] for i in range(1, n+1)})
    return P
P10, Pd = powers(10), powers(d)
B = [tuple(x) for x in json.load(open('blocks9.json'))]
def inv_of(p, q): return inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
bm = {}
for i in range(2):
    for j in range(2):
        for s in range(9):
            if i == j and s == 0: continue
            G = inv_of(B[i], act(P10[s], B[j])); q = act(P10[s], B[j])
            bm[(i, j, s)] = G[B[i][0]-1] >> (q[0]-1) & 1
def ok(p, q, need_a0):
    G = inv_of(p, q)
    if G is None: return False
    return not (need_a0 and (G[p[-1]-1] >> (q[-1]-1) & 1))
def valid(i, p):
    o = [act(Pd[s], p) for s in range(9)]
    return len(set(o)) == 9 and all(ok(p, o[s], bm[(i, i, s)]) for s in range(1, 5))
def cross(p, q): return all(ok(p, act(Pd[s], q), bm[(0, 1, s)]) for s in range(9))
rng = random.Random(rs); T0 = time.time(); labels = list(range(1, d+1))
pools = [[], []]; checked = 0
while time.time() - T0 < SECS:
    p = labels[:]; rng.shuffle(p); p = tuple(p)
    for i in range(2):
        if valid(i, p):
            pools[i].append(p)
            others = pools[1-i]
            for q in others:
                checked += 1
                pair = (p, q) if i == 0 else (q, p)
                if cross(*pair):
                    print(json.dumps({"d": d, "seeds": [list(pair[0]), list(pair[1])],
                                      "pools": [len(pools[0]), len(pools[1])], "secs": round(time.time()-T0)}), flush=True)
                    sys.exit(0)
print(json.dumps({"d": d, "seeds": None, "pools": [len(pools[0]), len(pools[1])], "cross_checked": checked}), flush=True)
