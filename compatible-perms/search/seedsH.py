"""Seeds for the 18-path S_10 block set using the order-3 subgroup H = <gamma^3>.
Blocks: 6 H-orbits {h^t beta_k}, beta_k = gamma^r B_i (k=(i,r)), h = gamma^3.  Seeds: 6 orbits {h_d^t sigma_k}
under an order-3 relabelling h_d of d labels; seed (k,t) is matched with block (k,t).
Conditions: seeds compatible; a = 0 wherever the blocks have b = 1.  Usage: seedsH.py d secs seed 'cycles'"""
import sys, json, random, time
from core import adjrows, inverse, act
d, SECS, rs, CYC = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), json.loads(sys.argv[4])
g10 = {i: i % 9 + 1 for i in range(1, 10)}; g10[10] = 10
def powmap(m, e, n):
    r = {i: i for i in range(1, n+1)}
    for _ in range(e): r = {i: m[r[i]] for i in r}
    return r
h10 = powmap(g10, 3, 10)
hd = {i: i for i in range(1, d+1)}
for c in CYC:
    for a, b in zip(c, c[1:] + c[:1]): hd[a] = b
H10 = [powmap(h10, t, 10) for t in range(3)]; Hd = [powmap(hd, t, d) for t in range(3)]
BR = [(10, 5, 7, 6, 8, 4, 9, 3, 2, 1), (8, 4, 10, 9, 7, 6, 3, 2, 5, 1)]
beta = [act(powmap(g10, r, 10), BR[i]) for i in range(2) for r in range(3)]       # 6 classes
K = len(beta)
def inv(p, q): return inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
bm = {}
for k in range(K):
    for l in range(K):
        for t in range(3):
            if k == l and t == 0: continue
            q = act(H10[t], beta[l]); G = inv(beta[k], q)
            assert G is not None and not ((G[beta[k][0]-1] >> (q[0]-1) & 1) and (G[beta[k][-1]-1] >> (q[-1]-1) & 1))
            bm[(k, l, t)] = G[beta[k][0]-1] >> (q[0]-1) & 1
def ok(p, q, a0):
    G = inv(p, q)
    return G is not None and not (a0 and (G[p[-1]-1] >> (q[-1]-1) & 1))
def valid(k, p):
    o = [act(Hd[t], p) for t in range(3)]
    return len(set(o)) == 3 and ok(p, o[1], bm[(k, k, 1)])
def cross(k, p, l, q): return all(ok(p, act(Hd[t], q), bm[(k, l, t)]) for t in range(3))
rng = random.Random(rs); T0 = time.time(); labels = list(range(1, d+1))
POOL = int(sys.argv[5]) if len(sys.argv) > 5 else 4000; pools = [[] for _ in range(K)]
while min(len(x) for x in pools) < POOL and time.time() - T0 < SECS / 4:
    p = labels[:]; rng.shuffle(p); p = tuple(p)
    for k in range(K):
        if len(pools[k]) < POOL and valid(k, p): pools[k].append(p)
print(f"d={d}: pools {[len(x) for x in pools]} ({time.time()-T0:.0f}s)", flush=True)
order = list(range(K))
def bt(idx, chosen, cand):
    if time.time() - T0 > SECS: return None
    if idx == K: return chosen
    k = order[idx]; C = cand[k][:]; rng.shuffle(C)
    for p in (C if idx else C[:2000]):
        newc = dict(cand); good = True
        for l in order[idx+1:]:
            newc[l] = [q for q in cand[l] if cross(k, p, l, q)]
            if not newc[l]: good = False; break
        if good:
            r = bt(idx+1, {**chosen, k: p}, newc)
            if r: return r
    return None
res = bt(0, {}, {k: pools[k] for k in range(K)})
if res:
    fam = [list(act(Hd[t], res[k])) for k in range(K) for t in range(3)]
    print(json.dumps({"d": d, "cycles": CYC, "reps": [list(res[k]) for k in range(K)], "family": fam,
                      "secs": round(time.time()-T0)}), flush=True)
else: print(json.dumps({"d": d, "found": False}), flush=True)
