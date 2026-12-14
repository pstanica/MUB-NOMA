"""Build seeds in dimension n0+m from an ordered 18-path family in dimension n0 by attaching m new
vertices to the ends of each member (all extensions Ext^r_rho, rho in S_m, 0<=r<=m), chosen per member
by backtracking so that the new family is pairwise compatible and a = 0 wherever the blocks have b = 1.
Usage: ext_seeds.py base.json m out.json"""
import sys, json, itertools, time
from core import adjrows, inverse, act
base = [tuple(p) for p in json.load(open(sys.argv[1]))]; m = int(sys.argv[2]); n0 = len(base[0]); L = len(base)
g = {i: i % 9 + 1 for i in range(1, 10)}; g[10] = 10
BR = [[10, 5, 7, 6, 8, 4, 9, 3, 2, 1], [8, 4, 10, 9, 7, 6, 3, 2, 5, 1]]
blocks = []
for r in BR:
    p = tuple(r)
    for _ in range(9): blocks.append(p); p = tuple(g[x] for x in p)
def inv(p, q): return inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
bflag = {}
for i, j in itertools.combinations(range(L), 2):
    G = inv(blocks[i], blocks[j]); bflag[(i, j)] = G[blocks[i][0]-1] >> (blocks[j][0]-1) & 1
pats = [(rho, r) for rho in itertools.permutations(range(1, m+1)) for r in range(m+1)]
def ext(p, pat):
    rho, r = pat; return tuple(n0 + x for x in rho[:r]) + p + tuple(n0 + x for x in rho[r:])
E = [[ext(b, pt) for b in (base[i], base[i][::-1]) for pt in pats] for i in range(L)]
pats = pats * 2
T0 = time.time()
ok = {}
for i, j in itertools.combinations(range(L), 2):
    for x in range(len(pats)):
        for y in range(len(pats)):
            p, q = E[i][x], E[j][y]; G = inv(p, q)
            ok[(i, j, x, y)] = G is not None and not (bflag[(i, j)] and (G[p[-1]-1] >> (q[-1]-1) & 1))
print(f"pair tables built ({time.time()-T0:.0f}s), {len(pats)} patterns", flush=True)
dom = {i: list(range(len(pats))) for i in range(L)}
def bt(k, choice, dom):
    if k == L: return choice
    for x in dom[k]:
        nd = {j: [y for y in dom[j] if ok[(k, j, x, y)]] for j in range(k+1, L)}
        if all(nd[j] for j in nd):
            res = bt(k+1, choice + [x], {**dom, **nd})
            if res: return res
    return None
sol = bt(0, [], dom)
if sol:
    seeds = [list(E[i][x]) for i, x in enumerate(sol)]
    json.dump(seeds, open(sys.argv[3], 'w')); print("FOUND", seeds, f"({time.time()-T0:.0f}s)")
else: print("no solution")
