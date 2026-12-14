"""Exact search: all admissible 9-cycle orbits in S_10 (self-extension test), the full orbit graph,
and its maximum cliques.  Stage 'list' shards the scan; stage 'graph' builds edges for a shard of rows."""
import sys, itertools, json
from core import adjrows, inverse, act
g = {i: i % 9 + 1 for i in range(1, 10)}; g[10] = 10
pw = [{i: i for i in range(1, 11)}]
for _ in range(8): pw.append({i: g[pw[-1][i]] for i in range(1, 11)})
def ok(p, q):
    G = inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
    return G is not None and not ((G[p[0]-1] >> (q[0]-1) & 1) and (G[p[-1]-1] >> (q[-1]-1) & 1))
stage, shard, nsh = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
if stage == "list":
    out = set()
    for first in range(1, 11):
        if first % nsh != shard: continue
        for rest in itertools.permutations([x for x in range(1, 11) if x != first]):
            p = (first,) + rest
            if not ok(p, act(pw[1], p)): continue
            o = [act(pw[s], p) for s in range(9)]
            if all(ok(p, o[s]) for s in range(2, 5)): out.add(min(o))
    print(json.dumps(sorted(out)))
else:
    V = [tuple(x) for x in json.load(open("all9_V.json"))]
    orbs = [[act(pw[s], q) for s in range(9)] for q in V]
    E = []
    for i in range(shard, len(V), nsh):
        for j in range(i + 1, len(V)):
            if all(ok(V[i], x) for x in orbs[j]): E.append((i, j))
    print(json.dumps(E))
