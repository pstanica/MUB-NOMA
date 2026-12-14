"""All 9-cycle orbits in S_10 compatible (self-extension test) with a given start orbit. Shard by first entry."""
import sys, itertools, json
from core import adjrows, inverse, act
start = tuple(json.loads(sys.argv[1])); shard = int(sys.argv[2]); nsh = int(sys.argv[3])
g = {i: i % 9 + 1 for i in range(1, 10)}; g[10] = 10
pw = [{i: i for i in range(1, 11)}]
for _ in range(8): pw.append({i: g[pw[-1][i]] for i in range(1, 11)})
def ok(p, q):
    G = inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
    return G is not None and not ((G[p[0]-1] >> (q[0]-1) & 1) and (G[p[-1]-1] >> (q[-1]-1) & 1))
S = [act(pw[s], start) for s in range(9)]
out = set()
for first in range(1, 11):
    if first % nsh != shard: continue
    for rest in itertools.permutations([x for x in range(1, 11) if x != first]):
        p = (first,) + rest
        if not all(ok(x, p) for x in S): continue
        o = [act(pw[s], p) for s in range(9)]
        if all(ok(p, o[s]) for s in range(1, 5)): out.add(min(o))
print(json.dumps(sorted(out)))
