import itertools, sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from verify import compatible, is_compatible_set, entries, mixed, adj, inv2, rank2

P = {8: [[8,1,5,7,4,6,3,2],[1,7,4,2,6,5,8,3],[1,6,7,4,8,3,5,2]],
     10:[[6,3,1,7,2,9,5,8,10,4],[1,4,3,7,6,8,9,2,10,5],[9,2,1,3,10,5,6,8,7,4]],
     12:[[11,7,8,12,5,6,1,4,3,2,10,9],[2,8,12,4,6,7,11,10,3,5,9,1],[7,6,8,9,3,5,12,2,1,11,4,10]],
     14:[[5,10,8,14,6,4,12,9,7,2,3,11,13,1],[2,8,6,4,13,1,11,3,9,12,10,14,5,7],[13,4,10,1,9,7,12,3,5,6,11,14,2,8]]}

def g(d):
    m = {x: x for x in range(1, d+1)}
    for c in ([1,2,3,4,5],) + (([6,7,8,9,10],) if d >= 10 else ()):
        for a, b in zip(c, c[1:] + c[:1]): m[a] = b
    return m
def act(m, p, u):
    for _ in range(u): p = [m[x] for x in p]
    return p
def orbit(d):
    m = g(d); return [act(m, P[d][i], u) for i in range(3) for u in range(5)]  # index (i,u) -> 5i+u

for d in P: assert all(sorted(p) == list(range(1, d+1)) for p in P[d]), d
blocks = orbit(8)
print("block set distinct & compatible:", len({tuple(b) for b in blocks}) == 15, is_compatible_set(blocks))
# claimed b=1 list, computed via representatives (i, j, h)
claimed = {(1,2,1),(1,2,4),(1,3,0),(1,3,1),(1,3,4),(2,2,1),(2,2,2),(2,3,1)}
m8 = g(8); found = set()
for i in range(3):
    for j in range(i, 3):
        for h in ((1, 2) if i == j else range(5)):
            if entries(P[8][i], act(m8, P[8][j], h))[0]: found.add((i+1, j+1, h))
print("b=1 representatives match claim:", found == claimed, sorted(found))
for d in P:
    S = orbit(d)
    ok = len({tuple(p) for p in S}) == 15 and is_compatible_set(S)
    # full test over all 105 pairs (no symmetry shortcut)
    bad = [(x, y) for x, y in itertools.combinations(range(15), 2)
           if entries(blocks[x], blocks[y])[0] and (entries(S[x], S[y])[1] or entries(blocks[x], blocks[y])[1])]
    direct = all(is_compatible_set([mixed(p, r, k) for p, r in zip(S, blocks)]) for k in (1, 2))
    print(f"d={d}: seed distinct&compatible={ok}, violations of ab=bc=0: {bad}, direct rank check k=1,2: {direct}")
# symmetry claim: entries depend only on (i,j,h)
for d in P:
    S, m = orbit(d), g(d); okk = True
    for x, y in itertools.combinations(range(15), 2):
        (i, u), (j, v) = divmod(x, 5), divmod(y, 5)
        rep = (entries(P[d][i], act(m, P[d][j], (v - u) % 5))[1], compatible(P[d][i], act(m, P[d][j], (v - u) % 5)))
        okk &= rep == (entries(S[x], S[y])[1], compatible(S[x], S[y]))
    print(f"d={d}: orbit reduction consistent: {okk}")
