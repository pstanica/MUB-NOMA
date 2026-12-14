"""Find gamma-invariant compatible sets in S_8, gamma = (1 2 3 4 5).
Usage: python3 find15.py self   (also require g*h=0: self-extendable, usable as blocks)
       python3 find15.py plain  (compatibility in dimension 8 only)"""
import itertools, sys, time, networkx as nx
from core import adjrows, inverse, act, perm_from_cycles
SELF = sys.argv[1] == "self"; t = 8
gam = perm_from_cycles(t, [[1, 2, 3, 4, 5]])
P = [{i: i for i in range(1, t+1)}]
for _ in range(4): P.append({i: gam[P[-1][i]] for i in P[-1]})       # gamma^0..gamma^4

def good(p, q):
    """compatible (sum nonsingular) and, if SELF, g*h = 0 at the endpoints"""
    G = inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
    if G is None: return False
    if not SELF: return True
    g = G[p[0]-1] >> (q[0]-1) & 1; h = G[p[-1]-1] >> (q[-1]-1) & 1
    return g * h == 0

T0 = time.time()
# Step 1: one representative per orbit (the lexicographically smallest member)
reps = [p for p in itertools.permutations(range(1, t+1)) if p == min(act(P[s], p) for s in range(5))]
# Step 2: admissible orbits: p compatible with gamma^s p, s = 1, 2 (s and -s give the same pair)
adm = [p for p in reps if all(good(p, act(P[s], p)) for s in (1, 2))]
# Step 3: orbit graph: O(p) -- O(q) iff p is good with every gamma^s q, s = 0..4
Gr = nx.Graph(); Gr.add_nodes_from(range(len(adm)))
for i, j in itertools.combinations(range(len(adm)), 2):
    if all(good(adm[i], act(P[s], adm[j])) for s in range(5)): Gr.add_edge(i, j)
# Step 4: maximum clique of orbits
best = max(nx.find_cliques(Gr), key=len)
fam = [act(P[s], adm[i]) for i in best for s in range(5)]
print(f"mode={'self-extendable' if SELF else 'plain'}: orbits {len(reps)}, admissible {len(adm)}, "
      f"edges {Gr.number_of_edges()}, max clique {len(best)} orbits -> {len(fam)} paths ({time.time()-T0:.0f}s)")
print("representatives:", [adm[i] for i in best])
# Step 5: independent check of all pairs
assert all(good(p, q) for p, q in itertools.combinations(fam, 2)); print("all", len(fam)*(len(fam)-1)//2, "pairs verified")
