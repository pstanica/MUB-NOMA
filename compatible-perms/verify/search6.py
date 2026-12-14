import itertools, networkx as nx, sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from verify import compatible, entries
P = list(itertools.permutations(range(1, 7)))
# M(6): paths up to reversal
paths = [p for p in P if p[0] < p[-1]]
G = nx.Graph(); G.add_nodes_from(paths)
for p, q in itertools.combinations(paths, 2):
    if compatible(p, q): G.add_edge(p, q)
print("M(6) =", max(len(c) for c in nx.find_cliques(G)))
# self-extension: oriented permutations, edge iff compatible and b*c = 0
H = nx.Graph(); H.add_nodes_from(P)
for p, q in itertools.combinations(P, 2):
    if compatible(p, q):
        b, c = entries(p, q)
        if b * c == 0: H.add_edge(p, q)
cl = [c for c in nx.find_cliques(H)]
m = max(len(c) for c in cl); print("max self-extendable family t=6:", m,
      "number of maximum cliques:", sum(len(c) == m for c in cl))
maxc = [frozenset(c) for c in cl if len(c) == m]
def canon(F):
    best = None
    for rev in (False, True):
        G2 = [p[::-1] if rev else p for p in F]
        for p in G2:
            inv = {v: i+1 for i, v in enumerate(p)}
            img = sorted(tuple(inv[x] for x in q) for q in G2)
            if best is None or img < best: best = img
    return tuple(best)
orb = {canon(F) for F in maxc}
print("classes under relabelling + global reversal:", len(orb))
S1 = [[1,2,3,4,5,6],[1,5,3,2,6,4],[2,1,6,4,3,5],[5,4,2,1,3,6],[1,4,5,3,6,2],[2,5,6,1,4,3],[4,2,3,6,1,5],[3,2,5,1,4,6]]
S2 = [[1,2,3,4,5,6],[1,3,6,2,5,4],[4,3,6,1,2,5],[1,4,6,5,3,2],[3,1,5,4,2,6],[2,6,1,4,5,3],[2,4,3,1,6,5],[5,1,4,2,3,6]]
c1, c2 = canon([tuple(p) for p in S1]), canon([tuple(p) for p in S2])
print("S1,S2 distinct classes:", c1 != c2, "both present:", c1 in orb, c2 in orb)
I = (1,2,3,4,5,6)
withI = [F for F in maxc if I in F]
print("maximum families containing I_6:", len(withI))
inv = lambda F: frozenset(tuple(7 - x for x in p[::-1]) for p in F)
cls = {min(tuple(sorted(F)), tuple(sorted(inv(F)))) for F in withI}
print("up to x->7-x with reversal:", len(cls))
print("S1 in:", frozenset(map(tuple,S1)) in withI, "S2 in:", frozenset(map(tuple,S2)) in withI,
      "S2 = image of S1:", inv(frozenset(map(tuple,S1))) == frozenset(map(tuple,S2)))
