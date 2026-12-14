"""For a start orbit rep p0 in S_t, find ALL valid orbits compatible with it, then the exact max clique
containing p0. Usage: local_exh.py t cycles shard nshards start_seed"""
import itertools, sys, json, time, random, networkx as nx
from core import *
t = int(sys.argv[1]); cycles = json.loads(sys.argv[2]); rs = int(sys.argv[3])
m = perm_from_cycles(t, cycles)
order = 1; x = act(m, tuple(range(1, t+1)))
while x != tuple(range(1, t+1)): x = act(m, x); order += 1
P = [{i: i for i in range(1, t+1)}]
for _ in range(order-1): P.append({i: m[P[-1][i]] for i in P[-1]})
def ok(p, q, Rp=None):
    r = pair(p, q, Rp); return r is not None and r[0]*r[1] == 0
def valid(p):
    orb = [act(P[s], p) for s in range(order)]
    return len(set(orb)) == order and all(ok(p, orb[s]) for s in range(1, order // 2 + 1))
rng = random.Random(rs); labels = list(range(1, t+1))
while True:
    p0 = labels[:]; rng.shuffle(p0); p0 = tuple(p0)
    if valid(p0): break
orb0 = [act(P[s], p0) for s in range(order)]; R0 = [adjrows(q) for q in orb0]
T0 = time.time(); nbrs = []
for p in itertools.permutations(labels):
    orb = [act(P[s], p) for s in range(order)]
    if p != min(orb): continue
    Rp = adjrows(p)
    if not all(ok(q, p, Rq) for q, Rq in zip(orb0, R0)): continue   # p vs every member of orbit(p0)
    if valid(p): nbrs.append(p)
G = nx.Graph(); G.add_nodes_from(range(len(nbrs)))
orbs = [[act(P[s], q) for s in range(order)] for q in nbrs]
for i, j in itertools.combinations(range(len(nbrs)), 2):
    Ri = adjrows(nbrs[i])
    if all(ok(nbrs[i], q, Ri) for q in orbs[j]): G.add_edge(i, j)
cl = max(nx.find_cliques(G), key=len) if nbrs else []
print(f"start {p0}: {len(nbrs)} compatible orbits, {G.number_of_edges()} edges, "
      f"max clique incl. start = {len(cl)+1} orbits = {(len(cl)+1)*order} paths ({time.time()-T0:.0f}s) "
      f"reps {[p0]+[nbrs[i] for i in cl]}", flush=True)
