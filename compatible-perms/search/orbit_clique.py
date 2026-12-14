"""Sample a pool of valid orbit representatives, build the orbit graph, take maximum cliques.
Usage: orbit_clique.py t cycles poolsize seed"""
import random, sys, time, json, itertools, networkx as nx
from core import *
t = int(sys.argv[1]); cycles = json.loads(sys.argv[2]); N = int(sys.argv[3]); rs = int(sys.argv[4])
m = perm_from_cycles(t, cycles)
order = 1; x = act(m, tuple(range(1, t+1)))
while x != tuple(range(1, t+1)): x = act(m, x); order += 1
P = [{i: i for i in range(1, t+1)}]
for _ in range(order-1): P.append({i: m[P[-1][i]] for i in P[-1]})
rng = random.Random(rs)
def ok(p, q, Rp=None):
    r = pair(p, q, Rp); return r is not None and r[0]*r[1] == 0
def valid(p):
    orb = [act(P[s], p) for s in range(order)]
    return len(set(orb)) == order and all(ok(p, orb[s]) for s in range(1, order // 2 + 1))
labels = list(range(1, t+1)); pool = []; T0 = time.time()
while len(pool) < N:
    p = labels[:]; rng.shuffle(p); p = tuple(p)
    if valid(p): pool.append(p)
orbs = [[act(P[s], p) for s in range(order)] for p in pool]
R = [adjrows(p) for p in pool]
G = nx.Graph(); G.add_nodes_from(range(N))
for i, j in itertools.combinations(range(N), 2):
    if all(ok(pool[i], q, R[i]) for q in orbs[j]): G.add_edge(i, j)
cl = max(nx.find_cliques(G), key=len)
print(f"t={t} {cycles} order {order} pool {N}: edges {G.number_of_edges()}, max {len(cl)} orbits = {len(cl)*order} "
      f"({time.time()-T0:.0f}s) reps {[pool[i] for i in cl]}", flush=True)
