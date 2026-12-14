"""Sweep relabelling groups <gamma> of S_t for gamma-invariant self-extendable block sets
(pairwise compatible, g*h = 0) with more than 15 paths.
Usage: sweep_groups.py t secs_per_group 'json list of cycle lists' ..."""
import sys, json, time, random, itertools, networkx as nx
from core import adjrows, inverse, act, perm_from_cycles

t = int(sys.argv[1]); SECS = float(sys.argv[2]); specs = [json.loads(a) for a in sys.argv[3:]]

def ok(p, q):
    G = inverse([x ^ y for x, y in zip(adjrows(p), adjrows(q))])
    if G is None: return False
    return not ((G[p[0]-1] >> (q[0]-1) & 1) and (G[p[-1]-1] >> (q[-1]-1) & 1))

def run(cycles, rs=0):
    m = perm_from_cycles(t, cycles); idt = tuple(range(1, t+1))
    pw = [dict(zip(idt, idt))]
    while True:
        nxt = {i: m[pw[-1][i]] for i in idt}
        if tuple(nxt[i] for i in idt) == idt: break
        pw.append(nxt)
    order = len(pw); rng = random.Random(rs); T0 = time.time()
    def orb(p): return [act(pw[s], p) for s in range(order)]
    def valid(p):
        o = orb(p)
        return len(set(o)) == order and all(ok(p, o[s]) for s in range(1, order // 2 + 1))
    def cross(p, q): return all(ok(p, x) for x in orb(q))
    pool, tried = [], 0
    while time.time() - T0 < SECS / 2 and len(pool) < 1500:
        p = list(idt); rng.shuffle(p); p = tuple(p); tried += 1
        if valid(p): pool.append(p)
    rate = len(pool) / max(tried, 1)
    best = [pool[0]] if pool else []
    if len(pool) > 1:
        G = nx.Graph(); G.add_nodes_from(range(len(pool)))
        for i, j in itertools.combinations(range(len(pool)), 2):
            if time.time() - T0 > SECS: break
            if cross(pool[i], pool[j]): G.add_edge(i, j)
        cl = max(nx.find_cliques(G), key=len)
        best = [pool[i] for i in cl]
    size = len(best) * order
    print(f"{cycles}: order {order}, valid-orbit rate {rate:.4f} ({len(pool)} found), "
          f"best {len(best)} orbits = {size} paths ({time.time()-T0:.0f}s)"
          + (f"  reps {best}" if size > 15 else ""), flush=True)

for c in specs: run(c)
