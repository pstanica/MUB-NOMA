import itertools, sys, time, networkx as nx
from core import *
t = 8
groups = {
 "7-cycle":      [[1,2,3,4,5,6,7]],
 "5-cycle":      [[1,2,3,4,5]],
 "(123)(45678)": [[1,2,3],[4,5,6,7,8]],
 "(1234)(5678)": [[1,2,3,4],[5,6,7,8]],
 "(123)(456)":   [[1,2,3],[4,5,6]],
 "(1234567)+":   [[1,2,3,4,5,6,7]],
}
def run(name, cycles, cap=None):
    T0 = time.time(); m = perm_from_cycles(t, cycles)
    order = 1; x = act(m, tuple(range(1, t+1)))
    while x != tuple(range(1, t+1)): x = act(m, x); order += 1
    pows = [None]*order; cur = {i: i for i in range(1, t+1)}
    for s in range(order): pows[s] = dict(cur); cur = {i: m[cur[i]] for i in cur}
    seen, reps = set(), []
    for p in itertools.permutations(range(1, t+1)):
        if p in seen: continue
        orb = [act(pows[s], p) for s in range(order)]
        seen.update(orb)
        if len(set(orb)) < order: continue        # require free orbit
        ok = True
        for s in range(1, order // 2 + 1):
            r = pair(p, orb[s])
            if r is None or r[0] * r[1]: ok = False; break
        if ok: reps.append((p, orb))
    G = nx.Graph(); G.add_nodes_from(range(len(reps)))
    R = [adjrows(p) for p, _ in reps]
    for i, j in itertools.combinations(range(len(reps)), 2):
        p = reps[i][0]; good = True
        for q in reps[j][1]:
            r = pair(p, q, R[i], None)
            if r is None or r[0]*r[1]: good = False; break
        if good: G.add_edge(i, j)
    best = max(nx.find_cliques(G), key=len) if len(reps) else []
    print(f"{name}: order {order}, valid orbits {len(reps)}, edges {G.number_of_edges()}, "
          f"max orbits {len(best)} -> size {len(best)*order}  ({time.time()-T0:.0f}s)", flush=True)
    return [reps[i][0] for i in best], order
if __name__ == "__main__":
    for name in sys.argv[1:]:
        best, order = run(name, groups[name]); print("   reps:", best)
