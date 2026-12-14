"""Exhaustive search for self-extendable block sets invariant under a cyclic relabelling
(Corollary `cor:orbit-graph`).

Steps:
  1. list one representative per admissible orbit (condition (i) with the admissibility test);
  2. build the orbit graph (condition (ii));
  3. take all maximum cliques;
  4. choose the block set and orientation with the fewest pairs b = 1
     (reversing all blocks swaps b and c; fewer b = 1 pairs means fewer constraints on the seeds).
The scans are split over worker processes by the value of p(1).
"""
import itertools
from multiprocessing import Pool

import networkx as nx

from .orbits import Relabelling, internal_ok, cross_ok, expand
from .paths import admissible, endpoint_entries


def _list_shard(args):
    n, cycles, firsts = args
    rel = Relabelling(n, cycles)
    found = []
    for first in firsts:
        rest = [v for v in range(1, n + 1) if v != first]
        for tail in itertools.permutations(rest):
            p = (first,) + tail
            # cheap test first: most permutations already fail against omega p
            if not admissible(p, rel.act(1, p)):
                continue
            orb = rel.orbit(p)
            if p != min(orb):                      # keep one representative per orbit
                continue
            if internal_ok(rel, p, admissible):
                found.append(p)
    return found


def _edge_shard(args):
    n, cycles, reps, rows = args
    rel = Relabelling(n, cycles)
    return [(i, j) for i in rows for j in range(i + 1, len(reps))
            if cross_ok(rel, reps[i], reps[j], admissible)]


def admissible_orbits(n, cycles, workers=4):
    """Representatives of all admissible orbits (condition (i)), sorted."""
    shards = [(n, cycles, [f for f in range(1, n + 1) if f % workers == w]) for w in range(workers)]
    with Pool(workers) as pool:
        reps = sorted(p for part in pool.map(_list_shard, shards) for p in part)
    return reps


def orbit_graph(n, cycles, reps, workers=4):
    """Edges of the orbit graph on the given representatives (condition (ii))."""
    shards = [(n, cycles, reps, range(w, len(reps), workers)) for w in range(workers)]
    with Pool(workers) as pool:
        return [e for part in pool.map(_edge_shard, shards) for e in part]


def maximum_cliques(num_nodes, edges):
    """All maximum cliques of the orbit graph."""
    g = nx.Graph()
    g.add_nodes_from(range(num_nodes))
    g.add_edges_from(edges)
    cliques = list(nx.find_cliques(g))
    best = max(len(c) for c in cliques)
    return [sorted(c) for c in cliques if len(c) == best]


def count_b_ones(family):
    """Number of pairs of the family with b = 1 (first-endpoint entry)."""
    return sum(endpoint_entries(p, q)[0] for p, q in itertools.combinations(family, 2))


def choose_block_set(rel, reps, cliques):
    """Among all maximum cliques and both orientations, the block set with fewest b = 1 pairs.
    Ties are broken by the sorted representatives, so the choice is deterministic."""
    best = None
    for c in cliques:
        for reverse in (False, True):
            r = [tuple(reps[i][::-1]) if reverse else tuple(reps[i]) for i in c]
            key = (count_b_ones(expand(rel, r)), sorted(r))
            if best is None or key < best[0]:
                best = (key, r)
    return best[1], best[0][0]


def search_blocks(n, cycles, workers=4, log=print):
    """Full exhaustive block search under <omega>; returns a summary dictionary."""
    rel = Relabelling(n, cycles)
    reps = admissible_orbits(n, cycles, workers)
    log(f"  S_{n}, omega = {cycles}: {len(reps)} admissible orbits")
    edges = orbit_graph(n, cycles, reps, workers)
    cliques = maximum_cliques(len(reps), edges)
    size = len(cliques[0]) * rel.order
    log(f"  orbit graph: {len(edges)} edges; maximum clique {len(cliques[0])} orbits "
        f"-> {size} paths; {len(cliques)} maximum block sets")
    chosen, nb = choose_block_set(rel, reps, cliques)
    log(f"  chosen block set (fewest b = 1 pairs: {nb}): {chosen}")
    return {"n": n, "cycles": cycles, "order": rel.order, "admissible_orbits": len(reps),
            "edges": len(edges), "max_orbits": len(cliques[0]), "size": size,
            "num_maximum_sets": len(cliques), "block_reps": [list(r) for r in chosen], "b_ones": nb}
