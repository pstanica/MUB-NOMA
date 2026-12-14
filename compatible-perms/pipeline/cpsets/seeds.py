"""Search for seeds matched with a fixed block set (Proposition `prop:orbit-matching`).

Blocks: orbits omega_t^k rho_i (i = 1..r, k = 0..m-1).  Seeds: orbits omega_d^k pi_i with omega_d of the
same order m; seed (i, k) is matched with block (i, k).  The conditions on the seeds are
    pi_i ~ omega_d^s pi_j   and   a(pi_i, omega_d^s pi_j) = 0 whenever b(rho_i, omega_t^s rho_j) = 1,
for the triples (i, j, s) of Proposition `prop:orbit-reduction`.  The blocks enter only through the
table of b-values.

Search: random candidates per orbit class (those passing the internal condition), then backtracking
over the classes with forward filtering of the remaining candidate pools.
"""
import random
import time

from .orbits import Relabelling, refine
from .paths import endpoint_entries
from . import f2
from .paths import sum_matrix


def b_table(block_rel, block_reps):
    """b-value of every block triple (i, j, s), i, j over all classes (ordered), s over all shifts."""
    r, m = len(block_reps), block_rel.order
    table = {}
    for i in range(r):
        for j in range(r):
            for s in range(m):
                if i == j and s == 0:
                    continue
                e = endpoint_entries(block_reps[i], block_rel.act(s, block_reps[j]))
                assert e is not None and e[0] * e[1] == 0, "block set is not self-extendable"
                table[(i, j, s)] = e[0]
    return table


def _seed_pair_ok(p, q, need_a_zero):
    """p ~ q, and if required a = (A_p + A_q)^{-1}[last(p), last(q)] = 0."""
    G = f2.inverse(sum_matrix(p, q))
    if G is None:
        return False
    return not (need_a_zero and f2.entry(G, p[-1] - 1, q[-1] - 1))


def search_seeds(block_n, block_cycles, block_reps, d, seed_cycles, subgroup=None,
                 pool_size=20000, time_limit=1800, rng_seed=1, log=print):
    """Find seed representatives in S_d.

    subgroup: if given (an order h dividing m), the blocks are first rewritten as orbits of the
              subgroup of order h (Remark `rem:orbit-subgroup`) and seed_cycles must have order h.
    Returns (seed_rel, seed_reps, block_rel, block_reps) with matching class order, or None."""
    block_rel = Relabelling(block_n, block_cycles)
    reps = [tuple(r) for r in block_reps]
    if subgroup is not None:
        block_rel, reps = refine(block_rel, reps, subgroup)
    seed_rel = Relabelling(d, seed_cycles)
    assert seed_rel.order == block_rel.order, "seed and block relabellings must have the same order"
    m, r = block_rel.order, len(reps)
    bt = b_table(block_rel, reps)

    def internal(i, p):
        orb = seed_rel.orbit(p)
        return len(set(orb)) == m and all(_seed_pair_ok(p, orb[s], bt[(i, i, s)]) for s in range(1, m // 2 + 1))

    def cross(i, p, j, q):
        return all(_seed_pair_ok(p, seed_rel.act(s, q), bt[(i, j, s)]) for s in range(m))

    rng = random.Random(rng_seed)
    t0 = time.time()
    labels = list(range(1, d + 1))
    pools = [[] for _ in range(r)]
    # 1. candidate pools: random permutations passing the internal condition of each class
    while min(len(x) for x in pools) < pool_size and time.time() - t0 < time_limit / 4:
        p = labels[:]
        rng.shuffle(p)
        p = tuple(p)
        for i in range(r):
            if len(pools[i]) < pool_size and internal(i, p):
                pools[i].append(p)
    log(f"  d = {d}: candidate pools {[len(x) for x in pools]} ({time.time() - t0:.0f}s)")

    # 2. backtracking over the classes.  At each step the class with the fewest remaining candidates is
    #    filled next ("most constrained first"); after fixing a candidate p for class i, the candidate
    #    lists of all unfilled classes j are filtered by the cross condition with p.
    def backtrack(chosen, cand):
        if time.time() - t0 > time_limit:
            return None
        if len(chosen) == r:
            return chosen
        i = min(cand, key=lambda c: len(cand[c]))
        order = cand[i][:]
        rng.shuffle(order)
        for p in order:
            new = {}
            for j in cand:
                if j == i:
                    continue
                new[j] = [q for q in cand[j] if (cross(i, p, j, q) if i < j else cross(j, q, i, p))]
                if not new[j]:
                    break
            else:
                res = backtrack({**chosen, i: p}, new)
                if res:
                    return res
            if time.time() - t0 > time_limit:
                return None
        return None

    sol = backtrack({}, {i: pools[i] for i in range(r)})
    found = [sol[i] for i in range(r)] if sol else None
    log(f"  d = {d}: {'found' if found else 'not found'} ({time.time() - t0:.0f}s)")
    if not found:
        return None
    return seed_rel, [list(p) for p in found], block_rel, [list(p) for p in reps]
