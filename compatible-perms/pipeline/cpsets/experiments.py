"""The 3-cycle obstruction experiment (Remark `rem:orbit-obstruction`).

For a relabelling tau of S_n (n even) made of c disjoint 3-cycles and f = n - 3c fixed points, estimate
P(p ~ tau p) over random paths p.  Observation (not proved): the probability is 0 whenever f > c.
"""
import random

from .orbits import Relabelling
from .paths import compatible


def three_cycle_obstruction(max_n=18, samples=3000, rng_seed=2):
    rng = random.Random(rng_seed)
    rows = []
    for n in range(8, max_n + 1, 2):
        for c in range(1, n // 3 + 1):
            tau = Relabelling(n, [[3 * j + 1, 3 * j + 2, 3 * j + 3] for j in range(c)])
            hits = 0
            for _ in range(samples):
                p = list(range(1, n + 1))
                rng.shuffle(p)
                hits += compatible(p, tau.act(1, p))
            rows.append((n, c, n - 3 * c, hits / samples))
    return rows
