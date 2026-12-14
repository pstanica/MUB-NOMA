"""Direct verification of a construction, without using the orbit symmetry.

For seeds pi_x and blocks rho_x (x indexes the matched pairs) it checks:
  * the seeds are distinct and pairwise compatible;
  * the blocks are distinct, pairwise compatible and b*c = 0 for every pair (self-extendable);
  * a*b = 0 for every pair (Theorem `thm:family`);
  * the extended sets pi_x || rho_x + d || ... in dimensions d + t*ell are compatible (rank check).
"""
import itertools

from .paths import is_compatible_set, endpoint_entries, extend, lift


def verify_construction(seeds, blocks, ells=(1, 2), lift_check=True):
    assert len(seeds) == len(blocks)
    d, t = len(seeds[0]), len(blocks[0])
    res = {"d": d, "t": t, "size": len(seeds)}
    res["seeds_distinct"] = len({tuple(p) for p in seeds}) == len(seeds) and \
        all(sorted(p) == list(range(1, d + 1)) for p in seeds)
    res["blocks_distinct"] = len({tuple(p) for p in blocks}) == len(blocks)
    res["seeds_compatible"] = is_compatible_set(seeds)
    res["blocks_compatible"] = is_compatible_set(blocks)
    viol_bc, viol_ab = [], []
    for x, y in itertools.combinations(range(len(seeds)), 2):
        b, c = endpoint_entries(blocks[x], blocks[y])
        a = endpoint_entries(seeds[x], seeds[y])[1]
        if b * c:
            viol_bc.append((x, y))
        if a * b:
            viol_ab.append((x, y))
    res["bc_violations"], res["ab_violations"] = viol_bc, viol_ab
    res["rank_checks"] = {d + t * ell: is_compatible_set([extend(p, r, ell) for p, r in zip(seeds, blocks)])
                          for ell in ells}
    if lift_check:   # odd dimension d + t + 1 by attaching one vertex (Corollary `cor:odd`)
        n1 = d + t
        res["rank_checks"][n1 + 1] = is_compatible_set([lift(extend(p, r, 1)) for p, r in zip(seeds, blocks)])
    res["ok"] = (res["seeds_distinct"] and res["blocks_distinct"] and res["seeds_compatible"]
                 and res["blocks_compatible"] and not viol_bc and not viol_ab
                 and all(res["rank_checks"].values()))
    return res


def format_result(name, res):
    rc = ", ".join(f"{n}: {'ok' if v else 'FAIL'}" for n, v in sorted(res["rank_checks"].items()))
    return (f"{name}: {'OK' if res['ok'] else 'FAILED'}  (size {res['size']}, d = {res['d']}, t = {res['t']}; "
            f"seeds compatible {res['seeds_compatible']}, blocks compatible {res['blocks_compatible']}, "
            f"b*c violations {len(res['bc_violations'])}, a*b violations {len(res['ab_violations'])}; "
            f"rank checks {rc})")
