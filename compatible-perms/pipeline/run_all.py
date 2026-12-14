#!/usr/bin/env python3
"""Generate and verify all results on compatible sets for n >= 8.

Usage (run from this folder):
    python3 run_all.py verify       # verify the published sets (about 1 minute)
    python3 run_all.py coverage     # table of the best sizes for 8 <= n <= 40
    python3 run_all.py search       # re-derive block and seed sets with the orbit method (20-60 minutes)
    python3 run_all.py search --only 10:16 --attempts 4   # one seed target, 4 parallel attempts
    python3 run_all.py experiment   # the 3-cycle obstruction experiment (a few seconds)
    python3 run_all.py tables       # LaTeX tables of the published constructions -> output/tables.tex
    python3 run_all.py all          # verify, coverage, experiment, tables, search

Results are printed and written to the folder output/.

Workflow of the search mode (see Section `sec:orbit` of the paper):
  1. Blocks: for t = 8 under omega = (1 2 3 4 5) and t = 10 under omega = (1 2 ... 9), list all admissible
     orbits, build the orbit graph, take the maximum cliques (15 and 18 paths), and choose the block set
     and orientation with the fewest pairs b = 1.
  2. Seeds: for each target dimension d, search seed orbits under a relabelling of the same order
     (or of the order-3 subgroup for t = 10, d = 16), with a = 0 wherever the blocks have b = 1.
  3. Verification: every construction is checked pair by pair and by rank in dimensions d + t, d + 2t
     and the odd dimension d + t + 1, without using the symmetry.
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from cpsets import data, latex
from cpsets.orbits import Relabelling, expand, refine
from cpsets.verify import verify_construction, format_result
from cpsets.blocks import search_blocks
from cpsets.seeds import search_seeds
from cpsets.experiments import three_cycle_obstruction

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")


def families(c):
    """Seed and block families of a construction, matched by index (class i, exponent k)."""
    block_rel = Relabelling(c["t"], c["block_cycles"])
    reps = [tuple(r) for r in c["block_reps"]]
    if c["subgroup"]:
        block_rel, reps = refine(block_rel, reps, c["subgroup"])
    blocks = expand(block_rel, reps)
    if c["d"] == c["t"] and c["seed_reps"] == c["block_reps"]:
        return blocks, blocks, block_rel.order, len(reps)
    seeds = expand(Relabelling(c["d"], c["seed_cycles"]), [tuple(r) for r in c["seed_reps"]])
    return seeds, blocks, block_rel.order, len(reps)


def cmd_verify(report):
    report("== Verification of the published constructions")
    ok = True
    for c in data.PUBLISHED:
        seeds, blocks, _, _ = families(c)
        res = verify_construction(seeds, blocks)
        report(format_result(c["name"], res))
        ok &= res["ok"]
    report("All constructions verified." if ok else "SOME CONSTRUCTIONS FAILED.")
    return ok


def coverage(max_n=40):
    """Best size for every 8 <= n <= max_n from the constructions; odd n from n - 1 by the lift."""
    # size of a construction = number of blocks = (number of block orbits) x (order of omega_t)
    cons = [(c["t"], c["d"], len(c["block_reps"]) * Relabelling(c["t"], c["block_cycles"]).order, c["name"])
            for c in data.PUBLISHED]
    rows = []
    for n in range(8, max_n + 1):
        even = n if n % 2 == 0 else n - 1
        best = max(((size, f"t={t}, d={d}") for t, d, size, _ in cons if even >= d and (even - d) % t == 0),
                   default=(0, "-"))
        src = best[1] + ("" if n % 2 == 0 else f", lifted from n={even}")
        rows.append((n, best[0], src))
    return rows


def cmd_coverage(report):
    report("== Best sizes obtained (even n from the constructions; odd n by the lift from n - 1)")
    rows = coverage()
    for n, s, src in rows:
        report(f"  n = {n:2d}: {s:2d}   ({src})")
    return rows


def cmd_experiment(report):
    report("== 3-cycle obstruction: P(p ~ tau p) for tau = c disjoint 3-cycles, f fixed points")
    for n, c, f, prob in three_cycle_obstruction():
        report(f"  n = {n:2d}, c = {c}, f = {f:2d}: {prob:.3f}" + ("   (never; f > c)" if prob == 0 else ""))


def cmd_tables(report):
    os.makedirs(OUT, exist_ok=True)
    parts = []
    for c in data.PUBLISHED:
        seeds, blocks, m, r = families(c)
        cap = (f"{c['name']}: blocks $\\rho_{{i,k}}$ in $S_{{{c['t']}}}$ and matched seeds $\\pi_{{i,k}}$ "
               f"in $S_{{{c['d']}}}$." + (" Blocks are listed as orbits of the order-3 subgroup." if c["subgroup"] else ""))
        parts.append(latex.construction_table(seeds, blocks, m, r, cap, f"tab:t{c['t']}d{c['d']}"))
    parts.append(latex.coverage_table(coverage()))
    path = os.path.join(OUT, "tables.tex")
    open(path, "w").write("\n".join(parts))
    report(f"== LaTeX tables written to {path}")


def _seed_attempt(args):
    """One independent seed search (run in a worker process); returns the result or None."""
    t, cycles, block_reps, plan, time_limit, rng_seed = args
    return search_seeds(t, cycles, block_reps, plan["d"], plan["seed_cycles"], subgroup=plan["subgroup"],
                        time_limit=time_limit, rng_seed=rng_seed, log=lambda m: print(f"  [attempt {rng_seed}]" + m[1:], flush=True))


def run_seed_plan(t, b, plan, time_limit, attempts):
    """Run `attempts` independent seed searches in parallel (different random seeds); first success wins."""
    jobs = [(t, b["cycles"], b["block_reps"], plan, time_limit, s) for s in range(1, attempts + 1)]
    if attempts == 1:
        return _seed_attempt(jobs[0])
    with Pool(attempts) as pool:
        for res in pool.imap_unordered(_seed_attempt, jobs):
            if res:
                pool.terminate()
                return res
    return None


def get_blocks(t, workers, report, fresh, source="search"):
    """Block set for t: the published one (source = "published"), or the result of the exhaustive
    block search, cached in output/blocks_t{t}.json."""
    if source == "published":
        c = next(c for c in data.PUBLISHED if c["t"] == t)
        report(f"== Using the published block set for t = {t}: {c['block_reps']}")
        return {"n": t, "cycles": c["block_cycles"], "block_reps": c["block_reps"], "source": "published"}
    path = os.path.join(OUT, f"blocks_t{t}.json")
    if os.path.exists(path) and not fresh:
        b = json.load(open(path))
        report(f"== Block set for t = {t} loaded from {path} (use --fresh to recompute): "
               f"{b['size']} paths, {b['admissible_orbits']} admissible orbits, {b['edges']} edges")
        return b
    report(f"== Block search, t = {t}")
    t0 = time.time()
    b = search_blocks(t, data.BLOCK_GROUPS[t], workers=workers, log=report)
    report(f"  ({time.time() - t0:.0f}s)")
    json.dump(b, open(path, "w"), indent=1)
    return b


def cmd_search(report, workers, time_limit, attempts=1, only=None, fresh=False, block_source="search"):
    """Re-derive blocks (t = 8, 10) and seeds; `only` = (t, d) restricts to one seed target."""
    os.makedirs(OUT, exist_ok=True)
    res_path = os.path.join(OUT, "search_results.json")
    results = json.load(open(res_path)) if (only and os.path.exists(res_path)) else {"blocks": {}, "seeds": []}
    for t in (8, 10):
        if only and only[0] != t:
            continue
        b = get_blocks(t, workers, report, fresh, block_source)
        # published-block runs are stored separately, so they never overwrite the search result
        results["blocks"][str(t) + ("-published" if block_source == "published" else "")] = b
        # self-extension: the block set itself covers d = t
        fam = expand(Relabelling(t, b["cycles"]), [tuple(r) for r in b["block_reps"]])
        report("  " + format_result(f"self-extension t={t}", verify_construction(fam, fam)))
        for plan in data.SEARCH_PLAN[t]:
            if only and only[1] != plan["d"]:
                continue
            report(f"== Seed search, t = {t}, d = {plan['d']} ({attempts} parallel attempt(s))")
            found = run_seed_plan(t, b, plan, time_limit, attempts)
            entry = dict(t=t, d=plan["d"], seed_cycles=plan["seed_cycles"], subgroup=plan["subgroup"],
                         block_source=block_source, found=bool(found))
            if found:
                seed_rel, seed_reps, block_rel, block_reps = found
                res = verify_construction(expand(seed_rel, [tuple(p) for p in seed_reps]),
                                          expand(block_rel, [tuple(p) for p in block_reps]))
                report("  " + format_result(f"t={t}, d={plan['d']}", res))
                entry.update(seed_reps=seed_reps, block_reps_in_class_order=block_reps, verified=res["ok"])
            else:
                report(f"  t={t}, d={plan['d']}: no seeds found within the time limit")
            results["seeds"] = [e for e in results["seeds"] if (e["t"], e["d"]) != (t, plan["d"])] + [entry]
            json.dump(results, open(res_path, "w"), indent=1)
    report(f"== Search results written to {res_path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["verify", "coverage", "search", "experiment", "tables", "all"])
    ap.add_argument("--workers", type=int, default=4, help="processes for the exhaustive block search")
    ap.add_argument("--time-limit", type=float, default=1800, help="seconds per seed search")
    ap.add_argument("--attempts", type=int, default=1, help="parallel independent seed searches per target")
    ap.add_argument("--only", help="restrict the search to one seed target, written t:d (e.g. 10:16)")
    ap.add_argument("--fresh", action="store_true", help="recompute the block sets even if cached")
    ap.add_argument("--block-source", choices=["search", "published"], default="search",
                    help="seeds are searched for the block set found by the search, or for the published one")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    log = open(os.path.join(OUT, f"{args.command}.log"), "w")

    def report(msg):
        print(msg, flush=True)
        log.write(msg + "\n"); log.flush()

    if args.command in ("verify", "all"):
        cmd_verify(report)
    if args.command in ("coverage", "all"):
        cmd_coverage(report)
    if args.command in ("experiment", "all"):
        cmd_experiment(report)
    if args.command in ("tables", "all"):
        cmd_tables(report)
    if args.command in ("search", "all"):
        only = tuple(int(x) for x in args.only.split(":")) if args.only else None
        cmd_search(report, args.workers, args.time_limit, args.attempts, only, args.fresh, args.block_source)


if __name__ == "__main__":
    main()
