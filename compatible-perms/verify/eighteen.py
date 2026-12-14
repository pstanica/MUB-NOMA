"""Verify the 18-path construction: blocks = two orbits in S_10 under the 9-cycle (1..9);
seeds = two orbits in S_d under a given order-9 relabelling; seed (i,u) is matched with block (i,u).
Checks, without using the orbit shortcut: blocks pairwise compatible with b*c = 0; seeds pairwise
compatible; a*b = b*c = 0 on all 153 pairs; and direct rank checks of the extended sets."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import is_compatible_set, entries, mixed

def orbit_family(reps, cycles, n):
    m = {i: i for i in range(1, n + 1)}
    for c in cycles:
        for a, b in zip(c, c[1:] + c[:1]): m[a] = b
    fam = []
    for r in reps:
        p = list(r)
        for _ in range(9): fam.append(p); p = [m[x] for x in p]
    return fam

BLOCK_REPS = [[10, 5, 7, 6, 8, 4, 9, 3, 2, 1], [8, 4, 10, 9, 7, 6, 3, 2, 5, 1]]
C9 = [list(range(1, 10))]

def check(seed_reps, seed_cycles, d, ks=(1, 2)):
    B = orbit_family(BLOCK_REPS, C9, 10)
    S = orbit_family(seed_reps, seed_cycles, d)
    assert len({tuple(x) for x in B}) == 18 and len({tuple(x) for x in S}) == 18
    assert is_compatible_set(B) and is_compatible_set(S)
    bad = []
    for x, y in itertools.combinations(range(18), 2):
        a = entries(S[x], S[y])[1]; b, c = entries(B[x], B[y])
        if a * b or b * c: bad.append((x, y))
    direct = {d + 10 * k: is_compatible_set([mixed(p, r, k) for p, r in zip(S, B)]) for k in ks}
    return bad, direct

if __name__ == "__main__":
    B = orbit_family(BLOCK_REPS, C9, 10)
    print("blocks: compatible", is_compatible_set(B),
          "| pairs with b*c=1:", sum(entries(p, q)[0] * entries(p, q)[1] for p, q in itertools.combinations(B, 2)),
          "| pairs with b=1:", sum(entries(p, q)[0] for p, q in itertools.combinations(B, 2)))
    print("self-extension (d=10):", {10 * (k + 1): is_compatible_set([mixed(p, p, k) for p in B]) for k in (1, 2)})
    for line in open(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != "--results" else []:
        rec = json.loads(line)
        if not rec.get("seeds"): continue
        bad, direct = check(rec["seeds"], rec.get("cycles", C9), rec["d"])
        print(f"d={rec['d']}: violations {bad}, direct rank checks {direct}")

def check_explicit(seeds_by_block, d, ks=(1, 2)):
    """seeds_by_block[x] is the seed matched with block x (block order: orbit i, exponent u = 0..8)."""
    B = orbit_family(BLOCK_REPS, C9, 10); S = seeds_by_block
    assert len({tuple(x) for x in S}) == 18 and all(sorted(x) == list(range(1, d + 1)) for x in S)
    assert is_compatible_set(S)
    bad = [(x, y) for x, y in itertools.combinations(range(18), 2)
           if entries(S[x], S[y])[1] * entries(B[x], B[y])[0] or entries(B[x], B[y])[0] * entries(B[x], B[y])[1]]
    return bad, {d + 10 * k: is_compatible_set([mixed(p, r, k) for p, r in zip(S, B)]) for k in ks}

def H_family_to_block_order(fam):
    """fam is ordered by class k = (i, r), i in {0,1}, r in {0,1,2}, then t = 0,1,2; block exponent u = r + 3t."""
    out = [None] * 18
    for k in range(6):
        i, r = divmod(k, 3)
        for t in range(3): out[9 * i + r + 3 * t] = fam[3 * k + t]
    return out

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "--results":
    R = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "eighteen_results.json")))
    for d, rec in sorted(R["seeds"].items(), key=lambda x: int(x[0])):
        print(f"d={d}:", check_explicit(rec["paths"], int(d)))
