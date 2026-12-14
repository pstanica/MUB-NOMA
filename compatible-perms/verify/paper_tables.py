"""Check the block and seed tables exactly as they are typeset in paper/main.tex.

For every table the permutations are read from the LaTeX source, so a copy error in the
paper is detected. For each table it checks
  * the stated relabeling: theta maps the seed in row k to the seed in row k+1
    (for n=16, theta has order 3 and maps row k to row k+3);
  * blocks: pairwise compatible and self-extendable (b*c = 0);
  * seeds: pairwise compatible, and the test a*b = b*c = 0 of Theorem Th_mix_extension
    for the seed in row k of orbit i matched with the block in row k of orbit i;
  * the number of pairs with b = 1 (36 of 153 for t = 10, 40 of 105 for t = 8);
  * a direct rank check of the extended sets in dimensions d + t and d + 2t.

Usage: python3 verify/paper_tables.py [path/to/main.tex]"""
import itertools, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import is_compatible_set, compatible, entries, mixed

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_TEX = os.path.join(HERE, "..", "paper", "main.tex")

def table_perms(tex, label):
    """All permutations [..] in the table environment with the given label, in reading order."""
    pos = tex.index("\\label{%s}" % label)
    start = tex.rfind("\\begin{table}", 0, pos)
    end = tex.index("\\end{table}", pos)
    body = tex[start:end]
    body = body[body.index("\\midrule"):]          # skip caption (it contains cycle notation)
    return [list(map(int, s.split(","))) for s in re.findall(r"\[(\d+(?:,\d+)*)\]", body)]

def by_columns(perms, ncols):
    """Row-wise table with ncols orbit columns -> list of orbits, each a list over k."""
    return [perms[i::ncols] for i in range(ncols)]

def by_groups(perms, ngroups):
    """Orbits typeset one after another (group of rows per orbit)."""
    m = len(perms) // ngroups
    return [perms[i * m:(i + 1) * m] for i in range(ngroups)]

def relabeling(cycles, n):
    m = {v: v for v in range(1, n + 1)}
    for c in cycles:
        for a, b in zip(c, c[1:] + c[:1]):
            m[a] = b
    return m

def check_relabeling(orbits, theta, step):
    """theta(row k) == row k+step (indices mod the orbit length) in every orbit."""
    for orb in orbits:
        m = len(orb)
        for k in range(m):
            if [theta[v] for v in orb[k]] != orb[(k + step) % m]:
                return False
    return True

def flatten(orbits):
    return [p for orb in orbits for p in orb]

def check_blocks(name, orbits, t, cycles):
    B = flatten(orbits)
    ok_rel = check_relabeling(orbits, relabeling(cycles, t), 1)
    ok_comp = is_compatible_set(B) and len({tuple(p) for p in B}) == len(B)
    pairs = list(itertools.combinations(range(len(B)), 2))
    if not ok_comp:
        print(f"{name}: relabeling {ok_rel}, compatible False")
        return False
    bc = [entries(B[x], B[y]) for x, y in pairs]
    ok_self = all(b * c == 0 for b, c in bc)
    nb1 = sum(b for b, _ in bc)
    print(f"{name}: relabeling {ok_rel}, compatible {ok_comp}, self-extendable {ok_self}, "
          f"pairs with b=1: {nb1} of {len(pairs)}")
    return ok_rel and ok_comp and ok_self

def check_seeds(name, seed_orbits, block_orbits, d, t, cycles, step=1):
    S, B = flatten(seed_orbits), flatten(block_orbits)
    assert len(S) == len(B)
    ok_rel = check_relabeling(seed_orbits, relabeling(cycles, d), step)
    ok_comp = is_compatible_set(S) and len({tuple(p) for p in S}) == len(S)
    bad = []
    for x, y in itertools.combinations(range(len(S)), 2):
        if not (compatible(S[x], S[y]) and compatible(B[x], B[y])):
            bad.append((x, y, "not compatible"))
            continue
        a = entries(S[x], S[y])[1]
        b, c = entries(B[x], B[y])
        if a * b or b * c:
            bad.append((x, y))
    direct = {d + t * k: is_compatible_set([mixed(p, r, k) for p, r in zip(S, B)]) for k in (1, 2)}
    print(f"{name}: relabeling {ok_rel}, seeds compatible {ok_comp}, "
          f"violations of ab=bc=0: {bad}, direct rank checks {direct}")
    return ok_rel and ok_comp and not bad and all(direct.values())

def main(path):
    tex = open(path, encoding="utf-8").read()
    C9, C5 = [tuple(range(1, 10))], [(1, 2, 3, 4, 5)]
    ok = True

    T10 = by_columns(table_perms(tex, "tab:self_ext_10"), 2)
    T8 = by_columns(table_perms(tex, "tab:self_ext_8"), 3)
    ok &= check_blocks("blocks t=10 (tab:self_ext_10)", T10, 10, C9)
    ok &= check_blocks("blocks t=8  (tab:self_ext_8) ", T8, 8, C5)

    # The blocks themselves as seeds (d = t).
    ok &= check_seeds("seeds d=10 (self)", T10, T10, 10, 10, C9)
    ok &= check_seeds("seeds d=8  (self)", T8, T8, 8, 8, C5)

    ok &= check_seeds("seeds d=12 (tab:seed12)", by_columns(table_perms(tex, "tab:seed12"), 2),
                      T10, 12, 10, C9)
    # d = 16: order-3 relabeling theta, matched with omega^3 on the blocks (rows k -> k+3).
    ok &= check_seeds("seeds d=16 (tab:seed16)", by_columns(table_perms(tex, "tab:seed16"), 2),
                      T10, 16, 10, [(1, 2, 3), (4, 5, 6), (7, 8, 9), (10, 11, 12)], step=3)
    ok &= check_seeds("seeds d=18 (tab:seed18)", by_columns(table_perms(tex, "tab:seed18"), 2),
                      T10, 18, 10, [tuple(range(1, 10)), tuple(range(10, 19))])
    ok &= check_seeds("seeds d=24 (tab:seed24)", by_groups(table_perms(tex, "tab:seed24"), 2),
                      T10, 24, 10, [tuple(range(1, 10)), tuple(range(10, 19)), (19, 20, 21), (22, 23, 24)])
    ok &= check_seeds("seeds d=14 (tab:seed14)", by_columns(table_perms(tex, "tab:seed14"), 3),
                      T8, 14, 8, [(1, 2, 3, 4, 5), (6, 7, 8, 9, 10)])
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return ok

if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_TEX) else 1)
