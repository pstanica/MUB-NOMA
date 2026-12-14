import itertools, sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from verify import compatible, entries
I = (1,2,3,4,5,6)
def counts(cands, edge):
    nb = {v: set() for v in cands}
    for v, w in itertools.combinations(cands, 2):
        if edge(v, w): nb[v].add(w); nb[w].add(v)
    cnt = {}
    def rec(r, C):
        cnt[r] = cnt.get(r, 0) + 1
        for v in sorted(C):
            rec(r + 1, {w for w in C if w > v and w in nb[v]})
    rec(1, nb[I]); return [cnt.get(r, 0) for r in range(1, 10)]
P = list(itertools.permutations(range(1, 7)))
print("ordinary      ", counts([p for p in P if p[0] < p[-1]], compatible))
print("self-extension", counts(P, lambda p, q: compatible(p, q) and entries(p, q)[0] * entries(p, q)[1] == 0))
