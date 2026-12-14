import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from fifteen import P, g, act, orbit
from verify import entries, adj, inv2
m = g(8)
for i in range(3):
    for u in range(5): print(f"({i+1},{u})", act(m, P[8][i], u))
print("comparisons (i,j,h): (b, c) at d=8 ; a at d=10,12,14")
for i in range(3):
    for j in range(i, 3):
        for h in ((1, 2) if i == j else range(5)):
            q = act(m, P[8][j], h); b, c = entries(P[8][i], q)
            a = [entries(P[d][i], act(g(d), P[d][j], h))[1] for d in (10, 12, 14)]
            print((i+1, j+1, h), "q =", q, " b,c =", (b, c), " a(10,12,14) =", a)
p, q = P[8][0], act(m, P[8][1], 1)
A = adj(p) ^ adj(q); G = inv2(A)
print("worked pair", p, q); print(A); print(G)
