import itertools
def adjrows(p):
    t = len(p); R = [0]*t
    for i in range(t-1):
        a, b = p[i]-1, p[i+1]-1; R[a] |= 1 << b; R[b] |= 1 << a
    return R
def inverse(R):
    """R: list of int rows (symmetric F2 matrix). Returns inverse rows or None."""
    t = len(R); M = [R[i] | (1 << (t+i)) for i in range(t)]
    for c in range(t):
        piv = next((i for i in range(c, t) if M[i] >> c & 1), None)
        if piv is None: return None
        M[c], M[piv] = M[piv], M[c]
        for i in range(t):
            if i != c and M[i] >> c & 1: M[i] ^= M[c]
    return [m >> t for m in M]
def rank(R, t):
    M = list(R); r = 0
    for c in range(t):
        piv = next((i for i in range(r, len(M)) if M[i] >> c & 1), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i] >> c & 1: M[i] ^= M[r]
        r += 1
    return r
def pair(p, q, Rp=None, Rq=None):
    """Return None if incompatible (even t), else (b, c) = (first-endpoint, last-endpoint) entries."""
    Rp = Rp or adjrows(p); Rq = Rq or adjrows(q)
    G = inverse([x ^ y for x, y in zip(Rp, Rq)])
    if G is None: return None
    return (G[p[0]-1] >> (q[0]-1) & 1, G[p[-1]-1] >> (q[-1]-1) & 1)
def act(m, p): return tuple(m[x] for x in p)
def perm_from_cycles(t, cycles):
    m = {x: x for x in range(1, t+1)}
    for c in cycles:
        for a, b in zip(c, c[1:] + c[:1]): m[a] = b
    return m
