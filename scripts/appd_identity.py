"""Small instance: X = {x0} u U, |U| = 5, U_b = 2 points of U (40 percent), f = 1, P(x0) = 3/10, P uniform on U
with total 7/10. C* = {h = 1_{X-{x0}}, h' = 1_{X-U_b}}. For every subset S of X (instances of the sample):
check L(g_{h,S}) = L(h) - sum_{x in S} P(x) err_h(x), and record for which S the inequality
L(g_{h1,S}) - L(g_{h2,S}) <= L(h1) - L(h2) fails for some ordered pair (h1,h2)."""
from fractions import Fraction as F
from itertools import combinations
X = ['x0', 'u1', 'u2', 'u3', 'u4', 'u5']; Ub = {'u1', 'u2'}
P = {'x0': F(3, 10)}; P.update({u: F(7, 50) for u in X[1:]})
assert sum(P.values()) == 1
f = {x: 1 for x in X}
h = {x: (0 if x == 'x0' else 1) for x in X}
hp = {x: (0 if x in Ub else 1) for x in X}
def L(g): return sum(P[x] for x in X if g[x] != f[x])
def g_of(c, S): return {x: (f[x] if x in S else c[x]) for x in X}
fails = 0; ident_ok = True; total = 0
for r in range(len(X)+1):
    for S in combinations(X, r):
        S = set(S); total += 1
        for c in (h, hp):
            if L(g_of(c, S)) != L(c) - sum(P[x] for x in S if c[x] != f[x]):
                ident_ok = False
        bad = False
        for c1, c2 in ((h, hp), (hp, h)):
            if L(g_of(c1, S)) - L(g_of(c2, S)) > L(c1) - L(c2):
                bad = True
        fails += bad
print("identity holds for every subset S:", ident_ok, f"({total} subsets)")
print("subsets S for which the inequality fails in some order:", fails)
s = {'x0'}
print("example S = {x0}: L(g_h,S) - L(g_h',S) =", L(g_of(h, s)) - L(g_of(hp, s)), "vs L(h) - L(h') =", L(h) - L(hp),
      "; reverse:", L(g_of(hp, s)) - L(g_of(h, s)), "vs", L(hp) - L(h))
