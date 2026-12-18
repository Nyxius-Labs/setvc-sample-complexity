"""Brute-force check of the d = 1 counts used in the improved Lemma (Few cells)(a):
for a family g_1..g_M of subsets of a finite set F such that no two disjoint subsets of F of size >= k0
are set-shattered by the family, (i) #distinct membership vectors <= 2 + 2 k0 M^2 and
(ii) #points of F in light cells (cells with < k0 points) <= 4 M^2 (k0 - 1).
k0 is computed exactly for each random family (least k0 with the property)."""
import random, itertools
def setshatter_pair_exists(fam, F, s):
    # is there a pair of disjoint subsets A, B of F with |A| = |B| = s set-shattered by fam?
    # A, B set-shattered iff exist members realising (1,1),(1,0),(0,1),(0,0) constant on A and on B.
    # Equivalent: choose members h11,h10,h01,h00; A must lie in {h11=1,h10=1,h01=0,h00=0}, B in {h11=1,h10=0,h01=1,h00=0}.
    best = False
    for h11 in fam:
        for h10 in fam:
            Acand = [x for x in F if h11[x] and h10[x]]
            if len(Acand) < s: continue
            for h01 in fam:
                A2 = [x for x in Acand if not h01[x]]
                if len(A2) < s: continue
                B1 = [x for x in F if h11[x] and (not h10[x]) and h01[x]]
                if len(B1) < s: continue
                for h00 in fam:
                    if sum(1 for x in A2 if not h00[x]) >= s and sum(1 for x in B1 if not h00[x]) >= s:
                        return True
    return False
def least_k0(fam, F):
    k = 1
    while setshatter_pair_exists(fam, F, k):
        k += 1
    return k
rng = random.Random(11)
worst_vec = 0; worst_light = 0; n_tests = 0; viol = 0
for trial in range(400):
    nF = rng.randint(4, 14); M = rng.randint(1, 7)
    F = list(range(nF))
    style = trial % 3
    fam = []
    for _ in range(M):
        if style == 0:
            fam.append({x: rng.random() < 0.5 for x in F})
        elif style == 1:  # nested-ish thresholds with noise
            th = rng.randint(0, nF)
            fam.append({x: (x < th) ^ (rng.random() < 0.15) for x in F})
        else:  # sparse sets
            fam.append({x: rng.random() < 0.25 for x in F})
    k0 = least_k0(fam, F)
    if k0 < 2:
        continue
    vecs = {}
    for x in F:
        v = tuple(int(g[x]) for g in fam)
        vecs.setdefault(v, []).append(x)
    nvec = len(vecs)
    light = sum(len(c) for c in vecs.values() if len(c) < k0)
    n_tests += 1
    worst_vec = max(worst_vec, nvec/(2 + 2*k0*M*M))
    worst_light = max(worst_light, light/(4*M*M*(k0-1)))
    if nvec > 2 + 2*k0*M*M or light > 4*M*M*(k0-1):
        viol += 1
print("families tested:", n_tests, " violations:", viol)
print("max #vectors / (2 + 2 k0 M^2) =", round(worst_vec, 4))
print("max light points / (4 M^2 (k0-1)) =", round(worst_light, 4))
# structured family: m lines of F_q^2 (k0 = 2 for lines), light points = intersection points
for q, m in [(5, 4), (7, 6), (11, 8)]:
    F = [(x, y) for x in range(q) for y in range(q)]
    lines = rng.sample([(a, b) for a in range(q) for b in range(q)], m)
    fam = [{(x, y): (a*x + b) % q == y for (x, y) in F} for (a, b) in lines]
    vecs = {}
    for p in F:
        v = tuple(int(g[p]) for g in fam); vecs.setdefault(v, []).append(p)
    light = sum(len(c) for c in vecs.values() if len(c) < 2)
    print(f"lines q={q} m={m}: vectors={len(vecs)} (bound {2+4*m*m}), light points={light} (bound {4*m*m})")
