"""C4 closing attempt, Lemma P (per-pair light count), brute force.
For a family g_1..g_M of subsets of a finite set F, with k0 the least integer such that no two disjoint
subsets of F of size >= k0 are set-shattered by the family, check for every pair u != v that the
points of F in light cells (cells of the membership-vector partition with < k0 points) lying in
g_u sym-diff g_v number at most (4M-8)(k0-1) when M >= 3 (and at most 2(k0-1) when M = 2).
Also: thick lines (clusters of j atoms on the points of F_q^2) for the sharpness of the r^2 threshold."""
import random, itertools, sys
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

def pair_light_max(fam, F, k0):
    vecs = {}
    for x in F:
        vecs.setdefault(tuple(int(g[x]) for g in fam), []).append(x)
    M = len(fam); worst = 0
    for u in range(M):
        for v in range(u+1, M):
            cnt = sum(len(c) for vec, c in vecs.items() if len(c) < k0 and vec[u] != vec[v])
            worst = max(worst, cnt)
    return worst

def bound(M, k0):
    return 2*(k0-1) if M == 2 else (4*M-8)*(k0-1)

if __name__ == "__main__":
    rng = random.Random(2027)
    tested = viol = 0; worst_ratio = 0.0
    for trial in range(900):
        nF = rng.randint(4, 13); M = rng.randint(2, 7)
        F = list(range(nF)); style = trial % 4; fam = []
        for _ in range(M):
            if style == 0:
                fam.append({x: rng.random() < 0.5 for x in F})
            elif style == 1:
                th = rng.randint(0, nF); fam.append({x: (x < th) ^ (rng.random() < 0.15) for x in F})
            elif style == 2:
                fam.append({x: rng.random() < 0.25 for x in F})
            else:
                a, b = rng.randint(0, nF), rng.randint(0, nF); a, b = min(a, b), max(a, b)
                fam.append({x: (a <= x < b) ^ (rng.random() < 0.1) for x in F})
        k0 = least_k0(fam, F)
        if k0 < 2:
            continue
        w = pair_light_max(fam, F, k0); tested += 1
        worst_ratio = max(worst_ratio, w/bound(M, k0))
        if w > bound(M, k0):
            viol += 1; print("VIOLATION", M, k0, w)
    print("random families tested:", tested, "violations:", viol, "max ratio:", round(worst_ratio, 4))
    for q, m in [(5, 5), (7, 7), (11, 9), (13, 12)]:
        F = [(x, y) for x in range(q) for y in range(q)]
        L = rng.sample([(a, b) for a in range(q) for b in range(q)], m)
        fam = [{(x, y): (a*x+b) % q == y for (x, y) in F} for (a, b) in L]
        w = pair_light_max(fam, F, 2)
        print(f"lines q={q} m={m}: max per-pair light points {w}, bound {bound(m, 2)}")
    for q, j in [(3, 2), (3, 3)]:
        F = [(x, y, c) for x in range(q) for y in range(q) for c in range(j)]
        fam = [{p: (a*p[0]+b) % q == p[1] for p in F} for a in range(q) for b in range(q)]
        k0 = least_k0(fam, F)
        print(f"thick lines q={q} j={j}: least k0 = {k0} (claim j+1 = {j+1}); members {len(fam)}")
