"""C1(i): memorising every instance of mass >= eps/D needs n1 = ceil((D/eps) ln(D/(eps delta))) draws.
Worst case: M = floor(D/eps) atoms of mass exactly eps/D (rest elsewhere). Exact Pr(some atom missed)
by inclusion-exclusion, compared with delta."""
import mpmath as mp
mp.mp.dps = 50
worst = 0
for D in [1, 2, 5, 10]:
    for eps in [mp.mpf('0.5'), mp.mpf('0.2'), mp.mpf('0.1')]:
        for delta in [mp.mpf('0.3'), mp.mpf('0.1'), mp.mpf('0.01')]:
            M = int(mp.floor(D/eps)); p = eps/D
            n1 = int(mp.ceil((D/eps)*mp.log(D/(eps*delta))))
            miss = mp.mpf(0)
            for j in range(1, M+1):
                miss += (-1)**(j+1)*mp.binomial(M, j)*(1-j*p)**n1
            worst = max(worst, miss/delta)
            assert miss <= delta, (D, eps, delta, miss)
print("max over grid of Pr(some heavy atom missed)/delta =", mp.nstr(worst, 6), "(must be <= 1)")
