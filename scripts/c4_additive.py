"""C4 checks: additive form m <= K(d+L)/eps^2 + 6 eps0^{-1} ln(1/(eps0 eps delta)) for k0 >= 2.
Requirements (per half, n' = floor(n/2)):
 R1 = KB (d+L)/eps^2,
 R2 = tau^{-1} ln(4/(tau delta))            (memorise atoms of mass >= tau, prob 1-delta/4),
 R3 = ln(1/(tau eta)) / (e^2 tau)           (empirical atoms <= alpha* = 8 eps0),
 tau = alpha*/(2 e^2) = 4 eps0/e^2, eta = min(delta/4, eps/32).
m <= 2 ceil(max(R1,R2,R3)) <= 4 KB (d+L)/eps^2 + 2 max(R2,R3)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from common import *
KBv = KB(); Kv = Kconst()
worst_ratio = 0; worst_small = 0; worst_mid = 0
grid_e = [mp.mpf(10)**(-j) for j in range(1, 60, 2)] + [mp.mpf('0.5'), mp.mpf('0.9')]
grid_d = [mp.mpf('0.3'), mp.mpf('0.125'), mp.mpf('1e-3'), mp.mpf('1e-9'), mp.mpf('1e-30')]
cases = [(1, k) for k in [2, 3, 5, 10, 100, 10**4]] + [(2, 2), (2, 10), (3, 2), (4, 3)]
for d, k0 in cases:
    e0 = eps0_new(d, k0)   # eps0 = rho1/(16 Phi_d(m1)) with the light-point bound
    tau = 4*e0/mp.e**2
    for eps in grid_e:
        for delta in grid_d:
            L = mp.log(1/delta)
            eta = min(delta/4, eps/32)
            R2 = mp.log(4/(tau*delta))/tau
            R3 = mp.log(1/(tau*eta))/(mp.e**2*tau)
            Lam = mp.log(1/(e0*eps*delta))
            worst_ratio = max(worst_ratio, max(R2, R3)/(Lam/e0))
            # check the full bound: 2*ceil(max(R1,R2,R3)) <= K(d+L)/eps^2 + 6 Lam/e0
            R1 = KBv*(d+L)/eps**2
            m = 2*mp.ceil(max(R1, R2, R3))
            assert m <= Kv*(d+L)/eps**2 + 6*Lam/e0, (d, k0, eps, delta)
            if eps <= e0:
                worst_small = max(worst_small, (6*Lam/e0)/((d+L)/eps**2))
            e0p = mp.sqrt(Kv*e0/(12*mp.log(1/e0)))
            if e0 < eps <= e0p:
                worst_mid = max(worst_mid, (6*Lam/e0)/(Kv*(d+L)/eps**2))
    print(f"d={d} k0={k0}: eps0={mp.nstr(e0,4)}  eps0'=sqrt(K eps0/(12 ln(1/eps0)))={mp.nstr(mp.sqrt(Kv*e0/(12*mp.log(1/e0))),4)}")
print("max over grid of max(R2,R3)/(ln(1/(eps0 eps delta))/eps0) =", mp.nstr(worst_ratio, 6), "(claim <= 2.66)")
print("for eps <= eps0: max of 6 eps0^{-1} ln(...) / ((d+L)/eps^2) =", mp.nstr(worst_small, 6), "(claim <= 0.58)")
print("for eps0 < eps <= eps0': max of 6 eps0^{-1} ln(...) / (K(d+L)/eps^2) =", mp.nstr(worst_mid, 6), "(claim <= 1)")
print("K =", Kv, " K+1 <= 2.1e7:", Kv + 1 <= 2.1e7)
