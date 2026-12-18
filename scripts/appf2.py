"""Additional values for the size-of-constants table and refined crossing points."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from common import *
from eps1 import eps1, explicit_m, reqs
Kst = mp.mpf('2.1e7'); L8 = mp.log(8)
d8 = mp.mpf(1)/8
print("t  k0  eps0  eps0'  eps1")
for t in [1, 2, 10, 100, 1000]:
    k0 = t+1
    e0 = eps0(1, k0); e0p = mp.sqrt(Kst*e0/(12*mp.log(1/e0)))
    print(t, k0, mp.nstr(e0, 2), mp.nstr(e0p, 2), mp.nstr(eps1(t, d8), 3))
for d in [2, 3]:
    for a in [1, 10, 100, 1000]:
        k0 = int(mp.floor((Kst*(d+L8)/a - L8 + 1)/(d+1))) + 1
        while ((d+1)*k0 - 1) <= Kst*(d+L8)/a - L8: k0 += 1
        print(f"d={d} a={a}: least k0 = {k0}, log10 eps0 = {mp.nstr(mp.log10(eps0_new(d,k0)),5)}")
def crossing_refined(a, t, delta=d8):
    lead = lambda e: a*(t + 1 + mp.log(1/delta))/e**2
    good = lambda e: explicit_m(e, t, delta) < lead(e)
    # scan down from 0.1 to find the first eps (from above) after which all smaller eps are good,
    # by bisection on log eps between the last bad and first good grid point of a fine grid
    grid = [mp.mpf(10)**(-mp.mpf(j)/200) for j in range(200, 200*12)]
    last_bad = None
    for e in grid:
        if not good(e): last_bad = e
    # all grid points below last_bad are good; refine between last_bad and next grid point
    lo = last_bad/mp.mpf(10)**(mp.mpf(1)/200); hi = last_bad
    for _ in range(60):
        mid = mp.sqrt(lo*hi)
        if good(mid): lo = mid
        else: hi = mid
    return lo
for a, t in [(1, 397), (1, 800), (10, 37), (10, 100), (100, 1), (100, 10)]:
    cr = crossing_refined(a, t)
    print(f"a={a} t={t}: explicit bound of Thm rate < D.1 leading term for all eps <= {mp.nstr(cr,3)}; coefficient ratio {mp.nstr(a*(t+1+L8)/(64*(L8+6*mp.log(2))),3)}")
