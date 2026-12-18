"""Values for the appendix on the size of the constants (K = 2.1e7 stated; 4K_B = 2.0798e7)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from common import *
from eps1 import eps1, explicit_m
Kst = mp.mpf('2.1e7')
L8 = mp.log(8)
print("== eps0(1,k0), eps0' and degrees ==")
prev = mp.mpf(1)
mono = True
for k0 in list(range(2, 40)) + [100, 101, 1000, 10**4, 10**6, 10**9]:
    e0 = eps0(1, k0)
    if e0 >= prev: mono = False
    prev = e0
    if k0 in [2, 3, 6, 9, 10, 101, 1000, 10**4, 10**6, 10**9]:
        e0p = mp.sqrt(Kst*e0/(12*mp.log(1/e0)))
        print(f"k0={k0}: eps0={mp.nstr(e0,3)} ln(1/eps0)={mp.nstr(mp.log(1/e0),4)} eps0'={mp.nstr(e0p,3)}"
              f" ln(1/eps0)/ln k0={mp.nstr(mp.log(1/e0)/mp.log(k0),4)}  6lnk0+4lnlnk0={mp.nstr(6*mp.log(k0)+4*mp.log(mp.log(k0)),4)}")
print("eps0(1,k0) decreasing on the grid:", mono, "; eps0(1,2) < 1e-13:", eps0(1,2) < mp.mpf('1e-13'))
for k0 in [10**6, 10**9, 10**12]:
    e0 = eps0(1, k0)
    print(f"  k0={k0}: ln(1/eps0) - 6 ln k0 - 4 ln ln k0 = {mp.nstr(mp.log(1/e0) - 6*mp.log(k0) - 4*mp.log(mp.log(k0)), 5)}")
print("== d >= 2 ==")
for d in range(2, 7):
    for k0 in [2, 3, 10]:
        e0 = eps0_new(d, k0)
        print(f"d={d} k0={k0}: log10 eps0 = {mp.nstr(mp.log10(e0),5)}")
for d in [2, 3]:
    a = mp.log(1/eps0_new(d, 10**6)); b = mp.log(1/eps0_new(d, 10**9))
    print(f"d={d}: slope of ln(1/eps0) in ln k0 between 1e6 and 1e9 = {mp.nstr((b-a)/mp.log(1000), 5)}  (d(2^(d+1)-2)+2 = {d*(2**(d+1)-2)+2}, plus logarithmic factors)")
print("== classical comparison: least k0 with (d+1)k0-1 > K(d+L)/a - L, d=1, delta=1/8, K=2.1e7 ==")
for a in [1, 10, 100, 1000]:
    k0 = int(mp.floor((Kst*(1+L8)/a - L8 + 1)/2)) + 1
    while (2*k0 - 1) <= Kst*(1+L8)/a - L8:
        k0 += 1
    e0 = eps0(1, k0); e0p = mp.sqrt(Kst*e0/(12*mp.log(1/e0)))
    print(f"a={a}: k0 >= {k0}  log10 eps0 = {mp.nstr(mp.log10(e0),4)}  log10 eps0' = {mp.nstr(mp.log10(e0p),4)}")
print("== necessity numbers (C2 form), d=1 ==")
for Kstar, name in [(Kst, 'K'), (2*Kst, '2K')]:
    V = mp.floor(600*Kstar*(1+L8)) + 1
    kmin = 1 + 400*16**3*V
    print(f"K*={name}: V = {mp.nstr(V,4)}, applies for k0 >= {mp.nstr(kmin,4)}, bound (1600 V/k0)^(1/3) = {mp.nstr((1600*V)**(mp.mpf(1)/3),4)} k0^(-1/3);"
          f" below 1/16 for k0 > {mp.nstr(1600*V*16**3,4)}")
print("== separating family: eps0(1,t+1), eps_1(t,1/8) ==")
for t in [1, 2, 100]:
    print(f"t={t}: eps0 = {mp.nstr(eps0(1,t+1),3)}, eps0' = {mp.nstr(mp.sqrt(Kst*eps0(1,t+1)/(12*mp.log(1/eps0(1,t+1)))),3)}, eps_1 = {mp.nstr(eps1(t, mp.mpf(1)/8),3)}")
print("== D.1 leading term with PERT-VC = t+1 vs 64(ln 8 + 6 ln 2) ==")
c64 = 64*(L8 + 6*mp.log(2))
print("64(ln8+6ln2) =", mp.nstr(c64, 6))
for a in [1, 10, 100]:
    t = 1
    while a*(t + 1 + L8) <= c64: t += 1
    print(f"a={a}: least t with a(t+1+ln8) > 64(ln8+6ln2): t = {t}")
def crossing(a, t, delta=mp.mpf(1)/8):
    # largest eps* (on a log grid) such that explicit_m(eps) < a(t+1+ln(1/delta))/eps^2 for all eps <= eps*
    lead = lambda e: a*(t + 1 + mp.log(1/delta))/e**2
    grid = [mp.mpf(10)**(-mp.mpf(j)/50) for j in range(50, 50*14)]
    last_ok = None
    for e in grid:  # decreasing eps
        if explicit_m(e, t, delta) < lead(e):
            if last_ok is None: last_ok = e
        else:
            last_ok = None
    return last_ok
for a, t in [(1, 397), (1, 800), (10, 37), (10, 100), (10, 1000), (100, 1), (100, 10)]:
    cr = crossing(a, t)
    gain = a*(t + 1 + L8)/c64
    print(f"a={a} t={t}: explicit bound below the D.1 leading term for all eps <= {mp.nstr(cr,3) if cr else None}; ratio of leading coefficients = {mp.nstr(gain,4)}")
