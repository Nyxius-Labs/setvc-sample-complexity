"""Size-of-constants values with the per-pair light-point count for d = 1 (Phi_1 = 4 m (k0-1)).
K = 2.1e7 (theorem constant), K' = 9e5 (part (b), second term K' k0 eps^{-4/3} ln(k0/(eps delta)))."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from common import *
from eps1 import eps1
Kst = mp.mpf('2.1e7'); Kp = mp.mpf('9e5'); L8 = mp.log(8); d8 = mp.mpf(1)/8
def e0p(e0): return mp.sqrt(Kst*e0/(12*mp.log(1/e0)))
def eps_b(k0):
    lo, hi = mp.mpf('1e-60'), mp.mpf('0.9999')
    f = lambda e: Kp*k0*e**(-mp.mpf(4)/3)*mp.log(k0/(e*d8)) - Kst*(1+L8)/e**2
    for _ in range(300):
        mid = mp.sqrt(lo*hi)
        if f(mid) <= 0: lo = mid
        else: hi = mid
    return lo
print("t k0 eps0 eps0' eps_b eps1")
for t in [1, 2, 10, 100, 1000]:
    k0 = t + 1; e0 = eps0_new(1, k0)
    print(t, k0, mp.nstr(e0, 2), mp.nstr(e0p(e0), 2), mp.nstr(eps_b(k0), 2), mp.nstr(eps1(t, d8), 3))
prev = 1; mono = True
for k0 in list(range(2, 60)) + [10**3, 10**4, 10**6, 10**9]:
    e0 = eps0_new(1, k0)
    if e0 >= prev: mono = False
    prev = e0
print("eps0(1,k0) decreasing:", mono, " eps0(1,2) =", mp.nstr(eps0_new(1,2), 4), " max over k0>=2 below 1.5e-7:", eps0_new(1,2) < mp.mpf('1.5e-7'))
for k0 in [10**6, 10**9, 10**12]:
    e0 = eps0_new(1, k0)
    print(f"k0={k0}: ln(1/eps0) - 3 ln k0 - 2 ln ln k0 = {mp.nstr(mp.log(1/e0) - 3*mp.log(k0) - 2*mp.log(mp.log(k0)), 5)}")
print("k0=3: ln(1/eps0) =", mp.nstr(mp.log(1/eps0_new(1, 3)), 4))
# classical comparison, d = 1 (k0 thresholds unchanged), new log10 eps0, eps0', eps_b
for a in [1, 10, 100, 1000]:
    k0 = int(mp.floor((Kst*(1+L8)/a - L8 + 1)/2)) + 1
    while (2*k0 - 1) <= Kst*(1+L8)/a - L8: k0 += 1
    e0 = eps0_new(1, k0)
    print(f"a={a}: least k0={k0}, log10 eps0={mp.nstr(mp.log10(e0),4)}, log10 eps0'={mp.nstr(mp.log10(e0p(e0)),4)}, log10 eps_b={mp.nstr(mp.log10(eps_b(k0)),4)}")
# necessity (a): eps' <= 32 K*(1+ln 8)/(k0-1) for K* = 2K
print("32*2K*(1+ln8) =", mp.nstr(32*2*Kst*(1+L8), 4))
