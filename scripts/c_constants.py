import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from common import *
print("cH =", cH)
print("C0 =", C0(), " C1 =", C1())
print("KB = max(1024, 256 C1^2) =", KB())
print("K = 4 KB =", Kconst(), " K+1 <= 2.1e7:", Kconst()+1 <= 2.1e7, " K+1 <= 2.08e7:", Kconst()+1<=2.08e7)
f = lambda u: mp.sqrt(mp.log(2*cH) + 2*mp.log(1/u))
I = mp.quad(f, [0, 1])
print("int_0^1 sqrt(ln 2cH + 2 ln 1/u) du =", I, " <= C0 :", I <= C0())
# Step 1 claim: Vbar*rho1*ln(e^2 cH/rho1) <= d
worst = 0
for d in range(1, 8):
    for k0 in [1,2,3,5,10,100,10**4,10**8]:
        p = params(d, k0)
        lhs = p['Vbar']*p['rho1']*mp.log(mp.e**2*cH/p['rho1'])
        worst = max(worst, lhs/d)
print("max over grid of Vbar rho1 ln(e^2 cH/rho1)/d =", worst, "(must be <= 1)")
# rho1 < 1/6 for k0>=2 ; eps0 < 1/96
mx = 0
for d in range(1,6):
    for k0 in [2,3,4,10,1000]:
        mx = max(mx, eps0(d,k0)*96)
print("max eps0*96 over grid (k0>=2):", mx)
