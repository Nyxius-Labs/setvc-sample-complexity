"""C4 closing attempt: constant of the eps^{-4/3} form of Theorem 4(b) with the per-pair light count.
r = eps^{2/3}, m_r = floor(2 c_H / r) + 1, Phi(m) = 4 m (k0-1), alpha_r = r/(2 Phi(m_r)),
tau = alpha_r/(2 e^2), eta = min(delta/4, eps/32);
R2 = ln(4/(tau delta))/tau, R3 = ln(1/(tau eta))/(e^2 tau), R4 = 36864 Vbar r ln(e^2 c_H / r)/eps^2.
Reports sup of 2 max(R2,R3,R4) / (k0 eps^{-4/3} ln(k0/(eps delta))) on a grid, the analytic bounds,
and the old K_B check 384^2 (C0 + 2 sqrt(ln 2))^2 <= K_B."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.append(os.path.expanduser("~/Library/Python/3.9/lib/python/site-packages"))
import mpmath as mp
from common import cH, C0, KB
e2 = mp.e**2
def parts(k0, eps, delta):
    Vbar = 2*k0 - 1; r = eps**(mp.mpf(2)/3)
    mr = mp.floor(2*cH/r) + 1; Phi = 4*mr*(k0-1); alpha = r/(2*Phi); tau = alpha/(2*e2)
    eta = min(delta/4, eps/32)
    R2 = mp.log(4/(tau*delta))/tau
    R3 = mp.log(1/(tau*eta))/(e2*tau)
    R4 = 36864*Vbar*r*mp.log(e2*cH/r)/eps**2
    den = k0*eps**(-mp.mpf(4)/3)*mp.log(k0/(eps*delta))
    return 2*R2/den, 2*R3/den, 2*R4/den, tau, r, mr
worst = [0, 0, 0]; arg = [None]*3
eps_grid = [mp.mpf(10)**(-mp.mpf(j)/8) for j in range(1, 240)] + [mp.mpf(x) for x in ['0.9','0.95','0.99','0.999','0.9999']]
del_grid = [mp.mpf(x) for x in ['0.9999','0.999','0.99','0.9','0.5','0.1','1e-3','1e-8','1e-30']]
for k0 in [2, 3, 4, 5, 10, 100, 1000, 10**5, 10**7]:
    for e in eps_grid:
        for dl in del_grid:
            p = parts(k0, e, dl)
            for i in range(3):
                if p[i] > worst[i]: worst[i] = p[i]; arg[i] = (k0, mp.nstr(e, 5), mp.nstr(dl, 5))
            T = 16*e2*(2*cH+1)*(k0-1)*e**(-mp.mpf(4)/3)
            assert 1/p[3] <= T*(1+mp.mpf('1e-40')), "tau^{-1} <= T fails"
            assert p[5] <= (2*cH+1)/p[4]
for i, nm in enumerate(["2R2'", "2R3'", "2R4'"]):
    print(nm, "sup ratio =", mp.nstr(worst[i], 6), "at", arg[i])
A = 2*16*e2*(2*cH+1)*mp.mpf(1)/2*mp.log(64*e2*(2*cH+1))/mp.log(2)
B = 2*16*(2*cH+1)*mp.mpf(1)/2*mp.log(512*e2*(2*cH+1))/mp.log(2)
Cc = 73728*mp.mpf(3)/2*mp.log(e2*cH)/mp.log(2)
print("analytic limits at k0=2, eps,delta->1:", mp.nstr(A, 6), mp.nstr(B, 6), mp.nstr(Cc, 6))
for k0 in [2,3,4,10,100,10**4]:
    val = 73728*mp.mpf(2*k0-1)/k0*mp.log(e2*cH)/mp.log(k0)
    print("  2R4' limit at k0 =", k0, ":", mp.nstr(val, 6))
print("384^2 (C0+2 sqrt ln2)^2 =", mp.nstr(384**2*(C0()+2*mp.sqrt(mp.log(2)))**2, 6), "<= K_B =", mp.nstr(KB(), 6))
