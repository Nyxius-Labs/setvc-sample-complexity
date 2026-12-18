"""Theorem (Rate): requirements on n' (per half) and eps_1(t,delta), the largest eps below which the
leading requirement R_main = 32(ln(1/delta)+6ln2)/eps^2 is the largest of the four.
R_a = tau^{-1} ln(2/(tau delta)), tau = eps^{4/3}/t           (Step 1, memorisation)
R_b = 16 L*/(3 eps), L* = ln(1/delta) + 2 ln(1/theta0) + 6 ln 2, theta0 = sqrt2 eps^{2/3}  (Step 2)
R_c = 2B(t+1) ln(4eB) + 2B ln(64/delta), B = 363 eps^{-4/3}     (Step 3)"""
import mpmath as mp
mp.mp.dps = 40
def reqs(eps, t, delta):
    L = mp.log(1/delta)
    tau = eps**(mp.mpf(4)/3)/t
    Ra = mp.log(2/(tau*delta))/tau
    Rmain = 32*(L + 6*mp.log(2))/eps**2
    th0 = mp.sqrt(2)*eps**(mp.mpf(2)/3)
    Ls = L + 2*mp.log(1/th0) + 6*mp.log(2)
    Rb = 16*Ls/(3*eps)
    B = 363*eps**(-mp.mpf(4)/3)
    Rc = 2*B*(t+1)*mp.log(4*mp.e*B) + 2*B*mp.log(64/delta)
    return Ra, Rmain, Rb, Rc
def eps1(t, delta):
    f = lambda le: max(reqs(mp.e**le, t, delta)[i] for i in (0, 2, 3)) - reqs(mp.e**le, t, delta)[1]
    lo, hi = mp.log(mp.mpf('1e-40')), mp.log(1/mp.e)
    assert f(lo) < 0 and f(hi) > 0
    for _ in range(200):
        mid = (lo + hi)/2
        if f(mid) < 0: lo = mid
        else: hi = mid
    return mp.e**lo
def explicit_m(eps, t, delta):
    return 2*mp.ceil(max(reqs(eps, t, delta)))
if __name__ == '__main__':
    delta = mp.mpf(1)/8
    for t in [1, 2, 10, 100, 1000]:
        e1 = eps1(t, delta)
        print(f"t={t}: eps_1 = {mp.nstr(e1, 4)}  eps_1 t^1.5 = {mp.nstr(e1*mp.mpf(t)**1.5, 4)}")
    vals = [eps1(t, delta)*mp.mpf(t)**1.5 for t in range(2, 1001)]
    print("t in 2..1000: min eps_1 t^1.5 =", mp.nstr(min(vals), 4), " max =", mp.nstr(max(vals), 4))
    vals1 = [eps1(t, delta)*mp.mpf(t)**1.5 for t in range(1, 1001)]
    print("t in 1..1000: min eps_1 t^1.5 =", mp.nstr(min(vals1), 4), " max =", mp.nstr(max(vals1), 4))
    for t in [10**4, 10**5, 10**6]:
        print(f"t={t}: eps_1 t^1.5 = {mp.nstr(eps1(t, delta)*mp.mpf(t)**1.5, 4)}")
    # monotonicity of ratios on (0, 1/e): spot check
    ok = True
    for t in [1, 2, 100]:
        prev = None
        for j in range(1, 400):
            e = mp.mpf(10)**(-mp.mpf(j)/20)
            if e >= 1/mp.e: continue
            Ra, Rm, Rb, Rc = reqs(e, t, delta)
            r = (Ra/Rm, Rb/Rm, Rc/Rm)
            if prev is not None and any(r[i] > prev[i] for i in range(3)):
                ok = False
            prev = r
    print("ratios increasing in eps (decreasing as eps falls) on grid:", ok)
