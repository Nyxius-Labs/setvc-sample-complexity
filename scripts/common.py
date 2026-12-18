import mpmath as mp
mp.mp.dps = 60

cH = 4*mp.e**2

def C0():
    return mp.sqrt(mp.log(2*cH)) + mp.sqrt(mp.pi/2)

def C1():
    return 24*(C0() + 1 + 2*mp.sqrt(mp.log(2)))

def KB():
    return max(mp.mpf(1024), 256*C1()**2)

def Kconst():
    return 4*KB()

def logbinom(m, k):
    m = mp.mpf(m); k = mp.mpf(k)
    if k < 0 or k > m:
        return -mp.inf
    return mp.loggamma(m+1) - mp.loggamma(k+1) - mp.loggamma(m-k+1)

def Nd(d, k0, m):
    """cell bound of Lemma fewcells: N_1(m)=2+k0 m^3; N_d for d>=2 (Anstee-Furedi)."""
    m = mp.mpf(m)
    if d == 1:
        return 2 + k0*m**3
    kappa = 2**(d+1)
    tot = mp.mpf(0)
    tot += (mp.mpf(k0)+kappa-1)/(kappa+1)*mp.e**logbinom(m, kappa)
    for j in range(kappa):
        tot += mp.e**logbinom(m, j) if j <= m else 0
    return tot

def params(d, k0):
    Vbar = (d+1)*k0 - 1
    w = mp.mpf(Vbar)/d
    Lam = mp.log(2*mp.e**2*cH*w)
    rho1 = 1/(2*w*Lam)
    H1 = (2*cH/rho1)**d
    m1 = mp.floor(H1) + 1
    return dict(Vbar=Vbar, w=w, Lam=Lam, rho1=rho1, H1=H1, m1=m1)

def eps0(d, k0):
    if k0 == 1:
        return mp.mpf(1)/16
    p = params(d, k0)
    return p['rho1']/(16*(k0-1)*Nd(d, k0, p['m1']))

def AF(m, t, kappa):
    """Anstee-Furedi bound (Theorem 1.6 of Anstee and Karp) on forb(m, t K_kappa), t >= 2."""
    tot = (mp.mpf(t)+kappa-1)/(kappa+1)*mp.e**logbinom(m, kappa)
    for j in range(kappa):
        tot += mp.e**logbinom(m, j) if j <= m else 0
    return tot

def Psi_d(d, k0, m):
    """per-pair light-point bound of Lemma (Few cells)(b), d >= 2:
    2 min{(k0-1) AF(m-2, k0), sum_s w_s AF(m-2, ceil(k0/2^s))}, kappa = 2^(d+1) - 2."""
    kappa = 2**(d+1) - 2
    a = (k0-1)*AF(m-2, k0, kappa)
    S = int(mp.floor(mp.log(k0-1, 2) + mp.mpf('1e-30')))
    b = mp.mpf(0)
    for s in range(S+1):
        b += min(2**(s+1)-1, k0-1)*AF(m-2, -(-k0//2**s), kappa)
    return 2*min(a, b)

def Lam_d(d, k0, m):
    """the light-point bound Phi_d(m) of Lemma (Packing under small atoms):
    d = 1: 4 m (k0-1), the per-pair count of Lemma (Few cells)(a); d >= 2: Psi_d(m) of Lemma (Few cells)(b)."""
    if k0 == 1:
        return mp.mpf(0)
    if d == 1:
        return 4*mp.mpf(m)*(k0-1)
    return Psi_d(d, k0, m)

def eps0_new(d, k0):
    if k0 == 1:
        return mp.mpf(1)/16
    p = params(d, k0)
    return p['rho1']/(16*Lam_d(d, k0, p['m1']))
