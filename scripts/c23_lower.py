"""C2/C3 checks for the lower bound with N = ceil(400 eps^-3) points per set.
(a) n <= d/(C eps^2) with C = 600 (delta < 1/7) and C = 6000 (delta < 1/3); w0 = 0.13; Hoeffding at 0.99.
(b) n <= ln(1/(8 delta))/(256 eps^2), N = max(ceil(400 eps^-3), ceil(100 n/eps))."""
import mpmath as mp
mp.mp.dps = 40
c = mp.mpf(400); w0 = mp.mpf('0.13'); hconf = mp.mpf('0.99')
ln100 = mp.log(100)
# KL bound for gamma <= 1/4
g = mp.linspace(mp.mpf('1e-6'), mp.mpf('0.25'), 2001)
print("max_{gamma<=1/4} KL/gamma^2 =", max(2*x*mp.log((1+2*x)/(1-2*x))/x**2 for x in g), "(must be <= 16)")
for C, dthr in [(600, mp.mpf(1)/7), (6000, mp.mpf(1)/3)]:
    EW = mp.mpf(1)/2 - 4*mp.sqrt(2)/mp.sqrt(C)
    PW = (EW - w0)/(1 - w0)
    pf = hconf*PW
    print(f"C={C}: E W >= {mp.nstr(EW,8)}, P(W>0.13) >= {mp.nstr(PW,8)}, x0.99 = {mp.nstr(pf,8)} > {mp.nstr(dthr,8)} : {pf > dthr}")
    # margin at eps <= 1/16 (worst eps for the sqrt term is eps = 1/16)
    worst = mp.inf
    for e in [mp.mpf(1)/16, mp.mpf(1)/32, mp.mpf('1e-3'), mp.mpf('1e-6')]:
        N = c*e**-3  # lower bound on N
        n = 1/(C*e**2)  # per unit d
        val = 8*e*w0 - n*(1+8*e)/N - mp.sqrt(2*ln100/N)   # with d = 1 worst case
        worst = min(worst, val/e)
    print(f"   min over eps of (excess lower bound)/eps = {mp.nstr(worst,8)} (must be > 1)")
    # monotonicity: ell >= 0.13 dN - n >= ln100/(8 gamma^2)
    e = mp.mpf(1)/16
    ell = w0*c*e**-3 - 1/(C*e**2)
    print(f"   ell_min at eps=1/16, d=1: {mp.nstr(ell,8)} vs ln100/(8 gamma^2) = {mp.nstr(ln100/(8*(4*e)**2),8)}")
# eps-scaling of ell_min/threshold improves as eps decreases (ell ~ eps^-3, thr ~ eps^-2)
# (b)
for e in [mp.mpf(1)/16, mp.mpf('1e-3')]:
    N = c*e**-3
    val = 8*e*mp.mpf('0.5') - mp.mpf('0.015')*e - mp.sqrt(2*ln100/N)
    print(f"(b) eps={mp.nstr(e,5)}: 4eps-0.015eps-sqrt(2ln100/N) = {mp.nstr(val/e,8)} eps (must be > 1)")
print("(b) unseen disagreement >= N/4 >= 100 eps^-3 >= ln100/(128 eps^2):", 100*16 >= ln100/128)
print("(b) 100/256 < 1 so ceil(100 n/eps) <= ceil(ln(1/delta) eps^-3):", 100/256 < 1)
# combined constants
L8 = mp.log(8); L7 = mp.log(7)
print("combined delta in [1/8,1/7): 600(1+ln 8) =", 600*(1+L8))
print("combined delta < 1/8 worst: 856 + 600 ln 8 =", 856 + 600*L8, " (<2104:", 856+600*L8 < 2104, ")")
print("combined delta in [1/7,1/3): 6000(1+ln 7) =", 6000*(1+L7))
print("combined delta < 1/8 with 6000:", 6000 + 6000*L8 + 256, " delta in [1/8,1/7) with 6000:", 6000*(1+L8))
