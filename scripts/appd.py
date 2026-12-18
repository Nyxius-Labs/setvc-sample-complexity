"""Appendix (single-sample learner of Theorem D.1): exact probabilities.
1) Unsplit MERM over C* = {1_{X-{x0}}, 1_{X-U_b}} with f = 1, P(x0)=0.3, P(U_b)=0.28, rest 0.42:
   empirical risks are #x0/n and #U_b/n; it picks 1_{X-U_b} iff #U_b < #x0 (ties counted against).
2) Memorisation count of the proof of D.1: n = ceil((2k ln(1/eps) + 2 ln(2/delta))/eps), eps=delta=0.1,
   probability that n draws contain all 2k/eps instances of mass eps/(2k) (inclusion-exclusion).
3) Factor at k=1000, eps=1/2, ln(1/delta)=1000."""
import mpmath as mp
from scipy.stats import binom
import numpy as np
def p_pick(n):
    a = np.arange(n+1)
    pa = binom.pmf(a, n, 0.3)
    # given #x0 = a, #U_b ~ Bin(n-a, 0.28/0.7)
    pb_less = binom.cdf(a-1, n-a, 0.4)
    return float(np.sum(pa*pb_less))
for n in [2000, 20000]:
    print(f"n={n}: Pr(unsplit learner picks 1_(X minus U_b)) = {p_pick(n):.6f}")
mp.mp.dps = 50
eps = mp.mpf('0.1'); delta = mp.mpf('0.1')
for k in [1, 2, 3, 5, 10]:
    n = int(mp.ceil((2*k*mp.log(1/eps) + 2*mp.log(2/delta))/eps))
    M = int(2*k/eps); p = eps/(2*k)
    allseen = mp.mpf(0)
    for j in range(0, M+1):
        allseen += (-1)**j*mp.binomial(M, j)*(1 - j*p)**n
    # count from the split learner: n1 >= (2k/eps)(ln(2k/eps) + ln(2/delta))
    n1 = int(mp.ceil((2*k/eps)*(mp.log(2*k/eps) + mp.log(2/delta))))
    allseen1 = mp.mpf(0)
    for j in range(0, M+1):
        allseen1 += (-1)**j*mp.binomial(M, j)*(1 - j*p)**n1
    print(f"k={k}: D.1 count n={n}: Pr(all {M} seen) = {mp.nstr(allseen,4)};  split count n1={n1}: Pr = {mp.nstr(allseen1,5)}")
k = 1000; e = mp.mpf('0.5'); L = mp.mpf(1000)
n1 = (2*k/e)*(mp.log(2*k/e) + mp.log(2) + L)
d1 = (1 + L)/e**2 + k*mp.log(1/e)/e
print("factor n1 / D.1 form at k=1000, eps=1/2, ln(1/delta)=1000:", mp.nstr(n1/d1, 5))
