# Numerical checks

Each script recomputes numbers stated in the paper. Results are named as in the paper (their numbers differ between the arXiv and the conference versions). Run any of them with Python 3 and mpmath (and numpy/scipy for appd.py), from this directory, for example `python3 eps1.py`. The scripts take seconds to a few minutes and use little memory.

| Script | What it checks | Where in the paper |
|---|---|---|
| common.py | constants c_H = 4e^2, C_0, C_1, K_B, K; the threshold eps_0(d, k_0) with the light-point bound Phi_d of Lemma (Packing under small atoms) (Phi_1(m) = 4 m (k_0 - 1); for d >= 2 the per-pair Anstee-Furedi bound of Lemma (Few cells)(b)) | used by the others |
| c_constants.py | C_0 = 3.27, C_1 = 142.5, K_B = 5.20e6, K = 4K_B = 2.08e7 <= 2.1e7; the entropy integral; Vbar rho_1 ln(e^2 c_H/rho_1) <= d | Theorem (Upper bound), proof of the upper bound |
| c4_additive.py | the second term R of Theorem (Upper bound)(a): 2 ceil(max(R_1, R_2, R_3)) <= K(d+L)/eps^2 + 6 ln(1/(eps_0 eps delta))/eps_0 on a grid; the two "in particular" claims | Theorem (Upper bound)(a) and its proof |
| c4_lightpoints.py | the counts of Lemma (Few cells)(a) (at most 2 + 2 k_0 M^2 membership vectors and 4 M^2 (k_0 - 1) points in light cells) on random families and on lines | Lemma (Few cells)(a) |
| c4c_sup.py | the constant K' = 9e5 of Theorem (Upper bound)(b) (largest ratios 1.05e5, 1.71e4, 8.59e5, as eps, delta -> 1 with k_0 = 2), tau^{-1} <= T, and the main-term constant 384^2 (C_0 + 2 sqrt(ln 2))^2 <= K_B | Theorem (Upper bound)(b) and its proof |
| c4c_pairlight.py | the per-pair count of Lemma (Few cells)(a) (at most (4M - 8)(k_0 - 1) light points inside the difference of two of M concepts) on random families with exact k_0 and on lines; the thick-lines example (least k_0 = j + 1) | Lemma (Few cells)(a), Section on open problems |
| c23_lower.py | the constants of Theorem (Lower bound): KL bound, E W, Pr(W > 0.13), the excess-risk margin 1.002 eps with 400 eps^-3 points per set, and the combined constants 2104 and 1.8e4 | Theorem (Lower bound) and its proof |
| c1_finite_diameter.py | the memorisation count of Corollary (Leading term)(i) against exact probabilities | proof of Corollary (Leading term) |
| c7_pertvc.py, c7_exact.py | PERT-VC(C^(t)) = t + 1: brute-force search for shattered sets under several approximation maps, and the exact averaging bound for t = 1 | Theorem (Separation)(c) |
| c6_product.py | PERT-VC of the product class C^(t)_d for d = 2, t = 1, q = 37 | appendix on further classes |
| eps1.py | eps_1(t, delta) of Theorem (Rate for t-almost-disjoint classes) (2.8e-4 at t = 2, 1.03e-6 at t = 100) and the range of eps_1 t^(3/2) | that theorem, its proof, and the appendix on the size of the constants |
| appf_new.py | the values of the table on the size of the constants and the general-threshold and classical-comparison paragraphs | Remark (Size of the constants), appendix on the size of the constants |
| appf.py, appf2.py | the necessity numbers for K* = 2K, the crossings with Theorem D.1 of Ben-David et al. (2026), eps_0 and the degree of 1/eps_0 for d >= 2, and the classical comparison for d = 2, 3 | extension of Proposition (Dependence on k_0), appendix on the size of the constants |
| appd.py | exact probabilities in the appendix on the single-sample learner (0.877, 0.9999; 0.916, 0.416, 0.100, 0.0023, 3.3e-8; the factor 749) | appendix on the single-sample learner |
| appd_identity.py | the memorisation identity and the failing order for every subset S of a six-point instance, in exact arithmetic | appendix on the single-sample learner |
