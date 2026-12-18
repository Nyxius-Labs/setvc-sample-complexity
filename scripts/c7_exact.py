"""Exact E_S[F_sigma(S)] for t=1 (all ordered S with distinct x), compared with (t+1)k/(q-1)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools, random
from c7_pertvc import polys, graph, perturb
rng = random.Random(7)
for (q, k) in [(11, 1), (13, 1)]:
    t = 1
    P = polys(q, t)
    G = [graph(c, q) for c in P]
    for strat in ['remove_x0', 'random', 'hash_remove']:
        phi = perturb(strat, q, t, k, P, rng)
        E = [g ^ h for g, h in zip(G, phi)]
        sums = {}
        nS = 0
        for a0 in range(q):
            for a1 in range(q):
                if a1 == a0: continue
                for b0 in range(q):
                    for b1 in range(q):
                        S = ((a0, b0), (a1, b1)); nS += 1
                        cnt = {}; bad = {}
                        for g, e in zip(G, E):
                            sig = (S[0] in g, S[1] in g)
                            cnt[sig] = cnt.get(sig, 0) + 1
                            if S[0] in e or S[1] in e:
                                bad[sig] = bad.get(sig, 0) + 1
                        for sig in cnt:
                            sums[sig] = sums.get(sig, 0.0) + bad.get(sig, 0)/cnt[sig]
        worst = max(v/nS for v in sums.values())
        print(f"q={q} k={k} {strat:12s} exact max_sigma E[F_sigma]={worst:.5f}  bound={(t+1)*k/(q-1):.5f}  ok={worst <= (t+1)*k/(q-1)+1e-12}")
