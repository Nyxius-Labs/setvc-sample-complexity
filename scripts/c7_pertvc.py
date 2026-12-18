"""C7 check: every class within k points of the degree-<=t polynomial graphs over F_q
shatters some (t+1)-set once q-1 > 2^(t+1)(t+1)k.  Brute force on small cases with
several adversarial perturbation maps, plus the averaging bound E[F_sigma] <= (t+1)k/(q-1)."""
import itertools, random, sys

def polys(q, t):
    return list(itertools.product(range(q), repeat=t+1))  # coefficients c0..ct

def ev(c, x, q):
    v = 0
    for a in reversed(c):
        v = (v*x + a) % q
    return v

def graph(c, q):
    return frozenset((x, ev(c, x, q)) for x in range(q))

def perturb(strategy, q, t, k, P, rng):
    """return list of sets phi(p) (as frozensets of points), |phi(p) xor G(p)| <= k"""
    out = []
    allpts = [(x, y) for x in range(q) for y in range(q)]
    for c in P:
        G = set(graph(c, q))
        if strategy == 'remove_x0':
            rem = [(x, ev(c, x, q)) for x in range(k)]
            G -= set(rem)
        elif strategy == 'random':
            for _ in range(k):
                if rng.random() < 0.5:
                    G.discard(rng.choice(sorted(G)))
                else:
                    G.add(rng.choice(allpts))
        elif strategy == 'add_shift':
            # add points just above the graph at x=0..k-1
            for x in range(k):
                G.add((x, (ev(c, x, q)+1) % q))
        elif strategy == 'hash_remove':
            # remove the point at x = h(c) (a function of the polynomial)
            xs = (sum((i+1)*a for i, a in enumerate(c)) * 7 + 3) % q
            G.discard((xs, ev(c, xs, q)))
        elif strategy == 'hash_add':
            xs = (sum((i+2)*a for i, a in enumerate(c)) * 5 + 1) % q
            G.add((xs, (ev(c, xs, q) + 1 + (c[0] % (q-1))) % q))
        out.append(frozenset(G))
    return out

def shattered(S, fam):
    pats = set()
    for h in fam:
        pats.add(tuple(1 if s in h else 0 for s in S))
        if len(pats) == 2**len(S):
            return True
    return len(pats) == 2**len(S)

def find_shattered(q, t, fam, rng, tries):
    for _ in range(tries):
        xs = rng.sample(range(q), t+1)
        S = [(x, rng.randrange(q)) for x in xs]
        if shattered(S, fam):
            return S
    return None

def avg_bad_fraction(q, t, k, P, phi, nS, rng):
    """estimate max_sigma E_S[F_sigma(S)] with S uniform over (t+1)-sets with distinct x"""
    worst = 0.0
    G = [graph(c, q) for c in P]
    tot = {}
    for _ in range(nS):
        xs = rng.sample(range(q), t+1)
        S = [(x, rng.randrange(q)) for x in xs]
        cnt = {}; bad = {}
        for g, h in zip(G, phi):
            sig = tuple(1 if s in g else 0 for s in S)
            cnt[sig] = cnt.get(sig, 0) + 1
            E = g ^ h
            if any(s in E for s in S):
                bad[sig] = bad.get(sig, 0) + 1
        for sig in cnt:
            tot.setdefault(sig, []).append(bad.get(sig, 0)/cnt[sig])
    for sig, v in tot.items():
        worst = max(worst, sum(v)/len(v))
    return worst

if __name__ == '__main__':
    rng = random.Random(12345)
    ok = True
    for (t, q, k, tries, nS) in [(1, 11, 1, 3000, 400), (1, 13, 1, 3000, 400), (1, 23, 2, 3000, 300), (2, 29, 1, 400, 40)]:
        assert q - 1 > 2**(t+1)*(t+1)*k
        P = polys(q, t)
        for strat in ['remove_x0', 'random', 'add_shift', 'hash_remove', 'hash_add']:
            phi = perturb(strat, q, t, k, P, rng)
            assert all(len(graph(c, q) ^ h) <= k for c, h in zip(P, phi))
            S = find_shattered(q, t, phi, rng, tries)
            wb = avg_bad_fraction(q, t, k, P, phi, nS, rng)
            bound = (t+1)*k/(q-1)
            print(f"t={t} q={q} k={k} {strat:12s} shattered set found: {S is not None}  "
                  f"max_sigma avg bad fraction={wb:.4f}  bound (t+1)k/(q-1)={bound:.4f}  ok={wb <= bound + 0.03}")
            ok &= (S is not None)
    print("ALL SHATTERED:", ok)
