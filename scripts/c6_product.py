"""C6 check: product class C^(t)_d (one member of C^(t) on each of d copies), d=2, t=1, one block
F_q^2 per copy, q=37 so that q-1 > 2^{d(t+1)}(t+1)k = 32 for k=1. For several perturbation maps phi
(|phi(h) xor h| <= k = 1 over the whole product), search random 4-sets S (two points with distinct x
in each copy) for one that phi(C) shatters."""
import random, itertools
q, t, d, k = 37, 1, 2, 1
assert q - 1 > 2**(d*(t+1))*(t+1)*k
lines = [(a, b) for a in range(q) for b in range(q)]  # y = a x + b
def on(line, pt):
    a, b = line; x, y = pt
    return (a*x + b) % q == y
rng = random.Random(2027)
def make_phi(strategy):
    # E maps a product member (i1, i2) (indices into lines) to its set of modified points (copy, (x,y))
    def E(i1, i2):
        l1, l2 = lines[i1], lines[i2]
        if strategy == 'remove_copy1_x0':
            return {(0, (0, l1[1] % q))}
        if strategy == 'remove_by_hash':
            c = (i1*31 + i2*17) % 2
            x = (i1 + 3*i2) % q
            l = l1 if c == 0 else l2
            return {(c, (x, (l[0]*x + l[1]) % q))}
        if strategy == 'add_by_hash':
            c = (i1 + i2) % 2
            x = (5*i1 + i2) % q
            l = l1 if c == 0 else l2
            return {(c, (x, (l[0]*x + l[1] + 1 + (i1 % (q-1))) % q))}
        raise ValueError
    return E
def shattered(S, E):
    # S: list of (copy, point); pattern of phi(h) on S
    need = set(itertools.product([0,1], repeat=len(S)))
    for i1 in range(len(lines)):
        for i2 in range(len(lines)):
            mods = E(i1, i2)
            pat = []
            for (c, pt) in S:
                inside = on(lines[i1] if c == 0 else lines[i2], pt)
                if (c, pt) in mods:
                    inside = not inside
                pat.append(1 if inside else 0)
            need.discard(tuple(pat))
            if not need:
                return True
    return False
for strat in ['remove_copy1_x0', 'remove_by_hash', 'add_by_hash']:
    E = make_phi(strat)
    found = None
    for trial in range(20):
        S = []
        for c in range(d):
            xs = rng.sample(range(q), t+1)
            S += [(c, (x, rng.randrange(q))) for x in xs]
        if shattered(S, E):
            found = (trial, S); break
    print(f"{strat:16s}: shattered 4-set found = {found is not None}" + (f" after {found[0]+1} tries" if found else ""))
