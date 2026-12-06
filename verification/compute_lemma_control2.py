# compute_lemma_control2.py -- (role: compute) stronger positive control for Lemma (2):
# find, by annealing, line multisets in AG(2,11) of size N covering every point >= 3 times with every
# direction count >= 2, far from the trivial "pencil" structure; check the general consequence
# Y^2 G, XY G, X^2 G in (X^11, Y^11) where G = prod_d l_d^{m_d-2}, deg G = N-24
# (for N = 42 this is exactly: coefficients of X^8Y^10, X^9Y^9, X^10Y^8 vanish).
import random, sys, math
from collections import Counter
P = 11
random.seed(11)
ALL = [(m, c) for m in range(P + 1) for c in range(P)]
def pts_on(line):
    m, c = line
    if m == P: return [(c, y) for y in range(P)]
    return [(x, (m * x + c) % P) for x in range(P)]
PTS = {l: pts_on(l) for l in ALL}

def G_of(lines):
    md = Counter(l[0] for l in lines)
    poly = {(0, 0): 1}
    for d in range(P + 1):
        for _ in range(md[d] - 2):
            new = Counter()
            for (i, j), c in poly.items():
                if d == P:
                    new[(i + 1, j)] = (new[(i + 1, j)] + c) % P
                else:
                    new[(i, j + 1)] = (new[(i, j + 1)] + c) % P
                    new[(i + 1, j)] = (new[(i + 1, j)] - d * c) % P
            poly = new
    return poly

def cond_ok(poly):
    for (i, j), c in poly.items():
        if c % P == 0: continue
        if (i <= 10 and j <= 8) or (i <= 9 and j <= 9) or (i <= 8 and j <= 10):
            return False
    return True

def anneal(N, iters=40000):
    # state: list of N lines with each direction >= 2
    lines = [(d, random.randrange(P)) for d in range(P + 1) for _ in range(2)] + random.choices(ALL, k=N - 24)
    cov = Counter()
    for l in lines:
        for p in PTS[l]: cov[p] += 1
    deficit = lambda cv: sum(max(0, 3 - cv[(x, y)]) for x in range(P) for y in range(P))
    cur = deficit(cov)
    T = 2.0
    md = Counter(l[0] for l in lines)
    for it in range(iters):
        if cur == 0: return lines
        i = random.randrange(N)
        old = lines[i]; new = random.choice(ALL)
        if old[0] != new[0] and md[old[0]] <= 2: continue
        # delta
        d = 0
        for p in PTS[old]:
            if cov[p] <= 3: d += 1
            cov[p] -= 1
        for p in PTS[new]:
            if cov[p] < 3: d -= 1
            cov[p] += 1
        if d <= 0 or random.random() < math.exp(-d / T):
            lines[i] = new; cur += d; md[old[0]] -= 1; md[new[0]] += 1
        else:
            for p in PTS[new]: cov[p] -= 1
            for p in PTS[old]: cov[p] += 1
        T = max(0.05, T * 0.9998)
    return None

out = []
for N in (42, 46, 50, 60):
    found = ok = 0; tries = 0; info = []
    while found < 25 and tries < 300:
        tries += 1
        L = anneal(N)
        if L is None: continue
        found += 1
        cov = Counter()
        for l in L:
            for p in PTS[l]: cov[p] += 1
        assert all(cov[(x, y)] >= 3 for x in range(P) for y in range(P))
        g = G_of(L)
        ok += cond_ok(g)
        info.append((max(cov.values()), max(Counter(L).values()), len(set(L))))
    out.append(f"N={N}: tries {tries}, coverings found {found}, condition holds in {ok}; (maxcov,maxmult,#distinct) sample {info[:4]}")
    print(out[-1], flush=True)
with open(sys.argv[1] if len(sys.argv) > 1 else "compute_lemma_control2_out.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(out) + "\n")
