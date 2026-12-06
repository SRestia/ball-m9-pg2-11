# compute_lemma_control.py -- (role: compute) positive/negative control for Lemma (2) of the original proof draft.
# Dual affine plane AG(2,11): a multiset of 42 lines covering every affine point >= 3 times, with
# m_d >= 2 lines in each of the 12 directions. Lemma (2) proof only uses these facts, so it predicts
# G = prod_d l_d^{m_d-2} (degree 18) has zero coefficients at X^8Y^10, X^9Y^9, X^10Y^8.
# Negative control: same direction counts but coverage violated.
import random, sys
from collections import Counter
P = 11
random.seed(2026)
# line = (m, c): m in 0..10 => y = m x + c ; m = 11 (inf) => x = c
def pts_on(line):
    m, c = line
    if m == P: return [(c, y) for y in range(P)]
    return [(x, (m * x + c) % P) for x in range(P)]
ALL = [(m, c) for m in range(P + 1) for c in range(P)]
PTS = {l: pts_on(l) for l in ALL}

def coverage(lines):
    cov = Counter()
    for l in lines:
        for p in PTS[l]: cov[p] += 1
    return cov

def Gcoeffs(lines):
    md = Counter(l[0] for l in lines)
    # homogeneous poly as dict {(i,j): coef} in X^i Y^j ; l_m = Y - m X, l_inf = X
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
    return [poly.get((8, 10), 0), poly.get((9, 9), 0), poly.get((10, 8), 0)], sum(md[d] - 2 for d in md)

def ok_struct(lines, need_cover=True):
    md = Counter(l[0] for l in lines)
    if any(md[d] < 2 for d in range(P + 1)): return False
    if need_cover:
        cov = coverage(lines)
        return all(cov[(x, y)] >= 3 for x in range(P) for y in range(P))
    return True

base = [(m, 0) for m in range(P + 1) for _ in range(3)] + random.sample(ALL, 6)
assert ok_struct(base)
lines = list(base)
pos_tests = pos_ok = 0
distinct = set()
steps = 0
for it in range(60000):
    i = random.randrange(42)
    cand = lines[:i] + [random.choice(ALL)] + lines[i + 1:]
    if ok_struct(cand):
        lines = cand; steps += 1
    if it % 200 == 0:
        key = tuple(sorted(lines))
        if key in distinct: continue
        distinct.add(key)
        co, deg = Gcoeffs(lines)
        assert deg == 18
        pos_tests += 1
        pos_ok += (co == [0, 0, 0])
maxmult = max(Counter(lines).values())
out = []
out.append(f"positive control: accepted moves {steps}, distinct sampled configs {pos_tests}, lemma holds in {pos_ok}")
out.append(f"  last config: max line multiplicity {maxmult}, #distinct lines {len(set(lines))}, max coverage {max(coverage(lines).values())}")
# negative control: random 42-multisets with every direction >=2 but some point covered < 3
neg_tests = neg_fail = 0
while neg_tests < 1000:
    L = [(d, random.randrange(P)) for d in range(P + 1) for _ in range(2)] + random.choices(ALL, k=18)
    if ok_struct(L, need_cover=True): continue
    co, deg = Gcoeffs(L)
    neg_tests += 1
    neg_fail += (co != [0, 0, 0])
out.append(f"negative control (coverage violated): {neg_tests} configs, condition (2) fails in {neg_fail}")
print("\n".join(out))
with open(sys.argv[1] if len(sys.argv) > 1 else "compute_lemma_control_out.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(out) + "\n")
