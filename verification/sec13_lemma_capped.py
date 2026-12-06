"""sec13: re-check lemma (2)-(3) consequences with the geometric cap e <= EMAX.
In sec13_checks.py the pure algebraic condition was tested WITHOUT a multiplicity cap and
'failed' only through exponents >= 11 (e.g. x^18 = x^11 * x^7 lies in (X^11,Y^11)).
The lemma's proof uses e(L) <= 9 (a line has at most 12 points). Here we impose e <= 10
(weaker than 9, so a stronger check) and verify: v in [6,8], max e <= 7, given a zero direction.
"""
import itertools, time
P = 11
EMAX = 10
t0 = time.time()
def polymul1(A, B):
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                C[i + j] = (C[i + j] + a * b) % P
    return C
pw = {}
for lam in range(P):
    pw[(lam, 0)] = [1]
    for m in range(1, 19):
        pw[(lam, m)] = polymul1(pw[(lam, m - 1)], [(-lam) % P, 1])
def cond(G):
    return G[8] == 0 and G[9] == 0 and G[10] == 0
def compositions(n, k, lo, hi):
    if k == 0:
        if n == 0: yield ()
        return
    for a in range(lo, min(hi, n - lo * (k - 1)) + 1):
        for rest in compositions(n - a, k - 1, lo, hi):
            yield (a,) + rest

# full enumeration over v <= 8 with 0,1 in support (AGL(1,11) normalisation), cap EMAX
from collections import Counter
hist = Counter(); bad = []
for v in range(1, 9):
    if v == 1:
        cands = [((0,), (18,))]
    else:
        cands = (((0, 1) + rest, ex) for rest in itertools.combinations(range(2, 11), v - 2)
                 for ex in compositions(18, v, 1, EMAX))
    for supp, ex in cands:
        if max(ex) > EMAX: continue
        G = [1]
        for lam, m in zip(supp, ex):
            G = polymul1(G, pw[(lam, m)])
        if cond(G):
            hist[(v, max(ex))] += 1
            if v < 6 or max(ex) > 7: bad.append((supp, ex))
    print("v =", v, "done", round(time.time() - t0, 1), "s", flush=True)
print("admissible (v, max e) histogram (supports normalised to contain 0,1):", sorted(hist.items()))
print("PASS" if not bad else "FAIL", "lemma with cap e<=%d: all admissible have 6<=v<=8 and max e<=7" % EMAX)
print("violations:", bad[:10])
