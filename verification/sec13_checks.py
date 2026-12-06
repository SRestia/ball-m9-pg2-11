"""sec13 verifier: checks for Sections 1, 2 (consequences used later), 3 of the original proof draft.
Pure stdlib, single thread. p = 11.
"""
import itertools, random, sys, time
from math import comb

p = 11
P = p
t0 = time.time()

def ok(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        ok.fails += 1
ok.fails = 0

# ---------- A. basic counting ----------
npts, nlines, k = 43, 133, 12
inc = npts * k
pairs = npts * (npts - 1)
S1 = inc - 3 * nlines
S2m = pairs - 6 * inc + 12 * nlines   # sum (i-3)(i-4)x_i
ok("sum e = 117", S1 == 117)
ok("sum e(e-1) = 306", S2m == 306)
ok("sum e^2 = 423", S2m + S1 == 423)
ok("max e >= 4 (t>=7)", (S2m + S1) > 3 * S1)
# point identity (1): P in B: sum_{L∋P}|L∩B| = 12 + 42; P notin B: 43
ok("(1) inner 18", 12 + 42 - 36 == 18)
ok("(1) outer 7", 43 - 36 == 7)

# ---------- B. partitions of 7 ----------
def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0:
        yield (); return
    for a in range(min(n, maxp), 0, -1):
        for rest in partitions(n - a, a):
            yield (a,) + rest
parts = list(partitions(7))
table = [(7,),(6,1),(5,2),(5,1,1),(4,3),(4,2,1),(4,1,1,1),(3,3,1),(3,2,2),(3,2,1,1),(3,1,1,1,1),
         (2,2,2,1),(2,2,1,1,1),(2,1,1,1,1,1),(1,)*7]
ok("partition table = all 15 partitions of 7", sorted(parts) == sorted(table) and len(parts) == 15)

# ---------- C. t = 7 by exhaustive integer search ----------
# x3..x7 >=0, sum x = 133, sum e x = 117, sum e^2 x = 423, 5 x7 <= 90
sols = []
for x7 in range(0, 19):
    for x6 in range(0, 40):
        for x5 in range(0, 60):
            rem_e = 117 - 4 * x7 - 3 * x6 - 2 * x5
            if rem_e < 0: break
            x4 = rem_e
            if 16 * x7 + 9 * x6 + 4 * x5 + x4 != 423: continue
            x3 = 133 - x7 - x6 - x5 - x4
            if x3 < 0: continue
            sols.append((x3, x4, x5, x6, x7))
ok("t=7: unique spectrum x7=18,x4=x5=0", len(sols) == 1 and sols[0][4] == 18 and sols[0][1] == 0 and sols[0][2] == 0)
print("   t=7 spectra:", sols)
x3, x4, x5, x6, x7 = sols[0]
# point types (a 7-lines, b 6-lines) with 4a+3b=18
types = [(a, b) for a in range(13) for b in range(13) if 4 * a + 3 * b == 18 and a + b <= 12]
ok("t=7 point types a in {0,3}", sorted(a for a, b in types) == [0, 3])
# n0 + n3 = 43, 3 n3 = 126
n3 = 126 // 3
ok("t=7 42 points with a=3; pair count 153 != 126", 3 * n3 == 126 and comb(18, 2) == 153 and n3 * 3 == 126)
# also check through 6-line counts consistency independent: 6-lines * 6 = sum b
# a=3 -> b=2 (42 pts), a=0 -> b=6 (1 pt): sum b = 84+6 = 90 = 6*x6 ?
print("   (side) x6 =", x6, " 6*x6 =", 6 * x6, " sum b =", 42 * 2 + 6)

# ---------- D. lemma monomial step ----------
# polynomials in X,Y as dict {(a,b):c}
def pmul(A, B):
    C = {}
    for (a1, b1), c1 in A.items():
        for (a2, b2), c2 in B.items():
            key = (a1 + a2, b1 + b2)
            C[key] = (C.get(key, 0) + c1 * c2) % P
    return {k: v for k, v in C.items() if v}
W = {(11, 1): 1, (1, 11): P - 1}
W2 = pmul(W, W)
def notinI3(poly):
    return {k: v for k, v in poly.items() if k[0] // 11 + k[1] // 11 < 3}
# all degree-18 monomials with both exponents < 11
mons = [(a, 18 - a) for a in range(8, 11)]
ok("deg-18 monomials with exps<11 are X^8Y^10,X^9Y^9,X^10Y^8", mons == [(8, 10), (9, 9), (10, 8)])
# linear map coeffs -> residue mod I^3; check injective over F_11 by brute force
inj = True
for c in itertools.product(range(P), repeat=3):
    if c == (0, 0, 0): continue
    G = {m: ci for m, ci in zip(mons, c) if ci}
    if not notinI3(pmul(W2, G)):
        inj = False; break
ok("W^2*G in I^3 forces the three coefficients 0", inj)
# also monomials with an exponent >= 11 times W^2 are in I^3
allin = all(not notinI3(pmul(W2, {(a, 18 - a): 1})) for a in range(19) if a >= 11 or 18 - a >= 11)
ok("W^2 * (X^11 or Y^11 multiple) in I^3", allin)
# invariance of I=(X^11,Y^11) under GL(2,11): (aX+bY)^11 = aX^11+bY^11 -- Frobenius, trivially true

# ---------- E. lemma conclusions by enumeration (infinity direction has e=0) ----------
# G(x) = prod_{lam in F11} (x-lam)^{e_lam}, sum e = 18; condition: coeff x^8,x^9,x^10 == 0.
def polymul1(A, B):
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                C[i + j] = (C[i + j] + a * b) % P
    return C
# powers of (x - lam)^m, coefficient lists low->high
pw = {}
for lam in range(P):
    pw[(lam, 0)] = [1]
    for m in range(1, 19):
        pw[(lam, m)] = polymul1(pw[(lam, m - 1)], [(-lam) % P, 1])
def cond(G):
    return G[8] == 0 and G[9] == 0 and G[10] == 0

def compositions(n, parts_, minv=0):
    if parts_ == 0:
        if n == 0: yield ()
        return
    if parts_ == 1:
        if n >= minv: yield (n,)
        return
    for a in range(minv, n - minv * (parts_ - 1) + 1):
        for rest in compositions(n - a, parts_ - 1, minv):
            yield (a,) + rest

# (i) v <= 5: by AGL(1,11) fix 0,1 in support (v>=2); v=1 handled separately
bad_small = []
for lam_m in [(0, 18)]:
    if cond(pw[lam_m]): bad_small.append(((0,), (18,)))
for v in range(2, 6):
    for rest in itertools.combinations(range(2, 11), v - 2):
        supp = (0, 1) + rest
        for ex in compositions(18, v, 1):
            G = [1]
            for lam, m in zip(supp, ex):
                G = polymul1(G, pw[(lam, m)])
            if cond(G):
                bad_small.append((supp, ex))
ok("lemma: no admissible G with 1<=v<=5 (with a zero direction)", not bad_small)
print("   v<=5 counterexamples:", bad_small[:5])

# (ii) some exponent >= 8: put it at 0
bad_big = []
for m0 in range(8, 19):
    for ex in compositions(18 - m0, 10, 0):
        G = pw[(0, m0)]
        for lam, m in zip(range(1, 11), ex):
            if m: G = polymul1(G, pw[(lam, m)])
        if cond(G):
            bad_big.append((m0, ex))
ok("lemma: no admissible G with some e>=8 (with a zero direction)", not bad_big)
print("   e>=8 counterexamples:", bad_big[:5])

# (iii) v >= 9 via DFS with prefix products
bad_large = []
count_nodes = [0]
def dfs(i, G, remaining, v):
    if remaining == 0:
        if v >= 9 and cond(G):
            bad_large.append(tuple(G))
        return
    if i == 11:
        return
    left = 10 - i  # points after point i
    for m in range(0, remaining + 1):
        nv = v + (1 if m else 0)
        need = max(0, 9 - nv)
        if need > left or remaining - m < need:
            continue
        count_nodes[0] += 1
        dfs(i + 1, polymul1(G, pw[(i, m)]) if m else G, remaining - m, nv)
dfs(0, [1], 18, 0)
ok("lemma: no admissible G with v>=9 (with a zero direction)", not bad_large)
print("   v>=9 nodes visited:", count_nodes[0], " time", round(time.time() - t0, 1))

# positive control: v=6,7,8 solutions exist (fix 0,1 in support, count up to AGL normalisation)
pc = {}
for v in (6,):
    cnt = 0; examples = []
    for rest in itertools.combinations(range(2, 11), v - 2):
        supp = (0, 1) + rest
        for ex in compositions(18, v, 1):
            G = [1]
            for lam, m in zip(supp, ex):
                G = polymul1(G, pw[(lam, m)])
            if cond(G):
                cnt += 1
                if len(examples) < 3: examples.append((supp, ex))
    pc[v] = (cnt, examples)
ok("positive control: admissible G with v=6 exist", pc[6][0] > 0)
print("   v=6 admissible (supp containing 0,1):", pc[6][0], pc[6][1])

# ---------- F. Section 3 tools ----------
random.seed(1)
dirs = [(1, 0)] + [(m, 1) for m in range(P)]  # 12 projective directions as functionals d=(d1,d2)
def Hcoeffs(A, d):
    # coefficients high->low of prod (Z - d(a))
    H = [1]
    for (x, y) in A:
        s = (d[0] * x + d[1] * y) % P
        H = [(H[i] if i < len(H) else 0) - (s * H[i - 1] if i >= 1 else 0) for i in range(len(H) + 1)]
        H = [h % P for h in H]
    return H
def esym(A, d, j):
    return Hcoeffs(A, d)[j]

# F1: E_d j-th coeff (from top) = C_j for j<10 whenever division exact.
# Use synthetic A: choose N_s >= 2 per class for one direction to test polynomial division.
def polydiv_hl(N, D):
    N = N[:]; q = []
    while len(N) >= len(D):
        c = N[0] * pow(D[0], -1, P) % P
        q.append(c)
        for i in range(len(D)):
            N[i] = (N[i] - c * D[i]) % P
        N.pop(0)
    return q, N
Z11Z2 = [0] * 23
# (Z^11 - Z)^2 = Z^22 - 2 Z^12 + Z^2 ; high->low index = 22 - deg
Z11Z2[0] = 1; Z11Z2[22 - 12] = P - 2; Z11Z2[22 - 2] = 1
good = True
for trial in range(300):
    n = random.choice([33, 34, 35])
    d = random.choice(dirs)
    # choose points: classes s with N_s>=2
    Ns = [2] * 11
    for _ in range(n - 22): Ns[random.randrange(11)] += 1
    A = []
    for s in range(11):
        # points on line d(a)=s
        line = [(x, y) for x in range(P) for y in range(P) if (d[0] * x + d[1] * y) % P == s]
        A += random.sample(line, Ns[s])
    H = Hcoeffs(A, d)
    q, rem = polydiv_hl(H, Z11Z2)
    # E_d expected prod (Z-s)^{N_s-2}
    E = [1]
    for s in range(11):
        for _ in range(Ns[s] - 2):
            E = [(E[i] if i < len(E) else 0) - (s * E[i - 1] if i >= 1 else 0) for i in range(len(E) + 1)]
            E = [e % P for e in E]
    if any(rem) or q != E or q[:10] != H[:10]:
        good = False; break
ok("(4): E_d polynomial when N_s>=2, = prod (Z-s)^{u_s}, top 10 coeffs = C_j", good)

# F2: C_j homogeneous deg j in d (check on 121 vectors incl. scaling) for random A
good = True
for trial in range(30):
    A = random.sample([(x, y) for x in range(P) for y in range(P)], random.choice([33, 34, 35]))
    for j in range(1, 10):
        for d in [(a, b) for a in range(P) for b in range(P) if (a, b) != (0, 0)]:
            for lam in range(1, P):
                if esym(A, ((lam * d[0]) % P, (lam * d[1]) % P), j) != pow(lam, j, P) * esym(A, d, j) % P:
                    good = False
        # interpolate a degree-j form from values on 12 reps and check form-ness: build form coeffs via solving
    if not good: break
ok("(4): C_j(lambda d) = lambda^j C_j(d)", good)
# polynomial-ness: C_j(d1,d2) equals sum over monomials -- check by verifying C_j agrees with an explicit
# degree-j form obtained by Lagrange on (1,m), m=0..j and (1,0)-direction check of top coefficient.
def form_check(A, j):
    # compute values f(m) = C_j(m,1) for m in F11 -> polynomial in m of degree <= j? and C_j(1,0) = top coeff
    vals = [esym(A, (m, 1), j) for m in range(P)]
    # interpolate degree<=10 poly in m via Lagrange over F11 (exact)
    # coefficients low->high
    coeffs = [0] * P
    for i in range(P):
        # basis poly L_i(m) = prod_{k!=i} (m-k)/(i-k)
        num = [1]; den = 1
        for kk in range(P):
            if kk == i: continue
            num = polymul1(num, [(-kk) % P, 1]); den = den * (i - kk) % P
        c = vals[i] * pow(den, -1, P) % P
        for a in range(len(num)):
            coeffs[a] = (coeffs[a] + c * num[a]) % P
    deg_ok = all(c == 0 for c in coeffs[j + 1:])
    top_ok = coeffs[j] == esym(A, (1, 0), j)
    return deg_ok and top_ok
good = all(form_check(random.sample([(x, y) for x in range(P) for y in range(P)], 34), j) for j in range(1, 10) for _ in range(3))
ok("(4): C_j(m,1) is a poly of degree <= j in m with top coeff C_j(1,0) (binary form of degree j)", good)

# F3: energy identity (5) and reconstruction (10) on random sets
good5 = good10 = True
for trial in range(200):
    n = random.choice([33, 34, 35, 20, 50])
    A = random.sample([(x, y) for x in range(P) for y in range(P)], n)
    Aset = set(A)
    tot = 0
    Nd = {}
    for d in dirs:
        Ns = [0] * P
        for (x, y) in A: Ns[(d[0] * x + d[1] * y) % P] += 1
        Nd[d] = Ns
        tot += sum((c - 3) ** 2 for c in Ns)
    if tot != n * n - 61 * n + 1188: good5 = False
    for X in [(x, y) for x in range(P) for y in range(P)]:
        if sum(Nd[d][(d[0] * X[0] + d[1] * X[1]) % P] for d in dirs) != n + 11 * (X in Aset):
            good10 = False
ok("(5) energy identity sum K_d = n^2-61n+1188", good5)
ok("(5) values 264,270,278", [n * n - 61 * n + 1188 for n in (33, 34, 35)] == [264, 270, 278])
ok("(10) reconstruction sum_d N_{d(X)} = n + 11*1_A(X)", good10)
ok("(6) K = sum u^2 - 2 sum u + 11 (algebra)", all(
    sum((u - 1) ** 2 for u in us) == sum(u * u for u in us) - 2 * sum(us) + 11
    for us in ([random.randrange(6) for _ in range(11)] for _ in range(100))))

# F4: item 1 coordinate/degree matching. Internal direction D, L at infinity with e(L)=7-r,
# affine line d=s has excess u_s. G_D(X,Y)=Y^{7-r} prod (X - sY)^{u_s}.
# Claim: G_D in (X^11,Y^11)  <=>  E_d(Z)=prod (Z-s)^{u_s} has zero coeffs at Z^10,Z^9,Z^8.
def G_in_I(us, eL):
    G = {(0, eL): 1}
    for s, u in enumerate(us):
        for _ in range(u):
            G = pmul(G, {(1, 0): 1, (0, 1): (-s) % P})
    return all(a >= 11 or b >= 11 for (a, b) in G)
def E_gap(us):
    E = [1]  # low->high
    for s, u in enumerate(us):
        E = polymul1(E, pw[(s, u)])
    return all(E[k] == 0 for k in (8, 9, 10) if k < len(E))
good = True; agree_pos = 0
for trial in range(4000):
    r = random.choice([0, 1, 2])
    tot = 11 + r
    us = [0] * 11
    # bias toward few supports to hit positives sometimes
    supp = random.sample(range(11), random.randint(1, 8))
    for _ in range(tot): us[random.choice(supp)] += 1
    a, b = G_in_I(us, 7 - r), E_gap(us)
    if a != b: good = False; break
    agree_pos += a
ok("item 1: G_D in I  <=>  E_d gap at Z^10,Z^9,Z^8 (deg E_d = 11+r, e(L)=7-r)", good)
print("   positives among random trials:", agree_pos)
# also verify the gap is invariant under translation s->s+c and scaling
good = True
for trial in range(2000):
    r = random.choice([0, 1, 2]); us = [0] * 11
    supp = random.sample(range(11), random.randint(1, 8))
    for _ in range(11 + r): us[random.choice(supp)] += 1
    base = E_gap(us)
    for c in range(P):
        for lam in range(1, P):
            us2 = [0] * 11
            for s in range(11): us2[(lam * s + c) % P] += us[s]
            if E_gap(us2) != base: good = False
    if not good: break
ok("item 1: gap property invariant under affine change of s", good)

# F5: external direction extras sum r; internal sum u = 11+r; number positive u_s = v(D)-1
ok("sum u_s internal = n-22 = 11+r", all((33 + r) - 22 == 11 + r for r in (0, 1, 2)))
ok("sum extras external = n-33 = r = 7-(t-3)", all((33 + r) - 33 == 7 - ((10 - r) - 3) for r in (0, 1, 2)))

print("fails:", ok.fails, " total time", round(time.time() - t0, 1), "s")
