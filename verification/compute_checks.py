# compute_checks.py -- (role: compute) recompute all other machine-checkable claims of the original proof draft
import sys, itertools, random
from fractions import Fraction
from collections import Counter

P = 11
INV = [0] + [pow(k, P - 2, P) for k in range(1, P)]
out = []
def pr(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s, flush=True)

def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % P
    return r
def peval(c, x):  # c[i] coefficient of Z^i
    return sum(ci * pow(x, i, P) for i, ci in enumerate(c)) % P
def ppow_lin(s, m):  # (Z - s)^m
    r = [1]
    for _ in range(m):
        r = polymul(r, [(-s) % P, 1])
    return r

# ---------------- Section 1 ----------------
pr("## Section 1")
N, NL = 43, 133
S1 = N * 12; S2 = N * 42
pr("sum i x_i =", S1, " sum i(i-1) x_i =", S2)
Se = S1 - 3 * NL
See1 = S2 - 6 * S1 + 12 * NL   # (i-3)(i-4) = i(i-1) - 6i + 12
pr("sum e =", Se, " sum e(e-1) =", See1, " sum e^2 =", See1 + Se, " 423>3*117:", See1 + Se > 3 * Se)
pr("=> e_max >= ceil(423/117) =", -(-(See1 + Se) // Se), " so t >= ", 3 + -(-(See1 + Se) // Se))
pr("point identity: P in B sum e =", (42 + 12) - 36, "; P not in B sum e =", 43 - 36)
# partitions of 7
def parts(n, mx):
    if n == 0: yield (); return
    for k in range(min(n, mx), 0, -1):
        for r in parts(n - k, k): yield (k,) + r
P7 = list(parts(7, 7))
doc = [(7,), (6,1), (5,2), (5,1,1), (4,3), (4,2,1), (4,1,1,1), (3,3,1), (3,2,2), (3,2,1,1), (3,1,1,1,1),
       (2,2,2,1), (2,2,1,1,1), (2,1,1,1,1,1), (1,)*7]
pr("partitions of 7:", len(P7), " doc list equals:", sorted(P7) == sorted(doc))
pr("outer pt on 10-line (e=7): other parts:", [p for p in P7 if p[0] == 7])
pr("outer pt on 9-line (e=6): ", [p for p in P7 if 6 in p])
# t=7 : all nonneg integer solutions x3..x7
sols = []
for x7 in range(0, 19):            # 5 x7 <= 90
    for x6 in range(0, NL + 1):
        for x5 in range(0, NL + 1 - x6 - x7):
            for x4 in range(0, NL + 1 - x5 - x6 - x7):
                x3 = NL - x4 - x5 - x6 - x7
                if 3*x3+4*x4+5*x5+6*x6+7*x7 != S1: continue
                if 6*x3+12*x4+20*x5+30*x6+42*x7 != S2: continue
                sols.append((x3, x4, x5, x6, x7))
pr("t=7 integer solutions (x3..x7) with x7<=18:", sols)
pr("  identity sum e(e-3) = 4x7-2x4-2x5 = 72 :", all(4*s[4]-2*s[1]-2*s[2] == 72 for s in sols))
ab = [(a, b) for a in range(13) for b in range(13) if 4*a + 3*b == 18 and a + b <= 12]
pr("  (a,b) with 4a+3b=18:", ab, " 18*7=", 18*7, " ->#a=3 points:", 126 // 3, " C(18,2)=", 18*17//2, " 42*C(3,2)=", 42*3)

# ---------------- Lemma consequences ----------------
pr("x3 bounds: 43*4/3 =", Fraction(43*4, 3), " 43*6/3 =", 43*6//3)

# ---------------- Section 3 identities ----------------
pr("## Section 3")
for n in (33, 34, 35):
    pr(f"n={n}: n(n-1)+12n-72n+1188 = {n*(n-1)+12*n-72*n+1188}, n^2-61n+1188 = {n*n-61*n+1188}")
# brute-force check (5) and (10) on random affine sets
random.seed(7)
pts_all = [(x, y) for x in range(P) for y in range(P)]
dirs = [(1, 0)] + [(m, 1) for m in range(P)]  # functionals d(a)=d1 a1 + d2 a2 (12 projective)
ok5 = ok10 = True
for trial in range(30):
    n = random.choice([33, 34, 35, 20, 50])
    A = set(random.sample(pts_all, n))
    tot = 0
    Ns = {}
    for d in dirs:
        Nd = Counter((d[0]*a[0] + d[1]*a[1]) % P for a in A)
        Ns[d] = Nd
        tot += sum((Nd[s] - 3) ** 2 for s in range(P))
    ok5 &= tot == n*n - 61*n + 1188
    for X in pts_all:
        lhs = sum(Ns[d][(d[0]*X[0] + d[1]*X[1]) % P] for d in dirs)
        ok10 &= lhs == n + 11 * (X in A)
pr("identity (5) on 30 random affine sets:", ok5, "; reconstruction (10):", ok10)
ok6 = all(sum((x-1)**2 for x in u) == sum(x*x for x in u) - 2*sum(u) + 11
          for u in ([random.randint(0, 6) for _ in range(11)] for _ in range(1000)))
pr("identity (6) (11 positions) on random u:", ok6)
# C_j(d) coefficient structure: E_d top coefficients = C_j for j<10
ok4 = True
for trial in range(20):
    n = random.choice([33, 34, 35])
    while True:
        A = random.sample(pts_all, n)
        d = random.choice(dirs)
        Nd = Counter((d[0]*a[0] + d[1]*a[1]) % P for a in A)
        if all(Nd[s] >= 2 for s in range(P)): break
    H = [1]
    for a in A: H = polymul(H, [(-(d[0]*a[0]+d[1]*a[1])) % P, 1])
    E = [1]
    for s in range(P): E = polymul(E, ppow_lin(s, Nd[s] - 2))
    for j in range(1, 10):
        ok4 &= H[n - j] == E[(n - 22) - j]
pr("E_d top coefficients j=1..9 equal C_j (H_d) on 20 random sets:", ok4)

# ---------------- Section 4 polynomials ----------------
pr("## Section 4 (t=10)")
cub = [(-1) % P, 6, 3, 1]
pr("Z^3+3Z^2+6Z-1 values s=0..10:", [peval(cub, s) for s in range(P)], " doc: [10,9,9,5,3,9,7,3,3,2,6]")
# derive: singles' power sums -3, Newton
p1 = p2 = p3 = (-3) % P
s1 = p1; s2 = (s1*p1 - p2) * INV[2] % P; s3 = (s2*p1 - s1*p2 + p3) * INV[3] % P
pr("Newton from p1=p2=p3=-3: cubic coeffs [Z^0..Z^3] =", [(-s3) % P, s2, (-s1) % P, 1])
# check (5,3,1,1,1) at 0,1 cannot exist directly: any 3 singles in F11\{0,1}? (also covered by enumeration)
found = []
for trip in itertools.combinations([s for s in range(2, P)], 3):
    E = polymul(polymul(ppow_lin(0, 5), ppow_lin(1, 3)), polymul(polymul(ppow_lin(trip[0],1), ppow_lin(trip[1],1)), ppow_lin(trip[2],1)))
    if E[10] == E[9] == E[8] == 0: found.append(trip)
pr("(5,3,1,1,1) with 5@0,3@1: valid single-triples:", found)
pr("energy check 264 <= 30h+24(10-h) -> h>=", min(h for h in range(11) if 30*h+24*(10-h) >= 264))
pr("264 <= 30h+14(10-h) & 30h<=264 -> h in", [h for h in range(11) if 30*h+14*(10-h) >= 264 and 30*h <= 264])
# Z^7(Z^4+c): nonzero roots
pr("Z^4=-c nonzero solutions max over c:", max(sum(1 for z in range(1, P) if (pow(z, 4, P) + c) % P == 0) for c in range(1, P)))
# C5 argument: f(T)=a1T+..+a4T^4; can f(T)^2=1 hold at >=8 nonzero T ?
best = 0
for a in itertools.product(range(P), repeat=4):
    cnt = sum(1 for T in range(1, P) if (sum(a[i]*pow(T, i+1, P) for i in range(4)) ** 2 - 1) % P == 0)
    best = max(best, cnt)
pr("max #nonzero T with f(T)^2=1 over all f (deg<=4, f(0)=0):", best, " (doc: 8 is impossible)")
pr("-1 is square mod 11:", any(x*x % P == P-1 for x in range(P)))

# ---------------- Section 5 polynomials ----------------
pr("## Section 5 (t=9)")
def solve_mod(Arows, b):  # Gaussian elimination mod P, returns one solution + nullspace basis
    m = len(Arows); ncol = len(Arows[0])
    M = [list(r) + [bb] for r, bb in zip(Arows, b)]
    piv = []; r = 0
    for c in range(ncol):
        pr_ = next((i for i in range(r, m) if M[i][c] % P), None)
        if pr_ is None: continue
        M[r], M[pr_] = M[pr_], M[r]
        iv = INV[M[r][c] % P]; M[r] = [x * iv % P for x in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f*y) % P for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(all(x == 0 for x in M[i][:ncol]) and M[i][ncol] for i in range(m)): return None, None
    sol = [0]*ncol
    for i, c in enumerate(piv): sol[c] = M[i][ncol]
    free = [c for c in range(ncol) if c not in piv]
    null = []
    for f in free:
        v = [0]*ncol; v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i][f]) % P
        null.append(v)
    return sol, null

def coeff_conditions(base, nfree, n, degs):
    # E = base * (Z^nfree + sum_{i<nfree} c_i Z^i); return linear system in c for coefficients at degs
    rows, rhs = [], []
    for dg in degs:
        row = []
        for i in range(nfree):
            mono = [0]*i + [1]
            row.append(polymul(base, mono)[dg] if dg < len(polymul(base, mono)) else 0)
        lead = polymul(base, [0]*nfree + [1])
        rows.append(row); rhs.append((-lead[dg]) % P)
    return rows, rhs
base54 = polymul(ppow_lin(0, 5), ppow_lin(1, 4))
rows, rhs = coeff_conditions(base54, 3, 12, [10, 9, 8])
sol, null = solve_mod(rows, rhs)
pr("(5,4,1,1,1): cubic Z^3+aZ^2+bZ+c with [c,b,a] =", sol, " nullspace:", null, " doc U = Z^3+5Z^2+3Z+8 -> [8,3,5]")
pr("  doc's equations reproduce: rows", rows, "rhs", rhs)
U = [8, 3, 5, 1]
pr("U values s=0..10:", [peval(U, s) for s in range(P)], " doc: [8,6,9,1,10,9,4,1,6,3,9]")
pr("267<=31h+27(9-h) -> h>=", min(h for h in range(10) if 31*h+27*(9-h) >= 267))
# heavy form: Z^6(Z^6+aZ^5+bZ+c): check numbers of nonzero roots
# (direct check that (Z-d0)(Z^11 - eps Z^6) etc. is covered by enumeration script)
pr("O-argument: 3*4+9*2+6 =", 3*4+9*2+6)

# ---------------- Section 6 ----------------
pr("## Section 6 (t=8)")
base55 = polymul(ppow_lin(0, 5), ppow_lin(1, 5))
rows, rhs = coeff_conditions(base55, 3, 13, [10, 9, 8])
sol, null = solve_mod(rows, rhs)
pr("(5,5,..): [c,b,a] =", sol, " null:", null, " doc (a,b,c)=(4,4,1)")
pr("  doc equations rows", rows, "rhs", rhs)
Q3 = [sol[0], sol[1], sol[2], 1]
pr("  roots of Z^3+4Z^2+4Z+1:", [s for s in range(P) if peval(Q3, s) == 0], " (-1,2,1/2) =", ((-1) % P, 2, INV[2]))
pr("  roots symmetric about 1/2 under s->1-s:", sorted({0,1}|set(s for s in range(P) if peval(Q3, s)==0)) == sorted({(1-s)%P for s in [0,1]+[s for s in range(P) if peval(Q3, s)==0]}))
rows, rhs = coeff_conditions(base54, 4, 13, [10, 9, 8])
sol, null = solve_mod(rows, rhs)
pr("(5,4,...): quartic [d0,c,b,a] particular =", sol, " null:", null)
pr("  doc equations rows", rows, "rhs", rhs)
# express family as T + a U : choose a=0 particular
T = None
for lam in range(P):
    v = [(sol[i] + lam*null[0][i]) % P for i in range(4)]
    if v[3] == 0: T = v[:3] + [0]  # a=0
# T coefficients: Z^0..Z^3 plus Z^4
Tpoly = [T[0], T[1], T[2], 0, 1]
pr("  T(Z) (a=0 member) coeffs Z^0..Z^4:", Tpoly, " doc T = Z^4+7Z^2-Z+8 -> [8,10,7,0,1]")
pr("  null vector (as poly Z^0..Z^3) equals U:", null[0] == [8, 3, 5, 1] or [x*INV[null[0][3]]%P for x in null[0]] == [8,3,5,1])
tbl = [(-peval(Tpoly, s) * INV[peval(U, s)]) % P for s in range(P)]
pr("  -T(s)/U(s) table:", tbl, " doc: [10,3,3,5,9,0,3,5,9,4,3]")
cnt = Counter((tbl[s]) for s in range(2, P))
pr("  a-values hit by >=3 s outside {0,1}:", [a for a, c in cnt.items() if c >= 3], " ; T+3U at 1:", (peval(Tpoly, 1) + 3*peval(U, 1)) % P)
pr("  energy bounds: (4,4,3,1,1) K=", sum((x-1)**2 for x in [4,4,3,1,1]+[0]*6), " (5,3,3,1,1) K=", sum((x-1)**2 for x in [5,3,3,1,1]+[0]*6))
pr("  (9): 270-2z <= 240+8h: h>0 for all z<=4:", all(270-2*z > 240 for z in range(5)), "; z<=2 -> h>=", min(h for h in range(9) if 240+8*h >= 266))
pr("  sum_{s} s^2 =", sum(s*s for s in range(P)) % P, "; 10+18 mod 11 =", 28 % P, "; 20*15 =", 300, "<=306")
# rank 4 and kernel
M = [[pow(s, j, P) for s in range(1, 6)] for j in (1, 3, 5, 7)]
sol, null = solve_mod(M, [0]*4)
pr("  matrix rows j=1,3,5,7 cols s=1..5: kernel basis:", null, " (doc: span of (1,2,3,4,5))")
pr("  even power sums over nonzero s (2,4,6,8):", [sum(pow(s, k, P) for s in range(1, P)) % P for k in (2,4,6,8)])
# lambda*s with |Delta| in [-5,5]: absolute values
for lam in range(1, P):
    av = sorted(min(lam*s % P, P - lam*s % P) for s in range(1, 6))
    assert av == [1,2,3,4,5]
pr("  for every lambda!=0, |lambda s| (s=1..5) is a permutation of 1..5: True")
# quadratic forms: character sum and number of nonzero-square values over 12 directions
sq = {x*x % P for x in range(1, P)}
chi = lambda x: 0 if x % P == 0 else (1 if x % P in sq else -1)
maxsq_nondeg = 0; maxsq_all = {}
bad = []
for a, b, c in itertools.product(range(P), repeat=3):
    if (a, b, c) == (0, 0, 0): continue
    vals = [(a*d1*d1 + b*d1*d2 + c*d2*d2) % P for (d1, d2) in dirs]
    nsq = sum(1 for v in vals if v in sq)
    disc = (b*b - 4*a*c) % P
    if disc != 0:
        maxsq_nondeg = max(maxsq_nondeg, nsq)
        if sum(chi(v) for v in vals) != 0: bad.append((a,b,c))
    else:
        # degenerate: if it takes a nonzero square value then it's a square of linear form
        if nsq > 0:
            ok = any(all((vals[i] - (l1*d1 + l2*d2)**2) % P == 0 for i, (d1, d2) in enumerate(dirs)) for l1 in range(P) for l2 in range(P))
            if not ok: bad.append(('deg', a, b, c))
pr("  nondegenerate binary quadratic forms: char-sum over 12 directions always 0:", not [x for x in bad if x[0] != 'deg'],
   "; max #nonzero-square values:", maxsq_nondeg, "(need 9)")
pr("  degenerate forms with a nonzero square value are squares of linear forms:", not [x for x in bad if x[0] == 'deg'])
pr("  sum_x chi(x^2-c) for c!=0:", sorted(set(sum(chi(x*x - c) for x in range(P)) for c in range(1, P))))
pr("  5^2 mod 11 =", 25 % P, "; 14 mod 11 =", 14 % P, "; 3 is square:", 3 in sq, "; 5w not in {0,+-w,+-3w}:", 5 not in {0,1,10,3,8})
pr("  alt ending bounds: u0=1 K<= ", 1-1 and 0 or (0 + 2*(16+4) + 1) - 26 + 11, " u0=3:", (9 + 2*(16+1)) - 26 + 11, " u0=5:", (25 + 2*(9+1)) - 26 + 11)
pr("  (1,3) h=4:", 4*38+30+3*28, " (2,1) h=4:", 4*38+2*30+28+26, " u0=3 energy >=", 270-5*38-2*30, " 3 pairs max:", 3**2+2*(9+1+1)-15)
pr("  (12) bounds: 5+3+4 =", 5+3+4)

# ---------------- Section 7 orbits ----------------
pr("## Section 7 orbits")
INF = P
def mobius(a, b, c, d, x):
    if x == INF:
        return INF if c == 0 else a * INV[c] % P
    den = (c*x + d) % P
    if den == 0: return INF
    return (a*x + b) * INV[den] % P
G = []
seen = set()
for a, b, c, d in itertools.product(range(P), repeat=4):
    if (a*d - b*c) % P == 0: continue
    perm = tuple(mobius(a, b, c, d, x) for x in range(P + 1))
    if perm not in seen:
        seen.add(perm); G.append(perm)
pr("|PGL(2,11)| =", len(G))
def orbits(group, pts, k):
    rem = set(itertools.combinations(pts, k)); n = 0
    while rem:
        S = rem.pop(); n += 1
        for g in group:
            rem.discard(tuple(sorted(g[x] for x in S)))
    return n
for t in (7, 8, 9, 10):
    pr(f"  t={t}: PGL(2,11) orbits on {12-t}-subsets of PG(1,11):", orbits(G, range(P+1), 12 - t))
# cycle type census
def ctype(g):
    seenx = set(); cyc = []
    for x in range(len(g)):
        if x in seenx: continue
        l = 0; y = x
        while y not in seenx: seenx.add(y); y = g[y]; l += 1
        cyc.append(l)
    return tuple(sorted(cyc))
pr("  cycle types census:", sorted(Counter(ctype(g) for g in G).items()))
AGL = [tuple(((a*x + b) % P) for x in range(P)) for a in range(1, P) for b in range(P)]
for k in (2, 3, 4, 5, 6, 7, 8):
    pr(f"  AGL(1,11) orbits on {k}-subsets of F11:", orbits(AGL, range(P), k))
pr("  AGL cycle types:", sorted(Counter(ctype(g) for g in AGL).items()))

with open(sys.argv[1] if len(sys.argv) > 1 else "compute_checks_out.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(out) + "\n")
