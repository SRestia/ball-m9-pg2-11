# sec6_verify.py -- adversarial check of Section 6 (t = 8) of the original proof draft
# Pure stdlib. Field K = F_11.
import itertools
from collections import Counter

p = 11
K = range(p)
inv = {x: pow(x, p - 2, p) for x in range(1, p)}

def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return r

def E_poly(u):
    """monic prod (Z-s)^{u_s}, coefficients from highest degree down."""
    P = [1]
    for s in K:
        for _ in range(u[s]):
            P = polymul(P, [1, (-s) % p])
    return P

def psum(u, j):
    return sum(u[s] * pow(s, j, p) for s in K) % p

def energy(u):
    return sum((x - 1) ** 2 for x in u)

# ---------- 1. outer directions: centroid forces extras at +-a or both at 0 ----------
outer_ok = True
for s1 in K:
    for s2 in K:
        if (s1 + s2) % p == 0:
            ex = Counter([s1, s2])
            if not ((s1 == s2 == 0) or (s1 != s2)):
                outer_ok = False
print("[1] outer: extras (s1,s2) with s1+s2=0 are {a,-a} (a!=0) or {0,0}:", outer_ok)

# ---------- 2. enumerate all inner local types ----------
# u in [0,5]^11, sum 13, #positive in 5..7, gap: e3=e4=e5=0 (coeff of Z^10,Z^9,Z^8)
def gen(i, rem, cur):
    if i == p:
        if rem == 0:
            yield tuple(cur)
        return
    for x in range(0, min(5, rem) + 1):
        if rem - x <= 5 * (p - 1 - i):
            cur.append(x)
            yield from gen(i + 1, rem - x, cur)
            cur.pop()

# use power sums: with Newton, e_k for k<=5 determined by p_1..p_5
def elem_from_psums(ps, kmax):
    e = [1] + [0] * kmax
    for k in range(1, kmax + 1):
        s = 0
        for i in range(1, k + 1):
            s += ((-1) ** (i - 1)) * e[k - i] * ps[i]
        e[k] = s * inv[k] % p
    return e

inner_types = []
cnt = 0
for u in gen(0, 13, []):
    cnt += 1
    npos = sum(1 for x in u if x > 0)
    if not (5 <= npos <= 7):
        continue
    ps = [None] + [psum(u, j) for j in range(1, 6)]
    e = elem_from_psums(ps, 5)
    if e[3] == 0 and e[4] == 0 and e[5] == 0:
        inner_types.append(u)
print("[2] vectors enumerated:", cnt, " gap-satisfying inner types:", len(inner_types))
# sanity: cross-check gap by explicit polynomial on a sample
for u in inner_types[:200]:
    P = E_poly(u)
    assert P[3] == 0 and P[4] == 0 and P[5] == 0
print("    explicit-polynomial cross-check on 200 samples OK")

two5 = [u for u in inner_types if sorted(u, reverse=True)[:2] == [5, 5]]
five4 = [u for u in inner_types if 5 in u and 4 in u]
print("[2a] types with two 5s:", len(two5),
      " shapes:", Counter(tuple(sorted([x for x in u if x], reverse=True)) for u in two5))
# check symmetry about midpoint of the two 5-positions, singles at mid, mid+-3w
sym_ok = True
for u in two5:
    f = [s for s in K if u[s] == 5]
    a, b = f
    m = (a + b) * inv[2] % p
    w = (b - m) % p
    singles = sorted(s for s in K if u[s] == 1)
    expect = sorted([m, (m + 3 * w) % p, (m - 3 * w) % p])
    if singles != expect:
        sym_ok = False
print("     singles = {m, m+-3w} with 5s at m+-w:", sym_ok)
print("[2b] types with both a 5 and a 4:", len(five4))
nonheavy = [u for u in inner_types if u not in two5]
print("[2c] max energy heavy:", max(energy(u) for u in two5),
      " min:", min(energy(u) for u in two5))
print("     max energy non-heavy:", max(energy(u) for u in nonheavy))
print("     non-heavy shapes reaching 30:",
      Counter(tuple(sorted([x for x in u if x], reverse=True)) for u in nonheavy if energy(u) == 30))

# ---------- 3. linear systems in the text ----------
# (5,5): Z^5(Z-1)^5(Z^3+aZ^2+bZ+c)
sols = []
for a, b, c in itertools.product(K, K, K):
    P = polymul(polymul(E_poly([5, 5] + [0] * 9), [1]), [1, a, b, c])
    if P[3] == 0 and P[4] == 0 and P[5] == 0:
        sols.append((a, b, c))
print("[3a] (5,5) cubic solutions:", sols)
cub = [1, 4, 4, 1]
roots = [s for s in K if sum(cub[i] * pow(s, 3 - i, p) for i in range(4)) % p == 0]
print("     roots of Z^3+4Z^2+4Z+1:", roots, " (-1,2,1/2)=", [(-1) % p, 2, inv[2]])
# (5,4): quartic family
sols = []
base = E_poly([4 if s == 1 else (5 if s == 0 else 0) for s in K])
for a, b, c, d in itertools.product(K, K, K, K):
    P = polymul(base, [1, a, b, c, d])
    if P[3] == 0 and P[4] == 0 and P[5] == 0:
        sols.append((a, b, c, d))
print("[3b] (5,4) quartic solutions count:", len(sols))
T = [1, 0, 7, (-1) % p, 8]
U = [0, 1, 5, 3, 8]
fam = sorted(tuple((T[i] + a * U[i]) % p for i in range(1, 5)) for a in K)
print("     equals {T + aU}:", fam == sorted(sols))
def ev(P, s):
    return sum(P[i] * pow(s, len(P) - 1 - i, p) for i in range(len(P))) % p
print("     U roots:", [s for s in K if ev(U[1:], s) == 0])
print("     table -T/U:", [(-ev(T, s) * inv[ev(U[1:], s)]) % p for s in K])
# ---------- 3c. (5,3,1,1,1) in t=10 and U cubic not needed here ----------

# ---------- 4. global constraints: p1=0 (centroid), p7=0 (C7==0) => symmetric ----------
cands = [u for u in inner_types if psum(u, 1) == 0 and psum(u, 7) == 0]
sym = [u for u in cands if all(u[s] == u[(-s) % p] for s in K)]
print("[4] inner types with p1=p7=0:", len(cands), " of which symmetric:", len(sym))
# heavy with p1 = 0: midpoint 0 ?
h0 = [u for u in two5 if psum(u, 1) == 0]
print("    heavy with p1=0:", len(h0), " all odd/symmetric about 0:",
      all(u[s] == u[(-s) % p] for u in h0 for s in K), " all u_0=1:", all(u[0] == 1 for u in h0))
print("    M2 at heavy (p2) values / w^2:",
      set(psum(u, 2) * inv[pow([s for s in K if u[s] == 5][0], 2, p)] % p for u in h0))
# Delta argument standalone
bad = 0
for D in itertools.product(range(-5, 6), repeat=5):
    if sum(abs(x) for x in D) > 13 or all(x == 0 for x in D):
        continue
    if all(sum(D[s - 1] * pow(s, j, p) for s in range(1, 6)) % p == 0 for j in (1, 3, 5, 7)):
        bad += 1
print("    nonzero Delta in [-5,5]^5, sum|D|<=13, killing j=1,3,5,7:", bad)

# ---------- 5. 'no-Braun' ending: symmetric types by u_0 ----------
for u0 in (1, 3, 5):
    S = [u for u in sym if u[0] == u0]
    nh = [u for u in S if u not in two5]
    print("[5] u_0=%d: symmetric types %d, heavy %d, max non-heavy energy %s" %
          (u0, len(S), len([u for u in S if u in two5]),
           max((energy(u) for u in nh), default=None)))
# u_0 = 3 with p2 = 0 (Q = 0) -- should be empty
S3 = [u for u in sym if u[0] == 3 and psum(u, 2) == 0]
print("    u_0=3 symmetric with p2=0:", len(S3))
S3e = [u for u in sym if u[0] == 3 and energy(u) >= 20]
print("    u_0=3 symmetric energy>=20, #nonzero pairs:",
      Counter(sum(1 for s in range(1, 6) if u[s] > 0) for u in S3e))
# (12): u_0=5 dirs: max part at nonzero position; u_0=3 dir: max part at nonzero pos
print("    max nonzero-position part, u_0=5:",
      max(max(u[1:]) for u in sym if u[0] == 5),
      " u_0=3:", max(max(u[1:]) for u in sym if u[0] == 3))
# energy bookkeeping
print("    (1,3),h=4:", 4 * 38 + 30 + 3 * 28, " (2,1),h=4:", 4 * 38 + 2 * 30 + 28 + 26,
      " needed 270")
# heavy value d(V) = +-5w not in {0,+-w,+-3w}
print("    5^2 mod 11 =", 25 % p, "; +-5 in {0,+-1,+-3}?",
      any(x in (0, 1, 10, 3, 8) for x in (5, 6)))

# ---------- 6. quadratic-character claim ----------
sq = {x * x % p for x in range(1, p)}
dirs = [(1, y) for y in K] + [(0, 1)]
maxsq_nonsquare_form = 0
viol = 0
for A, B, C in itertools.product(K, K, K):
    if (A, B, C) == (0, 0, 0):
        continue
    vals = [(A * x * x + B * x * y + C * y * y) % p for x, y in dirs]
    nsq = sum(1 for v in vals if v in sq)
    # is the form a square of a linear form?
    is_sq = any(all((A, B, C) == ((l1 * l1) % p, (2 * l1 * l2) % p, (l2 * l2) % p)
                    for _ in [0]) for l1 in K for l2 in K)
    if not is_sq:
        maxsq_nonsquare_form = max(maxsq_nonsquare_form, nsq)
        if nsq >= 9:
            viol += 1
print("[6] max #directions with nonzero-square value for non-square forms:",
      maxsq_nonsquare_form, " violations (>=9):", viol)

# ---------- 7. energy identity (5) for t=8 ----------
n = 35
print("[7] (5) at n=35:", n * (n - 1) + 12 * n - 6 * 12 * n + 9 * 132, n * n - 61 * n + 1188)
# central inversion nontrivial in PGL(3,11)
M = [[p - 1, 0, 0], [0, p - 1, 0], [0, 0, 1]]
scalar = all(M[i][j] == (M[0][0] if i == j else 0) for i in range(3) for j in range(3))
print("    diag(-1,-1,1) scalar in GL(3,11)?", scalar)
