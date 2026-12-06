# sec5_ : adversarial check of Section 5 (t = 9) of the original proof draft
# Pure stdlib. Single thread. p = 11.
import itertools, sys
from math import comb

p = 11
K = range(p)
inv = [0] + [pow(i, p - 2, p) for i in range(1, p)]


def pmul(a, b):
    # polys as coefficient lists, index = degree
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return r


def prod_roots(u):
    E = [1]
    for s, m in enumerate(u):
        for _ in range(m):
            E = pmul(E, [(-s) % p, 1])
    return E


def elem_from_power_sums(ps, kmax):
    # ps[j] = power sum p_j (j>=1); returns e[0..kmax] mod p via Newton (k < p needed)
    e = [1] + [0] * kmax
    for k in range(1, kmax + 1):
        acc = 0
        for i in range(1, k + 1):
            acc += (-1) ** (i - 1) * e[k - i] * ps[i]
        e[k] = (acc * inv[k]) % p
    return e


def compositions(total, parts, cap):
    # all tuples of length `parts`, entries 0..cap, summing to total
    if parts == 1:
        if total <= cap:
            yield (total,)
        return
    for x in range(min(cap, total) + 1):
        for rest in compositions(total - x, parts - 1, cap):
            yield (x,) + rest


pw = [[pow(s, j, p) for j in range(12)] for s in K]

# ---------------------------------------------------------------
print("== (5) energy identity: sum_d K_d = n^2-61n+1188 ==")
for t in (8, 9, 10):
    n = 43 - t
    # direct: sum_d sum_s N_s(N_s-1) = n(n-1); sum_d sum_s N_s = 12n
    tot = n * (n - 1) + 12 * n - 6 * 12 * n + 9 * 12 * 11
    print(" t=%d n=%d sumK=%d formula=%d" % (t, n, tot, n * n - 61 * n + 1188))
print(" 34 mod 11 =", 34 % 11, "(invertible -> centroid translation OK)")

# ---------------------------------------------------------------
print("\n== inner directions for t=9: u in {0..6}^11, sum 12 ==")
# conditions: coeff of Z^10,Z^9,Z^8 zero  <=> e2=e3=e4=0 ; C1=0 <=> e1=0
sols_all = []  # (u, e1)
cnt = 0
for u in compositions(12, 11, 6):
    cnt += 1
    ps = [0] * 5
    for j in range(1, 5):
        ps[j] = sum(u[s] * pw[s][j] for s in K if u[s]) % p
    e = elem_from_power_sums(ps, 4)
    if e[2] == 0 and e[3] == 0 and e[4] == 0:
        sols_all.append((u, e[1]))
print(" vectors enumerated:", cnt, " satisfying missing-coefficient condition:", len(sols_all))

# cross-check a sample by direct multiplication
bad = 0
for u, e1 in sols_all:
    E = prod_roots(u)
    assert len(E) == 13 and E[12] == 1
    if not (E[10] == 0 and E[9] == 0 and E[8] == 0 and E[11] == (-e1) % p):
        bad += 1
print(" direct-multiplication cross-check failures:", bad)


def energy(u):
    return sum((x - 1) ** 2 for x in u)


def typ(u):
    return tuple(sorted([x for x in u if x], reverse=True))


from collections import Counter
print(" #positive parts distribution (no lemma restriction imposed):",
      Counter(sum(1 for x in u if x) for u, _ in sols_all))

heavy = [(u, e1) for u, e1 in sols_all if 6 in u]
nonheavy = [(u, e1) for u, e1 in sols_all if 6 not in u]
print(" heavy (has part 6):", len(heavy), " types:", Counter(typ(u) for u, _ in heavy))
print(" heavy energies:", Counter((typ(u), energy(u)) for u, _ in heavy))

# with centroid C1 = 0 (e1 = 0)
heavy0 = [u for u, e1 in heavy if e1 == 0]
print(" heavy with C1=0:", len(heavy0), " all have u_0>=1:", all(u[0] >= 1 for u in heavy0),
      " u_0 values:", Counter(u[0] for u in heavy0))
# check form (8): E = Z * ((Z-c0)^11 - eps (Z-c0)^6)
ok8 = 0
for u in heavy0:
    c0 = u.index(6)
    E = prod_roots(u)
    found = False
    for eps in (1, p - 1):
        A = [1]
        for _ in range(11):
            A = pmul(A, [(-c0) % p, 1])
        Bp = [1]
        for _ in range(6):
            Bp = pmul(Bp, [(-c0) % p, 1])
        F = A[:]
        for i, x in enumerate(Bp):
            F[i] = (F[i] - eps * x) % p
        F = pmul([0, 1], F)
        if F == E:
            found = True
    ok8 += found
print(" heavy C1=0 matching form (8) with d0=0:", ok8, "/", len(heavy0))

# heavy without lemma's positivity restriction: are there heavy solutions with <5 positive parts?
print(" heavy solutions with <5 positive parts:",
      [typ(u) for u, _ in heavy if sum(1 for x in u if x) < 5][:5])

# non-heavy energies
def maxE(lst):
    return max(energy(u) for u in lst) if lst else None

nh_lemma = [u for u, e1 in nonheavy if 5 <= sum(1 for x in u if x) <= 7]
print(" non-heavy, lemma-admissible (5..7 positive parts): count", len(nh_lemma),
      " max energy", maxE(nh_lemma))
print("   types attaining max:", Counter(typ(u) for u in nh_lemma if energy(u) == maxE(nh_lemma)))
print("   with C1=0 too: max energy", maxE([u for u, e1 in nonheavy if e1 == 0 and 5 <= sum(1 for x in u if x) <= 7]))
print("   all non-heavy (any #parts) max energy", maxE([u for u, _ in nonheavy]))
print("   any (5,4,1,1,1)?", any(typ(u) == (5, 4, 1, 1, 1) for u, _ in sols_all))

# partitions of 12, parts<=5, >=5 parts: energy > 27 ?
print(" partitions of 12, max<=5, 5..7 parts, energy>27:")
def parts_gen(n, mx):
    if n == 0:
        yield ()
        return
    for x in range(min(n, mx), 0, -1):
        for r in parts_gen(n - x, x):
            yield (x,) + r
for pa in parts_gen(12, 5):
    if 5 <= len(pa) <= 7:
        en = sum(x * x for x in pa) - 2 * 12 + 11
        if en > 27:
            print("   ", pa, en)

# ---------------------------------------------------------------
print("\n== (5,4,1,1,1): linear system and U(Z) ==")
for a in K:
    for b in K:
        for c in K:
            E = pmul(pmul(prod_roots([5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
                          prod_roots([0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0])), [c, b, a, 1])
            if E[10] == 0 and E[9] == 0 and E[8] == 0:
                vals = [(s ** 3 + a * s * s + b * s + c) % p for s in K]
                print(" (a,b,c)=", (a, b, c), " values on 0..10:", vals)
# check GPT's printed linear equations at that solution
a, b, c = 5, 3, 8
print(" GPT eqs:", (b - 4 * a + 6) % p, (c - 4 * b + 6 * a - 4) % p, (-4 * c + 6 * b - 4 * a + 1) % p)

# ---------------------------------------------------------------
print("\n== inequality 267 <= 31h + 27(9-h) ==")
print(" feasible h:", [h for h in range(10) if 267 <= 31 * h + 27 * (9 - h)])

print("\n== O in A: sum_d N_0 = 34 + 11*1_A(O); lower bound 3*4+9*2+h ==")
for h in range(6, 10):
    print(" h=%d lower bound %d vs 34" % (h, 12 + 18 + h))

# ---------------------------------------------------------------
print("\n== Lemma (1-var form) sanity: deg-18 split poly over F_11, coeffs x^8,x^9,x^10 zero ==")
# count distinct roots w; expect 6<=w<=8
wcount = Counter()
for w in list(range(1, 6)) + list(range(9, 12)):
    for S in itertools.combinations(K, w):
        for m in compositions(18 - w, w, 8):  # multiplicity e <= 9 (a line has <= 12 points)
            mult = [x + 1 for x in m]
            ps = [0] * 11
            for j in range(1, 11):
                ps[j] = sum(mult[i] * pw[S[i]][j] for i in range(w)) % p
            e = elem_from_power_sums(ps, 10)
            if e[8] == 0 and e[9] == 0 and e[10] == 0:
                wcount[w] += 1
    print(" w=%d: solutions %d" % (w, wcount[w]))
    sys.stdout.flush()
print("done")
