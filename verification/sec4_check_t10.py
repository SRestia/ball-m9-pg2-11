# sec4_: independent brute-force checks of Section 4 (t = 10) of the original proof draft
# Field K = F_11. Interior direction: E(Z) = prod_s (Z-s)^{u_s}, sum u_s = 11, u_s <= 7.
p = 11

def polymul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i+j] = (r[i+j] + x*y) % p
    return r

# precompute (Z-s)^k as coefficient list, index = power
lin = {}
for s in range(p):
    lin[(s, 0)] = [1]
    for k in range(1, 12):
        lin[(s, k)] = polymul(lin[(s, k-1)], [(-s) % p, 1])

def E_of(u):
    r = [1]
    for s in range(p):
        if u[s]:
            r = polymul(r, lin[(s, u[s])])
    return r  # degree 11

def compositions(total, parts, cap):
    if parts == 1:
        if total <= cap:
            yield (total,)
        return
    for x in range(min(total, cap)+1):
        for rest in compositions(total-x, parts-1, cap):
            yield (x,)+rest

def energy(u):
    return sum((x-1)**2 for x in u)

# 1) all placements with Z^10,Z^9,Z^8 coefficients zero (lemma (2) for an interior direction)
lac3 = []   # coefficient Z^10, Z^9, Z^8 zero
lac4 = []   # additionally Z^7 zero (C_4 == 0)
cnt = 0
for u in compositions(11, 11, 7):
    cnt += 1
    E = E_of(u)
    if E[10] == 0 and E[9] == 0 and E[8] == 0:
        lac3.append((u, E))
        if E[7] == 0:
            lac4.append((u, E))
print("compositions enumerated:", cnt)
print("lacunary (Z^10,Z^9,Z^8 = 0):", len(lac3))

from collections import Counter
def typ(u):
    return tuple(sorted([x for x in u if x], reverse=True))

types3 = Counter(typ(u) for u, E in lac3)
print("types with 3 lacunae (incl. all-ones):")
for t, c in sorted(types3.items(), key=lambda kv: (-kv[0][0], kv[0])):
    print("  ", t, "count", c, "energy", energy(list(t)+[0]*(11-len(t))))

# Section 4 claims for t=10:
# (a) no part 7 ; (b) part 6 => E = (Z-c)^11 - eps (Z-c)^6, type (6,1^5), energy 30
# (c) non-heavy energy <= 24 (excluding all-ones type which Ball excludes)
ok = True
for u, E in lac3:
    t = typ(u)
    if t[0] == 7:
        print("FAIL: part 7 occurs", u); ok = False
    if t[0] == 6:
        c = u.index(6)
        good = False
        for eps in (1, -1):
            F = [0]*12
            a = lin[(c, 11)]
            b = lin[(c, 6)]
            for i in range(12):
                F[i] = (a[i] - eps*(b[i] if i < len(b) else 0)) % p
            if F == E:
                good = True
        if not good or t != (6,1,1,1,1,1):
            print("FAIL heavy form", u); ok = False
        if E[6] not in (1, p-1):
            print("FAIL C5 not +-1", u); ok = False
        if E[7] != 0:
            print("FAIL C4 nonzero on heavy", u); ok = False
    elif len(t) < 11:
        if energy(u) > 24:
            print("FAIL non-heavy energy >24", u, t); ok = False
print("part (a)-(c) checks ok:", ok)
print("positive-part counts in lac3:", Counter(len(typ(u)) for u, E in lac3))

# (d) after C_4 == 0: exactly 6 distinct roots, no part 5 or 4, energy <= 14 for non-heavy
types4 = Counter(typ(u) for u, E in lac4)
print("types with 4 lacunae (C4==0):")
for t, c in sorted(types4.items(), key=lambda kv: (-kv[0][0], kv[0])):
    print("  ", t, "count", c, "energy", energy(list(t)+[0]*(11-len(t))))

# 2) Newton step: cubic Z^3+3Z^2+6Z-1 values
vals = [(s**3 + 3*s*s + 6*s - 1) % p for s in range(p)]
print("cubic values:", vals)
# direct check: E = Z^5 (Z-1)^3 * cubic with lacunae -> solve over all cubics
sols = []
base = polymul(lin[(0,5)], lin[(1,3)])
for a in range(p):
    for b in range(p):
        for c in range(p):
            E = polymul(base, [c, b, a, 1])
            if E[10] == 0 and E[9] == 0 and E[8] == 0:
                sols.append((a, b, c))
print("cubics making Z^5(Z-1)^3*q lacunary:", sols)

# 3) energy formula (5)
for t in (10, 9, 8):
    n = 43 - t
    print("t", t, "sum K =", n*(n-1) + 12*n - 6*12*n + 9*132, " n^2-61n+1188 =", n*n - 61*n + 1188)

# 4) partitions of 11, parts <=5, 5..7 parts, energy >24
def partitions(n, maxpart):
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n-k, k):
            yield (k,)+rest
big = [q for q in partitions(11, 5) if 5 <= len(q) <= 7 and sum(x*x for x in q) - 11 > 24]
print("partitions of 11 (parts<=5, 5..7 parts) with energy>24:", big)
mx = max(sum(x*x for x in q) - 11 for q in partitions(11, 3) if len(q) == 6)
print("max energy, 6 parts each <=3:", mx)

# 5) h bounds
print("h with 264 <= 30h+24(10-h):", [h for h in range(11) if 264 <= 30*h + 24*(10-h)])
print("h with 264 <= 30h+14(10-h) and 30h<=264:", [h for h in range(11) if 264 <= 30*h + 14*(10-h) and 30*h <= 264])

# 6) final C_5 argument: f(T) = a1 T + ... + a4 T^4 ; need f(T)^2 = 1 at >= 8 nonzero T
best = 0
for a1 in range(p):
    for a2 in range(p):
        for a3 in range(p):
            for a4 in range(p):
                k = 0
                for T in range(1, p):
                    v = (a1*T + a2*T*T + a3*T**3 + a4*T**4) % p
                    if v*v % p == 1:
                        k += 1
                best = max(best, k)
print("max #nonzero T with f(T)^2=1 over deg<=4, f(0)=0:", best, "(need 8 for existence)")
# also without the f(0)=0 / deg<=4 restriction being exactly these (sanity): general quintic form C5 vanishing at two given directions
