# compute_local_enum.py -- independent exhaustive check of the local "missing-coefficient" types
# (role: compute). Field F_11. For t in {10,9,8}: enumerate u=(u_s)_{s in F11}, u_s>=0,
# sum u_s = nE = 21-t, u_s <= t-3, #positive in [5,7]; E(Z)=prod (Z-s)^{u_s}.
# Base condition: coefficients of Z^10, Z^9, Z^8 (absolute positions) of E vanish.
# Extra conditions (barycenter C1=0, C4=0, C7=0) are applied separately for the corresponding claims.
import sys
from collections import Counter, defaultdict

P = 11
INV = [0] + [pow(k, P - 2, P) for k in range(1, P)]
JMAX = 8  # need e_1..e_8 at most


def esym_from_u(u):
    # power sums p_k = sum u_s s^k (k=1..JMAX), then Newton -> e_k (k<11 so division ok)
    p = [0] * (JMAX + 1)
    for s in range(P):
        if u[s]:
            sk = 1
            for k in range(1, JMAX + 1):
                sk = sk * s % P
                p[k] = (p[k] + u[s] * sk) % P
    e = [1] + [0] * JMAX
    for k in range(1, JMAX + 1):
        acc = 0
        for i in range(1, k + 1):
            term = e[k - i] * p[i]
            acc += term if i % 2 == 1 else -term
        e[k] = acc % P * INV[k] % P
    return e


def coef(e, n, deg):
    # coefficient of Z^deg in E of degree n, deg = n - j
    j = n - deg
    if j < 0:
        return 0
    if j == 0:
        return 1
    assert j <= JMAX
    return (e[j] if j % 2 == 0 else -e[j]) % P


def full_poly(u):
    # exact polynomial (list, index = degree) for cross-checks
    poly = [1]
    for s in range(P):
        for _ in range(u[s]):
            new = [0] * (len(poly) + 1)
            for i, c in enumerate(poly):
                new[i + 1] = (new[i + 1] + c) % P
                new[i] = (new[i] - s * c) % P
            poly = new
    return poly


def gen(n, cap):
    u = [0] * P

    def rec(s, rem, npos):
        if npos > 7:
            return
        if s == P - 1:
            if rem <= cap:
                u[s] = rem
                np2 = npos + (1 if rem > 0 else 0)
                if 5 <= np2 <= 7:
                    yield tuple(u)
                u[s] = 0
            return
        if npos + (P - s) < 5:
            return
        for m in range(0, min(cap, rem) + 1):
            u[s] = m
            yield from rec(s + 1, rem - m, npos + (1 if m > 0 else 0))
        u[s] = 0

    yield from rec(0, n, 0)


def energy(u):
    return sum((x - 1) ** 2 for x in u)


def typ(u):
    return tuple(sorted([x for x in u if x > 0], reverse=True))


def main():
    out = []
    pr = lambda *a: out.append(" ".join(str(x) for x in a))
    data = {}
    for t in (10, 9, 8):
        n = 21 - t
        cap = t - 3
        total = 0
        valid = []
        for u in gen(n, cap):
            total += 1
            e = esym_from_u(u)
            if coef(e, n, 10) == 0 and coef(e, n, 9) == 0 and coef(e, n, 8) == 0:
                valid.append((u, e))
        data[t] = (n, cap, valid)
        pr(f"=== t={t}: nE={n}, cap={cap}, enumerated u (pos-count 5..7) = {total}, valid (Z^10,Z^9,Z^8 = 0) = {len(valid)}")
        tc = Counter(typ(u) for u, _ in valid)
        for ty, c in sorted(tc.items(), key=lambda kv: (-energy(list(kv[0]) + [0] * (P - len(kv[0]))), kv[0])):
            pr(f"   type {ty}  K={energy(list(ty) + [0] * (P - len(ty)))}  count(ordered placements)={c}")
    # cross-check Newton vs full polynomial on a sample
    import random
    random.seed(1)
    for t in (10, 9, 8):
        n, cap, valid = data[t]
        for u, e in random.sample(valid, min(200, len(valid))):
            fp = full_poly(u)
            assert len(fp) == n + 1 and fp[n] == 1
            for j in range(1, JMAX + 1):
                if n - j >= 0:
                    assert fp[n - j] == coef(e, n, n - j), (u, j)
    pr("Newton vs full-poly cross-check on samples: OK")

    # ---------------- t = 10 ----------------
    n, cap, valid = data[10]
    pr("\n##### t=10 claims")
    pr("part 7 present in some valid u:", any(7 in u for u, _ in valid))
    heavy = [(u, e) for u, e in valid if 6 in u]
    pr("heavy (part 6) types:", Counter(typ(u) for u, _ in heavy))
    # check form (Z-c)^11 - eps (Z-c)^6
    okform = True
    for u, e in heavy:
        c = u.index(6)
        fp = full_poly(u)
        found = False
        for eps in (1, P - 1):
            # (Z-c)^11 = Z^11 - c ; (Z-c)^6 binomial
            tgt = [0] * (n + 1)
            tgt[11] = 1
            tgt[0] = (tgt[0] - c) % P
            from math import comb
            for k in range(7):
                tgt[k] = (tgt[k] - eps * comb(6, k) * pow(-c, 6 - k, P)) % P
            if tgt == fp:
                found = True
        okform &= found
    pr("all heavy u have E=(Z-c)^11 - eps(Z-c)^6:", okform, " #heavy ordered:", len(heavy))
    pr("heavy energies:", sorted(set(energy(u) for u, _ in heavy)))
    pr("heavy: C4 (Z^7 coeff) values:", sorted(set(coef(e, n, 7) for u, e in heavy)),
       " C5 (Z^6 coeff) values:", sorted(set(coef(e, n, 6) for u, e in heavy)))
    nh = [(u, e) for u, e in valid if 6 not in u]
    pr("non-heavy energies achievable:", sorted(set(energy(u) for u, _ in nh)), " max:", max(energy(u) for u, _ in nh))
    pr("(5,3,1,1,1) present:", any(typ(u) == (5, 3, 1, 1, 1) for u, _ in valid))
    # after C4 == 0
    v4 = [(u, e) for u, e in valid if coef(e, n, 7) == 0]
    pr("with C4=0 (Z^7 coeff 0): #valid", len(v4), " types:", dict(Counter(typ(u) for u, _ in v4)))
    pr("  distinct-root counts:", sorted(set(sum(1 for x in u if x) for u, _ in v4)))
    pr("  non-heavy contain 4 or 5:", any((4 in u or 5 in u) for u, _ in v4 if 6 not in u))
    nh4 = [energy(u) for u, _ in v4 if 6 not in u]
    pr("  non-heavy energies:", sorted(set(nh4)), " max:", max(nh4) if nh4 else None)
    # global feasibility for energy sum 264 with 10 inner dirs, 2 outer dirs energy 0
    Eh = 30
    Enh_all = sorted(set(energy(u) for u, _ in nh))
    Enh_4 = sorted(set(nh4))
    pr("  h range from 264 <= 30h + maxNH(10-h), no C4:", [h for h in range(11) if 30 * h + max(Enh_all) * (10 - h) >= 264])
    pr("  h range with C4 (h>=4 needed for C4==0):", [h for h in range(4, 11) if 30 * h + (max(Enh_4) if Enh_4 else 0) * (10 - h) >= 264 and 30 * h <= 264])
    # exact feasibility of sum = 264 with h heavy at energy 30 and (10-h) energies from Enh_4
    def reach(vals, k, target):
        S = {0}
        for _ in range(k):
            S = {a + b for a in S for b in vals}
        return target in S
    pr("  exact: h with 264 reachable (C4=0 energies):", [h for h in range(4, 11) if reach(Enh_4, 10 - h, 264 - 30 * h)])

    # ---------------- t = 9 ----------------
    n, cap, valid = data[9]
    pr("\n##### t=9 claims")
    heavy = [(u, e) for u, e in valid if 6 in u]
    pr("heavy types (no barycenter):", dict(Counter(typ(u) for u, _ in heavy)))
    pr("heavy energies:", sorted(set(energy(u) for u, _ in heavy)))
    # check form (Z-d0)((Z-c0)^11 - eps (Z-c0)^6)
    from math import comb
    okf = True
    for u, e in heavy:
        c0 = u.index(6)
        fp = full_poly(u)
        found = False
        for eps in (1, P - 1):
            base = [0] * 12
            base[11] = 1
            base[0] = (base[0] - c0) % P
            for k in range(7):
                base[k] = (base[k] - eps * comb(6, k) * pow(-c0, 6 - k, P)) % P
            for d0 in range(P):
                tgt = [0] * 13
                for i, c in enumerate(base):
                    tgt[i + 1] = (tgt[i + 1] + c) % P
                    tgt[i] = (tgt[i] - d0 * c) % P
                if tgt == fp:
                    found = True
        okf &= found
    pr("all heavy have form (8):", okf)
    hb = [(u, e) for u, e in heavy if coef(e, n, 11) == 0]
    pr("heavy with C1=0: count", len(hb), " all have u_0>=1:", all(u[0] >= 1 for u, _ in hb),
       " types:", dict(Counter(typ(u) for u, _ in hb)), " u_0 values:", sorted(set(u[0] for u, _ in hb)))
    nh = [(u, e) for u, e in valid if 6 not in u]
    pr("non-heavy energies (no barycenter):", sorted(set(energy(u) for u, _ in nh)), " max:", max(energy(u) for u, _ in nh))
    pr("non-heavy types with K>=27:", dict(Counter(typ(u) for u, _ in nh if energy(u) >= 27)))
    pr("(5,4,1,1,1) present:", any(typ(u) == (5, 4, 1, 1, 1) for u, _ in valid))
    nhb = [(u, e) for u, e in nh if coef(e, n, 11) == 0]
    pr("non-heavy with C1=0 energies:", sorted(set(energy(u) for u, _ in nhb)), " u_0 values:", sorted(set(u[0] for u, _ in nhb)))
    pr("  h with 267 <= 31h+27(9-h):", [h for h in range(10) if 31 * h + 27 * (9 - h) >= 267])
    # sharper: exact achievable energies
    Eh = sorted(set(energy(u) for u, _ in hb))
    En = sorted(set(energy(u) for u, _ in nhb))
    def reach2(k_h, k_n, target):
        S = {0}
        for _ in range(k_h):
            S = {a + b for a in S for b in Eh}
        for _ in range(k_n):
            S = {a + b for a in S for b in En}
        return target in S
    pr("  exact: h with 267 reachable (barycentric energies):", [h for h in range(10) if reach2(h, 9 - h, 267)])
    # O-argument: sum over 12 directions of N_0 if O not in A: outer 4 each (3 dirs), inner 2+u_0
    minN0_heavy = min(2 + u[0] for u, _ in hb)
    minN0_nh = min(2 + u[0] for u, _ in nhb)
    pr("  min N_0 heavy:", minN0_heavy, " min N_0 non-heavy:", minN0_nh,
       " => min sum N_0 with h=6:", 3 * 4 + 6 * minN0_heavy + 3 * minN0_nh, "(needs 34 if O not in A)")

    # ---------------- t = 8 ----------------
    n, cap, valid = data[8]
    pr("\n##### t=8 claims")
    heavy = [(u, e) for u, e in valid if Counter(u)[5] >= 2]
    pr("heavy (two 5s) types:", dict(Counter(typ(u) for u, _ in heavy)), " energies:", sorted(set(energy(u) for u, _ in heavy)))
    # position structure: roots of 5s at 0,1 -> singles at -1,2,1/2
    norm = []
    for u, e in heavy:
        fives = [s for s in range(P) if u[s] == 5]
        ones = [s for s in range(P) if u[s] == 1]
        # affine map sending fives[0]->0, fives[1]->1
        a, b = fives
        inv = INV[(b - a) % P]
        img = sorted(((x - a) * inv) % P for x in ones)
        norm.append(tuple(img))
    pr("singles after sending 5s to 0,1 (both orders):", sorted(set(norm)))
    # symmetry about midpoint & barycentric
    hb = [(u, e) for u, e in heavy if coef(e, n, 12) == 0]
    ok = True
    for u, e in hb:
        fives = [s for s in range(P) if u[s] == 5]
        w = fives[0]
        ok &= (fives[1] == (-w) % P) and u[0] == 1 and u[3 * w % P] == 1 and u[(-3 * w) % P] == 1
    pr("heavy with C1=0: count", len(hb), " all of form 5 at +-w, 1 at 0,+-3w:", ok)
    pr("heavy with C1=0 E odd (all even-degree coeffs 0):",
       all(all(c == 0 for i, c in enumerate(full_poly(u)) if i % 2 == 0) for u, _ in hb))
    M2h = sorted(set(sum(u[s] * s * s for s in range(P)) % P for u, _ in hb))
    pr("heavy M2 = sum u_s s^2 values (28w^2):", M2h, " w^2*6 values:", sorted(set(6 * w * w % P for w in range(1, P))))
    pr("5 and 4 coexist in some valid u:", any((5 in u and 4 in u) for u, _ in valid))
    nh = [(u, e) for u, e in valid if Counter(u)[5] < 2]
    pr("non-heavy energies (no barycenter):", sorted(set(energy(u) for u, _ in nh)), " max:", max(energy(u) for u, _ in nh))
    pr("non-heavy types with K>=28:", dict(Counter(typ(u) for u, _ in nh if energy(u) >= 28)))
    nhb = [(u, e) for u, e in nh if coef(e, n, 12) == 0]
    pr("non-heavy with C1=0 energies:", sorted(set(energy(u) for u, _ in nhb)))
    # with C7 = 0 (Z^6 coefficient, j=7)
    v7 = [(u, e) for u, e in valid if coef(e, n, 12) == 0 and coef(e, n, 6) == 0]
    sym = all(all(u[s] == u[(-s) % P] for s in range(P)) for u, _ in v7)
    pr("with C1=0 and C7=0: #valid", len(v7), " all symmetric u_s=u_-s:", sym)
    pr("  types:", dict(Counter(typ(u) for u, _ in v7)))
    nh7 = [(u, e) for u, e in v7 if Counter(u)[5] < 2]
    for u0 in (1, 3, 5):
        es = [energy(u) for u, _ in nh7 if u[0] == u0]
        pr(f"  non-heavy u_0={u0}: #={len(es)} energies {sorted(set(es))} max {max(es) if es else None}")
    pr("  u_0 values present:", sorted(set(u[0] for u, _ in v7)))
    # u_0=3 with Q=0 (j=2 coefficient zero, i.e. sum u_s s^2 = 0)
    bad = [u for u, e in v7 if u[0] == 3 and coef(e, n, 11) == 0]
    pr("  u_0=3 and Z^11 coeff (=-Q) zero: count", len(bad), bad[:5])
    bad2 = [u for u, e in v7 if u[0] == 3 and sum(u[s] * s * s for s in range(P)) % P == 0]
    pr("  u_0=3 and p_2=0: count", len(bad2))
    # u_0=3 directions: #pairs vs energy
    for u, e in v7:
        pass
    pr("  u_0=3: (pairs, energy) set:", sorted(set((sum(1 for s in range(1, 6) if u[s]), energy(u)) for u, _ in nh7 if u[0] == 3)))
    pr("  u_0=5: max nonzero-position part:", max((max(u[s] for s in range(1, P)) for u, _ in nh7 if u[0] == 5), default=None))
    pr("  u_0=3: max nonzero-position part:", max((max(u[s] for s in range(1, P)) for u, _ in nh7 if u[0] == 3), default=None))
    # global: alternative ending, exact energy reachability with z=0, sum inner = 270
    E1 = sorted(set(energy(u) for u, _ in nh7 if u[0] == 1))
    E3 = sorted(set(energy(u) for u, _ in nh7 if u[0] == 3))
    E5 = sorted(set(energy(u) for u, _ in nh7 if u[0] == 5))
    res = []
    for j in range(0, 3):
        for p in range(0, 6):
            if 2 * j + p != 5:
                continue
            for h in range(0, 9 - j - p):
                m1 = 8 - j - p - h
                S = {38 * h}
                for vals, k in ((E5, j), (E3, p), (E1, m1)):
                    for _ in range(k):
                        S = {a + b for a in S for b in vals}
                if 270 in S:
                    res.append((j, p, h))
    pr("  exact (j,p,h) with inner energy 270 reachable [no h>=4 assumption]:", res)
    with open(sys.argv[1] if len(sys.argv) > 1 else "compute_local_enum_out.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
