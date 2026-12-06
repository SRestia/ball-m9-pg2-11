# lemma2_ checker: ideal-theoretic steps of Lemma 2 (the original proof draft, section 2).
# (A) Linear algebra over F_11: kernel of  G -> (X^11 Y - X Y^11)^2 G  mod I^3,
#     I = (X^11, Y^11), on homogeneous forms of degree D. Lemma claims for D = 18 the
#     kernel is exactly {X^11 g + Y^11 h} (dim 16). Also D = 19 (44-point case) for contrast.
# (B) Real triple blocking sets in PG(2,q), q in {5,7,11} (random greedy + pruned to
#     minimal). For every P in B: dualize with P* at infinity, F = prod of 42.. affine
#     lines; check (i) F in J^3, J = (X^q - X, Y^q - Y), by the unique expansion in the
#     basis X^a Y^b f^i g^j (0<=a,b<q), i.e. all coefficients with i+j<3 vanish;
#     (ii) top(F) in I^3 (monomial test); (iii) top(F) = c (X^q Y - X Y^q)^2 G_P with
#     G_P = prod l_L^{e(L)}; (iv) Gbar = G_P mod I is killed by Y^2, XY, X^2 mod I.
# (C) Negative control: delete one point of B so a line has only 2 points; for P off
#     that line F must fail (i).
import random, itertools, sys
random.seed(12345)

# ---------- polynomial helpers (dict {(a,b): c}) ----------
def pmul(A, B, q):
    R = {}
    for (a1, b1), c1 in A.items():
        for (a2, b2), c2 in B.items():
            k = (a1 + a2, b1 + b2)
            R[k] = (R.get(k, 0) + c1 * c2) % q
    return {k: v for k, v in R.items() if v}

def ppow(A, n, q):
    R = {(0, 0): 1}
    for _ in range(n):
        R = pmul(R, A, q)
    return R

def qfloor_sum(k, q):
    return k[0] // q + k[1] // q

# ---------- (A) kernel dimension ----------
def rank_mod(rows, p):
    rows = [r[:] for r in rows]
    rank = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = None
        for r in range(rank, len(rows)):
            if rows[r][c] % p:
                piv = r; break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        iv = pow(rows[rank][c], p - 2, p)
        rows[rank] = [(x * iv) % p for x in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][c] % p:
                f = rows[r][c]
                rows[r] = [(x - f * y) % p for x, y in zip(rows[r], rows[rank])]
        rank += 1
    return rank

def partA(q=11):
    S = {(q, 1): 1, (1, q): q - 1}          # X^q Y - X Y^q
    S2 = pmul(S, S, q)
    for D in (2 * q - 4, 2 * q - 3):
        # image of each monomial X^a Y^{D-a}, reduced mod I^3 (drop monomials with floor-sum >= 3)
        cols = []
        keys = set()
        imgs = []
        for a in range(D + 1):
            img = pmul(S2, {(a, D - a): 1}, q)
            img = {k: v for k, v in img.items() if qfloor_sum(k, q) < 3}
            imgs.append(img); keys |= set(img)
        keys = sorted(keys)
        M = [[img.get(k, 0) for k in keys] for img in imgs]   # rows = monomials of G
        r = rank_mod(M, q) if keys else 0
        ker = (D + 1) - r
        # dimension of span{X^q g + Y^q h}: monomials X^a Y^{D-a} with a>=q or D-a>=q
        expected = sum(1 for a in range(D + 1) if a >= q or D - a >= q)
        print(f"(A) q={q} D={D}: kernel dim {ker}; dim of (X^q,Y^q)_D = {expected}; "
              f"equal: {ker == expected}; kernel monomial basis check below")
        # since the map is monomial-diagonal up to the 3 terms, check which single monomials die
        dead = [a for a in range(D + 1) if not imgs[a]]
        print("     monomials X^a Y^(D-a) mapped to 0: a in", dead)

# ---------- PG(2,q) ----------
def points(q):
    P = []
    for x in range(q):
        for y in range(q):
            P.append((x, y, 1))
    for x in range(q):
        P.append((x, 1, 0))
    P.append((1, 0, 0))
    return P

def normalize(v, q):
    for c in reversed(range(3)):
        if v[c] % q:
            iv = pow(v[c], q - 2, q)
            return tuple((x * iv) % q for x in v)
    raise ValueError

def build_incidence(q):
    pts = points(q)
    lines = pts[:]  # line coords [u0,u1,u2]
    on = [[i for i, p in enumerate(pts) if sum(a * b for a, b in zip(p, L)) % q == 0] for L in lines]
    thru = [[] for _ in pts]
    for li, ps in enumerate(on):
        for pi in ps:
            thru[pi].append(li)
    return pts, lines, on, thru

def random_triple_blocking(q, inc):
    pts, lines, on, thru = inc
    B = set()
    cnt = [0] * len(lines)
    while True:
        bad = [l for l in range(len(lines)) if cnt[l] < 3]
        if not bad:
            break
        l = random.choice(bad)
        p = random.choice([p for p in on[l] if p not in B])
        B.add(p)
        for m in thru[p]:
            cnt[m] += 1
    order = list(B); random.shuffle(order)
    for p in order:
        if all(cnt[m] >= 4 for m in thru[p]):
            B.remove(p)
            for m in thru[p]:
                cnt[m] -= 1
    return B, cnt

def det3(M, q):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) % q

def inv3(M, q):
    d = det3(M, q); di = pow(d, q - 2, q)
    C = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[M[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            C[i][j] = ((-1) ** (i + j)) * (m[0][0] * m[1][1] - m[0][1] * m[1][0])
    return [[(C[j][i] * di) % q for j in range(3)] for i in range(3)]

def map_P_to_e3(P, q):
    # columns v1, v2, P forming a basis; M = A^{-1} sends P -> e3
    for v1 in itertools.product(range(q), repeat=3):
        for v2 in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            A = [[v1[r], v2[r], P[r]] for r in range(3)]
            if det3(A, q):
                return inv3(A, q)

def apply(M, v, q):
    return tuple(sum(M[r][c] * v[c] for c in range(3)) % q for r in range(3))

def expand_in_basis_low_terms(F, q):
    """Reduce F by the basis X^a Y^b f^i g^j (f=X^q-X, g=Y^q-Y) from the top monomial down.
    Return the set of (i,j) with nonzero coefficient and i+j<3 (empty iff F in J^3)."""
    F = dict(F)
    f_pows = {}
    bad = set()
    fpoly = {(q, 0): 1, (1, 0): q - 1}
    gpoly = {(0, q): 1, (0, 1): q - 1}
    cache = {}
    def basis(a, b, i, j):
        key = (i, j)
        if key not in cache:
            cache[key] = pmul(ppow(fpoly, i, q), ppow(gpoly, j, q), q)
        return {(x + a, y + b): c for (x, y), c in cache[key].items()}
    while F:
        # pick a monomial of maximal total degree (any one; each basis element's
        # non-leading monomials have strictly lower total degree)
        k = max(F, key=lambda t: (t[0] + t[1], t))
        c = F[k]
        i, a = divmod(k[0], q); j, b = divmod(k[1], q)
        if i + j < 3:
            bad.add((i, j))
        E = basis(a, b, i, j)
        for m, v in E.items():
            nv = (F.get(m, 0) - c * v) % q
            if nv:
                F[m] = nv
            else:
                F.pop(m, None)
    return bad

def check_set(q, inc, B, label, verbose=False, full_J3=True, only_points=None):
    pts, lines, on, thru = inc
    Bset = set(B)
    S = {(q, 1): 1, (1, q): q - 1}
    S2 = pmul(S, S, q)
    res = {"i": 0, "ii": 0, "iii": 0, "iv": 0, "n": 0}
    targets = only_points if only_points is not None else sorted(Bset)
    for Pi in targets:
        P = pts[Pi]
        M = map_P_to_e3(P, q)
        F = {(0, 0): 1}
        top = {(0, 0): 1}
        for Qi in Bset:
            if Qi == Pi:
                continue
            Qp = apply(M, pts[Qi], q)
            assert (Qp[0], Qp[1]) != (0, 0)
            F = pmul(F, {(1, 0): Qp[0], (0, 1): Qp[1], (0, 0): Qp[2]}, q)
            top = pmul(top, {(1, 0): Qp[0], (0, 1): Qp[1]}, q)
        # G_P
        G = {(0, 0): 1}
        for li in thru[Pi]:
            e = sum(1 for x in on[li] if x in Bset) - 3
            Qi = next(x for x in on[li] if x != Pi)
            Qp = apply(M, pts[Qi], q)
            G = pmul(G, ppow({(1, 0): Qp[0], (0, 1): Qp[1]}, e, q), q)
        res["n"] += 1
        if full_J3:
            bad = expand_in_basis_low_terms(F, q)
            res["i"] += (not bad)
        ok2 = all(qfloor_sum(k, q) >= 3 for k in top)
        res["ii"] += ok2
        # (iii) top == c * S2 * G
        SG = pmul(S2, G, q)
        k0 = next(iter(SG))
        c = (top.get(k0, 0) * pow(SG[k0], q - 2, q)) % q
        ok3 = c != 0 and set(top) == set(SG) and all((c * SG[k]) % q == top[k] for k in SG)
        res["iii"] += ok3
        Gbar = {k: v for k, v in G.items() if k[0] < q and k[1] < q}
        ok4 = True
        for mult in [(0, 2), (1, 1), (2, 0)]:
            Z = pmul(Gbar, {mult: 1}, q)
            if any(k[0] < q and k[1] < q for k in Z):
                ok4 = False
        res["iv"] += ok4
    print(f"  {label}: |B|={len(Bset)} points tested={res['n']}  F in J^3: {res['i'] if full_J3 else 'skip'}"
          f"  top in I^3: {res['ii']}  top=c*S^2*G_P: {res['iii']}  Gbar killed: {res['iv']}")
    return res

def main():
    partA(11)
    partA(7)
    for q, nsets in [(5, 6), (7, 4), (11, 2)]:
        inc = build_incidence(q)
        pts, lines, on, thru = inc
        print(f"(B) q={q}")
        for s in range(nsets):
            B, cnt = random_triple_blocking(q, inc)
            assert all(c >= 3 for c in cnt)
            only = None if q < 11 else sorted(B)[:6]
            check_set(q, inc, B, f"set {s}", full_J3=True, only_points=only)
        # (C) negative control
        print(f"(C) q={q} negative control (remove a point so some line has 2 points)")
        for s in range(3):
            B, cnt = random_triple_blocking(q, inc)
            # find a 3-line, remove one of its points
            l3 = next(l for l in range(len(lines)) if sum(1 for x in on[l] if x in B) == 3)
            rem = next(x for x in on[l3] if x in B)
            B2 = set(B); B2.remove(rem)
            # choose P in B2 not on l3 (so l3 is an affine dual point covered twice)
            cand = [x for x in B2 if x not in on[l3]]
            only = cand[:4]
            check_set(q, inc, B2, f"neg {s}", full_J3=True, only_points=only)

main()
