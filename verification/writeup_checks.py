# writeup_checks.py -- 正式稿 proof.md 的独立复核脚本（写稿会话另写，不依赖 verify/ 里其他脚本）。
# 纯标准库，单线程。用法： python writeup_checks.py [输出文件]
# 每一项对应 proof.md 中的一处有限断言；全部是全集穷举，除非注明。
import sys, itertools
from collections import Counter

P = 11
out = []


def pr(*a):
    s = " ".join(str(x) for x in a)
    out.append(s)
    print(s, flush=True)


FAILS = []


def check(name, cond, extra=""):
    pr(("PASS " if cond else "FAIL ") + name + (("  | " + str(extra)) if extra != "" else ""))
    if not cond:
        FAILS.append(name)


inv = [0] + [pow(k, P - 2, P) for k in range(1, P)]
SQ = {x * x % P for x in range(1, P)}

# ---------- polynomial helpers (coefficient lists, index = degree) ----------


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % P
    return r


def ppow(a, n):
    r = [1]
    for _ in range(n):
        r = pmul(r, a)
    return r


def peval(a, x):
    v = 0
    for c in reversed(a):
        v = (v * x + c) % P
    return v


def from_u(u):
    r = [1]
    for s in range(P):
        for _ in range(u[s]):
            r = pmul(r, [(-s) % P, 1])
    return r


def partitions(n, maxpart=None, minparts=1, maxparts=None):
    maxpart = n if maxpart is None else maxpart
    res = []

    def rec(rem, mx, cur):
        if rem == 0:
            if len(cur) >= minparts and (maxparts is None or len(cur) <= maxparts):
                res.append(tuple(cur))
            return
        if maxparts is not None and len(cur) >= maxparts:
            return
        for k in range(min(rem, mx), 0, -1):
            rec(rem - k, k, cur + [k])
    rec(n, maxpart, [])
    return res


# =====================================================================
pr("## 0. 44 点构造与编码侧不等式")
pts = []
for x in range(P):
    for y in range(P):
        pts.append((x, y, 1))
for x in range(P):
    pts.append((x, 1, 0))
pts.append((1, 0, 0))
lines = pts[:]  # same normal forms for line coordinates
inc = {l: [p for p in pts if (l[0] * p[0] + l[1] * p[1] + l[2] * p[2]) % P == 0] for l in lines}
check("PG(2,11): 133 点 133 线, 每线 12 点", len(pts) == 133 and all(len(v) == 12 for v in inc.values()))


def norm(p):
    p = [c % P for c in p]
    k = max(i for i in range(3) if p[i])
    iv = inv[p[k]]
    return tuple(c * iv % P for c in p)


four = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]  # lines X=0, Y=0, Z=0, X+Y+Z=0
B44 = set()
for l in four:
    B44 |= set(inc[norm(l)])
# diagonal points: (X=0 ∩ Y=0)(Z=0 ∩ X+Y+Z=0) etc.
V = {}
for a, b in itertools.combinations(range(4), 2):
    la, lb = four[a], four[b]
    cr = (la[1] * lb[2] - la[2] * lb[1], la[2] * lb[0] - la[0] * lb[2], la[0] * lb[1] - la[1] * lb[0])
    V[(a, b)] = norm(cr)


def join(p, q):
    return norm((p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]))


D1 = join(V[(0, 1)], V[(2, 3)])
D2 = join(V[(0, 2)], V[(1, 3)])
D3 = join(V[(0, 3)], V[(1, 2)])


def meet(l, m):
    return join(l, m)


E12, E13 = meet(D1, D2), meet(D1, D3)
check("四线并集 42 点", len(B44) == 42)
B44 |= {E12, E13}
cnt = Counter(len(set(inc[l]) & B44) for l in lines)
check("四线 + 两个对角点 = 44 点三重阻塞集", len(B44) == 44 and min(cnt) >= 3, dict(sorted(cnt.items())))
comp = Counter(12 - k for k in cnt.elements())
check("补集 89 点, 每线至多 9 点且有 9 线", 133 - 44 == 89 and max(comp) == 9)
check("编码侧: m + 12(9-m) >= 90 仅 m<=1", [m for m in range(0, 10) if m + 12 * (9 - m) >= 90] == [0, 1])
check("1 + 12*7 = 85 < 89 (存在恰 9 点的线)", 1 + 12 * 7 == 85)
check("Griesmer g_11(3,81) = 90", 81 + -(-81 // 11) + -(-81 // 121) == 90)

# =====================================================================
pr("## 1. 第 1 节计数")
check("516, 1806", 43 * 12 == 516 and 43 * 42 == 1806)
check("Σe=117, Σe(e-1)=306, Σe²=423, 3·117=351, Σe(e-3)=72",
      516 - 3 * 133 == 117 and 1806 - 6 * 516 + 12 * 133 == 306 and 306 + 117 == 423 and 423 - 351 == 72)
check("e(e-3), e=0..4 = 0,-2,-2,0,4", [e * (e - 3) for e in range(5)] == [0, -2, -2, 0, 4])
check("4a+3b=18 的非负解", [(a, b) for a in range(7) for b in range(7) if 4 * a + 3 * b == 18] == [(0, 6), (3, 2)])
check("C(18,2)=153 ≠ 42·3=126", 18 * 17 // 2 == 153 and 42 * 3 == 126)
sols = []
for x7 in range(0, 19):
    for x6 in range(0, 134):
        for x5 in range(0, 134 - x6):
            # x4, x3 from the two linear equations
            # sum x = 133 ; sum i x = 516 ; sum i(i-1) x = 1806
            # unknown x3,x4:  x3+x4 = 133-x5-x6-x7 ; 3x3+4x4 = 516-5x5-6x6-7x7
            s0 = 133 - x5 - x6 - x7
            s1 = 516 - 5 * x5 - 6 * x6 - 7 * x7
            x4 = s1 - 3 * s0
            x3 = s0 - x4
            if x3 < 0 or x4 < 0:
                continue
            if 6 * x3 + 12 * x4 + 20 * x5 + 30 * x6 + 42 * x7 == 1806:
                sols.append((x3, x4, x5, x6, x7))
check("t=7 且 x7<=18 的整数谱唯一 (100,0,0,15,18)", sols == [(100, 0, 0, 15, 18)], sols)

# =====================================================================
pr("## 2. 引理 2.1 的单项式计算")
bad = [(A, 42 - A) for A in range(43) if A // 11 + (42 - A) // 11 <= 2]
check("42 次单项式中不在 I^3 的恰为 X^32Y^10, X^21Y^21, X^10Y^32", bad == [(10, 32), (21, 21), (32, 10)], bad)
S2 = {(22, 2): 1, (12, 12): P - 2, (2, 22): 1}
img = {}
for al in range(19):
    be = 18 - al
    hits = {}
    for (a, b), c in S2.items():
        m = (a + al, b + be)
        if m in bad:
            hits[m] = c
    img[al] = hits
check("S²·X^αY^{18-α} 落在 I^3 外的分量: 仅 α=8,9,10, 各对应一个不同单项式",
      {al: h for al, h in img.items() if h} == {8: {(10, 32): 1}, 9: {(21, 21): P - 2}, 10: {(32, 10): 1}},
      {al: h for al, h in img.items() if h})
check("18 次单项式中两指数都<11 的恰为 α=8,9,10", [al for al in range(19) if al < 11 and 18 - al < 11] == [8, 9, 10])
# S = X^11 Y - X Y^11 = product of 12 linear forms (check as functions + degree: X*prod_{l}(... ) identity by expansion)
# prod_{lam in K}(X - lam Y) = X^11 - X Y^10
pp = [1]
for lam in range(P):
    pp = pmul(pp, [(-lam) % P, 1])  # in x with Y=1
check("∏_λ (x-λ) = x^11 - x", pp == [0, P - 1] + [0] * 9 + [1])

# =====================================================================
pr("## 3. 第 3 节数值")
for n, v in ((33, 264), (34, 270), (35, 278)):
    check(f"(3.3) n={n}: n²-61n+1188 = {v}", n * n - 61 * n + 1188 == v and n * (n - 1) + 12 * n - 72 * n + 9 * 132 == v)

# =====================================================================
pr("## 4. 分拆枚举（正文各表）")


def ssq(p):
    return sum(x * x for x in p)


c10 = [p for p in partitions(11, 5, 5, 7) if ssq(p) > 35]
check("t=10 非重: 11 的分拆(部件<=5, 5..7 个) 中 Σu²>35 仅 (5,3,1,1,1)", c10 == [(5, 3, 1, 1, 1)], c10)
check("  其中最大部件 5 的余部(6 分成 4..6 份)", sorted(partitions(6, 5, 4, 6)) == sorted([(3, 1, 1, 1), (2, 2, 1, 1), (2, 1, 1, 1, 1), (1,) * 6]))
c10b = partitions(11, 3, 6, 6)
check("t=10, C4≡0 后: 11 分成 6 个 <=3 的部件", sorted(c10b) == sorted([(3, 3, 2, 1, 1, 1), (3, 2, 2, 2, 1, 1), (2, 2, 2, 2, 2, 1)]),
      [(p, ssq(p) - 11) for p in c10b])
c9 = [p for p in partitions(12, 5, 5, 7) if ssq(p) > 40]
check("t=9 非重: 12 的分拆(部件<=5, 5..7 个) 中 Σu²>40 仅 (5,4,1,1,1)", c9 == [(5, 4, 1, 1, 1)], c9)
check("  其中最大部件 5 的余部(7 分成 4..6 份)", sorted(partitions(7, 5, 4, 6)) == sorted(
    [(4, 1, 1, 1), (3, 2, 1, 1), (2, 2, 2, 1), (3, 1, 1, 1, 1), (2, 2, 1, 1, 1), (2, 1, 1, 1, 1, 1)]))
check("u²<=(c+1)u-c 对 1<=u<=c", all(u * u <= (c + 1) * u - c for c in range(1, 8) for u in range(1, c + 1)))
c8a = max(ssq(p) for p in partitions(13, 4, 5, 7))
c8b = max(ssq(p) for p in partitions(8, 3, 4, 6)) + 25
check("t=8 非重: 无 5 时 Σu²<=45 (实际 43); 一个 5 其余<=3 时 Σu²<=45 (实际 45)", c8a == 43 and c8b == 45, (c8a, c8b))
# symmetric half-vectors
h5 = [p for p in partitions(4, 3, 2, 3)]
h3 = [p for p in partitions(5, 5, 2, 3)]
h1 = [p for p in partitions(6, 5, 2, 3)]
check("对称型 u0=5: 半向量", sorted(h5) == sorted([(3, 1), (2, 2), (2, 1, 1)]), [(p, 25 + 2 * ssq(p) - 15) for p in h5])
check("对称型 u0=3: 半向量", sorted(h3) == sorted([(4, 1), (3, 2), (3, 1, 1), (2, 2, 1)]), [(p, 9 + 2 * ssq(p) - 15) for p in h3])
check("对称型 u0=1: 半向量", sorted(h1) == sorted([(5, 1), (4, 2), (3, 3), (4, 1, 1), (3, 2, 1), (2, 2, 2)]),
      [(p, 1 + 2 * ssq(p) - 15) for p in h1])
check("能量上界 30/28/26 与 3 对时 16", max(25 + 2 * ssq(p) - 15 for p in h5) == 30 and max(9 + 2 * ssq(p) - 15 for p in h3) == 28
      and max(1 + 2 * ssq(p) - 15 for p in h1 if p != (5, 1)) == 26 and max(9 + 2 * ssq(p) - 15 for p in h3 if len(p) == 3) == 16)
check("算术: 4·38+30+3·28=266, 4·38+2·30+28+26=266, 270-5·38-2·30=20",
      4 * 38 + 30 + 3 * 28 == 266 and 4 * 38 + 60 + 28 + 26 == 266 and 270 - 190 - 60 == 20)

# =====================================================================
pr("## 5. 正文中的多项式表")
cub = [P - 1, 6, 3, 1]
check("Z³+3Z²+6Z-1 取值表", [peval(cub, s) for s in range(P)] == [10, 9, 9, 5, 3, 9, 7, 3, 3, 2, 6])
# Newton for the cubic
p1 = p2 = p3 = (-3) % P
s1 = p1
s2 = (s1 * p1 - p2) * inv[2] % P
s3 = (p3 - s1 * p2 + s2 * p1) * inv[3] % P
check("Newton: σ1=-3, σ2=6, σ3=1", (s1, s2, s3) == (8, 6, 1))
solA = [(a, b, c) for a in range(P) for b in range(P) for c in range(P)
        if pmul(pmul([0] * 5 + [1], ppow([P - 1, 1], 3)), [c, b, a, 1])[8:11] == [0, 0, 0]]
check("Z^5(Z-1)^3·cubic 缺 Z^8,Z^9,Z^10 的唯一解 = (3,6,-1)", solA == [(3, 6, 10)], solA)
U = [8, 3, 5, 1]
T = [8, P - 1, 7, 0, 1]
check("U 取值表", [peval(U, s) for s in range(P)] == [8, 6, 9, 1, 10, 9, 4, 1, 6, 3, 9])
check("T 取值表", [peval(T, s) for s in range(P)] == [8, 4, 6, 6, 9, 0, 10, 6, 1, 10, 6])
tab = [(-peval(T, s) * inv[peval(U, s)]) % P for s in range(P)]
check("-T/U 表", tab == [10, 3, 3, 5, 9, 0, 3, 5, 9, 4, 3])
check("  s=2..10 中出现>=3 次的值只有 3, 且 s=1 处也是 3", [a for a in range(P) if tab[2:].count(a) >= 3] == [3] and tab[1] == 3)
solB = [(a, b, c) for a in range(P) for b in range(P) for c in range(P)
        if pmul(pmul([0] * 5 + [1], ppow([P - 1, 1], 4)), [c, b, a, 1])[8:11] == [0, 0, 0]]
check("Z^5(Z-1)^4·cubic 缺项唯一解 (a,b,c)=(5,3,8)", solB == [(5, 3, 8)], solB)
solC = [(a, b, c) for a in range(P) for b in range(P) for c in range(P)
        if pmul(pmul([0] * 5 + [1], ppow([P - 1, 1], 5)), [c, b, a, 1])[8:11] == [0, 0, 0]]
check("Z^5(Z-1)^5·cubic 缺项唯一解 (a,b,c)=(4,4,1)", solC == [(4, 4, 1)], solC)
check("Z³+4Z²+4Z+1 = (Z+1)(Z²+3Z+1), 根 {10,2,6}", pmul([1, 1], [1, 3, 1]) == [1, 4, 4, 1]
      and [s for s in range(P) if peval([1, 4, 4, 1], s) == 0] == [2, 6, 10] and 16 % P == 5)
solD = [(a, b, c, d) for a in range(P) for b in range(P) for c in range(P) for d in range(P)
        if pmul(pmul([0] * 5 + [1], ppow([P - 1, 1], 4)), [d, c, b, a, 1])[8:11] == [0, 0, 0]]
fam = sorted((a, (5 * a + 7) % P, (3 * a - 1) % P, (8 * a + 8) % P) for a in range(P))
check("Z^5(Z-1)^4·quartic 缺项解族 = T+aU (11 个)", sorted(solD) == fam)
# coefficient formulas printed in the text (random spot check of the linear forms)
ok = True
for a in range(P):
    for b in range(P):
        for c in range(0, P, 3):
            pr4 = pmul(ppow([P - 1, 1], 4), [c, b, a, 1])
            ok &= pr4[5] == (b - 4 * a + 6) % P and pr4[4] == (c - 4 * b + 6 * a - 4) % P and pr4[3] == (-4 * c + 6 * b - 4 * a + 1) % P
            pr5 = pmul(ppow([P - 1, 1], 5), [c, b, a, 1])
            ok &= pr5[5] == (c - 5 * b + 10 * a - 10) % P and pr5[4] == (-5 * c + 10 * b - 10 * a + 5) % P and pr5[3] == (10 * c - 10 * b + 5 * a - 1) % P
            for d in (0, 1, 7):
                q4 = pmul(ppow([P - 1, 1], 4), [d, c, b, a, 1])
                ok &= q4[5] == (c - 4 * b + 6 * a - 4) % P and q4[4] == (d - 4 * c + 6 * b - 4 * a + 1) % P and q4[3] == (-4 * d + 6 * c - 4 * b + a) % P
check("正文三组系数公式", ok)
check("-1 不是 mod 11 的平方; 5²=3; 28≡6; 14≡3", (P - 1) not in SQ and 25 % P == 3 and 28 % P == 6 and 14 % P == 3)
check("5 不在 {0,±1,±3} mod 11", 5 not in {0, 1, 10, 3, 8})
check("Σ_{s} s^m = 0 (m=1,2,4,6,8)", all(sum(pow(s, m, P) for s in range(P)) % P == 0 for m in (1, 2, 4, 6, 8)))
check("34≡1, 35≡2 mod 11", 34 % P == 1 and 35 % P == 2)
check("z^4 在 K* 上每个值至多 2 个原像", max(Counter(pow(z, 4, P) for z in range(1, P)).values()) == 2)
check("z^5=±1 对所有 z∈K*", {pow(z, 5, P) for z in range(1, P)} == {1, P - 1})

# =====================================================================
pr("## 6. 内方向局部型的独立全集穷举（幂和 + Newton；命中者再用直接乘法复核）")


def enum_valid(r, cap):
    """all u in [0,cap]^11 with sum 11+r whose E=prod (Z-s)^{u_s} has zero Z^10,Z^9,Z^8 coefficients."""
    tot = 11 + r
    pw = [[pow(s, j, P) for j in range(8)] for s in range(P)]
    res = []
    u = [0] * P
    n_enum = 0

    def rec(s, rem, p):
        nonlocal n_enum
        if s == P - 1:
            if rem > cap:
                return
            u[s] = rem
            n_enum += 1
            q = [(p[j] + rem * pw[s][j]) % P for j in range(8)]
            e = [1] + [0] * 7
            for k in range(1, 8):
                acc = 0
                sg = 1
                for i in range(1, k + 1):
                    acc += sg * e[k - i] * q[i]
                    sg = -sg
                e[k] = acc * inv[k] % P
            if e[1 + r] == 0 and e[2 + r] == 0 and e[3 + r] == 0:
                res.append((tuple(u), tuple(e)))
            return
        lo = max(0, rem - cap * (P - 1 - s))
        for m in range(lo, min(cap, rem) + 1):
            u[s] = m
            rec(s + 1, rem - m, [(p[j] + m * pw[s][j]) % P for j in range(8)])
    rec(0, tot, [0] * 8)
    return res, n_enum


def typ(u):
    return tuple(sorted((x for x in u if x), reverse=True))


def energy(u):
    return sum((x - 1) ** 2 for x in u)


DATA = {}
for t, r, cap in ((10, 0, 7), (9, 1, 6), (8, 2, 5)):
    res, n_enum = enum_valid(r, cap)
    # cross-check by direct multiplication
    okm = True
    for u, e in res:
        E = from_u(u)
        okm &= E[8:11] == [0, 0, 0]
        deg = 11 + r
        okm &= all(E[deg - j] == ((-1) ** j * e[j]) % P for j in range(8))
    cnt = Counter(typ(u) for u, e in res)
    pr(f"t={t}: 枚举 {n_enum} 个 u（不限正部件个数）, 满足缺项 {len(res)}, 直接乘法复核 {'OK' if okm else 'MISMATCH'}")
    for ty in sorted(cnt, key=lambda x: (-len([1 for _ in x]) * 0, -energy(list(x) + [0] * (11 - len(x))), x)):
        pr(f"    型 {ty}  K={energy(list(ty) + [0] * (11 - len(ty)))}  放置数={cnt[ty]}")
    if not okm:
        FAILS.append(f"t={t} cross-check")
    DATA[t] = res


def coef(u, deg, k):
    return from_u(u)[k]


# ---- t = 10 ----
res = DATA[10]
adm = [(u, e) for u, e in res if 5 <= len(typ(u)) <= 7]
check("t=10: 正部件数分布 ⊆ {5,6,7,11}", {len(typ(u)) for u, e in res} <= {5, 6, 7, 11}, sorted({len(typ(u)) for u, e in res}))
check("t=10: 无部件 7", all(max(u) <= 6 for u, e in adm))
heavy = [(u, e) for u, e in adm if max(u) == 6]
okh = True
for u, e in heavy:
    c = u.index(6)
    E = from_u(u)
    forms = []
    for eps in (1, P - 1):
        F = ppow([(-c) % P, 1], 11)
        G6 = ppow([(-c) % P, 1], 6)
        F = [(F[i] - eps * (G6[i] if i < len(G6) else 0)) % P for i in range(len(F))]
        forms.append(F)
    okh &= E in forms and typ(u) == (6, 1, 1, 1, 1, 1) and E[7] == 0 and E[6] in (1, P - 1)
check("t=10: 部件 6 ⇒ (4.1) 型, 型 (6,1^5), Z^7 系数 0, Z^6 系数 ±1", okh and len(heavy) > 0, len(heavy))
check("t=10: 非重方向 K<=24", max(energy(u) for u, e in adm if max(u) <= 5) == 24)
c4 = [(u, e) for u, e in adm if e[4] == 0]
check("t=10: C4=0 ⇒ 恰 6 个正部件; 非重者无 4,5 且 K<=14",
      all(len(typ(u)) == 6 for u, e in c4) and all(max(u) <= 3 and energy(u) <= 14 for u, e in c4 if max(u) < 6),
      Counter(typ(u) for u, e in c4))
check("t=10 注记: C4=0 的非重型只有 (2^5,1), K=10; 20h=164 无整数解",
      {typ(u) for u, e in c4 if max(u) < 6} == {(2, 2, 2, 2, 2, 1)} and 164 % 20 != 0)
# C5 ending brute force
mx = 0
for a1 in range(P):
    for a2 in range(P):
        for a3 in range(P):
            for a4 in range(P):
                f = [0, a1, a2, a3, a4]
                k = sum(1 for T_ in range(1, P) if peval(f, T_) in (1, P - 1))
                mx = max(mx, k)
check("t=10 收尾对照: deg f<=4, f(0)=0 时 f(T)²=1 的非零 T 至多 6 个 (<8)", mx == 6, mx)

# ---- t = 9 ----
res = DATA[9]
adm = [(u, e) for u, e in res if 5 <= len(typ(u)) <= 7]
check("t=9: 正部件数分布 ⊆ {5,6,7,11}", {len(typ(u)) for u, e in res} <= {5, 6, 7, 11}, sorted({len(typ(u)) for u, e in res}))
heavy = [(u, e) for u, e in adm if max(u) == 6]
okh = True
for u, e in heavy:
    c0 = u.index(6)
    E = from_u(u)
    found = False
    for d0 in range(P):
        for eps in (1, P - 1):
            F = ppow([(-c0) % P, 1], 11)
            G6 = ppow([(-c0) % P, 1], 6)
            F = [(F[i] - eps * (G6[i] if i < len(G6) else 0)) % P for i in range(len(F))]
            F = pmul([(-d0) % P, 1], F)
            if F == E:
                found = True
                okh &= (E[11] == (-d0) % P)
                if e[1] == 0:
                    okh &= d0 == 0 and u[0] >= 1
    okh &= found and typ(u) in ((6, 2, 1, 1, 1, 1), (6, 1, 1, 1, 1, 1, 1))
check("t=9: 部件 6 ⇒ (5.1) 型; 型 (6,1^6)/(6,2,1^4); C1=0 ⇒ d0=0 且 u_0>=1", okh and len(heavy) > 0, len(heavy))
check("t=9: 重方向 K ∈ {29,31}", {energy(u) for u, e in heavy} == {29, 31})
check("t=9: 非重方向 K<=27 (实际最大 21)", max(energy(u) for u, e in adm if max(u) <= 5) == 21)

# ---- t = 8 ----
res = DATA[8]
adm = [(u, e) for u, e in res if 5 <= len(typ(u)) <= 7]
check("t=8: 正部件数分布 ⊆ {5,6,7,11}", {len(typ(u)) for u, e in res} <= {5, 6, 7, 11}, sorted({len(typ(u)) for u, e in res}))
heavy = [(u, e) for u, e in adm if list(u).count(5) == 2]
okh = True
for u, e in heavy:
    a, b = [s for s in range(P) if u[s] == 5]
    m = (a + b) * inv[2] % P
    w = (a - b) * inv[2] % P
    exp = Counter({(m + w) % P: 5, (m - w) % P: 5, m: 1, (m + 3 * w) % P: 1, (m - 3 * w) % P: 1})
    okh &= Counter({s: u[s] for s in range(P) if u[s]}) == exp
    if e[1] == 0:
        okh &= m == 0 and sum(u[s] * s * s for s in range(P)) % P == 6 * w * w % P
        E = from_u(u)
        okh &= all(E[k] == 0 for k in range(0, 14, 2))
check("t=8: 两个 5 ⇒ 型 (5,5,1,1,1), 位置 m±w, m, m±3w; C1=0 ⇒ m=0, E 为奇, p2=6w²", okh and len(heavy) > 0, len(heavy))
check("t=8: 5 与 4 不共存", not any(5 in u and 4 in u for u, e in adm))
check("t=8: 非重方向 K<=30 (实际最大 28)", max(energy(u) for u, e in adm if list(u).count(5) < 2) == 28)
sym = [(u, e) for u, e in adm if e[1] == 0 and e[7] == 0]
check("t=8: C1=0 且 C7=0 ⇒ u_s=u_{-s}", all(all(u[s] == u[(-s) % P] for s in range(P)) for u, e in sym) and len(sym) > 0, len(sym))
sym_all = [(u, e) for u, e in res if e[1] == 0 and e[7] == 0]
check("  (不限正部件数时同样成立)", all(all(u[s] == u[(-s) % P] for s in range(P)) for u, e in sym_all), len(sym_all))
by0 = {}
for u, e in sym:
    if list(u).count(5) == 2:
        continue
    by0.setdefault(u[0], set()).add((typ(u), energy(u)))
pr("    对称非重型按 u_0:", {k: sorted(v) for k, v in sorted(by0.items())})
check("t=8: 对称非重型 u_0∈{1,3,5}, 能量上界 26/28/30 成立",
      set(by0) <= {1, 3, 5} and all(K <= {1: 26, 3: 28, 5: 30}[k] for k, v in by0.items() for _, K in v))
check("t=8: u_0=3 且 p_2=0 的对称型不存在",
      not any(u[0] == 3 and sum(u[s] * s * s for s in range(P)) % P == 0 for u, e in sym))
check("t=8: u_0=5 的对称型中非零位置部件<=3; u_0=3 的<=4",
      all(max(u[1:]) <= 3 for u, e in sym if u[0] == 5) and all(max(u[1:]) <= 4 for u, e in sym if u[0] == 3))
# Delta argument
okd = True
for lam in range(1, P):
    reps = []
    for s in range(1, 6):
        v = lam * s % P
        reps.append(v if v <= 5 else v - P)
    okd &= sorted(abs(x) for x in reps) == [1, 2, 3, 4, 5]
check("Δ 论证: λ≠0 时 |λs| (s=1..5) 是 1..5 的排列, 和为 15>13", okd)
M = [[pow(s, j, P) for s in range(1, 6)] for j in (1, 3, 5, 7)]
ker = [v for v in itertools.product(range(P), repeat=5) if all(sum(M[i][k] * v[k] for k in range(5)) % P == 0 for i in range(4))]
check("矩阵 (s^j) j=1,3,5,7; s=1..5 的核 = K·(1,2,3,4,5)", sorted(ker) == sorted(tuple(lam * s % P for s in range(1, 6)) for lam in range(P)))

# ---- quadratic forms ----
pr("## 7. 二元二次型")
projpts = [(1, 0)] + [(x, 1) for x in range(P)]
mx_non = 0
ok_sq = True
for a in range(P):
    for b in range(P):
        for c in range(P):
            if (a, b, c) == (0, 0, 0):
                continue
            vals = [(a * x * x + b * x * y + c * y * y) % P for x, y in projpts]
            nsq = sum(1 for v in vals if v in SQ)
            is_sq_lin = any((l1 * l1 % P, 2 * l1 * l2 % P, l2 * l2 % P) == (a, b, c) for l1 in range(P) for l2 in range(P))
            if not is_sq_lin:
                mx_non = max(mx_non, nsq)
            else:
                ok_sq &= vals.count(0) == 1
            if sum(1 for v in vals if v == 0) > 2:
                ok_sq = False
check("非线性式平方的非零二次型: 取非零平方值的射影方向至多 6 个; 非零型至多 2 个零点; 线性式平方恰 1 个零点",
      mx_non == 6 and ok_sq, mx_non)

pr("")
pr("TOTAL FAILS:", len(FAILS), FAILS)
if len(sys.argv) > 1:
    with open(sys.argv[1], "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
raise SystemExit(bool(FAILS))
