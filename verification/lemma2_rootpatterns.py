# lemma2_ checker: exhaustive enumeration of the local "gap" condition of Lemma 2.
#
# Setting (q = 11): P in B, a 3-line through P placed at infinity of the pencil, so
# G(x) = prod_{lambda in F_11} (x - lambda)^{m_lambda}, sum m = 18 (all roots finite).
# Lemma (2) says G = x^11 g + h with deg g, deg h <= 7, i.e. the coefficients of
# x^10, x^9, x^8 vanish  <=>  e_8 = e_9 = e_10 = 0 (elementary symmetric functions
# of the 18 roots with multiplicity).
# Claims checked:   number w of distinct roots satisfies 6 <= w <= 8, and every m <= 7.
# The gap property is invariant under x -> a x + b (shown in lemma2 report), so we
# enumerate supports up to AGL(1,11) and ALL multiplicity vectors on each support
# (no cap on parts). Independent cross-check of hits by direct polynomial product.
import itertools, sys, collections

q = 11
D = 18

def agl_canon(S):
    best = None
    for a in range(1, q):
        for b in range(q):
            T = tuple(sorted((a * s + b) % q for s in S))
            if best is None or T < best:
                best = T
    return best

reps = collections.defaultdict(set)
for w in range(1, q + 1):
    for S in itertools.combinations(range(q), w):
        reps[w].add(agl_canon(S))

pw = [[pow(l, i, q) for i in range(11)] for l in range(q)]
inv = [0] + [pow(j, q - 2, q) for j in range(1, q)]

def esym_from_psum(p):
    # Newton: j e_j = sum_{i=1}^j (-1)^{i-1} e_{j-i} p_i, j <= 10
    e = [1] + [0] * 10
    for j in range(1, 11):
        s = 0
        for i in range(1, j + 1):
            t = e[j - i] * p[i]
            s += t if (i % 2 == 1) else -t
        e[j] = (s * inv[j]) % q
    return e

def compositions(n, k):
    # positive compositions of n into k parts
    for cuts in itertools.combinations(range(1, n), k - 1):
        prev = 0
        out = []
        for c in cuts:
            out.append(c - prev); prev = c
        out.append(n - prev)
        yield out

def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % q
    return r

def direct_gap(S, ms):
    # coefficients low->high
    poly = [1]
    for l, m in zip(S, ms):
        for _ in range(m):
            poly = polymul(poly, [(-l) % q, 1])
    assert len(poly) == D + 1
    return poly[8] == 0 and poly[9] == 0 and poly[10] == 0, poly

hits = collections.Counter()      # (w, maxpart) -> count
hit_examples = {}
total = 0
crosscheck_fail = 0
for w in range(1, q + 1):
    for S in sorted(reps[w]):
        for ms in compositions(D, w):
            total += 1
            p = [0] * 11
            for l, m in zip(S, ms):
                for i in range(1, 11):
                    p[i] += m * pw[l][i]
            p = [x % q for x in p]
            e = esym_from_psum(p)
            if e[8] == 0 and e[9] == 0 and e[10] == 0:
                ok, poly = direct_gap(S, ms)
                if not ok:
                    crosscheck_fail += 1
                key = (w, max(ms))
                hits[key] += 1
                hit_examples.setdefault(key, (S, ms))

print("AGL(1,11) support orbit reps per size:", {w: len(reps[w]) for w in reps})
print("multiplicity vectors examined:", total)
print("cross-check failures (Newton vs direct product):", crosscheck_fail)
print("gap-polynomial hits by (distinct roots w, max multiplicity):")
for k in sorted(hits):
    print("  ", k, hits[k], "example support/mults:", hit_examples[k])
ws = sorted(set(k[0] for k in hits))
mx = max(k[1] for k in hits) if hits else None
print("distinct-root counts occurring:", ws, " max multiplicity occurring:", mx)
print("Unfiltered (no geometric cap) 6<=w<=8:", all(6 <= k[0] <= 8 for k in hits))
# Geometric cap: e(L) = |L cap B| - 3 <= 12 - 3 = 9. Lemma's argument uses mult < 11.
capped = {k: v for k, v in hits.items() if k[1] <= 10}
print("With multiplicities <= 10 (geometric cap is 9):")
print("  CLAIM 6<=w<=8:", all(6 <= k[0] <= 8 for k in capped), sorted(set(k[0] for k in capped)))
print("  CLAIM e<=7  :", all(k[1] <= 7 for k in capped), "max =", max(k[1] for k in capped))
print("  all uncapped hits have a multiplicity >= 11:", all(k[1] >= 11 for k in hits if k not in capped))

# negative control: a random sample of non-gap vectors must fail the direct test too
import random
random.seed(1)
neg = 0
for _ in range(2000):
    w = random.randint(1, 11)
    S = random.choice(sorted(reps[w]))
    ms = random.choice(list(itertools.islice(compositions(D, w), 0, 3000)))
    p = [0] * 11
    for l, m in zip(S, ms):
        for i in range(1, 11):
            p[i] += m * pw[l][i]
    e = esym_from_psum([x % q for x in p])
    newton = (e[8] == 0 and e[9] == 0 and e[10] == 0)
    if newton != direct_gap(S, ms)[0]:
        neg += 1
print("random Newton-vs-direct disagreements (should be 0):", neg)
