# compute_point_local.py -- (role: compute) exhaustive check of Lemma (2)-(3) at a point P in B.
# Pencil of 12 directions; one direction with e=0 (a 3-line, exists by Ball's 43 lower bound) put at
# infinity. e_s >= 0 on the 11 finite directions, sum 18, e_s <= 9 (t <= 12).
# Condition (2): G(x) = prod (x-s)^{e_s} (degree 18) has zero coefficients at x^10, x^9, x^8.
# Output: all valid (multiset) types, number v of positive directions, max part.
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from collections import Counter

P = 11
INV = [0] + [pow(k, P - 2, P) for k in range(1, P)]
TOT = 18
CAP = 9


def compositions(total, k, cap):
    res = []
    cur = [0] * k

    def rec(i, rem):
        if i == k - 1:
            if 1 <= rem <= cap:
                cur[i] = rem
                res.append(tuple(cur))
            return
        for m in range(1, min(cap, rem - (k - 1 - i)) + 1):
            cur[i] = m
            rec(i + 1, rem - m)
    rec(0, total)
    return np.array(res, dtype=np.int64)


def main():
    out = []
    pr = lambda *a: (out.append(" ".join(str(x) for x in a)), print(*a, flush=True))
    powtab = np.array([[pow(s, j, P) for j in range(11)] for s in range(P)], dtype=np.int64)  # [s][j]
    valid_types = Counter()
    valid_examples = {}
    vcount = Counter()
    total_checked = 0
    for k in range(2, 12):
        comps = compositions(TOT, k, CAP)
        if len(comps) == 0:
            continue
        subsets = list(itertools.combinations(range(P), k))
        nvalid_k = 0
        # chunk subsets
        CH = max(1, 1_000_000 // len(comps))
        for c0 in range(0, len(subsets), CH):
            subs = np.array(subsets[c0:c0 + CH], dtype=np.int64)  # (ns, k)
            ns = len(subs)
            # p_j[c, sub] = sum_i comps[c,i]*subs_pow[sub,i,j]
            p = [None] * 11
            for j in range(1, 11):
                pw = powtab[subs, j]  # (ns, k)
                p[j] = (comps @ pw.T) % P  # (nc, ns)
            e = [np.ones_like(p[1])] + [None] * 10
            for kk in range(1, 11):
                acc = np.zeros_like(p[1])
                for i in range(1, kk + 1):
                    if i % 2 == 1:
                        acc += e[kk - i] * p[i]
                    else:
                        acc -= e[kk - i] * p[i]
                e[kk] = (acc % P) * INV[kk] % P
            ok = (e[8] == 0) & (e[9] == 0) & (e[10] == 0)
            total_checked += ok.size
            ci, si = np.nonzero(ok)
            for a, b in zip(ci.tolist(), si.tolist()):
                ty = tuple(sorted(comps[a].tolist(), reverse=True))
                valid_types[ty] += 1
                vcount[k] += 1
                nvalid_k += 1
                if ty not in valid_examples:
                    u = [0] * P
                    for pos, m in zip(subs[b].tolist(), comps[a].tolist()):
                        u[pos] = m
                    valid_examples[ty] = u
        pr(f"k={k}: compositions={len(comps)} subsets={len(subsets)} valid={nvalid_k}")
    pr("total (finite e-vectors) checked:", total_checked)
    pr("number of positive finite directions v' (v = v', infinity has e=0) among valid:", dict(sorted(vcount.items())))
    pr("max part among valid:", max(max(t) for t in valid_types))
    for ty, c in sorted(valid_types.items(), key=lambda kv: (len(kv[0]), kv[0])):
        pr(f"  type {ty} v={len(ty)} count={c} example={valid_examples[ty]}")
    with open(sys.argv[1] if len(sys.argv) > 1 else "compute_point_local_out.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
