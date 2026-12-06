# compute_outer.py -- (role: compute) outer-direction checks: N_s = 3 + extras, extras sum r = 10 - t,
# barycentric (sum_s s*N_s = 0) for t=9,8. E = prod (Z-s)^{N_s-2}.
import itertools
P = 11
def polymul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] = (r[i+j] + x*y) % P
    return r
def E_of(N):
    E = [1]
    for s in range(P):
        for _ in range(N[s]-2): E = polymul(E, [(-s) % P, 1])
    return E
for t in (10, 9, 8):
    r = 10 - t; n = 33 + r
    res = set()
    for extras in itertools.product(range(r+1), repeat=P):
        if sum(extras) != r: continue
        N = [3+x for x in extras]
        bary = sum(s*N[s] for s in range(P)) % P == 0
        if t < 10 and not bary: continue
        E = E_of(N); deg = len(E)-1
        K = sum((x-3)**2 for x in N)
        M2 = sum(s*s*N[s] for s in range(P)) % P
        odd = all(c == 0 for i, c in enumerate(E) if i % 2 == 0)
        top = [E[deg-j] for j in range(1, 8)]  # C_1..C_7
        res.add((tuple(i for i in range(P) if extras[i]), tuple(extras[i] for i in range(P) if extras[i]), K, M2, odd, tuple(top)))
    print(f"t={t}: outer patterns (positions, extras, K, M2, E odd, C1..C7):")
    for x in sorted(res): print("   ", x)
