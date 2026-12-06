# sec6_partcount_sensitivity.py -- how much Section 6 depends on Lemma (3) (5..7 positive affine parts)
from collections import Counter
p=11
inv={x:pow(x,p-2,p) for x in range(1,p)}
def gen(i,rem,cur):
    if i==p:
        if rem==0: yield tuple(cur)
        return
    for x in range(0,min(5,rem)+1):
        if rem-x<=5*(p-1-i):
            cur.append(x); yield from gen(i+1,rem-x,cur); cur.pop()
def ps(u,j): return sum(u[s]*pow(s,j,p) for s in range(p))%p
def el(P,k):
    e=[1]+[0]*k
    for m in range(1,k+1):
        e[m]=sum(((-1)**(i-1))*e[m-i]*P[i] for i in range(1,m+1))*inv[m]%p
    return e
T=[]
for u in gen(0,13,[]):
    P=[None]+[ps(u,j) for j in range(1,6)]
    e=el(P,5)
    if e[3]==e[4]==e[5]==0: T.append(u)
shape=lambda u:tuple(sorted([x for x in u if x],reverse=True))
print("gap types (no part-count filter):",len(T))
print("part-count distribution:",Counter(len(shape(u)) for u in T))
print("shapes with <5 parts:",Counter(shape(u) for u in T if len(shape(u))<5))
print("shapes with >7 parts:",Counter(shape(u) for u in T if len(shape(u))>7))
c=[u for u in T if ps(u,1)==0 and ps(u,7)==0]
print("p1=p7=0 types (any part count):",len(c)," symmetric:",sum(all(u[s]==u[(-s)%p] for s in range(p)) for u in c))
