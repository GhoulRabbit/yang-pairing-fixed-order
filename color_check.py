"""Small independent checks of the exterior signs used in Sections 19 to 24.
The forms have Gaussian-integer entries. All comparisons are exact.
"""
from itertools import combinations,permutations,product
from collections import defaultdict
from random import Random
from functools import lru_cache
from math import prod
rng=Random(500375)
zero=(0,)*9
def inv(L):
    return (-1)**sum(x>y for i,x in enumerate(L) for y in L[i+1:])
def dot(x,y):
    return sum(w.conjugate()*y.get(k,0) for k,w in x.items())
def norm(x):
    s=dot(x,x)
    assert s.imag==0
    return int(s.real)
def wedge(x,y):
    z=defaultdict(complex)
    for i,a in x.items():
        for j,b in y.items():
            if not set(i).intersection(j):
                z[tuple(sorted(i+j))]+=inv(i+j)*a*b
    return z
def adj(x,y):
    z=defaultdict(complex)
    for i,a in x.items():
        for j,b in y.items():
            if set(i)<=set(j):
                k=tuple(t for t in j if t not in i)
                z[k]+=inv(i+k)*a.conjugate()*b
    return z
def star(x,d):
    z={}
    for i,a in x.items():
        k=tuple(t for t in range(d) if t not in i)
        z[k]=inv(i+k)*a.conjugate()
    return z
@lru_cache(None)
def minors(rows,cols):
    return [(inv(p),tuple(3*i+j for i,j in zip(rows,p))) for p in permutations(cols)]
def orbital(forms,d,short=False):
    buckets=defaultdict(list)
    for K in product(*forms):
        a=prod(f[k] for f,k in zip(forms,K))
        order=[3*j+c for c,z in enumerate(K) for j in z]
        row=tuple(tuple(c for c,k in enumerate(K) if j in k) for j in range(d))
        buckets[tuple(map(len,row))].append((row,inv(order)*a))
    P=defaultdict(complex)
    for bucket in buckets.values():
        for (r,a),(c,b) in product(bucket,repeat=2):
            common=[minors(s,t) for s,t in zip(r,c) if s]
            if short:
                terms={zero:a.conjugate()*b}
                for part in common:
                    update=defaultdict(complex)
                    for idx,coef in terms.items():
                        for sign,indices in part:
                            table=list(idx)
                            for j in indices:table[j]+=1
                            if max(table[0],table[1],table[3])<=1:
                                update[tuple(table)]+=coef*sign
                    terms=update
                for idx,coef in terms.items():P[idx]+=coef
                continue
            for parts in product(*common):
                table=[0]*9
                coef=a.conjugate()*b
                for sign,indices in parts:
                    for j in indices:table[j]+=1
                    coef*=sign
                P[tuple(table)]+=coef
    return P
def sparse(d,j,size=3):
    z={}
    while len(z)<size:
        k=tuple(sorted(rng.sample(range(d),j)))
        z[k]=rng.choice((1,-1,1j,-1j,1+1j))
    return z
def rho(x,d):
    rows=[adj({(i,):1},x) for i in range(d)]
    return [[dot(v,u) for v in rows] for u in rows]
def mm(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def trace(A):
    return sum(a[i] for i,a in enumerate(A))
def odd(p,q):
    d=p+q+2
    x=sparse(d,p)
    # Include a nonzero contraction and two coordinates of a single orbital.
    i=next(iter(x))
    fresh=next(v for v in range(d) if v not in i)
    x[tuple(sorted(i[1:]+(fresh,)))]=1-1j
    y=sparse(d,q)
    y[tuple(sorted(i[1:]+tuple(rng.sample([j for j in range(d) if j not in i],q-p+1))))]=1j
    S=rho(x,d)
    vals=[adj(adj({(i,):1},x),y) for i in range(d)]
    G=[[dot(v,u) for u in vals] for v in vals]
    U=trace(mm(S,G))
    Z=sum(norm(wedge(x,w)) for w in vals)
    P=orbital([x,x,y],d,True)
    N=(0,1,p-1,1,p-1,0,p-1,0,q-p+1)
    assert U==-P[N] and U.real>0,(p,U,P[N])
    assert Z==sum(a for m,a in P.items() if m[0]==1 and m[1]==m[3]==0)
    if p<=3:
        R=orbital([x,x,star(y,d)],d)
        assert Z==-sum(m[0]*a for m,a in R.items() if m[4]==0)
    print('Odd degree',p,'partner',q,'U',int(U.real),'Z',Z)
def covariance(p,q):
    d=p+1+q+2
    x,b,y=sparse(d,p),sparse(d,p+1),sparse(d,q)
    P=orbital([x,b,y],d)
    X=wedge(x,y);V=wedge(b,y)
    C=dot(adj(x,X),adj(b,V)).real
    Z=norm(adj(b,X))
    assert norm(X)*norm(b)==sum(a for m,a in P.items() if m[4]==p+1)
    assert norm(V)*norm(x)==sum(a for m,a in P.items() if m[0]==p)
    assert Z==-sum(a for m,a in P.items() if m[4]==0)
    assert C==sum(a.real for m,a in P.items() if m[1]==0)
    print('Covariance',p,q,'C',int(C),'Z',Z)
def triple(q):
    d=q+6
    x=sparse(d,4)
    y=sparse(d,q)
    S,T=rho(x,d),rho(y,d)
    P=orbital([x,x,y],d)
    assert P[1,3,0,3,1,0,0,0,q]==-norm(y)*trace(mm(S,S))
    assert P[1,3,0,3,0,1,0,1,q-1]==trace(mm(mm(S,S),T))
    assert P[0,3,1,4,0,0,0,1,q-1]==-norm(x)*trace(mm(S,T))
    assert P[0,4,0,4,0,0,0,0,q]==norm(x)**2*norm(y)
    print('Trace of S squared times T, partner',q,int(trace(mm(mm(S,S),T)).real))
if __name__=='__main__':
    for p,q in [(3,3),(3,5),(5,7),(7,13),(9,11)]:odd(p,q)
    for p,q in [(2,3),(2,5),(4,5),(4,9)]:covariance(p,q)
    for q in (3,5,7):triple(q)