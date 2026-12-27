"""Recover the three limiting matrix maps on 144 signed coordinates."""
from collections import defaultdict
from functools import cache
from math import gcd, comb, factorial, lcm
from flint import fmpz_mat as Z, fmpq_mat as Q, fmpq_poly as Poly
import verify_uniform7 as U
from verify_uniform7 import monomial, allocate, subtract, symmetric, mon, fac, plus, mult

def entries(tag,left,right):
    c,r,v,h,k,X,Y=tag
    a,b=left
    p,q=right
    out=defaultdict(dict)
    for l in range(k+1):
        core=mon(c,2,0,h+l)
        for i in allocate(l,tuple(map(min,a,b))):
            for j in allocate(l,tuple(map(min,p,q))):
                scale=(-1)**l*factorial(l)*factorial(k)**2
                scale,rem=divmod(scale,fac(i)*fac(j))
                assert not rem
                P=symmetric(c,0,subtract(a,i),subtract(p,j),2 if c!=0 else 0,X)
                Q0=symmetric(c,1,subtract(b,i),subtract(q,j),-1 if c!=0 else 1,
                             0 if c!=0 else Y)
                for s,A in P.items():
                    for t,B in Q0.items():
                        plus(out[l,s,t],mult(core,mult(A,B)),scale)
    return out

def build(c):
    sectors=[]
    for raw,V in U.sectors(0 if c==0 else -1):
        tag=(c,)+raw[1:]
        _,r,v,h,k,X,Y=tag
        seq=[]
        for j in range(k+1):
            for i in range(j+1):
                col=defaultdict(int)
                for (l,s,t),poly in entries(tag,V[i],V[j]).items():
                    if c==-1:
                        assert t==0 and k-l+s<=14
                        a,b=l,s
                    elif c==0:
                        degree=k+22-v-2*h
                        assert k-l+s<=degree and t<=14
                        if k-l+s<degree:continue
                        a,b=0,t
                    else:
                        degree=2*min(7-h,14-2*h-v)
                        assert t==0 and k-l+s<=degree
                        if k-l+s<degree:continue
                        a,b=0,0
                    for z,w in poly.items():
                        if w:col[a,b,U.INDEX[z]]+=w
                seq.append({key:w for key,w in col.items() if w})
        common=gcd(*(w for row in seq for w in row.values()))
        assert common>0
        sectors.append((tag,seq,common))
    assert sum(len(t) for _,t,_ in sectors)==540
    return sectors

def matrix(sectors,u):
    A=Z(540,540)
    col=0
    delta=2*(u-10)
    for (c,r,v,h,k,X,Y),seq,g in sectors:
        for j in range(k+1):
            for i in range(j+1):
                t=seq[j*(j+1)//2+i]
                out=defaultdict(int)
                for (l,s,a),w in t.items():
                    if c==-1:
                        coef=monomial(X+delta,s)*monomial(r+v+1+delta-l,k-l)
                    elif c==0:coef=monomial(Y+delta,s)
                    else:coef=1
                    out[a]+=w*coef
                for a,w in out.items():
                    z,rem=divmod(w*(1+(i!=j)),g)
                    assert rem==0
                    A[a,col]=z
                col+=1
    return A

def shifted_positive(p):
    q=p(Poly([10,1]))
    assert q(0)>0 and all(x>=0 for x in q.coeffs())

def diagonal(vals):
    A=Z(len(vals),len(vals))
    for i,x in enumerate(vals):A[i,i]=int(x)
    return A

def advance(history,H,d):
    # Check vanishing forward differences of order d+1.
    for i in range(len(history)):
        old=history[i]
        history[i]=H
        H=H-old
    if len(history)<=d:history.append(H)
    else:assert not H

def recover(c,config):
    sectors=build(c)
    bundle=config['maps'][str(c)]
    assert len(bundle)==len(sectors)
    opts=[]
    D=Poly([1])
    for (tag,seq,g),(q,degree,_,_) in zip(sectors,bundle):
        assert 0<=degree<=20
        p=Poly(q)
        shifted_positive(p)
        D=(D*p)//D.gcd(p)
        D=D/D.leading_coefficient()
        opts.extend([(p,degree)]*len(seq))
    # A common polynomial denominator suffices for the residual identity.
    D=Poly(D.numer())
    D*=lcm(*(int((D//p).denom())for p,d in opts))
    quot=[D//p for p,d in opts]
    assert all(q.denom()==1 for q in quot)
    d=max(j for p,j in opts)
    degree=max(j+z.degree()for (_,j),z in zip(opts,quot))
    order=max(D.degree(),degree+{-1:14,0:14,2:0}[c])
    J=U.spectrum()
    grid=[];history=[]
    if c==0:
        tests=config['order']
        assert len(tests)==len(sectors)
        scale=[]
        for (_,items,_),raw in zip(sectors,tests):
            p=Poly(raw)
            shifted_positive(p)
            assert p.degree()<=14
            scale.extend([p]*len(items))
    last=max(d,28 if c==0 else 0)
    for u in range(10,last+11):
        A=matrix(sectors,u)
        if c==0:
            N,b=Q(A).inv().numer_denom()
            # The auxiliary row factors clear the denominators of the entire inverse.
            R=diagonal([p(u)*factorial(30)**2 for p in scale])*N
            H=R/b
            assert H*b==R
            advance(history,H,14)
            T=Q(N*J)/b
        else:
            T=Q(A).solve(Q(J))
        if u<=10+d:
            X=Q(diagonal([p(u)for p,j in opts]))*T
            P,r=X.numer_denom()
            assert r==1
            grid.append(P)
    V=Z([[u**j for j in range(d+1)]for u in range(10,11+d)])
    V,b=Q(V).inv().numer_denom()
    result=[]
    for i in range(d+1):
        S=Z(540,144)
        for j,G in enumerate(grid):
            S+=G*V[i,j]
        K=S/b
        assert K*b==S
        result.append(K)
    for j,P in enumerate(result):
        for i,row in enumerate(P.tolist()):
            if j>opts[i][1]:assert not any(row)
    # Interpolation proves the polynomial identity on the full parameter interval.
    for u in range(10,11+order):
        K=result[-1]
        for P in reversed(result[:-1]):K=K*u+P
        E=diagonal([q(u) for q in quot])*K
        assert matrix(sectors,u)*E==J*int(D(u))
    print('channel',c,'map degree',d,'identity degree bound',order,flush=True)
    return [tag for tag,_,_ in sectors],result



