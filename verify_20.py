"""Integer verification of the two separating inequalities at K=5, N=20.

Run with Python 3.11 or later, assertions enabled, in the same folder as
verify_finite.py and the two JSON files.  No numerical libraries are required.
The variable z is (M-30)/20.  The two ambient dimensions are 30+20z
and 29+20z.  All comparisons are coefficientwise polynomial identities.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json
from verify_finite import R, E, ONE, F, tables, enc, mult, plus, crossing
from verify_finite import canonical, fac, angular, factor, add_shift

HERE=Path(__file__).resolve().parent
ORDER=20
A=[36*6*7,36*13*10,36*100]
B=[13*14,27*10,100]


def conv(a,b):
    s=[0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        if x:
            add_shift(s,b,x,j)
    return s


def adjoint(a):
    return tuple(a[3*j+i] for i,j in product(R,repeat=2))


def coordinates(m):
    # One variable for each pair of transposed tables. The real polynomial
    # coefficient at either member of the pair is multiplied by the same scalar.
    lookup={}
    first=[]
    for a in tables(m,m):
        b=adjoint(a)
        if a>b:
            continue
        key=len(first)
        lookup[enc(a)]=lookup[enc(b)]=key
        first.append(a)
    return lookup,first


def basis(c):
    # The pivot is set to one. This substitution is its own inverse.
    z=[]
    for k in range(9):
        w=[0]*9
        w[k]=1
        z.append(crossing(tuple(w),c))
    cof=[]
    for i,j in product(R,repeat=2):
        a,b=[h for h in R if h!=i]
        x,y=[h for h in R if h!=j]
        pol={}
        plus(pol,mult(z[3*a+x],z[3*b+y]),(-1)**(i+j))
        plus(pol,mult(z[3*a+y],z[3*b+x]),-(-1)**(i+j))
        cof.append({n:v for n,v in pol.items() if v})
    det={}
    for i in R:
        plus(det,mult(z[i],cof[i]))
    return z,cof,[{n:v for n,v in det.items() if v}]


BASIS={c:basis(c) for c in (-1,0,1,2)}


@lru_cache(None)
def mon(c,kind,i,n):
    return mult(BASIS[c][kind][i],mon(c,kind,i,n-1)) if n else ONE


def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))


def allocate(k,a):
    for x in range(min(k,a[0])+1):
        for y in range(min(a[1],k-x)+1):
            if k-x-y<=a[2]:
                yield x,y,k-x-y


def sectors(p,c):
    tags=(p,5,15)
    D=p+25
    m=tuple(D-x if i==c else x for i,x in enumerate(tags))
    # The possibly increasing coordinate is c. It is already largest.
    g=c if c>=0 else 2
    assert m[g]==max(m)
    for h in range(min(m)+1):
        for v in range(max(0,sum(m)-D-2*h),sum(m)-max(m)-2*h+1):
            u=sum(m)-2*v-3*h
            a=tuple(max(0,t-v-h) for t in m)
            b=tuple(max(0,v+h-t) for t in m)
            d=v-sum(b)
            if d<0:
                continue
            assert u>=0 and u-sum(a)==d and b[g]==0
            rows=[]
            for j in range(d+1):
                k=[i for i in R if i!=g]
                l=[0,0,0]
                l[k[0]]=j
                l[k[1]]=d-j
                x=tuple(a[i]+l[i] for i in R)
                y=tuple(b[i]+l[i] for i in R)
                rows.append((x,y))
            yield (c,u,v,h,d,a[g]),rows


@lru_cache(30000)
def symmetric(c,kind,a,b,X,L):
    # Returns L! times a divided symmetric coefficient. In the first
    # symmetric power we additionally multiply by (X+20z)!, expanding
    # the quotient with the pivot factorial as a falling product.
    g=c if c>=0 else 2
    extra=10 if kind==0 else 0
    aa=tuple(t+extra*(i==g) for i,t in enumerate(a))
    bb=tuple(t+extra*(i==g) for i,t in enumerate(b))
    out=defaultdict(dict)
    for n in tables(aa,bb):
        pol=ONE
        for i,j in enumerate(n):
            if j:
                pol=mult(pol,mon(c,kind,i,j))
        if kind:
            delta=0
            den=fac(n)
        else:
            delta=X+extra-n[4*g]
            assert 0<=delta<=L
            den=fac(n)//F[n[4*g]]
        value,rem=divmod(F[L],den)
        assert rem==0
        plus(out[delta],pol,value)
    return dict(out)


def sector_entry(label,row,col):
    c,u,v,h,d,X=label
    x,y=row
    a,b=col
    # L! clears every fixed factorial denominator of the first power.
    # There are at most 2(u-X) indices outside the pivot entry.
    L=2*(u-X)
    assert x[c if c>=0 else 2]==a[c if c>=0 else 2]==X
    first=tuple(map(min,x,y))
    second=tuple(map(min,a,b))
    assert sum(first)==sum(second)==d
    slope=ORDER if c>=0 else 0
    for ell in range(d+1):
        coeff=[(-1)**ell*F[ell]]
        for i in range(ell,d):
            coeff=factor(coeff,u+v+1-i,slope)
        det=mon(c,2,0,h+ell)
        pieces=defaultdict(dict)
        for ii in allocate(ell,first):
            for jj in allocate(ell,second):
                q=F[d]**2//(fac(ii)*fac(jj))
                s=symmetric(c,0,subtract(x,ii),subtract(a,jj),X,L)
                t=symmetric(c,1,subtract(y,ii),subtract(b,jj),0,v)[0]
                for delta,W in s.items():
                    plus(pieces[delta],mult(W,t),q)
        for delta,W in pieces.items():
            g=coeff
            for j in range(delta):
                g=factor(g,X-j,slope)
            yield g,mult(det,W)


def positive(M):
    """Exact Schur elimination with division by the preceding pivot."""
    M=[row[:] for row in M]
    previous=1
    for k in range(len(M)):
        pivot=M[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)):
                M[i][j],r=divmod(M[i][j]*pivot-M[i][k]*M[k][j],previous)
                assert r==0
        previous=pivot
    return True


def prove_sector(label,rows,lookup,values):
    n=len(rows)
    coefficients={}
    for i in range(n):
        for j in range(i+1):
            total=[]
            for pol,Z in sector_entry(label,rows[i],rows[j]):
                s=[0]*len(values)
                for key,z in Z.items():
                    if z:
                        b=lookup[key]
                        for a,row in enumerate(values):
                            s[a]+=z*row[b]
                add_shift(total,conv(pol,s),1)
            for degree,t in enumerate(total):
                if t:
                    if degree not in coefficients:
                        coefficients[degree]=[[0]*n for _ in range(n)]
                    coefficients[degree][i][j]=coefficients[degree][j][i]=t
    for k,M in coefficients.items():
        assert positive(M),(label,k)
    return len(coefficients)


def target(p,t,weights,Q):
    g=int(t[0]==p and t[4]==5 and t[8]==15)
    pol=[]
    if p==5:
        for j,x,y in angular(t,p,15):
            add_shift(pol,A,1000*weights[j]*x)
            add_shift(pol,B,-1000*weights[j]*y)
        add_shift(pol,A,-Q*g)
        if t[4]==5 and t[6]==4:
            add_shift(pol,B,-760*Q)
        if t==(0,1,4,1,4,0,4,0,11):
            add_shift(pol,B,-1000*Q)
    else:
        [a]=weights
        add_shift(pol,conv(A,A),(990*Q+981*a)*g)
        # X and V arise by merging the two colors other than the spectator.
        add_shift(pol,conv(A,B),-1000*(Q*int(t[0]==4)+a*int(t[4]==5)))
        # The coefficient with all five particles transferred has sign -1.
        if t[4]==0:
            add_shift(pol,conv(B,B),1000*Q)
    return pol


def orbit(p,t):
    if p==5:
        if any(t[i]==5 for i in (2,5,6,7)):
            return None,0
        return canonical(t)
    if t[1]==4 or t[3]==4:
        return None,0
    return min(t,adjoint(t)),1


def check(p,obj):
    colors=(-1,2,0) if p==5 else (-1,2,1,0)
    m=(p,5,15)
    lookup,first=coordinates(m)
    values=obj['forms']
    weights=obj['weights']
    Q=obj['denominator']
    assert (obj['p'],obj['q'],obj['r'])==(p,15,10)
    assert type(Q) is int and Q>0 and len(values)==len(colors)
    assert len(weights)==(7 if p==5 else 1)
    assert all(type(x) is int and x>=0 for x in weights)
    assert all(len(f)==(3 if p==5 else 5) for f in values)
    assert all(len(row)==len(first) and all(type(x) is int for x in row)
               for f in values for row in f)
    residual=defaultdict(list)
    for t in tables(m,m):
        o,sg=orbit(p,t)
        if not sg:
            continue
        i=lookup[enc(t)]
        add_shift(residual[o],target(p,t,weights,Q),-sg)
        for form in values:
            add_shift(residual[o],[row[i] for row in form],sg)
    assert len(residual)==(51 if p==5 else 130)
    assert all(not any(s) for s in residual.values())
    print(f'  {len(residual)} exact table identities')
    count=0
    for c,form in zip(colors,values):
        blocks=0
        n=0
        for label,rows in sectors(p,c):
            blocks+=prove_sector(label,rows,lookup,form)
            n+=1
        assert n==(36 if p==5 else 30)
        print(f'  Color {c:2d}    {n} sectors    {blocks} positive coefficients',flush=True)
        count+=blocks
    print(f'PASS p={p}, {count} positive definite coefficient matrices',flush=True)


if __name__=='__main__':
    data=json.loads((HERE/'particles20-5.json').read_text(encoding='ascii'))
    assert len(data)==2
    check(5,data[0])
    check(4,data[1])

