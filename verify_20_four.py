"""Check the four-form step of the K=5, N=20 argument. Here r=10+12z."""
from collections import defaultdict
from math import lcm
from pathlib import Path
import json
from verify_finite import SCALE, R, F, tables, enc, mult, sym, other, fac
from verify_finite import angular, crossing, pd_check, unpack

HERE=Path(__file__).resolve().parent


def margins(c,p,q):
    a=[p,p,q]
    if c>=0:
        a[c]=29-a[c]
    return tuple(a)


def gram_entries(s,com,p,q):
    c=s['color']
    assert c in (-1,0,2)
    u,v,w,h=s['shape']
    assert min(u,v,w,h)>=0
    rows=[tuple(tuple(x) for x in r) for r in s['rows']]
    m=margins(c,p,q)
    for a,b,d in rows:
        assert len(a)==len(b)==len(d)==3 and min(a+b+d)>=0
        assert [sum(a),sum(b),sum(d)]==[u,v,w]
        assert all(a[i]+b[i]+w-d[i]+h==m[i] for i in R)
        assert c<0 or 0<=m[c]-a[c]<=2
    columns=s['columns']
    for col in columns:
        assert all(0<=t<=8 and 0<=i<len(rows) for t,i,v0 in col)
    A={}
    for k,idx,pack in s['blocks']:
        vals=unpack(pack,com)
        n=len(idx)
        assert 0<=k<=12 and n and len(vals)==n*(n+1)//2
        H=[[0]*n for _ in range(n)]
        assert min(idx)>=0 and max(idx)<len(columns)
        off=0
        for j in range(n):
            for i in range(j+1):
                H[i][j]=H[j][i]=vals[off]
                off+=1
        assert pd_check(H)
        test=[r[:] for r in H]
        test[-1][-1]=0
        assert not pd_check(test)
        # Store every row pair in the lower triangle. The factor two for
        # the off-diagonal terms is applied after projection onto real orbits.
        for i,ii in enumerate(idx):
            for j,jj in enumerate(idx):
                val=H[i][j]
                if not val:
                    continue
                for a,r,s0 in columns[ii]:
                    for b,t,t0 in columns[jj]:
                        if r<t:
                            continue
                        a1=A.setdefault((r,t),{})
                        power0=k+a+b
                        a1[power0]=a1.get(power0,0)+s0*t0*val
    return rows,A


def add_shift(a,b,t,k=0):
    if len(a)<len(b)+k:
        a.extend([0]*(len(b)+k-len(a)))
    for i,y in enumerate(b):
        a[k+i]+=t*y


def factor(a,x,y):
    b=[0]*(len(a)+1)
    for i,z in enumerate(a):
        b[i]+=x*z
        b[i+1]+=y*z
    return b


def tensor_sum(groups,c,com,den,p,q):
    # Kronecker packing only batches sums of integer coefficient arrays.
    # We bound the absolute contribution to each entry during accumulation
    # and unpack before the remaining polynomial arithmetic.
    m=margins(c,p,q)
    width=0
    prepared=[]
    for s in groups:
        rows,A=gram_entries(s,com,p,q)
        scale=den//s['divide']
        for (r,t),a in A.items():
            norm=scale*(1+(r!=t))*sum(abs(x) for x in a.values())
            width=max(width,norm.bit_length())
        prepared.append((rows,A,scale))
    bits=width+384
    beta=1<<bits
    total_bound=0
    packed=[defaultdict(int) for _ in range(3)]
    for rows,A,scale in prepared:
        for (r,t),coeff in A.items():
            R0=sum(val << (bits*j) for j,val in coeff.items())
            if not R0:
                continue
            R0*=scale*(1+(r!=t))
            a,b,d=rows[r]
            ap,bp,dp=rows[t]
            h=m[0]-a[0]-b[0]-sum(d)+d[0]
            first=sym(a,ap,c)
            for k,tail in other(b,d,h,bp,dp,c,0 if c<0 else m[c]-a[c]):
                tab=mult(first,tail)
                total_bound+=sum(abs(z) for z in tab.values())
                dest=packed[k]
                for key,z in tab.items():
                    dest[key]+=z*R0
    assert (total_bound << (width+1)) < beta
    # A term of pivot degree k carries the falling factorial
    # (N_cc+12*z)(N_cc+12*z-1)...(N_cc+12*z-k+1).
    raw={}
    for n in tables(m,m):
        key=enc(n)
        polynomial=[]
        for k,A in enumerate(packed):
            val=A.get(key,0)
            if not val:
                continue
            coeff=[]
            while val:
                r=val%beta
                if 2*r>beta:
                    r-=beta
                coeff.append(r)
                val=(val-r)//beta
            for j in range(k):
                assert c>=0
                coeff=factor(coeff,n[4*c]-j,2*SCALE)
            add_shift(polynomial,coeff,1)
        if polynomial:
            v=fac(n)//(F[n[4*c]] if c>=0 else 1)
            raw[key]=[v*x for x in polynomial]
    return raw



def canonical(n):
    # The first two colors have even degree here.
    images=[]
    for a in ((0,1,2),(1,0,2)):
        for b in ((0,1,2),(1,0,2)):
            t=tuple(n[3*i+j] for i in a for j in b)
            images.append(t)
            images.append(tuple(t[3*j+i] for i in R for j in R))
    return min(images)


def check():
    obj=json.loads((HERE/'particles20-4.json').read_text(encoding='ascii'))
    p,q=obj['p'],obj['q']
    assert (p,q,obj['r'],obj['scale'],obj['degree'])==(4,15,10,6,4)
    groups=obj['sectors']
    assert all(s['color'] in (-1,0,2) and s['divide']>0 for s in groups)
    common=obj['common']
    den=lcm(*(s['divide'] for s in groups))
    U=factor(factor([36],6,6),7,6)
    V=factor(factor([1],13,6),14,6)
    C=factor(factor([42],8,6),9,6)
    D=factor(factor([72],6,6),7,6)
    weights=defaultdict(list)
    for t,i,x in obj['weights']:
        assert 0<=t<=2 and 0<=i<=6 and x>0
        weights[i].append((t,x))
    assert any(t==0 and x>0 for t,x in weights[0])
    raw={}
    for c in (-1,0,2):
        g=[s for s in groups if s['color']==c]
        raw[c]=tensor_sum(g,c,common,den,p,q)
        print(f'  Color {c:2d}    {len(g)} sectors',flush=True)
    # Compare a_x(x wedge *y) to the bound in (4,11,r+4).
    # The second color is the spectator, with degree four.
    for n in tables(margins(2,p,q),margins(2,p,q)):
        if n[4]==0:
            for t,w in obj['compare']:
                assert 0<=t<=2 and w>0
                add_shift(raw[2].setdefault(enc(n),[]),D,-w*den,t)
    m=(p,p,q)
    reduced={}
    for n in tables(m,m):
        pol=reduced.setdefault(canonical(n),[])
        for c in (-1,0,2):
            for mon,w in crossing(n,c).items():
                if mon in raw[c]:
                    add_shift(pol,raw[c][mon],w)
        for i,g,h in angular(n,p,q):
            for t,x in weights[i]:
                add_shift(pol,U,-den*g*x,t)
                add_shift(pol,V,den*h*x,t)
            if i==6:
                for t,w in obj['compare']:
                    add_shift(pol,C,den*h*w,t)
    assert all(not any(v) for v in reduced.values())
    assert len(reduced)==38
    blocks=sum(len(s['blocks']) for s in groups)
    print(f'  {blocks} positive definite blocks and negative controls')
    print(f'  {len(reduced)} coefficient identities and {len(obj["weights"])} positive weights')
    print('PASS four-form bound for (4,15,r) at every even r>=10',flush=True)


if __name__=='__main__':
    check()
