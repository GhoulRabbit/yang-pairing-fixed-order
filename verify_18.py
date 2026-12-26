"""Verify the parametric three-color certificates using only integer arithmetic.

Python >= 3.11, standard library only. No numerical solver or auxiliary files.
Use M=28+2*shift+12*z, with z>=0.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial, lcm, prod
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled, without -O.")
HERE = Path(__file__).resolve().parent
R = range(3)
E = tuple(1 << (6*k) if k not in (0, 4, 8) else 0 for k in range(9))
ONE = {0: 1}
F = tuple(map(factorial, range(64)))
SCALE = 6


def tables(a, b):
    """All 3-by-3 tables with these row and column sums."""
    for m in range(min(a[0], b[0]) + 1):
        for n in range(min(a[0]-m, b[1]) + 1):
            k = a[0]-m-n
            if k > b[2]:
                continue
            for x in range(min(a[1], b[0]-m) + 1):
                lo = max(0, a[1]-x-b[2]+k)
                hi = min(a[1]-x, b[1]-n)
                for y in range(lo, hi+1):
                    h = a[1]-x-y
                    yield (m,n,k, x,y,h, b[0]-m-x,b[1]-n-y,b[2]-k-h)


def enc(a):
    return sum(x*y for x,y in zip(E,a))


def mult(a,b):
    u = {}
    for i,x in a.items():
        for j,y in b.items():
            u[i+j] = u.get(i+j,0) + x*y
    return {k:v for k,v in u.items() if v}


def plus(a,b,t=1):
    for j,y in b.items():
        a[j] = a.get(j,0) + t*y


def minor(i,j):
    r,s = [k for k in R if k!=i]
    a,b = [k for k in R if k!=j]
    h = (-1)**(i+j)
    return {E[3*r+a]+E[3*s+b]:h, E[3*r+b]+E[3*s+a]:-h}


COF = [minor(i,j) for i,j in product(R,repeat=2)]
DET = {}
for j in R:
    plus(DET,mult({E[j]:1},COF[j]))


@lru_cache(None)
def power(i,k):
    if k==0:
        return ONE
    return mult(COF[i] if i<9 else DET, power(i,k-1))


def fac(a):
    return prod(F[n] for n in a)


@lru_cache(20000)
def sym(a,b,c=-1):
    # For c>=0 divide by a_c! b_c!, and omit the factorial of entry (c,c).
    # Three extra diagonal units enumerate all possible off-diagonal data,
    # including a formally negative diagonal in the first symmetric power.
    if c<0:
        v = fac(a)*fac(b)
        return {enc(u):v//fac(u) for u in tables(a,b)}
    v = (fac(a)//F[a[c]]) * (fac(b)//F[b[c]])
    aa = tuple(t+3*(i==c) for i,t in enumerate(a))
    bb = tuple(t+3*(i==c) for i,t in enumerate(b))
    out = {}
    for u in tables(aa,bb):
        w,r = divmod(v,fac(u)//F[u[4*c]])
        assert r==0
        out[enc(u)] = w
    return out


@lru_cache(10000)
def sym_cofactor(a,b):
    v = fac(a)*fac(b)
    out = {}
    for u in tables(a,b):
        pol = ONE
        for i,n in enumerate(u):
            if n:
                pol = mult(pol,power(i,n))
        plus(out,pol,v//fac(u))
    return {k:w for k,w in out.items() if w}


@lru_cache(20000)
def other(b,d,h,bp,dp,c,m):
    pol = mult(mult(sym(b,bp),sym_cofactor(d,dp)),power(9,h))
    if c<0:
        return ((0, pol),)
    # The entry (c,c) contributed by all factors except the first symmetric power.
    sides = [E[3*c+j] for j in R if j!=c]
    groups = defaultdict(dict)
    for j,n in pol.items():
        count = m - sum((j//b0)%64 for b0 in sides)
        assert 0<=count<=3
        groups[count][j] = n
    return tuple(groups.items())


def canonical(n):
    """Compress real coefficients using row swap, column swap and transpose."""
    record = {}
    for a,b,tr in product(range(2),repeat=3):
        rows = (a,1-a,2)
        cols = (b,1-b,2)
        key = tuple(n[3*rows[j]+cols[i] if tr else 3*rows[i]+cols[j]]
                    for i,j in product(R,repeat=2))
        h = (-1)**(a+b)
        if key in record and record[key]!=h:
            return None,0
        record[key] = h
    t = min(record)
    return t,record[t]


def crossing(n,c):
    if c<0:
        return {enc(n):1}
    pol = ONE
    for k,a in enumerate(n):
        if not a:
            continue
        i,j = divmod(k,3)
        if i==c or j==c:
            row = {E[k]*a:(-1)**a if i==c and j!=c else 1}
        else:
            x,y = E[k],E[3*i+c]+E[3*c+j]
            row = {(a-h)*x+h*y:(-1)**h*comb(a,h) for h in range(a+1)}
        pol = mult(pol,row)
    return pol


def pd_check(A):
    """Integer Schur complements with a proved downward rounding error."""
    n=len(A)
    cut=max(0,max(abs(x).bit_length() for row in A for x in row)-160)
    # A/2**cut dominates B. Each dropped fractional part has modulus <1.
    B=[[(x>>cut)-n*(i==j) for j,x in enumerate(row)] for i,row in enumerate(A)]
    for i in range(n):
        t=B[i][i]
        if t<=0:
            return False
        for j in range(i+1,n):
            u=B[j][i]
            for k in range(i+1,j+1):
                # Subtract floor(product/t) and a shift of n on the diagonal.
                # The exact Schur complement dominates this next test matrix.
                B[j][k]-=(u*B[k][i])//t+n*(j==k)
    return True


def unpack(pack,common):
    values,exceptions = pack
    res = [common*n for n in values]
    for i,x in exceptions:
        assert 0<=i<len(res) and res[i]==0
        res[i]=x
    return res


def margins(c,p,q):
    a=[p,p,q]
    if c>=0:
        a[c]=30-a[c]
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
        assert c<0 or 0<=m[c]-a[c]<=3
        assert c<0 or a[c]>=2
    return blocks(s,com,rows)


def blocks(s,com,rows):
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


def tensor_sum(groups,c,com,den,p,q,shift):
    # Kronecker packing only batches sums of integer coefficient arrays.
    # We bound the absolute contribution to each entry during accumulation
    # and unpack before the remaining polynomial arithmetic.
    m=margins(c,p,q)
    width=0
    prepared=[]
    for s in groups:
        rows,A=gram_entries(s,com,p,q)
        scale=s['multiply']*(den//s['divide'])
        for (r,t),a in A.items():
            norm=scale*(1+(r!=t))*sum(abs(x) for x in a.values())
            width=max(width,norm.bit_length())
        prepared.append((rows,A,scale))
    bits=width+384
    beta=1<<bits
    total_bound=0
    packed=[defaultdict(int) for _ in range(4)]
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
                coeff=factor(coeff,n[4*c]-j-2+2*shift,2*SCALE)
            add_shift(polynomial,coeff,1)
        if polynomial:
            v=fac(n)//(F[n[4*c]] if c>=0 else 1)
            raw[key]=[v*x for x in polynomial]
    return raw


def angular(n,p,q):
    # The first p//2+1 rows are self moments. The others are mixed moments.
    pairs=[]
    for j in (1,2):
        spectator=3-j
        s=n[3*j]
        ordinary=n[4*spectator]==(q if spectator==2 else p)
        merged=n[3*spectator]==0
        if j==1 and s<=p//2:
            pairs.append((s,(-1)**s*int(ordinary),(-1)**s*int(merged)))
        if j==2 and 1<=s<=min(p,q):
            pairs.append((p//2+s,(-1)**s*int(ordinary),(-1)**s*int(merged)))
    return pairs


def convolution(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[i+j]+=x*y
    return out


def rising(x,n,w):
    a=[w]
    for j in range(n):
        a=factor(a,x+j,SCALE)
    return a


def parameter_comparisons(obj,p,q,den,raw):
    a,b=p//2,q//2
    assert obj['shift']==0
    base=5+obj['shift']
    H=defaultdict(list)
    for block in obj['comparisons']:
        D=block['kind']
        rows=block['rows']
        _,A=blocks(block,obj['common'],rows)
        if D=='double':
            assert rows==[0] and p<=q
            # Leave one particle out of x,x and multiply by the hole form.
            assert min(p,q-p+1)>=1
            assert min(2*p-1,q-p+1) in ((1,) if p==9 else (5,9))
            u=rising(base+a+1,a,comb(a+b,2*a))
            v=rising(base+b-a+1,a,comb(a+b,a))
            g=A[0,0]
            poly=[g.get(i,0)*(den//block['divide']) for i in range(max(g)+1)]
            for j in range(p+1):
                add_shift(H[1,j],convolution(u,poly),(-1)**j*(p-j))
            add_shift(H[2,p-1],convolution(v,poly),-1)
            continue
        assert type(D) is int and 1<=D<=p and D%2
        assert all(type(i) is int and 0<=i<=D for i in rows)
        s=(p-D)//2
        assert s==0 or p+(q-p+D)<=16
        u=rising(base+a+1,s,comb(a+b-s,a))
        v=rising(base+1,s,comb(a+b,a))
        # D=1 is stored as a scalar without an interpolation factor.
        scale=den//block['divide']
        if D==1:
            assert rows==[0]
        else:
            scale*=factorial(D+s)
        def project(x,y,z,w):
            ans=[]
            for (r,t),pol in A.items():
                i,j=rows[r],rows[t]
                for h in range(max(0,i+j-D),min(i,j)+1):
                    value=comb(x,D-i-j+h)*comb(y,j-h)*comb(z,i-h)
                    if not value:
                        continue
                    weight=scale*(1+(r!=t))*value
                    assert weight%factorial(h)==0
                    coeff=[weight//factorial(h)]
                    for k in range(h):
                        coeff=factor(coeff,w-k,2*SCALE)
                    for b0,b1 in pol.items():
                        add_shift(ans,coeff,b1,b0)
            return ans
        for j in range(p+1):
            coeff=project(p-j,j,j,p+2*base-j)
            if coeff:
                h=convolution(u,coeff)
                for i in range(j+1):
                    add_shift(H[2,i],h,(-1)**(i+j)*comb(p-i,j-i))
        # Complement the third color. The middle color is the spectator.
        m=margins(2,p,q)
        for n in tables(m,m):
            if n[4]:
                continue
            coeff=project(n[0],n[2],n[6],n[8]-2+2*obj['shift'])
            if coeff:
                add_shift(raw[2].setdefault(enc(n),[]),convolution(v,coeff),-(-1)**p)
    return H



def rotation_check(reduced,p):
    from itertools import permutations
    from math import gcd
    assert p==9
    keys={n:i for i,n in enumerate(reduced)}
    def reduce_row(v):
        while v:
            i=min(v)
            if i not in basis:
                break
            w=basis[i]
            x,y=v[i],w[i]
            v={j:y*t for j,t in v.items()}
            for j,z in w.items():
                v[j]=v.get(j,0)-x*z
            v={j:z for j,z in v.items() if z}
        if v:
            g=gcd(*v.values())
            v={j:z//g for j,z in v.items()}
        return v
    perm=[]
    for a in permutations(R):
        sign=(-1)**sum(a[i]>a[j] for j in R for i in range(j))
        perm.append((a,sign))
    basis={}
    def add(v,n,sgn):
        if any(n[i]==p for i in (2,5,6,7)):
            return
        rep,sign=canonical(n)
        if sign:
            v[keys[rep]]+=sgn*sign
    m=(p,p,p)
    for n in tables(m,m):
        row=defaultdict(int)
        for a,sign in perm:
            add(row,tuple(n[3*i+j] for i in a for j in R),sign)
            add(row,tuple(n[3*i+j] for i in R for j in a),-sign)
        v=reduce_row({i:t for i,t in row.items() if t})
        if v:
            basis[min(v)]=v
    assert len(basis)==78
    for j in range(max(len(a) for a in reduced.values())):
        v={keys[n]:a[j] for n,a in reduced.items() if j<len(a) and a[j]}
        assert not reduce_row(v),('rotation identity',j)
    print(f'  {len(basis)} independent equations from unitary averaging')



def check(path):
    obj=json.loads(path.read_text(encoding='ascii'))
    p,q=obj['degrees']
    assert (p,q) in ((5,13),(7,11),(9,9))
    assert obj['column_scale']==1
    assert obj['format']==1 and obj['cut']==min(p,q) and obj['scale']==SCALE
    assert path.name==f'particles18-{min(p,q)}.json'
    groups=obj['sectors']
    assert all(s['color'] in (-1,0,2) and s['divide']>0 for s in groups)
    assert all(type(s['multiply']) is int and s['multiply']>0 for s in groups)
    assert all(s['divide']>0 for s in obj['comparisons'])
    common=obj['common']
    den=lcm(*(s['divide'] for s in groups+obj['comparisons']))
    a,b=max(p,q)//2,min(p,q)//2
    assert obj['shift']==0
    base=5+obj['shift']
    U=[comb(a+b,b)]
    V=[1]
    for j in range(1,b+1):
        U=factor(U,base+j,SCALE)
        V=factor(V,base+j+a,SCALE)
    weights=defaultdict(list)
    for t,i,x in obj['weights']:
        assert 0<=t<=12 and 0<=i<=p//2+min(p,q) and x>0
        weights[i].append((t,x))
    assert any(t==0 and x>0 for t,x in weights[0])
    raw={}
    for c in (-1,0,2):
        g=[s for s in groups if s['color']==c]
        raw[c]=tensor_sum(g,c,common,den,p,q,obj["shift"])
        print(f'  Color {c:2d}    {len(g)} sectors',flush=True)
    H=parameter_comparisons(obj,p,q,den,raw)
    m=(p,p,q)
    reduced={}
    degree=0
    for n in tables(m,m):
        if any(n[i]==min(p,q) for i in (2,5,6,7)):
            continue  # the smaller odd form annihilates the larger by contraction
        rep,sign=canonical(n)
        if not sign:
            continue
        pol=reduced.setdefault(rep,[])
        for c in (-1,0,2):
            for mon,w in crossing(n,c).items():
                if mon in raw[c]:
                    add_shift(pol,raw[c][mon],sign*w)
        for i in (1,2):
            if not n[3*(3-i)]:
                j=n[3*i]
                add_shift(pol,H[i,j],sign*(-1)**j)
        for i,g,h in angular(n,p,q):
            for t,x in weights[i]:
                add_shift(pol,U,-sign*den*g*x,t)
                add_shift(pol,V,sign*den*h*x,t)
                degree=max(degree,len(U)-1+t)
    assert degree==obj['degree']
    if p==9:
        rotation_check(reduced,p)
    else:
        assert all(not any(v) for v in reduced.values())
    assert len(reduced)=={5:51,7:143,9:262}[p]
    blocks=sum(len(s['blocks']) for s in groups+obj['comparisons'])
    print(f'  {blocks} positive definite blocks and negative controls')
    print(f'  {len(reduced)} coefficient identities, target degree {degree}')
    print(f'  {len(obj["weights"])} positive weights')
    print(f'PASS K={min(p,q)}, N=18, even M>={18+2*base}',flush=True)


if __name__=='__main__':
    if hasattr(sys,'set_int_max_str_digits'):
        sys.set_int_max_str_digits(50000)
    cases=sys.argv[1:] or ['9','5','7']
    for s in cases:
        assert s in ('9','5','7')
        check(HERE/f'particles18-{s}.json')
