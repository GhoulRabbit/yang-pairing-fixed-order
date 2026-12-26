"""Exact verification for the 28-orbital argument. Use Python 3.11+, no -O.

The accompanying verify_finite.py supplies elementary table, Hodge, Schur
and factorial routines. No third-party modules are used.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from functools import lru_cache
from math import comb, lcm
import json
import sys
from verify_finite import (E, HERE, R, crossing, enc, fac,
                           pd_check, tables, unpack)


CASES = [(7,13), (8,9), (5,15), (6,9), (6,11), (6,7),
         (4,11), (5,17), (4,5), (4,9), (4,7)]


STAGES = {(7,13):1, (9,11):1, (5,15):2, (9,13):2, (11,11):2,
          (7,15):3, (11,13):3, (5,17):4, (5,19):5, (9,15):6, (7,17):7}


def odd_pair(abc):
    return tuple(sorted(k for k in abc if k%2))


def check_order(current,targets):
    for abc in targets:
        if min(abc)==0:
            continue
        odd = odd_pair(abc)
        if not odd:
            # Use the even reduction at the two smallest entries.
            assert sum(sorted(abc)[:2])<=18
            continue
        assert len(odd)==2
        if odd[0]<=3 or sum(odd)<=18 or sum(odd)==26 or odd==current:
            continue
        assert STAGES[odd]<STAGES[current],(odd,current)


def canonical(n,p):
    """Compress real coefficients using row swap, column swap and transpose."""
    record = {}
    for a,b,tr in product(range(2),repeat=3):
        rows = (a,1-a,2)
        cols = (b,1-b,2)
        key = tuple(n[3*rows[j]+cols[i] if tr else 3*rows[i]+cols[j]]
                    for i,j in product(R,repeat=2))
        h = (-1)**(p*(a+b))
        if key in record and record[key]!=h:
            return None,0
        record[key] = h
    t = min(record)
    return t,record[t]


def margins(c,p,q):
    a=[p,p,q]
    if c>=0:
        a[c]=28-a[c]
    return tuple(a)


def yang(p,q,r):
    assert min(p,q,r)>=0 and p+q+r==28
    a,b,c = p//2,q//2,r//2
    return Fraction(comb(a+b,a)*comb(a+c,a),comb(a+b+c,a))


def matrix(common,pack,n):
    assert n>0
    z = unpack(pack,common)
    assert len(z)==n*(n+1)//2 and all(type(i) is int for i in z)
    A = [[0]*n for _ in range(n)]
    k = 0
    for i in range(n):
        for j in range(i+1):
            A[i][j] = A[j][i] = z[k]
            k += 1
    assert pd_check(A)
    last=A[-1][-1]
    A[-1][-1]=0
    assert not pd_check(A)
    A[-1][-1]=last
    return A


def form(H,x):
    return [sum(i*j for i,j in zip(row,x)) for row in H]


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


@lru_cache(20000)
def moves(a,b,i,j):
    # An upper transvection U=I+t E_ij acts on X by U and on Y by U^#.
    forw = E[3*i+j]
    back = E[3*j+i]
    ans = []
    for l in range(a[j]+1):
        aa = list(a)
        aa[j] -= l
        aa[i] += l
        for k in range(b[i]+1):
            bb = list(b)
            bb[i] -= k
            bb[j] += k
            ans.append((tuple(aa),tuple(bb),forw*(l+k),back*(l+k),
                        (-1)**k*comb(a[j],l)*comb(b[i],k)))
    return ans


def triangular(record,m,common):
    _,(c,u,v,h),d,rows,pack = record
    n = len(rows[0][2])
    H = matrix(common,pack,n)
    assert c in (-1,0,2) and min(u,v,h)>=0 and d>0
    state = {}
    for a,b,x in rows:
        assert len(a)==len(b)==3 and min(a+b)>=0 and len(x)==n
        assert all(type(i) is int for i in x)
        assert sum(a)==u and sum(b)==v
        assert all(a[i]+v-b[i]+h==m[i] for i in R)
        key = (tuple(a),tuple(b),0,0)
        assert key not in state
        state[key] = x
    # Order of application is right to left in U_12(c) U_02(b) U_01(a).
    for i,j in ((0,1),(0,2),(1,2)):
        step = {}
        for (a,b,x,y),vec in state.items():
            for aa,bb,dx,dy,k in moves(a,b,i,j):
                key = aa,bb,x+dx,y+dy
                if key in step:
                    acc = step[key]
                    for l,w in enumerate(vec):
                        acc[l] += k*w
                else:
                    step[key] = [k*w for w in vec]
        state = {key:z for key,z in step.items() if any(z)}
    group = defaultdict(list)
    for (a,b,x,y),vec in state.items():
        group[a,b].append((x,y,vec))
    result = defaultdict(int)
    for (a,b),terms in group.items():
        norm = fac(a)*fac(b)
        for i,(x,y,vec) in enumerate(terms):
            row = form(H,vec)
            for j in range(i+1):
                t,w,other = terms[j]
                val = dot(row,other)*norm
                result[x+w] += val
                if j<i:
                    result[t+y] += val
    return result


@lru_cache(10000)
def diagonal(a,b,c,d):
    # The four nontrivial substitutions for D=L U with unit diagonals.
    z = {0:1}
    for power,steps in (
            (a, (0,E[3]+E[1])), (b, (E[5],E[3]+E[2])),
            (c, (E[7],E[6]+E[1])), (d, (0,E[6]+E[2],E[7]+E[5]))):
        for _ in range(power):
            next_poly = defaultdict(int)
            for x,k in z.items():
                for step in steps:
                    next_poly[x+step] += k
            z = next_poly
    return z


def extract(series,m):
    # At prescribed margins every D-monomial has a distinct lowest-degree
    # monomial after D=L U. Remove the monomials in increasing degree.
    result = {}
    for n in sorted(tables(m,m),key=lambda n:-n[0]-n[4]-n[8]):
        key = enc(n)
        coeff = series.get(key,0)
        if not coeff:
            continue
        shift = key - E[5]*n[5] - E[7]*n[7]
        for i,w in diagonal(n[4],n[5],n[7],n[8]).items():
            series[i+shift] -= coeff*w
        assert series[key]==0
        result[key] = coeff*fac(n)
    assert not any(series.values())
    return result


def base_tests(groups,p,q,common,den):
    out = {}
    for c in (-1,0,2):
        m = margins(c,p,q)
        series = defaultdict(int)
        for record in groups:
            if record[1][0]!=c:
                continue
            mult = den//record[2]
            for key,w in triangular(record,m,common).items():
                series[key] += w*mult
        out[c] = extract(series,m)
    return out


def count(n,i,k,merged,p,q):
    spectator = 3-i
    if n[3*i]!=k:
        return 0
    keep = n[3*spectator]==0 if merged else n[4*spectator]==(p if i==2 else q)
    return (-1)**k*int(keep)


def prod_corner(n,k,p):
    return comb(n[0],p-k)


def rows_weight(n,p,q,j,weights,Y):
    z = 0
    for slot,idx,w in weights:
        if slot!=j:
            continue
        assert type(w) is int and w>0 and 0<=idx<=p//2+min(p,q)
        i,k = (1,idx) if idx<=p//2 else (2,idx-p//2)
        z += w*(Y.numerator*count(n,i,k,False,p,q)-Y.denominator*count(n,i,k,True,p,q))
    return z


def matches(n,p,q,j,matching):
    z = 0
    for which,k,w in matching:
        assert type(w) is int and which in (0,1,2,3)
        assert 0<=k<=p
        if which in (0,1):
            a = (-1)**j*count(n,1,k,which==1,p,q)
        elif which==2:
            a = count(n,2,k,True,p,q) if j==0 else -prod_corner(n,k,p)
        else:
            a = count(n,2,k,True,p,q) if j==1 else -prod_corner(n,k,p)
        z += w*a
    return z


@lru_cache(100000)
def weight(a,b,c,d,D,k,l):
    # Coefficient selecting D indices of colors 0 and i in the two rows.
    return sum(comb(a,D-k-l+s)*comb(b,l-s)*comb(c,k-s)*comb(d,s)
               for s in range(max(0,k+l-D),min(k,l)+1))


def transfer(record,p,q,Y,common,den,extra,dependent):
    _,(i,D,kind,c),divide,rows,pack = record
    assert i in (1,2) and kind in ('prod','cont') and divide>0
    assert c==-1 or (i,c) in ((1,0),(2,2))
    m = margins(c,p,q)
    n = len(rows[0][1])
    H = matrix(common,pack,n)
    u,t,m0 = m[0],m[i],m[3-i]
    assert 0<=D<=u+t
    d = u+t-D
    a = 28-d-m0 if kind=='prod' else d-m0
    Y1 = yang(m0,a,28-a-m0)
    dependent.add(tuple(sorted((m0,a,28-a-m0))))
    ratio = Y1/Y
    A = []
    for row,(k,v) in enumerate(rows):
        assert len(v)==n and max(0,D-u)<=k<=min(t,D)
        assert all(type(x) is int for x in v)
        b = form(H,v)
        for l,w in rows:
            A.append((k,l,dot(b,w)))
    def value(a,b,c0,d):
        return sum(w*weight(a,b,c0,d,D,k,l) for k,l,w in A)
    powers = [(-1)**h*value(u-h,h,h,t-h) for h in range(min(u,t)+1)]
    factor = den//divide
    if c>=0:
        powers = [(-1)**k*sum(w*comb(p-k,h-k) for h,w in enumerate(powers) if h>=k)
                  for k in range(min(p,p if i==1 else q)+1)]
    for k,v in enumerate(powers):
        extra[i,k] += factor*ratio.numerator*v
    neg = defaultdict(int)
    for tab in tables(m,m):
        if kind=='cont' and tab[4*(3-i)]:
            continue
        v = value(tab[0],tab[i],tab[3*i],tab[4*i])
        sign = 1 if kind=='prod' else (-1)**m0
        neg[enc(tab)] -= factor*ratio.denominator*sign*v
    return neg


def check(case):
    p,q0,r0 = case['degrees']
    assert (p,q0) in CASES and r0==28-p-q0
    Y = yang(p,q0,r0)
    common = case['common']
    W,E0 = case['weights'],case['matching']
    S,C = case['sectors'],case['comparisons']
    assert all(v[0] in (0,1) for v in W+S+C)
    assert all(v[1][0] in (-1,0,2) for v in S)
    assert any(j==k==0 and v>0 for j,k,v in W)
    den = lcm(*(v[2] for v in S+C))
    dependent = set()
    totals = []
    for slot,q in enumerate([q0,r0]):
        tests = [g for g in S if g[0]==slot]
        moves0 = [g for g in C if g[0]==slot]
        if not tests and not moves0 and not any(j==slot for j,_,_ in W) and not E0:
            continue
        raw = base_tests(tests,p,q,common,den)
        extra = defaultdict(int)
        for record in moves0:
            z = transfer(record,p,q,Y,common,den,extra,dependent)
            target = raw[record[1][-1]]
            for key,w in z.items():
                target[key] = target.get(key,0)+w
        residual = defaultdict(int)
        for n in tables((p,p,q),(p,p,q)):
            k = min(p,q)
            if p%2 and (q%2 or q>=p) and any(n[i]==k for i in (2,5,6,7)):
                continue
            rep,sg = canonical(n,p)
            if not sg:
                continue
            w = den*(matches(n,p,q,slot,E0)-rows_weight(n,p,q,slot,W,Y))
            w += sum(v*count(n,i,k,True,p,q) for (i,k),v in extra.items())
            for c in (-1,0,2):
                w += sum(z*raw[c].get(a,0) for a,z in crossing(n,c).items())
            residual[rep] += sg*w
        assert not any(residual.values()),(p,q,slot,'coefficient mismatch')
        totals.append(len(residual))
    check_order(odd_pair((p,q0,r0)),dependent)
    print(f'{p},{q0},{r0}  sectors {len(S)}, comparisons {len(C)}, weights {len(W)}, '
          f'matching {len(E0)}, orbits {totals}',flush=True)
    return dependent


def integers(v):
    if type(v) is int or type(v) is str:
        return True
    if isinstance(v,list):
        return all(integers(w) for w in v)
    if isinstance(v,dict):
        return all(integers(w) for w in v.values())
    return False


if __name__=='__main__':
    records = json.loads((HERE/'orbitals28.json').read_text(encoding='ascii'))
    assert integers(records)
    assert [tuple(v['degrees'][:2]) for v in records]==CASES
    if sys.argv[1:]:
        p,q = map(int,sys.argv[1:])
        assert (p,q) in CASES
        records = records[CASES.index((p,q)):CASES.index((p,q))+1]
    for row in records:
        check(row)
        moves.cache_clear()
        diagonal.cache_clear()
        weight.cache_clear()
    if len(records)==len(CASES):
        print('PASS all eleven identities and their order of application in 28 orbitals')
