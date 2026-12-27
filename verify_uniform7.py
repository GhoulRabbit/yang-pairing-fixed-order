"""Exact verification of the seventh cut with arbitrarily many particles.

Run with Python 3.11 or later, assertions enabled and python-flint installed.
Place ledger.json, rawdual0.json.gz, rawdual2.json.gz, edge4.json, verify_20.py and
verify_finite.py beside this file. No search code is needed.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, perm, prod, lcm
from pathlib import Path
import gzip
import json
from flint import fmpq_poly as Poly
from flint import fmpz_mat as Z, fmpq_mat as Q, fmpq as Rat
from verify_finite import tables, enc, fac, mult, plus, E, ONE
from verify_20 import coordinates, mon, allocate, subtract

if not __debug__:
    raise RuntimeError("Enable Python assertions.")
HERE = Path(__file__).resolve().parent
BASE = (7, 7, 15)
LABELS = tuple(tables(BASE, BASE))
INDEX, TRANSPOSE = coordinates(BASE)
assert len(LABELS) == 876 and len(TRANSPOSE) == 540

def orbit(a):
    if any(a[i] == 7 for i in (2, 5, 6, 7)):
        return None, 0
    ref = {}
    for i, j in product(range(2), repeat=2):
        rows = [(0, 1, 2), (1, 0, 2)][i]
        cols = [(0, 1, 2), (1, 0, 2)][j]
        b = tuple(a[3*x+y] for x in rows for y in cols)
        key = min(b, tuple(b[3*y+x] for x in range(3) for y in range(3)))
        sign = (-1)**(i+j)
        if key in ref and ref[key] != sign:
            return None, 0
        ref[key] = sign
    return min(ref), ref[min(ref)]

ORB = {a: orbit(a) for a in LABELS}
REPS = sorted({a for a, sign in ORB.values() if sign})
assert len(REPS) == 144
IDS = {a: i for i, a in enumerate(REPS)}

def coefficient(a):
    row = [0]*144
    t, sg = ORB[a]
    if sg:
        row[IDS[t]] = sg
    return row

def spectrum():
    R = Z(540, 144)
    for a in LABELS:
        t, sg = ORB[a]
        if sg:
            R[INDEX[enc(a)], IDS[t]] += sg
    return R

def stationary(u):
    G = Z(16, 144)
    H = Z(16, 144)
    for a in LABELS:
        t, sg = ORB[a]
        if not sg:
            continue
        j = IDS[t]
        for k in (1, 2):
            if a[3*(3-k)]:
                continue
            n = a[3*k]
            i = (k-1)*8+n
            H[i, j] += (-1)**n*sg
            if a[3-k] == a[3*(3-k)+k] == 0:
                G[i, j] += (-1)**n*sg
    W = (H-comb(u, 3)*G).tolist()
    # The last inequality is T-U for the one-body occupation test.
    m = coefficient((0,1,6,1,6,0,6,0,9))
    W.append([G[14, j]+m[j] for j in range(144)])
    W = Z([row for row in W if any(row)])
    return W

def square_minor(I, J):
    d = {}
    for p in permutations(J):
        inversions = sum(x > y for x, y in combinations(p, 2))
        code = sum(E[3*i+j] for i,j in zip(I, p))
        d[code] = d.get(code, 0)+(-1)**inversions
    return mult(d, d)

@cache
def paired_terms():
    choices = []
    for i in (1, 2, 3):
        for I, J in product(combinations(range(3), i), repeat=2):
            if I == J == (2,):
                continue
            change = tuple(int(j in S) for S in (I,J) for j in range(3))
            choices.append((change, square_minor(I,J)))
    # One singleton in both copies of x, and the other singleton in y.
    level = {(0,)*6: {0: 1, E[1]+E[3]: -1}}
    result = []
    for k in range(13):
        nxt = defaultdict(dict)
        for t, poly in level.items():
            if t[0] == t[1] == t[3] == t[4] == 3 and t[2] == 6:
                assert t[2] == t[5] <= 6
                result.append((k, t[2], [poly.get(enc(r), 0) for r in REPS]))
            for step, block in choices:
                z = tuple(x+y for x,y in zip(t,step))
                if max(z[j] for j in (0,1,3,4)) <= 3 and max(z[2], z[5]) <= 6:
                    plus(nxt[z], mult(poly, block))
        level = nxt
    return result


def paired_input(u):
    R=Q(144,1)
    for k,l,row in paired_terms():
        if l!=6:
            continue
        w=Rat(36*perm(u,k-l),factorial(k))
        for i,value in enumerate(row):
            R[i,0]+=value*w
    return R

def sectors(channel,r0=14):
    m = BASE if channel == -1 else (15+r0, 7, 15)
    g = 2 if channel == -1 else 0
    for h in range(8):
        for v in range(max(0,sum(m)-22-r0-2*h), sum(m)-max(m)-2*h+1):
            r = sum(m)-2*v-3*h
            a = tuple(max(0,x-v-h) for x in m)
            b = tuple(max(0,v+h-x) for x in m)
            k = r-sum(a)
            if k < 0:
                continue
            assert k == v-sum(b)
            cols = []
            for j in range(k+1):
                shift=(j,k-j,0) if channel==-1 else (0,k-j,j)
                cols.append(tuple(tuple(x+y for x,y in zip(t,shift)) for t in (a,b)))
            yield (channel, r, v, h, k, a[g], max(y[1] for x,y in cols)), cols

@cache
def symmetric(c, kind, left, right, pivot, exp):
    # All other denominators divide 32!, including after dropping
    # the diagonal factorial which will supply the moving degree.
    result = defaultdict(dict)
    for a in tables(left,right):
        pol = ONE
        for j, n in enumerate(a):
            if n:
                pol = mult(pol, mon(c,kind,j,n))
        x = a[4*pivot] if pivot >= 0 else 0
        weight, rem = divmod(factorial(32)*factorial(x), fac(a))
        assert not rem and x <= exp
        plus(result[exp-x],pol,weight)
    return result

@cache
def entries(label, left, right):
    c, r, v, h, k, X, Y = label
    a, b = left
    p, q = right
    out = defaultdict(dict)
    deg=2*min(7-h,14-2*h-v) if c==-1 else 7-h+min(a[2],b[2])+min(p[2],q[2])
    for l in range(k+1):
        core = mon(c,2,0,h+l)
        for i in allocate(l, tuple(map(min,a,b))):
            for j in allocate(l, tuple(map(min,p,q))):
                mult0 = (-1)**l*factorial(l)*factorial(k)**2
                mult0, rem = divmod(mult0,fac(i)*fac(j))
                assert not rem
                P = symmetric(c,0,subtract(a,i),subtract(p,j),2 if c==-1 else 0,X)
                Q0 = symmetric(c,1,subtract(b,i),subtract(q,j),-1 if c==-1 else 1,
                               0 if c==-1 else Y)
                for r1,A in P.items():
                    for r2,B in Q0.items():
                        if k-l+(r1 if c==-1 else r2)>=deg:
                            plus(out[l,r1,r2], mult(core,mult(A,B)), mult0)
    return {i:{k:v for k,v in x.items() if v} for i,x in out.items()}




def leading_terms(tag,cols):
    """Columns in the basis of falling powers, before common rescaling."""
    c,r,v,h,k,X,Y=tag
    columns=[]
    for j in range(k+1):
        for i in range(j+1):
            deg=2*min(7-h,14-2*h-v) if c==-1 else 7-h+i+j
            coef=defaultdict(int)
            for (l,s,t),poly in entries(tag,cols[i],cols[j]).items():
                power=k-l+(s if c==-1 else t)
                assert power<=deg
                if power==deg:
                    for key,w in poly.items():
                        coef[0 if c==-1 else s,INDEX[key]]+=w
            columns.append({a:w for a,w in coef.items() if w})
    assert all(i<=7 for row in columns for i,t in row)
    return columns

def monomial(d,k):
    return prod(d-i for i in range(k))

def sector_name(tag):
    c,r,v,h,k,X,Y=tag
    return ','.join(map(str,(c,v,h)))

@cache
def systems(c):
    sectors_here=[]
    offset=0
    for tag,cols in sectors(c):
        _,r,v,h,k,X,Y=tag
        data=leading_terms(tag,cols)
        val=[]
        for item in data:
            temp=defaultdict(int)
            for (i,t),w in item.items():
                temp[t]+=w*monomial(X,i)
            val.extend(temp.values())
        d=gcd(*val)
        key=sector_name(tag)
        g=CONFIG['scale'][key]
        assert d>0 and g>0
        sectors_here.append((key,k+1,offset,X,d,g,data))
        offset+=len(data)
    assert offset==540
    return sectors_here

def matrix(c,u):
    A=Z(540,540)
    for key,n,start,X,d,g,data in systems(c):
        z=X+2*(u-10) if c==0 else X
        vals=[monomial(z,l) for l in range(8)]
        for j in range(n):
            for i in range(j+1):
                ix=j*(j+1)//2+i
                col=defaultdict(int)
                for (l,t),w in data[ix].items():
                    col[t]+=w*vals[l]
                for t,w in col.items():
                    a,b=divmod(w*g*(1+(i!=j)),d)
                    assert b==0
                    A[t,start+ix]=a
    return A

@cache
def layout():
    table={key:(c,n,start) for c in (-1,0)
            for key,n,start,*_ in systems(c)}
    rows=[]
    for key,p,E,q in CONFIG['blocks']:
        c,n,start=table[key]
        assert sorted(set(p))==p and 0<=p[0]<=p[-1]<n
        assert 1<=len(E)<=2
        assert all(len(a)==len(E[0]) and all(len(row)==len(p) for row in a) for a in E)
        F=[Z(a) for a in E]
        power=Poly(list(map(Rat,q)))
        shifted=power(Poly([6,1]))
        assert power.degree()<=7 and shifted(0)>0 and min(shifted.coeffs())>=0
        slots=[start+p[i]*(p[i]+1)//2+p[j] for i in range(len(p)) for j in range(i+1)]
        rows.append((c,n,slots,F,power))
    return rows

def project(H,u,S):
    parts=(6*stationary(u)*S).tolist()
    for c,n,slots,F,power in layout():
        M=(F[0] if len(F)==1 else F[0]+u*F[1]).tolist()
        U=[]
        for t,x in enumerate(M):
            for b,y in enumerate(M[:t+1]):
                U.append([(1+(t!=b))*(x[i]*y[j]+(i!=j)*x[j]*y[i])
                          for i in range(len(x)) for j in range(i+1)])
        X=power(u)*(Z(U)*Q([H[c][j] for j in slots]))
        parts.extend(X.tolist())
    assert len(parts)==450 and all(Rat(x).denominator==1 for row in parts for x in row)
    return Z([[int(x) for x in row] for row in parts])

def differences(history,X,d):
    for j in range(len(history)):
        history[j],X=X,X-history[j]
    if len(history)==d+1:
        assert not X
    else:
        history.append(X)

def physical_rows():
    tags=list(map(tuple,CONFIG['reps']))
    assert len(tags)==144 and all(t in LABELS for t in tags)
    S=Z([coefficient(x) for x in tags]).transpose()
    assert S.rank()==144
    J=spectrum()*S
    H={-1:(Q(matrix(-1,10)).inv()*J).tolist()}
    hist=[];poly=[];values=[]
    for u in range(6,36):
        T=Q(matrix(0,u)).inv()
        D=prod(2*u+i for i in range(-11,9))
        differences(hist,D*T,20)
        H[0]=(T*J).tolist()
        P=project(H,u,S)
        differences(poly,P,7)
        if u<=13:
            values.append(P)
        h=paired_input(u)
        assert not P*S.transpose()*h
        print('Sample',u,flush=True)
    # Convert values at 6,...,13 to descending powers of v=1/u^(1/4).
    V=Z([[u**j for j in range(8)] for u in range(6,14)])
    C=V.solve(Z([[z for row in R.tolist() for z in row] for R in values]))
    assert all(x.denominator==1 for x in C.entries())
    return [[int(x) for x in row] for row in C.tolist()]

CONFIG=json.loads((HERE/'ledger.json').read_text())



def add_to(X,Y,weight,shift=0):
    if weight:
        for (d,j),a in Y.items():
            if a:
                X[d+shift,j]+=weight*a

def shifted(X,k):
    return defaultdict(int,{(d+k,j):a for (d,j),a in X.items() if a})

def column_steps(X):
    for tag,k,rows in CONFIG['cols'][1:]:
        assert tag==1
        chosen={i:row for i,row in rows}
        assert all(0<=i<144 for i in chosen)
        nxt=defaultdict(int)
        columns=defaultdict(list)
        for c,terms in rows:
            for j,w in terms:
                columns[j].append((c,w))
        for (d,i),a in X.items():
            if a:
                if i not in chosen:
                    nxt[d,i]+=a
                for j,w in columns[i]:
                    nxt[d+k,j]+=w*a
        X=nxt
    return {(d,i):x for (d,i),x in X.items() if x and i<143}

def precondition(poly):
    # Laurent monomials in v=u^(-1/4), stored as integer exponents.
    tag,initial,_=CONFIG['cols'][0]
    assert tag==0 and len(initial)==144
    original=[defaultdict(int) for i in range(450)]
    for k,coef in enumerate(poly):
        for p,a in enumerate(coef):
            if a:
                i,j=divmod(p,144)
                original[i][initial[j]-4*k,j]=a
    cursor=16
    rows=[]
    sizes=[16]
    for index,(powers,changes) in enumerate(CONFIG['rows']):
        if index==0:
            assert len(powers)==16
            for i,x in enumerate(powers):
                assert all(not H and len(delta)==16 for H,delta in changes)
                rows.append(shifted(original[i],x+sum(delta[i] for H,delta in changes)))
            continue
        n=len(layout()[index-1][3][0].tolist())
        sizes.append(n)
        assert len(powers)==n
        V=[[None]*n for i in range(n)]
        for i in range(n):
            for j in range(i+1):
                U=original[cursor]
                if i!=j:
                    assert all(a%2==0 for a in U.values())
                    U={t:a//2 for t,a in U.items()}
                V[i][j]=V[j][i]=shifted(U,powers[i]+powers[j])
                cursor+=1
        for H,delta in changes:
            if H:
                assert len(H)==n and all(len(row)==n for row in H)
                W=[[defaultdict(int) for j in range(n)] for i in range(n)]
                for i in range(n):
                    for j in range(n):
                        for a in range(n):
                            for b in range(n):
                                add_to(W[i][j],V[a][b],H[a][i]*H[b][j])
                V=W
            assert len(delta)==n
            V=[[shifted(V[i][j],delta[i]+delta[j]) for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(i+1):
                if i!=j:
                    add_to(V[i][j],V[j][i],1)
                rows.append(V[i][j])
    assert cursor==len(rows)==450 and len(sizes)==1+len(layout())
    R=CONFIG['row_power'];C=CONFIG['col_power']
    assert len(R)==450 and len(C)==143 and min(R)>=0 and max(R)<=3
    G=[]
    for i,row in enumerate(rows):
        A={}
        for (d,j),a in column_steps(row).items():
            k,r=divmod(d-R[i]-C[j],4)
            assert not r and 0<=k<=10
            A[k,j]=a
        G.append(A)
    return G,sizes

def rank_check(G):
    # Bound the determinant degree by the assignment dual.
    indices=CONFIG['minor']
    assert len(indices)==len(set(indices))==143 and min(indices)>=0 and max(indices)<450
    H=[G[i] for i in indices]
    N=[[-100000]*143 for row in H]
    for i,row in enumerate(H):
        for k,j in row:
            N[i][j]=max(N[i][j],k)
    match=CONFIG['match']
    assert sorted(match)==list(range(143))
    y=[0]*143
    for _ in range(143):
        for i,t in enumerate(match):
            for j in range(143):
                y[j]=max(y[j],y[t]+N[i][j]-N[i][t])
    x=[N[i][j]-y[j] for i,j in enumerate(match)]
    assert all(x[i]+y[j]>=N[i][j] for i in range(143) for j in range(143))
    assert sum(x)+sum(y)<=109
    values=[]
    for u in range(110):
        W=Z(143,143)
        for i,row in enumerate(H):
            for (k,j),a in row.items():
                W[i,j]+=a*u**k
        values.append(W.det())
    P=Poly([0]);B=Poly([1])
    for k in range(110):
        P+=values[0]*B
        B=B*Poly([-k,1])/(k+1)
        values=[r-l for l,r in zip(values,values[1:])]
    assert P.degree()==104
    U=Poly(P.coeffs()[::-1])
    assert all(U(u) for u in range(7,232))
    Z0=U(Poly([232,1]))/U.leading_coefficient()
    assert min(Z0.coeffs())>=0 and Z0(0)>0
    W=Z(450,143)
    for i,row in enumerate(G):
        for (k,j),a in row.items():
            W[i,j]+=6**(10-k)*a
    assert W.rank()==143
    print('Rank 143 for every integer u >= 6',flush=True)




def edge_systems():
    J=spectrum()
    groups={}
    for c in (-1,0):
        cols=[]
        for tag,V in sectors(c,4):
            _,r,v,h,k,X,Y=tag
            data=leading_terms(tag,V)
            start=len(cols)
            temp=[]
            for item in data:
                row=[0]*540
                for (l,t),w in item.items():
                    row[t]+=w*monomial(X,l)
                temp.append(row)
            d=gcd(*(w for row in temp for w in row))
            assert d>0
            for i in range(k+1):
                for j in range(i+1):
                    row=temp[i*(i+1)//2+j]
                    cols.append([w//d*(1+(i!=j)) for w in row])
            groups[sector_name(tag)]=k+1,start
        A=Z(cols).transpose()
        B,d,rank=A.transpose().rref()
        assert A.ncols()==rank==529
        piv=[next(j for j in range(540) if B[i,j]) for i in range(rank)]
        T=Z([[A[i,j] for j in range(rank)] for i in piv]).solve(
            Z([[J[i,j] for j in range(144)] for i in piv]))
        U,k=(A*T-J).rref()
        assert k==3
        if c==0:
            lines=Q(U.tolist()[:k])
            C=lines*lcm(*(int(x.denominator) for x in lines.entries()))
        for key,(size,a) in list(groups.items()):
            if key.startswith(str(c)+','):
                groups[key]=size,T.tolist()[a:a+size*(size+1)//2]
    return C,groups

def check_edge():
    weights,records,equations=json.loads((HERE/'edge4.json').read_text())
    C,H=edge_systems()
    W=stationary(5)
    assert len(weights)==W.nrows()==16 and min(weights)>0
    span=W.tolist()+C.tolist()
    relation=Q([weights])*W+Q([equations])*C
    for key,p,rows,scale,b in records:
        m,R=H.pop(key)
        assert sorted(set(p))==p and 0<=p[0]<=p[-1]<m
        n=len(rows)
        assert n>0 and len(b)==n*(n+1)//2 and min(scale)>0
        assert all(len(row)==len(p) for row in rows)
        F=Q([R[i*(i+1)//2+j] for i in p for j in p if j<=i])
        U=[]
        for i,x in enumerate(rows):
            for j,y in enumerate(rows[:i+1]):
                U.append([(1+(i!=j))*(x[a]*y[d]+(a!=d)*x[d]*y[a])
                          for a in range(len(p)) for d in range(a+1)])
            assert Z([[b[max(t,l)*(max(t,l)+1)//2+min(t,l)]
                       for t in range(i+1)] for l in range(i+1)]).det()>0
        A=Z(U)*F
        span.extend(A.tolist())
        relation+=Rat(*scale)*(Z([b])*A)
    assert not relation
    assert Q(span).rank()==143 and not Q(span)*paired_input(5)
    print('Four holes,',len(records),'positive definite weights, rank 143',flush=True)



def dual_polynomials(G):
    nodes=CONFIG['grid']
    assert sorted(set(nodes))==nodes and nodes[0]==0 and nodes[-1]==1000
    blocks=[[[0]*450 for k in range(19)] for _ in nodes]
    for cls in (0,2):
        f=HERE/f'rawdual{cls}.json.gz'
        pack=json.loads(gzip.decompress(f.read_bytes()))
        terms=[(k,j,4*k+cls-r) for k in range(5)
               for j,r in enumerate(CONFIG['row_power']) if 4*k+cls>=r]
        A=Z(15*143,len(terms))
        for i,(k,j,d) in enumerate(terms):
            for (h,b),val in G[j].items():
                A[(k+h)*143+b,i]=val
        free=pack['rows'];columns=pack['cols']
        assert len(set(free))==len(free) and min(free)>=0 and max(free)<len(terms)
        assert min(columns)>=0 and max(columns)<15*143
        chosen=set(free)
        fixed=[i for i in range(len(terms)) if i not in chosen]
        assert len(fixed)==len(columns)
        vals=Z(pack['values']).transpose()
        assert vals.nrows()==len(free) and vals.ncols()==len(nodes)
        reduced=[[A[i,j] for j in fixed] for i in columns]
        rhs=-(Z([[A[i,j] for j in free] for i in columns])*vals)
        solution=Z(reduced).solve(rhs)
        # Clear the denominators of each solution before checking the full identity.
        numerator=Z(len(terms),len(nodes))
        for p in range(len(nodes)):
            den=lcm(*(int(solution[j,p].denominator) for j in range(len(fixed))))
            for t,j in enumerate(fixed):
                numerator[j,p]=int(den*solution[t,p])
            for t,j in enumerate(free):
                numerator[j,p]=den*vals[t,p]
            for i,(k,j,d) in enumerate(terms):
                blocks[p][d][j]=int(numerator[i,p]//den)
        assert not A*numerator
        print('Polynomial identities, class',cls,'at',len(nodes),'nodes',flush=True)
    return nodes,blocks

def bernstein(a,b):
    # Clear 25000^18 and use the coefficients without dividing by C(19,k).
    X=25000
    L=16*a
    R=16*b
    return Z([[sum(comb(d,i)*L**(d-i)*R**i*comb(18-d,k-i)
                   for i in range(max(0,k-18+d),min(k,d)+1))*X**(18-d)
               for d in range(19)] for k in range(19)])

def positive(nodes,blocks,sizes):
    count=0
    for p,(a,b) in enumerate(zip(nodes,nodes[1:])):
        T=bernstein(a,b)
        L=(T*Z(blocks[p])).tolist()+[[0]*450]
        R=[[0]*450]+(T*Z(blocks[p+1])).tolist()
        for k,(x,y) in enumerate(zip(L,R)):
            row=[w+z for w,z in zip(x,y)]
            pad=19*comb(19,k)*25000**18
            offset=sizes[0]
            assert min(row[:offset])>pad
            count+=offset
            for n in sizes[1:]:
                B=[[0]*n for _ in range(n)]
                for i in range(n):
                    for j in range(i+1):
                        B[i][j]=B[j][i]=row[offset]-(i==j)*n*pad
                        offset+=1
                    assert Z([z[:i+1] for z in B[:i+1]]).det()>0
                    count+=1
            assert offset==450
    print('Strict positivity on',len(nodes)-1,'intervals,',count,'tests',flush=True)

def check():
    check_edge()
    rows=physical_rows()
    G,sizes=precondition(rows)
    rank_check(G)
    nodes,coeffs=dual_polynomials(G)
    positive(nodes,coeffs,sizes)
    print('PASS for every even hole count at least 4',flush=True)

if __name__=='__main__':
    check()


