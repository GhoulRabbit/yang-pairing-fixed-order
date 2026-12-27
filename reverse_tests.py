"""Scalar comparisons, polynomial congruences and the two reduced systems."""
from collections import defaultdict
from functools import cache
from math import comb, factorial, prod, gcd, lcm
from flint import fmpz_mat as Z, fmpq_mat as Q
import verify_uniform7 as U
from verify_arc import ordering, positive

def representative(a):
    return min(tuple(a[3*x+y]for x in r for y in c) if o else
               tuple(a[3*x+y]for y in c for x in r)
               for r in [(0,1,2),(1,0,2)] for c in [(0,1,2),(1,0,2)] for o in [0,1])

SIX=(6,6,15)
REPS=sorted({representative(t)for t in U.tables(SIX,SIX)})
ID={a:j for j,a in enumerate(REPS)}
assert len(ID)==110
SINGLE=Z(144,110)
for table in U.tables(SIX,SIX):
    for i in (0,1):
        a=list(table)
        a[i]+=1
        a[4-i]+=1
        index=U.IDS.get(tuple(a))
        if index is not None:SINGLE[index,ID[representative(table)]]+=(-1)**i
assert SINGLE.rank()==110

@cache
def paired(u):
    t=u-3
    v=Z(110,1)
    for m in U.tables((3,3,t),(3,3,t)):
        a=[2*x for x in m]
        a[8]+=1-2*(u-10)
        if tuple(a) in ID:
            v[ID[tuple(a)],0]+=36*factorial(t)//prod(factorial(x)for x in m)
    assert v
    return v

@cache
def change(k,j):
    g=Z(1,144)
    h=Z(1,144)
    for a in U.LABELS:
        t,s=U.ORB[a]
        if not s or a[3*(3-k)] or a[3*k]!=j:continue
        h[0,U.IDS[t]]+=s*(-1)**j
        if a[3-k]==a[3*(3-k)+k]==0:g[0,U.IDS[t]]+=s*(-1)**j
    return g,h

@cache
def other():
    M=Z(7,144)
    up=Z(1,144)
    for a in U.LABELS:
        t,s=U.ORB[a]
        if not s:continue
        if a[1]==a[3]==0:
            j=a[2]
            M[j,U.IDS[t]]+=(-1)**j*s
        up[0,U.IDS[t]]+=a[0]*s
    z=Z([U.coefficient((5,2,0,0,5,2,2,0,13))])
    return [Z([row])for row in M.tolist()],up,z

def sc(k,u,large=False):
    Y=comb(u,3)
    W=U.stationary(u)
    rows=W.tolist()
    m,n,Z2=other()
    for j in range(1,7):
        rows.extend((comb(u-j//2,3)*change(2,j)[1]-Y*m[j]).tolist())
    for j in ((1,3,5)if k==2 else range(7)):rows.extend(change(2,j)[0].tolist())
    g,h=change(1,0)
    C=change(2,2)[0]
    if k==2:
        rows.extend((comb(u-3,3)*h-Y*change(2,6)[0]).tolist())
        FF=sum((change(2,j)[1]*(-1)**j for j in range(8)),Z(1,144))
        rows.extend((comb(u+3,3)*FF-Y*n).tolist())
        T=Z(rows)*SINGLE
    else:
        if large:target=(300*u-27)*C-100*u*Z2
        elif k==0:target=149*C-50*Z2
        else:target=125*(u-3)*change(1,2)[0]-125*Z2-22*g
        rows.extend(target.tolist())
        T=Z(rows)
    return T

def scalarpoly(k,large=False):
    # Entries have degree at most six.
    X=[sc(k,u,large)for u in range(10,17)]
    V=Z([[u**j for j in range(7)]for u in range(10,17)])
    R,den=Q(V).inv().numer_denom()
    S=[sum((R[i,j]*X[j]for j in range(7)),Z(X[0].nrows(),X[0].ncols())).tolist()
       for i in range(7)]
    m=len(S[0])
    D=[gcd(*(int(x)for z in S for x in z[i]))for i in range(m)]
    return [Z([[x//d for x in z[i]]for i,d in enumerate(D)if d])for z in S]

def evaluate(P,u):
    A=P[-1]
    for K in reversed(P[:-1]):A=A*u+K
    return A

def congruence(P,Q):
    return Z([[P[i][s]*Q[j][t]+(s!=t)*P[i][t]*Q[j][s]
               for s,t in ordering(len(P[0]))]for i,j in ordering(len(P))])

def partition(c,tags,data,maps):
    out=[[],[]]
    offset=0
    for tag,record in zip(tags,maps):
        q,d,S,T=record
        n=tag[4]+1
        L=n*(n+1)//2
        raw=[Z([[A[i,j]for j in range(144)]for i in range(offset,offset+L)])for A in data[:d+1]]
        offset+=L
        for mode,C in enumerate([S,T]):
            if C is None:continue
            p=C[0]
            assert all(0<=i<n for i in p)
            if mode:E=C[1]
            else:E=[[[int(i==j)for j in range(len(p))]for i in range(len(p))]]
            scale=C[-1]
            assert scale>0
            assert all(len(x)==len(E[0])and all(len(z)==len(p)for z in x)for x in E)
            e=len(E[0])
            A=[[[sum(v for j,v in zip(p,row)if j==i)for i in range(n)]
                for row in x]for x in E]
            N=2*len(E)-1
            W=[Z(e*(e+1)//2,L)for _ in range(N)]
            for i,P in enumerate(A):
                for j,Q0 in enumerate(A):W[i+j]+=congruence(P,Q0)
            M=[X*SINGLE if mode else X for X in raw]
            P=[Z(W[0].nrows(),M[0].ncols())for i in range(len(M)+N-1)]
            for i,R in enumerate(W):
                for j,B in enumerate(M):
                    P[i+j]+=R*B
            for j,X in enumerate(P):
                P[j]=X/scale
                assert scale*P[j]==X
            while not P[-1]:P.pop()
            out[mode].append((e,P))
    assert offset==540
    return out

def kernel_check(blocks):
    d=max(len(P)for n,P in blocks)
    # The displayed kernel vector has polynomial entries of degree at most six.
    for u in range(10,10+d+6):
        h=paired(u)
        for n,P in blocks:assert not evaluate(P,u)*h

def finite_check(blocks,rec):
    u=rec['u']
    G=[]
    values=[]
    for n,P in blocks:
        M=evaluate(P,u).tolist()
        if n==0:G.append(len(M))
        else:
            G.append(n)
            M=[[t*(1+(i!=j)) for t in row]for row,(i,j) in zip(M,ordering(n))]
        values.extend(M)
    J=rec['J']
    p=rec['p']
    assert len(J)==len(p)==(109 if rec['kind']==2 else 144)
    assert len(set(p))==len(p) and len(set(J))==len(J)
    assert min(p)>=0 and max(p)<len(values) and min(J)>=0 and max(J)<len(values[0])
    omit=set(p)
    free=[i for i in range(len(values))if i not in omit]
    A=Z([[values[i][j]for i in p]for j in J])
    B=Z([[values[i][j]for i in free]for j in J])
    z=rec['z']
    assert len(z)==len(free)
    Y=Q(A).solve(Q(-(B*Z([[x]for x in z]))))
    X,d=Y.numer_denom()
    y=[0]*len(values)
    for i,x in zip(p,X.entries()):y[i]=int(x)
    for i,x in zip(free,z):y[i]=int(d)*x
    assert not Z([y])*Z(values)
    positive(y,G)

def add(y,z,k,a=1):
    for (j,h),v in z.items():
        y[j,h+k]=y.get((j,h+k),0)+a*v

def steps(row,ops):
    for X,H,k in ops:
        # Replace columns indexed by X by v^{-k} times the indicated combinations.
        Y={}
        for (j,t),a in row.items():
            if j not in X:Y[j,t]=a
        for (j,t),a in row.items():
            for i,b in zip(X,H[j]):
                if b:Y[i,t-k]=Y.get((i,t-k),0)+a*b
        row={i:x for i,x in Y.items()if x}
    return row

def interval_system(blocks,config,kind):
    dims=110 if kind==2 else 144
    reps=REPS if kind==2 else U.REPS
    ex=[15-a[8]for a in reps]
    cols=config['cols']
    for X,H,k in cols:
        assert len(H)==dims and len(set(X))==len(X) and min(X)>=0 and max(X)<dims
        assert all(len(r)==len(X)for r in H)
        assert Z([H[i]for i in X]).det()
    assert len(config['rows'])==len(blocks)-1
    A=[]
    sizes=[]
    for ind,(n,P)in enumerate(blocks):
        Z0=[{}for _ in range(P[0].nrows())]
        for i,M in enumerate(P):
            for h,b in enumerate(M.tolist()):
                for j,z in enumerate(b):
                    if z:Z0[h][j,-4*i-2*ex[j]]=int(z)
        if not n:
            sizes.append(len(Z0))
            for B in Z0:
                V=steps(B,cols)
                lo=min(d for j,d in V)
                A.append({(j,d-lo):z for (j,d),z in V.items()})
            continue
        sizes.append(n)
        order=ordering(n)
        fac,changes=config['rows'][ind-1]
        W=[]
        for (i,j),B in zip(order,Z0):
            W.append({})
            add(W[-1],B,fac[i]+fac[j])
        for H,t in changes:
            assert len(H)==n and all(len(x)==n for x in H)
            D=Z(H)
            assert D.det()!=0
            B=D.transpose().tolist()
            G=congruence(B,B).tolist()
            cols0=[]
            for row,(i,j) in zip(G,order):
                Y={}
                for a,R in zip(row,W):
                    if a:add(Y,R,t[i]+t[j],int(a))
                cols0.append({k:x for k,x in Y.items()if x})
            W=cols0
        for (i,j),B in zip(order,W):
            A.append({k:(1+(i!=j))*x for k,x in steps(B,cols).items()if x})
    sel=config['sel']
    assert len(set(sel))==len(sel)==(109 if kind==2 else 144)
    assert min(sel)>=0 and max(sel)<dims
    S={x:i for i,x in enumerate(sel)}
    a,b=config['scales']
    assert len(a)==len(A) and len(b)==len(sel)
    off=sizes[0]
    for n in sizes[1:]:
        for i,j in ordering(n):
            assert 2*a[off+i*(i+1)//2+j]==a[off+i*(i+3)//2]+a[off+j*(j+3)//2]
        off+=n*(n+1)//2
    assert off==len(A)
    R=[]
    for p,B in enumerate(A):
        V=[]
        for (i,t),w in B.items():
            assert t>=0
            if i in S:
                j=S[i]
                V.append((j,t,w<<(64+a[p]+b[j])))
        R.append(V)
    return R,len(sel),1<<64,sizes

