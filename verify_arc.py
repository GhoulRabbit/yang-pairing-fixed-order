"""Exact interval certificates for the bidirectional comparison.

Proposal of a Cholesky factor uses ordinary arithmetic. Every assertion
of positivity and every identity is subsequently verified on integers.
"""
from math import comb, sqrt, isqrt
from functools import cache
from flint import fmpz_mat as Z

def ordering(n):
    return [(i,j) for i in range(n) for j in range(i+1)]

def positive(row, groups, pad=0):
    n=groups[0]
    assert min(row[:n])>pad
    pos=n
    for n in groups[1:]:
        M=[[0]*n for _ in range(n)]
        for i,j in ordering(n):
            M[i][j]=M[j][i]=int(row[pos])-int(i==j)*pad
            pos+=1
        if n==1:
            assert M[0][0]>0
            continue
        # Symmetric elimination with exact integer operations.
        while len(M)>1:
            d=M[0][0]
            assert d>0
            M=[[d*z-r[0]*s for z,s in zip(r[1:],M[0][1:])]for r in M[1:]]
        assert M[0][0]>0
    assert pos==len(row)

def proposal(G,den):
    n=len(G)
    L=[]
    for i in range(n):
        r=[]
        for j in range(i):
            s=G[i][j]/den-sum(x*y for x,y in zip(r,L[j]))
            r.append(s/L[j][j])
        r.append(sqrt(G[i][i]/den-1.e-5-sum(x*x for x in r)))
        L.append(r+[0.]*(n-1-i))
    return Z([[round(t*(1<<40))for t in row]for row in L])

def verify_factor(G,den):
    L=proposal(G,den)
    R=(Z(G)*(1<<80)-L*L.transpose()*den).tolist()
    for i,row in enumerate(R):
        assert 2*row[i]>sum(abs(v)for v in row)

def pull_int(z,b):
    return ((z+(1<<(b-1)))%(1<<b))-(1<<(b-1))

def unpack_signed(z,b,N):
    row=[]
    for i in range(N):
        a=pull_int(z,b)
        row.append(a)
        z=(z-a)>>b
    assert not z
    return row

def rank_interval(R,m,N):
    """R contains sparse rows (column, degree, coefficient) of N times A.
    Each row uses just one degree parity. Form A^t A with packed integers."""
    b=max(abs(x).bit_length()for r in R for _,_,x in r)
    d=max(j for r in R for i,j,x in r)
    lim=2*b+((d+1)*len(R)).bit_length()+2
    H=[[0]*(i+1)for i in range(m)]
    for r in R:
        assert r
        p=r[0][1]%2
        v={}
        for i,j,x in r:
            assert j%2==p
            v[i]=v.get(i,0)+(x<<(lim*(j//2)))
        for i,x in v.items():
            u=x<<(lim*p)
            for j,y in v.items():
                if i>=j:H[i][j]+=u*y
    D=2*d
    T=[]
    for i,j in ordering(m):
        a=unpack_signed(H[i][j],lim,d+1)
        if i==j:
            # Subtract 1/3600 I before testing positivity.
            a[0]=3600*a[0]-N*N
            a[1:]=[3600*x for x in a[1:]]
        else:a=[3600*x for x in a]
        T.append(a)
    # Normalization uses 0 <= v <= 19/50.
    Q=Z([[comb(D-2*j,k-2*j)*19**(2*j)*50**(D-2*j)if k>=2*j else 0
          for j in range(d+1)]for k in range(D+1)])*Z(T).transpose()
    for k,row in enumerate(Q.tolist()):
        B=[[0]*m for _ in range(m)]
        for (i,j),x in zip(ordering(m),row):B[i][j]=B[j][i]=int(x)
        verify_factor(B,3600*N*N*comb(D,k)*50**D)
    return D+1

def conv(P,Q):
    a=[0]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        for j,y in enumerate(Q):a[i+j]+=x*y
    return a

@cache
def chebyshev(d,a,b,bern):
    S=[[1],[a,b]]
    for j in range(2,d+1):
        A=conv([2*a,2*b],S[-1])
        B=conv([1,2,1] if bern else [1,0,0],S[-2])
        S.append([x-y for x,y in zip(A,B)])
    T=[]
    for j,P in enumerate(S):
        if bern:T.append(conv(P,[comb(d-j,i) for i in range(d-j+1)]))
        else:T.append(P+[0]*(d-j))
    return Z(T).transpose()

@cache
def to_cheb(d):
    G=[[0]*(d+1)for i in range(d+1)]
    for i in range(d+1):
        for j in range(i+1):
            G[abs(i-2*j)][i]+=comb(i,j)<<(d-i)
    return Z(G)

def residual(R,m,N,left,right,H,pad):
    # H is the vector of Chebyshev coefficients, stored degree first.
    d=len(H)-1
    W=(chebyshev(d,0,1,False)*Z(H)).transpose().tolist()
    w=max(int(abs(x)).bit_length()for r in W for x in r)
    a=max(abs(x).bit_length()for r in R for _,_,x in r)
    bits=w+a+len(R).bit_length()+2
    D=max(j for r in R for _,j,_ in r)
    U=[[0]*m for i in range(D+1)]
    for rr,V in zip(R,W):
        z=sum(int(x)<<(i*bits)for i,x in enumerate(V))
        for i,j,x in rr:U[j][i]+=z*x
    # Form products before changing variables so that all entries stay integral.
    J=Z([[x for z in row for x in unpack_signed(z,bits,d+1)]for row in U])
    M=Z([[comb(i,j)*(left+right)**(i-j)*(right-left)**j*20000**(D-i)
          if i>=j else 0 for i in range(D+1)]for j in range(D+1)])
    A=(M*J).tolist()
    V=[[0]*m for i in range(d+D+1)]
    for i,r in enumerate(A):
        for j in range(m):
            for k in range(d+1):
                V[i+k][j]+=r[j*(d+1)+k]
    W=(to_cheb(d+D)*Z(V)).tolist()
    cap=sum(1+isqrt(sum(int(x)**2 for x in row))for row in W)
    assert 100*cap < (N*pad*20000**D)<<(d+D),(left,right,cap.bit_length())

def verify_intervals(R,m,N,groups,certs):
    end=0
    for left,right,H,pad in certs:
        assert left==end and left<right<=3800 and pad>0
        assert len(H)>1 and all(len(r)==len(R)for r in H)
        d=len(H)-1
        for a,b in [(-1,0),(0,1)]:
            V=chebyshev(d,a,b,True)*Z(H)
            for i,row in enumerate(V.tolist()):
                positive(row,groups,pad*comb(d,i))
        residual(R,m,N,left,right,H,pad)
        end=right
    assert end==3800
    return len(certs)

