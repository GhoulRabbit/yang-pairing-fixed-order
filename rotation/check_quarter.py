"""Direct finite-copy checks for quarter.tex, using exterior powers of real matrices."""
from itertools import combinations,product
from math import sqrt
from functools import lru_cache
import numpy as np
from scipy.linalg import expm,block_diag
from check_moment import create,norm
from check_fifth import check,checks
rng=np.random.default_rng(2712085)
@lru_cache(None)
def permutation(M,k):
    # Copy-major order on inputs, orbital-major order for the minor calculation.
    dp=1<<(M*k)
    a=np.arange(dp,dtype='int64')
    perm=np.zeros_like(a)
    sg=np.zeros(dp,dtype='int8')
    for i in range(k):
        for j in range(M):
            bit=(a>>((k-1-i)*M+j))&1
            perm|=bit<<((M-1-j)*k+i)
            for ii in range(i+1,k):
                for jj in range(j):
                    sg^=(bit&((a>>((k-1-ii)*M+jj))&1)).astype('int8')
    return perm,1-2*sg
def wedge(R):
    k=len(R)
    index=[[i for i in range(k)if j>>i&1]for j in range(1<<k)]
    a=np.zeros((1<<k,1<<k))
    for i,v in enumerate(index):
        for j,w in enumerate(index):
            if len(v)==len(w):a[i,j]=np.linalg.det(R[np.ix_(v,w)])
    return a
def apply(R,psi,M):
    k=len(R)
    p,sign=permutation(M,k)
    x=np.empty_like(psi);x[p]=psi*sign
    x=x.reshape((1<<k,)*M)
    W=wedge(R)
    for i in range(M):
        x=np.moveaxis(np.tensordot(W,x,axes=(1,i)),0,i)
    return x.reshape(-1)[p]*sign
def power(psi,k):
    v=psi
    for i in range(1,k):v=np.kron(v,psi)
    return v
def rot(R,psi,M):
    x=power(psi,len(R))
    return np.vdot(x,apply(R,x,M))
def words(M):
    L=create(M); c=[a for u in L for a in (u+u.T,1j*(u-u.T))]
    even=[J for j in range(0,2*M+1,2) for J in combinations(range(2*M),j)]
    def word(I):
        T=np.eye(1<<M)
        for i in I:T=T@c[i]
        return T*1j**(len(I)//2)
    return c,np.stack([word(I)for I in even]),np.array([len(I)//2 for I in even])
def case(M,trial):
    c,Z,order=words(M)
    N=np.array([i.bit_count()for i in range(1<<M)])
    def state(p):
        return norm((rng.normal(size=1<<M)+1j*rng.normal(size=1<<M))*(N%2==p))
    psi=state(trial%2)
    eps=state((trial//2)%2)
    def w(s):
        return s**order*(1+s*s)**(-M/2)
    def vec(x,s):
        return w(s)*np.einsum('i,aij,j->a',x.conj(),Z,x,optimize=True).real
    def F(d):
        y=vec(psi,sqrt((1-d)/(1+d)))
        return y@y
    def check_bound(R):
        d=np.diag(R)
        if min(d)<0:return
        if abs(rot(R,psi,M))>max(F(min(1,x))for x in d)+1.e-10:
            raise AssertionError((M,R))
    # Compare the Cauchy--Schwarz remainder to the independent matrix of minors.
    for k in range(2,min(5,9//M+2)):
        H=rng.normal(size=(k-1,k-1))
        J=rng.normal(size=(k-1,k-1))
        P=expm(.14*(H-H.T)); Q=expm(-.17*(J-J.T))
        d=rng.uniform(.25,.93);s=sqrt((1-d)/(1+d))
        e=np.eye(k-1)[:,0];D=np.eye(k-1)-(1-d)*np.outer(e,e)
        D1=d**0*sqrt(1-d*d)
        A=np.eye(k);A[0,0]=A[1,1]=d;A[1,0]=D1;A[0,1]=-D1
        R=block_diag(1.,P)@A@block_diag(1.,Q)
        B=D1*np.outer(e,e)
        R2=block_diag(P,Q.T)@np.block([[D,-B],[B,D]])@block_diag(Q,P.T)
        check(np.diag(R2),np.tile(np.diag(R)[1:],2),'copied diagonal')
        check_bound(R)
        if M*len(R2)<=14:check_bound(R2)
        x=power(psi,k-1)
        v=apply(P.T,x,M)
        w0=apply(Q,x,M)
        left=v.reshape(1<<M,-1)
        right=w0.reshape(1<<M,-1)
        y=w(s)*np.einsum('ia,bij,ja->b',left.conj(),Z,right,optimize=True)
        check(vec(psi,s)@y,rot(R,psi,M),'first coefficient via minors')
        check(np.vdot(y,y),rot(R2,psi,M),'remainder via minors')
    for s in (.02,.109,.31):
        C=(w(s)[:,None]*(Z@psi)).T
        K=C.conj().T@C
        tr3=np.trace(K@K@K)
        ans=0.
        for signs in product((-1,1),repeat=3):
            sig=np.prod(signs)
            d=(1+s*s)**3-8*sig*s**3
            b=s*(1-sig*s)/sqrt(d)
            th=np.arcsin(sqrt(3)*b)
            H=np.zeros((3,3))
            for k0,sg in enumerate(signs):H[k0-1,k0]=sg
            R=expm((H-H.T)*(2*th/sqrt(3)))
            check(np.diag(R),np.full(3,1-4*b*b),'third cycle diagonal')
            ans+=(d/(1+s*s)**3)**M*rot(R,psi,M)/8
            check_bound(R)
        check(ans,tr3,'third cycle vs Gram trace')
    # Cross-parity tilted MGF and signed Majorana angles.
    eye=np.eye(1<<M)
    P=np.diag((-1)**N)
    D=[np.kron(a,eye)for a in c]
    G=[np.kron(P,a)for a in c]
    s=.113
    Q=norm(rng.normal(size=len(Z[order==1])))
    Q=np.einsum('a,aij->ij',Q,Z[order==1])/sqrt(M)
    l=np.einsum('aij,bij->ab',Z.conj(),Q@Z-Z@Q,optimize=True)/len(eye)
    v=np.kron(eps,psi)
    V=np.eye(len(v))
    for a,g in zip(D,G):V=V@(np.eye(len(v))-s*a@g)/sqrt(1+s*s)
    for a in (-.2,.3):
        y=np.kron(eye,expm(a*Q))@V@np.kron(eye,expm(-a*Q))
        check(np.vdot(v,y@v),vec(psi,s)@expm(a*l)@vec(eps,s),'mixed tilted MGF')
    for k in range(3):
        h=rng.uniform(-.77,.77,size=2*M)
        V=np.eye(len(v))
        for a,g,u in zip(D,G,h):V=V@(np.eye(len(v))*np.cos(u)-np.sin(u)*a@g)
        rho=np.outer(psi,psi.conj())
        for j,u in enumerate(h):
            p=(1-np.tan(u))/2
            R=c[j]@P
            rho=(1-p)*rho+p*R@rho@R.conj().T
        test=2**M*np.prod(np.cos(h))*np.vdot(eps,rho@eps)
        check(np.vdot(v,V@v),test,'anisotropic signed angles')
        if test.real< -1.e-13:raise AssertionError(test)
if __name__=='__main__':
    for M in (2,3,4):
        for k in range(4):case(M,k)
    for key,(n,e) in checks.items():
        print(key,n,'max relative discrepancy',format(e,'.4g'))
