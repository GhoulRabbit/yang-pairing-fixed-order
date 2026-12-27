"""Independent low-dimensional checks of the operator identities in saving.tex."""
import numpy as np
from itertools import combinations, product
from math import pi, sin, cos, sqrt
from scipy.linalg import expm
def eq(U,V):
    if np.max(abs(U-V)) > 1e-8 * max(1,np.max(abs(U)),np.max(abs(V))):
        raise ArithmeticError(np.max(abs(U-V)),U.shape,V.shape)
def sign(A,B): return (-1)**sum(a>b for a in A for b in B)
def rem(A,I): return tuple(i for i in A if i not in I)
def wedges(A,B):
    ans={}
    for a,x in A.items():
        for b,y in B.items():
            if set(a)&set(b): continue
            c=tuple(sorted(a+b));ans[c]=ans.get(c,0)+sign(a,b)*x*y
    return ans
def drop(I,A):
    return {rem(a,I):x*sign(I,rem(a,I))for a,x in A.items() if set(I)<=set(a)}
def create(m):
    X=np.zeros((m,1<<m,1<<m))
    for i in range(m):
        for b in range(1<<m):
            if not b>>i&1: X[i,b+(1<<i),b]=(-1)**((b% (1<<i)).bit_count())
    return X
def norm(x):return x/np.linalg.norm(x)
rng=np.random.default_rng(132421)
def state(m,n=None):
    a=rng.normal(size=1<<m)+1j*rng.normal(size=1<<m)
    if n!=None:a*=[i.bit_count()==n for i in range(1<<m)]
    return norm(a)
def check(m):
    W=create(m);C=np.array([A for U in W for A in (U+U.T,1j*(U-U.T))])
    Id=np.identity(1<<m)
    def cm(I):
        V=Id
        for i in I:V=V@C[i]
        return V*(1j**(len(I)//2))
    keys=[list(combinations(range(2*m),j))for j in range(2*m+1)]
    Z={I:cm(I)for K in keys for I in K}
    def poly(A):
        return sum((z*Z[I]for I,z in A.items()),np.zeros_like(Id,dtype=complex))
    def random(k):return {I:v for I,v in zip(keys[k],rng.normal(size=len(keys[k])))}
    for p,q in product(range(1,2*m+1),repeat=2):
        if p%2!=q%2: continue
        A,B=random(p),random(q)
        U,V=poly(A),poly(B)
        T=(U@V+V@U)/2
        Q=0
        for r in range(p%2,1+min(p,q),2):
            for I in keys[r]: Q+=poly(wedges(drop(I,A),drop(I,B)))
        eq(T,Q)
    print(m,"all symmetrized products passed")
    for _ in range(4):
        s=rng.uniform(.03,.85)
        beta=(1+s*s)**(-m/2)
        A=[random(2*k)for k in range(m+1)]
        H=sum(beta*s**k*k*poly(a)for k,a in enumerate(A))
        acc=0;acc2=0
        for i in range(2*m):
            Odd=sum(beta*s**k*poly(drop((i,),a))for k,a in enumerate(A))
            acc+=C[i]@Odd
            acc2+=Odd@Odd
        eq(2*H,1j*acc)
        Q=0
        for d in range(2,2*m+1,2):
            for I in keys[d]:
                for j,a in enumerate(A):
                    for l,b in enumerate(A):
                        Q+=d*beta**2*s**(j+l)*poly(wedges(drop(I,a),drop(I,b)))
        eq(acc2,Q)
        L=expm(1j*np.arctan(s)*sum(np.kron(c,c)for c in C))
        for n in range(m+1):
            y=state(m,n);v=np.kron(y,y)
            coeff=np.array([sum(np.vdot(y,Z[I]@y).real**2 for I in keys[2*j])*s**(2*j)for j in range(m+1)])
            eq(np.vdot(v,L@v),beta**2*sum(coeff))
            J=np.diag([(-1)**b.bit_count() for b in range(1<<m)])
            E=sum(np.kron(w@J,w.T)for w in W)
            R=expm(2*np.arctan(s)*(E-E.T))
            eq(np.vdot(v,R@v),beta**2*sum(coeff))
    print(m,'odd square, rotation and spin characteristic passed')
    XX=np.eye(4**m);L=[np.kron(w,w) for w in W]
    D=[np.diag((np.diag(np.kron(w@w.T,Id))+np.diag(np.kron(Id,w@w.T)))/2) for w in W]
    J=np.diag([(-1)**b.bit_count() for b in range(1<<m)])
    Y=[np.kron(w@J,w.T)for w in W]
    def two(v):return np.kron(v,v.conj())
    for trial in range(6):
        v,w=rng.uniform(.5,1.0,size=2)
        t=1/sqrt(1+v*v);s=1/sqrt(1+w*w)
        f=rng.uniform(.86,1.02,size=m)
        vi=np.sqrt((f*t)**(-2)-1);wi=np.sqrt((f*s)**(-2)-1)
        E=F=XX
        for r,occ,U,V,g in zip(L,D,vi,wi,f):
            E=E@(XX+U*r)@np.diag((t*g)**(1-np.diag(occ)))
            F=F@(XX+V*r.T)@np.diag((s*g)**np.diag(occ))
        R=expm(sum(np.arctan(o)*(a-a.T)for o,a in zip(vi,Y)))
        for q in range(m+1):
            y=state(m,q);b=np.kron(y,y)
            eq(np.vdot(b,R@b),np.vdot(E@two(y),E@two(y)))
            for p in range(m-q+1):
                z=state(m,p+q);r=m-p-q
                ans=0
                for I in combinations(range(m),p):
                    W0=Id
                    for i in I: W0=W0@W[i]
                    ans+=abs(np.vdot(z,W0@y))**2*np.prod([f[i]*(vi[i]+wi[i])for i in I])
                eq(np.vdot(F@two(z),E@two(y)),ans*t**r*s**q*(s*t)**p*np.prod(f))
    print(m,'arbitrary orbital weights, crossing and both norms passed')
if __name__=='__main__': 
    for m in (1,2,3,4):check(m)

