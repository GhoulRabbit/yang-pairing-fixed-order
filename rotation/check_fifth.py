"""Independent finite-dimensional and exact polynomial checks for fifth.tex."""
from itertools import combinations
from math import comb,sqrt
import numpy as np
from scipy.linalg import expm
from check_moment import create,norm
from numpy.polynomial import Polynomial as Poly
rng=np.random.default_rng(27120085)
checks={}
def check(a,b,desc):
    e=float(np.max(abs(a-b)))/max(1,np.max(abs(a)),np.max(abs(b)))
    if e>2.e-10:raise AssertionError((desc,e))
    count,prev=checks.get(desc,(0,0.))
    checks[desc]=count+1,max(prev,e)
def case(M,trial):
    L=create(M);c=[a for u in L for a in (u+u.T,1j*(u-u.T))]
    eye=np.eye(1<<M);big=np.eye(1<<(2*M))
    N=np.array([i.bit_count()for i in range(len(eye))])
    P=np.diag((-1)**N)
    even=[J for j in range(0,2*M+1,2)for J in combinations(range(2*M),j)]
    def word(I):
        T=eye
        for i in I:T=T@c[i]
        return T*1j**(len(I)//2)
    Z=np.stack([word(I)for I in even])
    order=np.array([len(I)//2 for I in even])
    parity=trial%2
    psi=norm((rng.normal(size=len(eye))+1j*rng.normal(size=len(eye)))*(N%2==parity))
    s=.01+.235*rng.random()
    w=(1+s*s)**(-M/2)*s**order
    def coeff(X):
        return np.einsum('aij,ij->a',Z.conj(),X,optimize=True)/len(eye)
    def U(v):
        return w*np.einsum('i,aij,j->a',v.conj(),Z,v,optimize=True).real
    def ex(X,v):
        return np.vdot(v,X@v)
    def comm(A,B):
        return A@B-B@A
    def randomB():
        D=np.zeros((2*M,2*M))
        D[np.triu_indices(2*M,1)]=norm(rng.normal(size=M*(2*M-1)))
        return D-D.T
    def quad(D):
        return sum(1j*D[i,j]*c[i]@c[j]for i,j in combinations(range(2*M),2))/sqrt(M)
    B=randomB()
    Q=quad(B)
    l=np.stack([coeff(comm(Q,x)) for x in Z],axis=1)
    X=np.diag(N)
    # check trace-norm scale of the second commutator with N
    if np.linalg.norm(comm(Q,comm(Q,X)),ord=2)>12/M:raise ArithmeticError(M)
    d=[np.kron(a,eye) for a in c]
    g=[np.kron(P,a)for a in c]
    def G(D):
        return sum(D[i,j]*d[i]@g[j] for i in range(2*M)for j in range(2*M))
    V=big
    for a,b in zip(d,g):V=V@(big-s*a@b)/sqrt(1+s*s)
    u=U(psi)
    v=np.kron(psi,psi)
    for a in (.11,-.21,.34):
        A=np.kron(eye,expm(a*Q))
        R=A@V@np.kron(eye,expm(-a*Q))
        check(np.vdot(u,expm(a*l)@u),ex(R,v),'tilted MGF')
    z=2*s/(1+s*s);r=(1-s*s)/(1+s*s)
    J=1j*z/(2*r*sqrt(M))*G(B)
    W=-2*z/(r*M)*G(B.T@B)
    d2=J@J@V+V@J@J+2*J@V@J+V@W
    Q2=np.kron(eye,Q)
    check(d2,comm(Q2,comm(Q2,V)),'tilted Hessian, full matrix')
    check(ex(d2,v),np.vdot(l@u,l@u),'tilted Hessian vs derivation')
    f0=0.
    for n in range(parity,M+1,2):
        for m in range(parity,M+1,2):
            y=psi*(N==n);x=psi*(N==m)
            direct=ex(V,np.kron(y,x))
            check(direct,np.vdot(U(y),U(x)),'mixed occupation coefficient')
            if direct.real < -2.e-14:raise ArithmeticError(direct)
            f0+=direct
    D=sum(U(psi*np.exp(1j*2*np.pi*N*j/(M+1)))for j in range(M+1))/(M+1)
    check(f0,np.vdot(D,D),'dephasing')
    for q in rng.uniform(-1,1,6):
        xx=.8*q
        zz=z*np.cosh(xx);rr=sqrt(1-zz*zz)
        E=expm(.5*np.arctanh(z/r*np.sinh(xx))*np.array([[0,1],[1,0]]))
        check(E@np.array([[rr,-zz],[zz,rr]])@E,np.array([[r,-z*np.exp(-xx)],[z*np.exp(xx),r]]),'plane factorization')
def exact():
    # x = sin^2 (b/2), multiply the equation by (1-x).
    x=Poly(np.array([0,1],dtype=object))
    n=0
    for j in range(21):
        for l in range(-j,j+1):
            p=sum((-1)**r*comb(j+l,r)*comb(j-l,r)*x**r*(1-x)**(j-r)for r in range(j-abs(l)+1))
            dp=Poly(np.array([k*a for k,a in enumerate(p.coef)][1:] or [0],dtype=object))
            ddp=Poly(np.array([k*a for k,a in enumerate(dp.coef)][1:] or [0],dtype=object))
            w=j*(j+1)-l*l
            test=(1-x)*(x*(1-x)*ddp+(1-2*x)*dp+w*p)-l*l*x*p
            if any(test.coef)or p(0)!=1 or dp(0)!=-w or not all(type(c) in (int,np.int64)for c in p.coef):
                raise AssertionError((j,l,test.coef,p.coef))
            n+=1
    print(n,'exact integer polynomial identities and initial conditions')
if __name__=='__main__':
    exact()
    for M in (2,3,4):
        for k in range(4):case(M,k)
    for key,(n,e) in checks.items():
        print(key,n,'max relative discrepancy',format(e,'.4g'))
