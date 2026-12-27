"""Matrix checks of identities in sixth.tex. No inequality relies on sampling."""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
from math import factorial, sqrt
from check_moment import create,sign,norm,rem
rng=np.random.default_rng(7781566)
seen={}
def eq(a,b,name):
    e=np.max(abs(np.array(a)-np.array(b)))/max(1,np.max(abs(a)),np.max(abs(b)))
    if e>1.e-8:raise ArithmeticError(name,e)
    seen[name]=max(seen.get(name,0),e)
def anti(A,B):return A@B+B@A
def comm(A,B):return A@B-B@A
def case(M,trial):
    L=create(M);c=[a for u in L for a in (u+u.T,1j*(u-u.T))]
    eye=np.eye(1<<M)
    even=[J for j in range(0,2*M+1,2)for J in combinations(range(2*M),j)]
    def word(I):
        T=eye
        for i in I:T=T@c[i]
        return T*1j**(len(I)//2)
    Z=np.stack([word(I)for I in even])
    order=np.array([len(I)//2 for I in even])
    psi=norm(rng.normal(size=len(eye))+1j*rng.normal(size=len(eye)))
    s=.25+.35*rng.random();t=s*sqrt(M);b=(1+s*s)**(-M/2)
    w=b*s**order
    P=Z[order==1]
    pair=[J for J in even if len(J)==2]
    N=np.array([i.bit_count() for i in range(len(eye))])
    q=N[None,:]-N[:,None]
    W=1/t+np.exp(-.2*np.abs(q))
    def H(D):return np.einsum('a,aij->ij',w*D,Z,optimize=True)
    def coeff(X):return np.einsum('aij,ij->a',Z.conj(),X,optimize=True)/len(eye)
    def U(v):return w*np.einsum('i,aij,j->a',v.conj(),Z,v,optimize=True).real
    def WC(D):return coeff(H(D)*W)/w
    def ex(X,v=psi):return np.vdot(v,X@v)
    def sq(X):
        r,B=eigh(X)
        return (B*np.sqrt(r)[None,:])@B.conj().T
    d=U(psi);a=WC(d).real;A=H(a)
    eq(np.vdot(d,a),ex(A),'F')
    n=min(3+2*trial,len(pair))
    orth=np.linalg.qr(rng.normal(size=(len(pair),n)))[0].T
    Q=np.einsum('ab,bij->aij',orth,P)/sqrt(M)
    S=sum(x@x for x in Q)
    lam=.01/sqrt(n)
    g=np.sqrt([2*ex(x@x).real+1/sqrt(n)for x in Q])
    R=[[sqrt(lam/2)*(y*eye+z*x) for z in (+1,-1)]for x,y in zip(Q,g)]
    R0=sq(eye-lam*(np.sum(g*g)*eye+S))
    allR=[r for row in R for r in row]+[R0]
    eq(sum(r@r for r in allR),eye,'completeness')
    def drift(r):return U(r@psi)-ex(r@r)*d
    covs=[]
    for x,y,ops in zip(Q,g,R):
        sym=w*np.array([ex(anti(x,C))/2 for C in Z])
        covs.append(sym-ex(x)*d)
        eq(drift(ops[0])-drift(ops[1]),2*lam*y*covs[-1],'signs')
    meanerr=sum(U(r@psi)for r in allR)-d
    diffs=sum(ex(comm(r,comm(r,A))) for r in allR)
    eq(-2*np.vdot(a,meanerr),diffs,'mean error')
    Lj=[coeff(comm(x,comm(x,H(d))))/w for x in Q]
    eq(diffs-ex(comm(R0,comm(R0,A))),lam*np.vdot(a,sum(Lj)),'L2')
    hh=sum(anti(x,anti(y,comm(x,comm(y,A)))+anti(comm(x,y),comm(y,A))) for x in Q for y in Q)
    eq(hh,comm(S,comm(S,A)),'S2')
    lookup={k:i for i,k in enumerate(even)}
    t0=rng.normal(size=len(even))
    def delmat(I):
        ix=[p for p,I0 in enumerate(even)if set(I)<=set(I0)]
        iy=[lookup[rem(even[p],I)]for p in ix]
        v=np.array([sign(I,even[q])for q in iy])
        return ix,iy,v
    for x,r,cov in zip(Q,orth,covs):
        left=np.zeros_like(d)
        for val,J in zip(r,pair):
            xx,yy,u=delmat(J)
            left[yy]+=val*u*d[xx]/t
            left[xx]+=val*u*d[yy]*t/M
        eq(left,cov+ex(x)*d,'pair')
    anc=np.array([(w0*z)@psi for w0,z in zip(w,Z)]).T
    G=anc.conj().T@anc
    overlap=np.array([[len(set(I)&set(J)) for I in even]for J in even])
    v=.53
    for h in (2,4,6):
        if h>2*M:continue
        vals=np.array([0 if l<h else factorial(l)//factorial(l-h)*v**(l-h) for l in range(2*M+1)])
        f=np.vdot(t0,(G*vals[overlap])@t0)
        rhs=0
        for I in combinations(range(2*M),h):
            xx,yy,u=delmat(I)
            yy=np.array(yy)
            k=t0[xx]*u
            ind=np.ix_(yy,yy)
            rhs+=np.vdot(k,(G[ind]*v**overlap[ind])@k)
        eq(f,rhs*s**h*factorial(h),'derivative'+str(h))
    print('verified M=%d trial=%d'%(M,trial))
for M in (2,3,4,5):
    for trial in (0,1,2):
        case(M,trial)
for k,v in seen.items():print(k,v)

