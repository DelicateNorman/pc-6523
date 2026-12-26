"""Analytic constants and direct finite matrix controls, independent of continuum limit."""
import numpy as np
from fractions import Fraction as F
from math import pi

def certify(r,scale,A,lower=F(7,1000),upper=F(61,100)):
    M=F(11,7)  # pi/2 < 11/7
    assert 0<r<F(1,2)
    assert scale+5*r*r+5*scale*(2*r+r*r)<r
    assert 10*r+10*scale*(1+r)<F(3,10)
    assert 2*r+2*scale*(1+r)<F(6,100)
    d=M*(4*r+2*r*r)/(1-2*r)
    assert d<F(11,100)
    assert (1+2*r+scale*(1+r))*d+r+(1+r)*2*M*r<F(19,100)
    # Use 3 < pi < 22/7 on opposite endpoints of the two gap estimates.
    assert lower<=F(94,100)*F(3,2)*(F(31,100)/4/F(106,100))**2
    assert upper>=F(106,100)*2*M*(F(119,100)/4/F(7,10))**2
    assert M*(4*r+2*r*r)/(1-2*r)+F(1,2)+M*(2*r+r*r)<A*(1-r)**2

def finite(n,gamma,j,flip,rng):
    # Work with the direct complex Green matrix, without rotating the currents.
    dx=pi/n
    x=(np.arange(n)+.5)*dx
    f=np.exp(1j*x)
    G=.5j*dx*np.exp(1j*np.abs(x[:,None]-x))
    H=(G-G.conj().T)/(2j)
    groups=n//(2**j)
    h=pi/4; M=pi/2
    c=1/(gamma+h)
    P0=1j*c*f
    lam=2*gamma*c
    m=gamma*(lam-1)
    D=abs(1-2*gamma*c)+2*M*c
    C=m*c**4/(D**2+2*h*(gamma+M)*c*c)
    def avg(u):
        return np.repeat(u.reshape(-1,groups).mean(axis=1),groups)
    def terms(P):
        # Local density attached to the projected coordinate.
        green=P.conj()*(G@P) if not flip else (G.conj().T@P).conj()*P
        linear=f.conj()*P
        return (linear.imag-gamma*abs(P)**2-green.imag,linear.real+green.real)
    def value(b):
        A=G*b if flip else b[:,None]*G
        Q=gamma*np.diag(b-1)+(A-A.conj().T)/(2j)
        assert np.linalg.eigvalsh(Q).min()>0
        p=np.linalg.solve(Q,.5j*b*f)
        return dx*(gamma*np.vdot(p,p).real+np.dot(b,terms(p)[0]))
    assert np.linalg.norm(H@f-h*f)<1e-12
    B0=pi*gamma*c*c
    assert abs(value(np.full(n,lam))-B0)<1e-12
    v=-avg(terms(P0)[0])/c**2
    V=dx*np.dot(v,v)
    eta=2*m*c*c/(D**2+2*h*(gamma+M)*c*c)
    assert v.max()<=h+1e-12
    upper=value(lam+eta*v)
    assert upper<=B0-C*V+1e-12
    if j:
        assert upper<B0
    else:
        assert abs(upper-B0)<1e-12
    # Feasible finite-level amplitude via a projected linear solve.
    U=f.conj()[:,None]*G*f
    K=U.imag.T if flip else U.imag
    p=np.kron(np.eye(2**j),np.ones((groups,groups))/groups)
    u=np.linalg.solve(np.eye(n)+p@K@p/gamma,np.ones(n))
    P=1j*f*u/gamma
    residual,real=terms(P)
    assert np.linalg.norm(avg(residual))<1e-12
    rho=avg(real)/avg(abs(P)**2)
    assert np.max(abs(rho))<pi
    assert gamma*dx*np.vdot(P,P).real<=upper+1e-12
    # Test the exact orthogonality multiplier algebra on arbitrary trial currents.
    p1,p2=rng.normal(size=(2,n))+1j*rng.normal(size=(2,n))
    b=lam+eta*v
    total=p1+p2
    before=gamma*np.sum((1-b)*(abs(p1)**2+abs(p2)**2))
    correction=2*gamma*np.vdot(p1,(1-b)*p2).real
    after=gamma*np.sum((1-b)*abs(total)**2)
    assert abs(before+correction-after)<1e-9

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    good=[F(1,60),F(1,80),F(3,4),F(7,1000),F(61,100)]
    certify(*good)
    for i,x in enumerate([F(1,8),F(1,40),F(2,3),F(1,100),F(1,2)]):
        bad=good.copy()
        bad[i]=x
        try:
            certify(*bad)
        except AssertionError:
            continue
        raise ValueError('invalid constant not rejected')
    print('altered analytic constants rejected',5)
    rng=np.random.default_rng(6523)
    count=0
    for n in [32,64,128]:
        for g in [7.,16.,128.]:
            for j in range(5):
                for flip in [False,True]:
                    finite(n,g,j,flip,rng)
                    count+=1
    print('finite projected dual and amplitude controls',count)
    u,w=np.polynomial.legendre.leggauss(48)
    t=lambda x:(x-pi/2)/2-np.sin(2*x)/4
    V=pi/2*np.dot(w,t(pi*(u+1)/2)**2)
    V1=pi*(np.dot(w,t(pi*(u+1)/4))/2)**2
    assert abs(V-pi**3/48-5*pi/32)<1e-13
    assert abs(V1-pi*(pi/8+1/(2*pi))**2)<1e-13
    print('Gauss controls V1 and V_infinity',V1,V)
