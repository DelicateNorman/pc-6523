"""Gauss-Legendre antiderivative collocation in each cell for the projected fixed point."""
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander,legint
from math import pi
from fractions import Fraction as Q
def ok(x):
    if not x:raise ArithmeticError
def constants(r=Q(1,60),delta=Q(1,80)):
    p=Q(22,7)
    M=p/2
    lip=10*r+10*delta*(1+r)
    ball=delta+5*r*r+5*delta*(2*r+r*r)
    d=p*(4*r+2*r*r)/(2*(1-2*r))
    err=(1+2*r+delta*(1+r))*d+r+(1+r)*p*r
    ok(ball<r and lip<Q(3,10))
    ok(d<Q(11,100) and err<Q(19,100))
    ok((M*(4*r+2*r*r)/(1-2*r)+Q(1,2)+M*(2*r+r*r))/(1-r)**2<Q(3,4))
    return list(map(float,[ball,lip,d,err]))
def solve(g,j,flip,order):
    t,w=leggauss(order)
    # exact integrals of Legendre interpolants: rows carry output index.
    anti=legint(np.eye(order),lbnd=-1,axis=0)
    mat=legvander(t,order)@anti@np.linalg.inv(legvander(t,order-1))
    n=1 if j is None else 2**j
    dx=pi/n
    x=dx*(np.arange(n)[:,None]+(1+t)/2)
    c=np.exp(2j*x)
    avg=lambda y: (y@(w/2))[:,None]
    def pre(y):
        segment=dx*avg(y)
        return segment.cumsum(axis=0)-segment+y@(dx*mat.T/2)
    def post(y):
        return dx*avg(y).sum()-pre(y)
    def L(y,flip):
        if flip:return .5j*(post(y)+c.conj()*pre(c*y))
        return .5j*(pre(y)+c.conj()*post(c*y))
    def dL(y,flip):
        return c.conj()*(pre(c*y) if flip else post(c*y))
    u=np.zeros_like(c)
    v=np.zeros_like(x)
    for i in range(30):
        z,b=1+u,2+v
        F=-v*u-(b*L(z,flip)+L(b*z,not flip))/(2j*g)
        R=-abs(u)**2-(z.conj()*L(z,flip)).imag/g
        tmp=F.real-R if j is None else avg(F.real-R)
        u,v=F-tmp,2*tmp
    z,b=1+u,2+v
    stat=(b-1)*z+(b*L(z,flip)+L(b*z,not flip))/(2j*g)-b/2
    res=z.real-abs(z)**2-(z.conj()*L(z,flip)).imag/g
    bal=res if j is None else avg(res)
    ok(abs(stat).max()<1e-13 and abs(bal).max()<1e-13)
    rho=(-g*z.imag+(-1 if flip else 1)*(z.conj()*L(z,flip)).real)/abs(z)**2
    ok(abs(rho).max()<.75)
    if j is not None:
        zp=-(b*dL(z,flip)+dL(b*z,not flip))/(2j*g*(b-1))
        rp=zp.real-2*(z.conj()*zp).real-(zp.conj()*L(z,flip)+z.conj()*dL(z,flip)).imag/g
        ok(abs(g*zp).max()<.110 and abs(g*rp+(-1 if flip else 1)*np.sin(x)**2).max()<.19)
    h=pi/4
    return dx*g**2*avg((g/(g+h))**2-abs(z)**2).sum()
print('rational bisection controls',constants())
for r,d in [(Q(1,8),Q(1,80)),(Q(1,60),Q(1,40)),(Q(1,10),Q(1,80))]:
    try:constants(r,d)
    except ArithmeticError:pass
    else:raise ArithmeticError
for g in [40*pi,128,256,512,1024]:
    levels=[*range(7),None]
    a=np.array([[solve(g,j,flip,order) for j in levels] for order in (24,35) for flip in (False,True)])
    ok(abs(a-a[0]).max()<1e-8)
    vals=a[0]
    ok(abs(vals[0])<1e-8)
    diffs=np.diff(vals)
    ok(diffs.min()>0)
    ell=pi*2.**(-np.arange(7))
    ok(np.all((diffs[:-1]/ell[:-1]**2>.007)&(diffs[:-1]/ell[:-1]**2<.61)))
    tail=(vals[-1]-vals[:-1])/ell**2
    ok(np.all((tail>.007*4/3)&(tail<.61*4/3)))
    print('gamma',g,'scaled gap',vals[-1],'scaled successive reductions',np.round(diffs[:-1]*4.**np.arange(6),7))
print('160 independent collocation cases, three bad controls rejected.')
