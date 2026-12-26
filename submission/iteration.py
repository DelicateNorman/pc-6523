"""Midpoint quadrature controls for the continuum contraction.
The values printed here are numerical tests, not certified continuous integrals.
"""
import numpy as np
from math import pi

def run(n,gamma,flip):
    w=pi/n
    x=(np.arange(n)+.5)*w
    c=np.exp(2j*x)
    def prefix(a):
        return np.cumsum(a)
    def suffix(a):
        return np.cumsum(a[::-1])[::-1]
    def L0(a):
        return (.5j*w)*(prefix(a)+c.conj()*(suffix(c*a)-c*a))
    def H0(a):
        return (-.5j*w)*(suffix(a)+c.conj()*(prefix(c*a)-c*a))
    if flip:
        L=lambda a:-H0(a)
        H=lambda a:-L0(a)
    else:
        L,H=L0,H0
    z,b=np.ones(n,dtype=complex),np.full(n,2.)
    for _ in range(22):
        l=L(z)
        F=-(b-2)*(z-1)-(b*l-H(b*z))/(2j*gamma)
        R=-abs(z-1)**2-(z.conj()*l).imag/gamma
        z,b=1+R+1j*F.imag,2+2*(F.real-R)
    l=L(z)
    station=(b-1)*z+(b*l-H(b*z))/(2j*gamma)-b/2
    balance=z.real-abs(z)**2-(z.conj()*l).imag/gamma
    assert max(np.max(abs(station)),np.max(abs(balance)))<1.e-13
    rho=(-gamma*z.imag+(-1 if flip else 1)*(z.conj()*l).real)/abs(z)**2
    assert np.max(abs(rho))<.75
    assert np.max(abs(z-1))<1/60 and np.max(abs(b-2))<1/30
    h=pi/4
    # Evaluate difference pointwise before summing to reduce cancellation
    val=(w*gamma**2)*np.sum((gamma/(gamma+h))**2-abs(z)**2)
    return val

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for g in [128.,256.,512.,1024.,2048.]:
        estimates=np.array([[run(n,g,f) for f in [False,True]] for n in [1024,4096,16384]])
        assert np.max(abs(estimates[:,0]-estimates[:,1]))<1e-7
        assert np.max(abs(estimates[-1]-estimates[-2]))<5e-7
        print('gamma',int(g),'scaled gaps, finest midpoint grid',*estimates[-1])
