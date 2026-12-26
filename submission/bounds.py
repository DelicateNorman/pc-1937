"""Rational checks of the uniform constants and shell estimates."""
from fractions import Fraction as F

def check_constants(divisor=1024,slope=1024,cutoff=80,theta_max=F(5,4),spread=64):
    # sqrt(2) < 10/7 and theta^3 < 2.
    assert F(10,7)**2>2 and theta_max**3<2
    # Kernel to block via volumes and separation.
    assert F(2*4**3,3)<=spread
    # derivative of sum z^n 2^(-3n/2) at sqrt(2)
    static=2*spread*F(10,7)/divisor
    imaginary=F(2*spread,slope)
    assert static<F(1,4) and imaginary<=F(1,8)
    # Integrating the two regions, 3 field components, 2 choices of inner point
    hs_squared=F(2*3*3,1)/(F(7,3)*F(1,3))
    assert hs_squared<25
    dynamic=F(5,cutoff)
    assert dynamic<=F(1,16)
    assert 1-static-imaginary-dynamic>F(1,2)
    assert 1-static-dynamic-F(1,2)>F(1,4)
    return static,imaginary,dynamic

def sample(a,gamma,k,D):
    h=(1+k*D/3)*(k*D)**2/2
    J=h/gamma if gamma else 0
    assert gamma or 2*h<=a
    from math import ceil
    N=max(1,ceil(1024*J/a))
    theta=1+min(F(1,4),a/1024)
    r0=min(D,a/(80*(1+J)*k**2*(1+k*D/3)*D))
    assert F(128)*J/N<=a/8
    assert 5*(1+J)*k**2*(1+k*D/3)*D*r0<=a/16
    assert theta**3<2
    if gamma:
        c0=64*(1+h+2+2*k*D+(k*D)**2)
        theta0=1+min(F(1,4),gamma/(8*c0))
        assert c0*c0/8>=(1+h)**2
        assert 2*F(10,7)*c0*(theta0-1)<gamma/2
        assert theta0**3<2
    return N,r0

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    print('upper fractions of a',*[str(z) for z in check_constants()])
    for changes in [dict(divisor=256),dict(slope=512),dict(cutoff=40),
                    dict(theta_max=F(4,3)),dict(spread=32)]:
        try:
            check_constants(**changes)
        except AssertionError:
            continue
        raise ValueError('failed to reject '+str(changes))
    print('altered sufficient constants rejected',5)
    for p in [('1/10','1/10000',1,10),('1/3','1/5',3,1),(1,0,'1/4',2),(512,1,1,1)]:
        print('inputs',*p,'N and r0',*sample(*map(F,p)))
