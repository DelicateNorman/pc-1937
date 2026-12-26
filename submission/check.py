"""Independent finite tests of the radiation form and weighted dual inequalities."""
import numpy as np

def spherical():
    # Calculate a radial Green tensor using the two derivatives of e^(ikr)/r
    # and compare its imaginary part with independent angular quadrature.
    u,w=np.polynomial.legendre.leggauss(160)
    count=0
    for k in [.2,1,3]:
        for x in [.03,.1,.5,1.,3.,6.]:
            g=np.exp(1j*k*x)/(4*np.pi*x)
            d1=g*(1j*k-1/x)
            d2=g*((1j*k-1/x)**2+1/x**2)
            t=k*k*g+d1/x
            l=k*k*g+d2
            for eig,dist,st in [(t,(1+u**2)/2,-1),(l,1-u**2,2)]:
                rhs=k**3/(8*np.pi)*np.sum(w*dist*np.cos(k*x*u))
                assert abs(rhs-eig.imag)<2e-12
                assert abs(eig-st/(4*np.pi*x**3))<=k*k*(1+k*x/3)/(4*np.pi*x)
                count+=1
    return count

def herm(A):
    return (A+A.conj().T)/2

def model(a,gamma,h,rng):
    # Construct a positive tridiagonal contraction for the static part
    # and a residual with positive imaginary part. Use noncontiguous shells
    # when N is too large to lay out as a dense matrix.
    J=h/gamma if gamma else 0
    N=max(1,int(np.ceil(1024*J/a)))
    z=np.array(sorted(set(range(-6,5))|set(range(N-4,N+82))|
                      {N//4,N//2,3*N//4}))
    n=len(z)
    w=(1+min(.25,a/1024))**(-np.maximum(0,z-N).astype(float))
    j=J*np.maximum(0,np.minimum(1,1-z/N))
    m=w**2+1j*j
    assert all((w==1)|(j==0))
    T=np.diag(np.full(n,.5))
    for i in range(1,n):
        if z[i]-z[i-1]==1:
            T[i,i-1]=T[i-1,i]=rng.uniform(-.24,.24)
    C=rng.normal(size=(n,n))
    H=C.T@C/n
    K=herm(rng.normal(size=(n,n)))+1j*H
    K*=h/(2*np.linalg.norm(K))
    # Outer block has norm at most h and all other terms are scaled
    # so the weighted remainder is at most a/16 by its Frobenius norm.
    mask=np.where(z<=0,1.,w*min(1.,a/(16*h*(1+J))))
    K*=np.outer(mask,mask)
    A=(a-1j*gamma)*np.eye(n)+T-K
    M=m[:,None]*A
    Y=herm(M)/np.outer(w,w)
    assert np.linalg.eigvalsh(Y)[0]>=a/4
    # Test the homogeneous dual using arbitrary source f, radiation map R,
    # free amplitudes b. Build the quadratic form as one block matrix.
    f=rng.normal(size=n)+1j*rng.normal(size=n)
    b=np.array([1.,0.])
    R=rng.normal(size=(2,n))*w/np.sqrt(n)
    c=2*np.linalg.norm(R/w)**2
    U=np.column_stack((R,b))
    Q=np.zeros((n+1,n+1),dtype=complex)
    Q[:n,:n]=herm(M)
    Q[:n,-1]=-(m*f)/2
    Q[-1,:n]=Q[:n,-1].conj()
    dual=8*c/a*Q-U.conj().T@U
    dual[-1,-1]+=2+16*c*np.linalg.norm(m*f/w)**2/a**2
    scaling=np.r_[w,np.sqrt(dual[-1,-1].real)]
    assert np.linalg.eigvalsh(dual/np.outer(scaling,scaling))[0]>0
    # Actual solution of A P=f satisfies each cluster identity.
    P=np.linalg.solve(A,f)
    assert np.linalg.norm((A@P-f)*P.conj())<1e-8
    assert np.linalg.norm(w*P)<=4*np.linalg.norm(m*f/w)/a
    if gamma:
        # A separate geometric multiplier for just the skew test, using
        # a conservative upper bound for blocks of this finite model.
        eig,G=np.linalg.eigh(H)
        P=G@np.diag(np.clip(eig,0,1))@G.T
        # Diagonal absorptive perturbation with PSD imaginary part
        H0=np.diag(np.diag(P))
        A0=(a-1j*gamma)*np.eye(n)+T-1j*H0
        t=1+min(.25,gamma/(8*64))
        weights=t**(-np.arange(n))
        A1=weights[:,None]*A0/weights
        assert np.linalg.eigvalsh(herm(1j*A1))[0]>=gamma/2
    return 1

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    print('angular and dynamic-kernel comparisons',spherical())
    rng=np.random.default_rng(3917)
    p=[(.1,1.e-4,200.),(1/3,.2,9.),(1.,0.,.5),(512.,1.,1.),(1.,1.,.1)]
    print('weighted coercivity and dual block tests',sum(model(*row,rng) for row in p for _ in range(8)))
