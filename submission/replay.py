"""Independent examples and boundary checks using real-variable quadrature."""
import numpy as np
from scipy.special import expit,roots_legendre
pi=np.pi
s,t=roots_legendre(160)
r=(1+s)/2
weight=t/2
def step(z):
    y=np.clip(z,1e-10,1-1e-10)
    f=expit(1/(1-y)-1/y)
    return f, f*(1-f)*(y**(-2)+(1-y)**(-2))
def q(y,h):
    j=np.floor(y/(2*pi))
    local=y-j*2*pi
    return -2*pi*(j+step(local/h)[0])
def qy(y,h):
    return -2*pi*step(np.mod(y,2*pi)/h)[1]/h

# Break the interval wherever q(y) or q(y-pi) has a transition.
rows=[]
for h in [1/4,1/16,1/64,1/256]:
    breaks=[0,h,pi,pi+h,2*pi]
    y=np.concatenate([a+(b-a)*r for a,b in zip(breaks,breaks[1:])])
    dy=np.concatenate([(b-a)*weight/(2*pi) for a,b in zip(breaks,breaks[1:])])
    shift=pi+q(y,h)-q(y-pi,h)
    slope=qy(y,h)-qy(y-pi,h)
    assert abs(dy@shift)<1e-12 and abs(dy@(1+qy(y,h)))<1e-11
    # Omitting the compensating constant would lose zero mean.
    assert abs(dy@qy(y,h))>.99
    x=np.arange(36)[:,None]*pi/18
    initial=np.cos(x+q(y,h))
    transported=np.cos(x-shift+q(y,h))
    shifted=np.cos(x-pi+q(y-pi,h))
    assert np.max(abs(transported-shifted))<1e-13
    eps2=dy@np.mean((initial-np.cos(x))**2,axis=0)
    final2=dy@np.mean((transported-np.cos(x))**2,axis=0)
    assert abs(eps2+final2-2)<1e-12
    assert abs(q(h,h)-q(0,h)+2*pi)<1e-13
    rows.append([eps2/h,np.sqrt(h*(dy@slope**2)),h*max(abs(slope))])
assert np.max(np.ptp(np.array(rows),axis=0))<1e-9
print("Four widths, constant scaled squared distance and L2/Linf map costs:",
      " ".join("%.6f"%v for v in rows[0]))
print("Zero mean, scalar transport, phase separation and missing-constant test passed.")

# A different method of checking the potential gap. Sample worst edges as
# well as interior longitudinal shifts for both orientations and large speeds.
tests=0
Y=np.linspace(0,2*pi,121)
for b in [0,.1,.5,.9,.999,1-2**-20]:
    gamma=1-b
    for cy in [-1e10,-1,-1e-4,0,1e-4,1,1e10]:
        tau=1 if cy>=0 else -1
        h=gamma/8
        T=np.linspace(0,h,13)[:,None]
        high=tau*T
        low=-tau*np.arccos(-b*np.cos(Y))+T
        def F0(x):
            return (np.cos(x)+b*np.cos(Y))**2/2+cy*np.sin(x)
        assert F0(high).min()-F0(low).max() >= 3/8*gamma**2*(1+abs(cy))
        tests+=1
print(tests,"reference potential gaps passed, including near-equal amplitudes and both speed signs.")

# Composition of area-preserving shears creates genuinely folded images
# of graphs. Check the signed action and crossing against y-shifted graphs.
y=np.arange(16384)*2*pi/16384
for l in [-.1,.0,.1]:
    def graph(y):
        return np.arccos(l-.75*np.cos(y))
    x=graph(y)
    xp=.75*(-np.sin(y))/np.sin(x)
    X=x+2*np.sin(2*y)
    Xp=xp+4*np.cos(2*y)
    Y=y+2*np.sin(X)
    Yp=1+2*np.cos(X)*Xp
    assert min(Yp)<0 and abs(np.mean(X*Yp-x))<1e-12
    for angle in [0,.4,pi,5]:
        test=X-graph(Y-angle)
        assert min(test)<0<max(test)
    assert abs(np.mean((X+.125)*Yp-x)-.125)<1e-12
print("Twelve folded graph intersections passed. Adding a nonzero horizontal mean changes the action.")
