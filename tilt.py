"""Independent checks of the tilted chord comparison, using direct derivatives."""
from math import sqrt
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

z,a,s,r,L=sp.symbols("z a s r L",positive=True)
f=2-z/sp.sqrt(z*z+r*r)-(1-z)/sp.sqrt((1-z)**2+r*r)-L*r*r/2
Q=sp.diff(f,r)
T=(1-z)/((1-z)**2+r*r)**sp.Rational(3,2)
line=a+s*(sp.Rational(1,2)-z)
check=(r+s*z)*sp.diff(Q,r)+sp.diff(z*Q,z)-s*z*sp.diff(Q,r)
assert sp.simplify(check- (r*(sp.diff(T,z)-2*L)))==0
print("Independent radial differentiation and slope identity passed")
Q0=sp.lambdify([z,r,L],Q,'numpy')
Q1=sp.lambdify([z,r,L],sp.diff(Q,r),'numpy')
phi=sp.lambdify([z,r,L],f,'numpy')
def roots(fun,l,b):
    r=np.linspace(l,b,2501)
    f=fun(r)
    return [brentq(fun,r[i],r[i+1]) for i in np.flatnonzero(f[:-1]*f[1:]<0)]
def numbers(P):
    D=P*(5-3*P)/(1+P)
    x=(1-sqrt(P*D))/2
    c=sqrt((P-1)*(1-D)/4)
    w=8/(sqrt(P)*(P-D))
    y=roots(lambda z:Q0(z,c,w),x,.5)[-1]
    err=abs(quad(lambda z:Q0(z,c,w),x,.5,points=[y],epsabs=1e-12)[0])
    assert err<2e-12
    strict=0
    flat=0
    worst=0
    for scale in (.1,.4,.8,1,1.3,2):
        h=c*scale
        def integral(s,order):
            sol=0.
            t=lambda z:h+s*(.5-z)
            q=lambda z:Q0(z,t(z),w)
            for l,b,i in [(0,y,1),(y,.5,-1)]:
                breaks=[l]+roots(q,l,b)+[b]
                for l1,b1 in zip(breaks,breaks[1:]):
                    if i*q((l1+b1)/2)<=0:continue
                    if order==1:
                        integrand=lambda z:(.5-z)*q(z)
                    else:
                        integrand=lambda z:(.5-z)**2*Q1(z,t(z),w)
                    sol+=quad(integrand,l1,b1,epsabs=1e-11)[0]
            return sol
        for eta in [-1.98,-1.5,-.5,0,.5,1.5,1.98]:
            sl=h*eta
            c2=integral(sl,2)
            assert c2<=1e-10
            hd=h*8e-7
            fd=(integral(sl+hd,1)-integral(sl-hd,1))/(2*hd)
            rel=abs(c2-fd)/(1+abs(c2))
            worst=max(worst,rel)
            if c2<0:strict+=1
            else:flat+=1
    print(P, "y",y,"integral",err,"strict",strict,"flat",flat,"largest FD error",worst)
for P in (1.05,1.2,1.4,1.5,1.6,1.65):
    numbers(P)
