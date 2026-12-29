"""Numerical examples in geometric coordinates. No numerical bound enters the proof."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre
import math
def params(P):
    D=max(0,P*(5-3*P)/(P+1))
    H=(1-D)*(P-1)/4
    x=(1-math.sqrt(P*D))/2
    L=8/(math.sqrt(P)*(P-D))
    return x,H,L

def K(z,h):
    return z/(z*z+h)**1.5+(1-z)/((1-z)**2+h)**1.5

def free(z,L):
    if K(z,0)<=L: return 0.
    return brentq(lambda h:K(z,h)-L,0,2*L**(-2/3),xtol=1e-24)

def field(z,h):
    return 2-z/np.sqrt(z*z+h)-(1-z)/np.sqrt((1-z)**2+h)

def evaluate(P):
    x,H,L=params(P)
    def integral(f):
        def integrand(t):
            z=x*t**3
            return 3*x*t*t*f(z,free(z,L))
        return 2*(quad(integrand,0,1,epsabs=1e-13,epsrel=1e-12)[0]+
                  quad(lambda z:f(z,H),x,.5,epsabs=1e-13,epsrel=1e-12)[0])
    V=integral(lambda z,h:h)
    g=integral(field)
    if not abs(K(x,H)-L)<1e-9: raise ArithmeticError('join')
    if not abs(quad(lambda z:K(z,H)-L,x,.5)[0])<1e-8: raise ArithmeticError('mean')
    return V,g

def slope_test():
    # Maximize on either side of a prescribed chord pointwise.
    # Gauss integration uses different coordinates in the end and middle intervals.
    min_drop=float('inf')
    for P in [1.002,1.04,1.2,1.45,1.61,1.66]:
        x,H,L=params(P)
        y=brentq(lambda z:K(z,H)-L,x+1e-6*(.5-x),.5,xtol=1e-15)
        grids=[]
        for i,j in [(0,x),(x,y),(y,.5)]:
            r,w=roots_legendre(600)
            v=(1+r)/2
            z=i+(j-i)*v**3
            h=np.array([free(u,L) for u in z])
            grids.append((z,1.5*(j-i)*w*v*v,h))
        def J(a,t):
            value=0.
            for side in [-1,1]:
                for z,w,h in grids:
                    line=(a+side*t*(.5-z))**2
                    r=np.where(z<y,np.minimum(line,h),np.maximum(line,h))
                    value+=w.dot(field(z,r)-.5*L*r)
            return value
        best=J(np.sqrt(H),0)
        for a in np.sqrt(H)*np.array([.1,.5,.9,1,1.2,2,4]):
            last=J(a,0)
            if last>best+1e-11: raise ArithmeticError('height')
            for t in 2*a*np.array([.05,.1,.3,.6,.8,.9,.98,1]):
                val=J(a,t)
                if val>last+1e-11: raise ArithmeticError('slope')
                min_drop=min(min_drop,last-val)
                last=val
    print('smallest successive decrease across 336 tilt comparisons',min_drop)

if __name__=='__main__':
    print('P, left join, maximum radius, lambda, V/pi, g/(pi G rho)')
    for P in [1.02,1.2,1.5,5/3,2,4,5,10]:
        x,H,L=params(P)
        V,g=evaluate(P)
        print(' '.join('%.12g'%u for u in (P,x,math.sqrt(H),L,V,g)))
    slope_test()
