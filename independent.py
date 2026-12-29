"""A separate exact check by differentiation in confocal coordinates."""
import sympy as s
p,d=s.symbols('p d',positive=True)
P,D,r,t=s.symbols('P D r t',positive=True)
z=(1-p*d)/2
X=(p-d)/2
Y=(p+d)/2
h=(1-d*d)*(p*p-1)/4
K=s.factor(z/X**3+(1-z)/Y**3)
M=2/(p*X*Y)
def check(b):
    if not b: raise ArithmeticError()
def dz(f,g):
    def jac(a,b): return s.diff(a,p)*s.diff(b,d)-s.diff(a,d)*s.diff(b,p)
    return s.factor(jac(f,g)/jac(z,g))
kz=dz(K,h)
dh=dz(h,K)
ddh=dz(dh,K)
check(s.factor(K-M+8*d*d*((p*p+1)*d*d+3*p**4-5*p*p)/(p*(p*p-d*d)**3))==0)
# Recover the sign changes for a fixed positive radius.
m,v=s.symbols('m v')
num=s.factor(s.fraction(kz/d)[0].subs({p:s.sqrt(P),d:s.sqrt(1-m/(P-1))}))
pol=s.Poly(s.fraction(s.factor(num.subs(P,v+1+m)))[0]/16,v)
print('fixed-height derivative numerator, descending powers')
print([s.factor(x) for x in pol.all_coeffs()])
def signcert(f):
    num,den=s.fraction(s.factor(f))
    a=s.Poly(num.subs({p:s.sqrt(P),d:s.sqrt(D)}),P,D)
    for U,V in [(3+5*r,3+3*r),(5+3*r,3)]:
        lo=U*(5*V-3*U) if V!=3 else 0
        Dn=lo*U+t*V*V*(U+V)
        Dd=V*(U+V)*U*(1+t)
        def powers(term,k):
            x=[s.Poly(1,r,t)]
            for _ in range(k): x.append(x[-1]*s.Poly(term,r,t))
            return x
        up,vp=(powers(x,a.degree(P)) for x in [U,V])
        dp,ep=(powers(x,a.degree(D)) for x in [Dn,Dd])
        poly=sum(c*up[i]*vp[a.degree(P)-i]*dp[j]*ep[a.degree(D)-j]
                 for (i,j),c in a.terms())
        check(min(poly.coeffs())>0)
        if V==3: check(poly.nth(0,1)>0)
        print('positive numerator terms',len(poly.terms()))
    print('denominator',s.factor(den))
    return s.factor(den)
a=signcert(kz/d)
b=signcert(ddh)
# dz(K,h)/dz(h,K)=-K_h>0, so the sign of this cubic factor
# can also be checked directly using the unscaled derivative.
kh=s.factor(-s.Rational(3,2)*(z/X**5+(1-z)/Y**5))
check(s.factor(a-(p*p-d*d)**5)==0)
check(s.factor(b-9*p**2*(kh*(p*p-d*d)**5/(48*p))**3)==0)
print('both denominators have expected signs')
