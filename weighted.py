"""Exact derivative identity and a high precision evaluation along the affine trials."""
import sympy as sp
from mpmath import mp
mp.dps=85

def check(b):
    if not b: raise ValueError('check failed')

x,h,p=sp.symbols('x h p',positive=True)
S=x*x+h
f=x/S**sp.Rational(3,2)
for sig in (1,-1):
    D=lambda a:sig*sp.diff(a,x)+p*sp.diff(a,h)
    raw=sp.simplify(D(D(f))*S**sp.Rational(5,2)/x)
    orig=(6*x*x-9*h+3*sig*(4*x*x-h)*p/x+sp.Rational(15,4)*p*p)/S
    check(sp.simplify(raw-orig)==0)
    # The weighted average of this extra term vanishes by the first derivative.
    adjust=3*p/h*(sig*(h-2*x*x)/x-3*p/2)
    q=sp.cancel(orig+adjust)
    ext=sp.solve(sp.diff(q,p),p)[0]
    v=x*x/h
    check(sp.factor(q.subs(p,ext)-3*(2*v-3)*(2*v+1)/(1+6*v))==0)
print('weighted curvature identities passed for both end coordinates')

def endpoints(w):
    if w>mp.mpf(2)/3: return mp.sqrt(3),mp.mpf(0)
    if w<mp.mpf(1)/3: return mp.mpf(0),mp.sqrt(3)
    A=2*mp.sqrt(1-3*w+3*w*w)
    return 2*(3*w-1)/A,2*(2-3*w)/A

def value(a,b,s):
    k=b-a
    C=1+(s*k)**2
    term=1-(mp.sqrt(1+(s*b)**2)-s*a)/C
    if a==0: return term
    return term+s*s*a*k/C**mp.mpf('1.5')*(mp.asinh((C+s*s*a*k)/(s*a))-mp.asinh(s*k))

def integral(a,b,s):
    return mp.quad(lambda z: 1-z/mp.sqrt(z*z+(s*(a+(b-a)*z))**2),[0,s,mp.sqrt(s),1])

print('weight, A, B, quotient of consecutive residuals')
for j in [1,3,4,5,6,7,8,9,11]:
    w=mp.mpf(j)/12
    a,b=endpoints(w)
    A=w*a+(1-w)*b
    B=(b-a)*(w*a-(1-w)*b)
    check(abs(a*a+b*b+a*b-3)<mp.mpf('1e-76'))
    for c,d in [(a,b),(b,a)]:
        s=mp.mpf('0.003')
        check(abs(value(c,d,s)-integral(c,d,s))<mp.mpf('1e-72'))
    def residual(s):
        return (w*value(a,b,s)+(1-w)*value(b,a,s)-s*A)/(s*s)
    s=mp.mpf('1e-24')
    slope=(residual(s/10)-residual(s))/mp.log(10)
    check(abs(slope-B)<mp.mpf('1e-20'))
    print(*(mp.nstr(v,15) for v in (w,A,B,slope)))
