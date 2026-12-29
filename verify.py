"""Exact curvature certificate. Run with Python and SymPy. See proof, Section 4."""
import json
from pathlib import Path
import sympy as s

t,u,V,W=s.symbols('t u V W',positive=True)
z=u/(1+u)
b=1/(1+u)
Y2=(1-u)/((1+u)*(1-t*t))
H=Y2-b*b
A=(H-2*z*z)/t**5-(H-2*b*b)
B=-s.Rational(3,2)*(z/t**5+b)
C=3*z*(2*z*z-3*H)/t**7+3*b*(2*b*b-3*H)
D=s.Rational(3,2)*((4*z*z-H)/t**7-(4*b*b-H))
E=s.Rational(15,4)*(z/t**7+b)
F=C*B**2-2*D*A*B+E*A**2
q=t*t*(t+2)/(1+2*t)

def check(test,reason):
    if not test: raise ValueError(reason)

def expand(num,n,m):
    """Multiply by (1+V)^n (1+2t)^n, then by (1+W)^m."""
    g=sum(c*t**i*(V*t*t*(t+2))**j*((1+V)*(1+2*t))**(n-j)
          for (i,j),c in s.Poly(num,t,u).terms())
    f=s.Poly(g,t,V)
    check(f.degree(t)<=m,'degree')
    return s.Poly(sum(c*W**i*(1+W)**(m-i)*V**j
                    for (i,j),c in f.terms()),W,V)

def certificate():
    check(s.factor((z/t**3+b-2/(t*(1+t))) -
        (t-1)*(t**3+2*t**2-2*t*u-u)/(t**3*(1+t)*(1+u)))==0,'mean')
    out={}
    for tag,expr,n,m in [('A',A,2,10),('minusF',-F,4,24)]:
        num,den=s.fraction(s.factor(expr))
        if den.subs({t:s.Rational(1,2),u:0})<0: num,den=-num,-den
        if tag=='A':
            expected=t**5*(t+1)*(u+1)**2
        else:
            expected=4*t**15*(1-t)*(1+t)**2*(1+u)**4
        check(s.factor(den-expected)==0,'denominator')
        pol=expand(num,n,m)
        check(pol.degree(V)==n and all(x>0 for x in pol.coeffs()),'coefficient')
        rows=[[int(pol.nth(i,j)) for i in range(m+1)] for j in range(n+1)]
        check(any(rows[-1]),'endpoint')
        for j,row in enumerate(rows):
            nz=[c for c in row if c]
            print(tag, j, len(nz), min(nz), sum(nz))
        out[tag]=rows
    return out

def validate(got,reference):
    check(json.dumps(got,sort_keys=True)==json.dumps(reference,sort_keys=True),'certificate mismatch')

if __name__=='__main__':
    import copy,sys
    path=Path(__file__).with_name('curvature.json')
    c=certificate()
    if sys.argv[1:]==['--export']:
        path.write_text(json.dumps(c,indent=2)+'\n')
    stored=json.loads(path.read_text())
    validate(stored,c)
    for key in c:
        for j in [0,-1]:
            bad=copy.deepcopy(stored)
            bad[key][j][4]+=1
            try: validate(bad,c)
            except ValueError: continue
            raise AssertionError('accepted modified certificate')
    print('accepted exact tables and rejected four mutations')
