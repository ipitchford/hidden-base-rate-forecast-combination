"""Check all finite polynomial identities in the odds pooling proof. Requires SymPy."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
if not __debug__: raise RuntimeError("Run without -O to keep the exact checks enabled")
from sympy import Poly, Rational, expand, symbols, sqrt, cancel

t, m, x, y = symbols('t m x y')
r = sqrt(5)
C = (5*r-11)/8
D = m**2 + 6*m + 1
L = (3-t)*m + 1-3*t

def sign(z):
    # sign by rational comparisons and squaring, with no numerical evaluation
    z=expand(z)
    a, b = z.coeff(r,0), z.coeff(r,1)
    assert (z == a+b*r or expand(z-a-b*r)==0) and a.is_Rational and b.is_Rational
    if b<0: return '-' if a<=0 or a*a < 5*b*b else '+'
    if b>0: return '+' if a>=0 or a*a < 5*b*b else '-'
    return '+' if a>0 else ('-' if a<0 else '0')

assert sign(C-Rational(1,48))=='+'
# Clearing denominators in the affine majorant (multiplier t(m+t)^2 D^2 > 0 for m,t > 0):
w=symbols('w')
q=m/(m+t); pp=t/(1+t); Fm=m*(m+3)/D
lhs=t*(m+t)**2*D**2*(C*((1-w)*q/pp+w*(1-q)/(1-pp))-(Fm-q)**2)
assert cancel(lhs-(C*(1+t)*(t+m)*D**2*((1-w)*m+w*t**2)-t*m**2*L**2))==0
print('clearing identity for the affine majorant verified')
Q=(1+t)*(t+m)*D**2*((Rational(3,2)-t)*m+(t-Rational(1,2))*t**2)-48*t*m**2*L**2
for u,v in [(y,2+2*y),(1+4*y,2+2*y),(2+y,1)]:
    R=Poly(cancel((2+2*x)**5*v**6*Q.subs({t:(1+2*x)/(2+2*x),m:u/v})),x,y,domain='ZZ')
    cs=R.coeffs()
    print('range 1/2<=t<=1 (paper case one): substitution',u,v,'nonzero count',len(cs),'min',min(cs),'sum',sum(cs))
    assert min(cs)>0
P=C*(1+t)*(t+m)*D**2-t*m*L**2
a,b,c,d=Poly(P,t).all_coeffs()
# leading coefficient negative and constant term positive for m>0
assert expand(a+m*(m+3)**2)==0
assert expand(d-C*m*D**2)==0
# P(1/2)>0 for m>0 follows from the first range at t=1/2, where w=0, since C>1/48:
assert expand(P.subs(t,Rational(1,2))-(Q.subs(t,Rational(1,2))/(48*m)+(C-Rational(1,48))*Rational(3,2)*(Rational(1,2)+m)*D**2))==0
print('cubic in t: a=-m(m+3)^2<0, d=C m D^2>0, P(1/2)>0 verified')
disc=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
E,rem=divmod(Poly(disc,m,extension=r),Poly((m-1)**2*D**3,m,extension=r))
assert rem.is_zero
for poly,word,checks in [(Poly(c,m),'++---+','+-+'),(E,'++-------++','---')]:
    s=''.join(sign(u) for u in poly.all_coeffs())
    z=''.join(sign(poly.eval(h)) for h in (Rational(1,50),1,20))
    print('range 0<t<1/2 (paper case two): signs',s,'values at 1/50,1,20',z)
    assert s==word and z==checks
assert expand(P.subs(m,1) - 16*(t-r+2)**2*((1+r)/2-t))==0
print('PASS product.py')
