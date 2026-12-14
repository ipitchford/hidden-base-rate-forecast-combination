"""Independent checks for the affinity and group formulas in Appendix H (Lemma 14 and Theorem 13).
The binary examples are numerical diagnostics. They do not prove the bound.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as F
import mpmath as mp
import sympy as s
if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
x,c=s.symbols('x c',real=True)
g=x*s.atanh(x)
f=s.sqrt(1-x*x)*s.exp(c*s.atanh(x))
assert s.simplify(s.diff(f,x,2)*(1-x*x)**2+(1-c*c)*f)==0
assert s.simplify(s.diff(g,x,2)*(1-x*x)**2-2)==0
last=F(1)
for k in range(1,513):
    coefficient=F(((k+1)**2)//4,k*(k+1))
    assert max(F(j*(k+1-j),k*(k+1)) for j in range(1,k+1))==coefficient
    assert last>=coefficient and coefficient>F(1,4)
    last=coefficient
mp.mp.dps=55
def logistic(z): return 1/(1+mp.exp(-z))
cases=equal=0
for i in range(-6,7):
    for j in range(-6,7):
        a,b=mp.mpf(2)**i,mp.mpf(2)**j
        # Two log likelihood ratios are 2a and -2b.
        p0=-mp.expm1(-2*b)/(mp.exp(2*a)-mp.exp(-2*b))
        p1=p0*mp.exp(2*a)
        assert mp.almosteq(p1+mp.exp(-2*b)*(1-p0),1)
        J=(p1-p0)*2*(a+b)
        # Tilt with zero mean score, using the original probabilities.
        tilt=mp.log(b*(1-p0)/(a*p0))/(2*(a+b))
        assert 0<tilt<1
        value=-mp.log(p0*mp.exp(2*a*tilt)+(1-p0)*mp.exp(-2*b*tilt))
        low,high=mp.mpf(0),a+b+1
        for _ in range(182):
            z=(low+high)/2
            if 4*z*mp.tanh(z)<J: low=z
            else: high=z
        diff=mp.log(mp.cosh((low+high)/2))-value
        assert (abs(diff)<mp.mpf('1e-45') if i==j else diff>0)
        equal+=int(i==j)
        cases+=1
print("Curvatures verified. Checked multiplicities 1 to 512.")
print("Binary affinity examples",cases,"symmetric equalities",equal)

