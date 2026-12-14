"""Symbolic checks for rounding and the critical compression cost. No asymptotic claims from simulation."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import sympy as s
from fractions import Fraction as F
def truncate(f,z,d):
    return s.expand(s.series(f,z,0,d+1).removeO())
x,b,z=s.symbols('x b z',real=True)
r=(3-s.sqrt(5))/4
K=(5*s.sqrt(5)-11)/8
assert s.simplify(r/(1-r)*(s.Rational(1,2)-r)**2-K)==0
t=r/(1-r)
P=x*(x+3)/(x*x+6*x+1)
Q=x/(x+t)
R=r*(1+t/x)*(Q-P)**2
assert s.simplify(R.diff(x).subs(x,1))==0
assert P.diff(x).subs(x,1)==s.Rational(1,8)
assert F(986,3969)*(F(3969,4930)-F(1,2))**2==F(1131008,48917925)
print("Rounding example lower bound",float(F(1131008,48917925)))
# Independently expand around equal laws. Scale both x and b by z for total degree.
mid=(1+z*x/2)**(s.Rational(1,2)+z*b)*(1-z*x/2)**(s.Rational(1,2)-z*b)
gap=z*x*s.log((1+z*x/2)/(1-z*x/2))/8-1-b*x*z*z+mid
quartic=x**4/576+(b*x-x*x/24)**2/2
assert s.simplify(truncate(gap,z,4)-z**4*quartic)==0
y=s.symbols('y',positive=True)
a=y*y/2-y*s.coth(y)+1-s.log(s.sinh(y)/y)
assert s.simplify(s.diff(a,y)-(y*s.coth(y)-1)**2/y)==0
assert truncate(a,y,4)==y**4/36
j=2*x*s.tanh(x/2)
assert truncate(s.log(s.cosh(x/2))-j/8-j*j/192,x,4)==0
assert F(1,128)-F(1,384)==F(1,192)
assert F(8**2,192)==F(1,3)
print("Compression threshold quartic, pointwise gap, independent binary expansion and 1/3 coefficient verified.")

