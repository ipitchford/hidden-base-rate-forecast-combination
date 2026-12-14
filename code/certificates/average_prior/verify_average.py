"""Exact proof of the average-prior risk bounds. Python >=3.9, SymPy, NumPy.
No input data or optimisation needed. Run: python verify_average.py
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from functools import lru_cache
from math import comb, lcm
import numpy as np
import sympy as s

Q = s.Rational
var = x, y, p = s.symbols('x y p')
L, U = Q(2254, 100000), Q(2255, 100000)
K, r = (5*s.sqrt(5)-11)/8, (3-s.sqrt(5))/4
half = Q(1, 2)
u, v, m = x*y, (1-x)*(1-y), (x+y)/2
d, e = (1-p)*u+p*v, (1-m)*u+m*v
D, N = (1-p)*d*e**2, u**2*v**2*(m-p)**2   # risk N/(pD)


def G(a):
    # At a=K, the last three terms of W equal (p-r)^2.
    W = (x-half)**2+(y-half)**2+p**2+(3*half-2*p)*(1-2*a)/5-Q(1,4)
    return a-Q(2,25)*(x-half)*(y-half)-W/1000


def H(z):
    z, t = 2*z-1, 1-2*p
    return (15*t+46*t**3+(6+11*t**2)*z-(2*t+29*t**3)*z**2+(2*t**2-5)*z**3)/100


def F3(a):
    return D*G(a)-p*N/u


def require(statement):
    if not statement:
        raise ValueError('Certificate failed')


@lru_cache(None)
def transforms(n):
    # Each transform is scaled by a common positive integer.
    t = lcm(*(comb(n, i) for i in range(n+1)))
    B = [[comb(j,i)*t//comb(n,i) for i in range(n+1)] for j in range(n+1)]
    A = [[comb(j,i)*2**(n-j) for i in range(n+1)] for j in range(n+1)]
    A = np.array(A, dtype=object)
    return np.array(B, dtype=object), A, A[::-1, ::-1]


def apply(T, array, axis):
    return np.moveaxis(np.tensordot(T, array, axes=(1, axis)), 0, axis)


def on_cube(f, box):
    """Substitute affine coordinates and clear the common denominator."""
    g = f.subs({z: a+(b-a)*z for z, (a,b) in zip(var,box)})
    factor, poly = s.Poly(g, *var, domain='QQ').clear_denoms(convert=True)
    require(factor > 0)
    return poly


def bern(poly, degrees=None):
    size = tuple(d+1 for d in (degrees or poly.degree_list()))
    a = np.zeros(size, dtype=object)  # arbitrary-precision Python integers
    for powers, coeff in poly.terms():
        require(coeff.is_Integer)
        a[powers] = int(coeff)
    for axis, n in enumerate(size):
        a = apply(transforms(n-1)[0], a, axis)
    return a


def cover(a, depth=0):
    if a.min() >= 0:
        return 1
    require(depth < 40)
    axis = depth % 3
    return sum(cover(apply(T,a,axis), depth+1)
               for T in transforms(a.shape[axis]-1)[1:])


def centre(box):
    # Check the exact stationary zero. Hessian is affine in a.
    point = {x: half, y: half, p: r}
    f = F3(K)
    for g in [f]+[f.diff(z) for z in var]:
        require(s.simplify(g.subs(point)) == 0)
    for endpoint in (L, U):
        h = on_cube(F3(endpoint), box)
        degree = h.degree_list()
        # All six entries use the same denominator and Bernstein degrees.
        a,b,c,d,e,f = [bern(h.diff(v,w), degree)
                       for i,v in enumerate(var) for w in var[i:]]
        for minor in (a, a*d-b*b, a*d*f+2*b*c*e-b*b*f-a*e*e-d*c*c):
            require(minor.min() > 0)
        print('Hessian', endpoint, 'positive definite matrices', a.size)


def main():
    require((8*L+11)**2 < 125 < (8*U+11)**2)
    require(s.simplify((1-2*K)/5-r) == 0 and s.simplify(r**2-3*r/2+Q(1,4)) == 0)
    unit, low, high = (0,1), (0,Q(1,5)), (Q(1,5),1)
    small, large = (0,Q(6,25)), (Q(6,25),half)
    middle, core = (Q(47,100),Q(53,100)), (Q(4,25), Q(11,50))
    # exact: core[0] < (3-sqrt5)/4 < core[1], by squaring
    require(3-4*core[0] > 0 and (3-4*core[0])**2 > 5 and 3-4*core[1] > 0 and (3-4*core[1])**2 < 5)
    F1 = D*(u*G(L)+p**2/8*((p-x)*y+(p-y)*x))-p*N
    F2 = D*(y*G(L)+p**2/8*(p-y))-p*N/x
    F4 = p*D*(Q(223,10000)+(x-p)*H(y)+(y-p)*H(x))-N
    # The two substitutions cover [0,1/5] x [1/5,1] and cancel x^3.
    cases = [
        ('low-low', F1, [low,low,small]),
        ('mixed A', F2.xreplace({x:x/5, y:1-4*x*y/5})/x**3, [unit,unit,small]),
        ('mixed B', F2.xreplace({x:x*y/5, y:1-4*x/5})/x**3, [unit,unit,small]),
        # F3 is symmetric, hence the first two strips cover y outside too.
        ('high 1', F3(L), [(high[0],middle[0]),high,small]),
        ('high 2', F3(L), [(middle[1],high[1]),high,small]),
        ('high 3', F3(L), [middle,middle,(0,core[0])]),
        ('high 4', F3(L), [middle,middle,(core[1],small[1])]),
        ('central prior', F4, [unit,unit,large])
    ]
    total = 0
    for name, f, box in cases:
        a = bern(on_cube(f,box))
        leaves = cover(a)
        total += leaves
        print(name, 'degrees', tuple(n-1 for n in a.shape), 'leaves', leaves)
    print('Total leaves', total)
    centre([middle,middle,core])
    print('PASS')


if __name__ == '__main__':
    main()
