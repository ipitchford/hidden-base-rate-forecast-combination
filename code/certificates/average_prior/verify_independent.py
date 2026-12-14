"""Independent exact check of the average-prior inequality.

Usage: python verify_independent.py
Requires SymPy and NumPy. All polynomial and array operations are exact.
Starts from the Bayesian forecast formula and the six stated majorants.
Verifies positivity after projective coordinate changes on each box.
Each child is recomputed from the original polynomial in the chart.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from functools import lru_cache
from math import lcm
import sympy as sp
import numpy as np

Q = sp.Rational
x, y, m = axes = sp.symbols("x y m")
half = Q(1, 2)
star = (3-sp.sqrt(5))/4
sharp = (5*sp.sqrt(5)-11)/8
loL, hiL = Q(2254248593,10**11), Q(2254248594,10**11)
q0, q1 = Q(63,128), Q(65,128)
r0, r1 = Q(188,1000), Q(194,1000)
bands = [0, 130, 180, 220, 250, 300, 500]
params = [(51,19,68), (54,105,82), (100,154,79),
          (156,246,74), (185,501,71), None]


def check(ok):
    if not ok:
        raise ValueError("Verification failed")


def as_poly(expr):
    return sp.Poly(expr, *axes, domain=sp.QQ)


def bayes(t):
    return (1-t)*x*y/((1-t)*x*y + t*(1-x)*(1-y))


# Original iid product-law integrand.
kernel = sp.cancel((x*y/m + (1-x)*(1-y)/(1-m))
                   * (bayes(m) - bayes((x+y)/2))**2)
denominator = m*(1-m)*(x*y*(1-m)+m*(1-x)*(1-y))*(x*(1-x)+y*(1-y))**2
num = as_poly(sp.cancel(kernel*denominator))
den = as_poly(denominator)


def difference(coeffs, level):
    if coeffs is None:
        def h(z):
            a = z-half
            b = m-half
            return ((448*a**3-105*a) + (797*a**4-1140*a**2+452)*b
                    + (2166*a**3-1160*a)*b**2)/1000
        majorant = Q(43,2000) - (y-m)*h(x) - (x-m)*h(y)
        return den*as_poly(majorant)-num
    a, b, c = map(lambda k: Q(k,1000), coeffs)
    def h(z):
        return z*(1-z)*(z-half)**2*(a*z+b*(z-half)**2)
    penalty = ((x-half)**2 + (y-half)**2 + (4*m*m-6*m+1)**2/25)/1000
    bound = x*y*(level - penalty - c*(x-half)*(y-half))
    bound -= (y-m)*h(x)+(x-m)*h(y)
    # Multiply (bound / m^2 - kernel) by denominator*m.
    return den.exquo(as_poly(m))*as_poly(bound)-num*as_poly(m)


@lru_cache(maxsize=None)
def projective(degree, left, right):
    """Coefficients of the homogeneous powers, indexed by monomial.

    z = (left + right*t)/(1+t). Repeated linear multiplication builds
    the common-denominator representation of each basis element z^j.
    """
    scale = lcm(int(left.q), int(right.q))
    L, R = int(left*scale), int(right*scale)
    table = []
    for j in range(degree+1):
        line = [scale**(degree-j)]
        for k in range(degree):
            a, b = (L,R) if k<j else (1,1)
            line = [a*i+b*h for i,h in zip(line+[0], [0]+line)]
        table.append(line)
    return np.array(table, dtype=object)


def tensor(polys):
    # Single common positive multiplier also for entire Hessian.
    shape = tuple(max(int(p.degree(a)) for p in polys)+1 for a in axes)
    arrays = np.zeros((len(polys),)+shape, dtype=object)
    factor = lcm(*(int(v.q) for p in polys for v in p.coeffs()))
    for j,p in enumerate(polys):
        for term, value in p.terms():
            arrays[(j,)+term] = int(value*factor)
    return arrays


def expand_on_box(A, box):
    # NumPy "object" with only Python ints has unbounded exact arithmetic.
    for left, right in box:
        transform = projective(A.shape[1]-1,left,right)
        A = np.tensordot(A,transform,axes=([1],[0]))
    return A


def prove(A, box, depth=0):
    if expand_on_box(A, box).min() >= 0:
        return 1
    if depth >= 27:
        raise ValueError("A box remained unresolved",box)
    k = (depth+2)%3
    a,b = box[k]
    mid = (a+b)/2
    return sum(prove(A, box[:k]+[(s,t)]+box[k+1:], depth+1)
               for s,t in ((a,mid),(mid,b)))


def local_check(coeffs):
    check(loL < sharp and sharp < hiL)
    check(r0 < star and star < r1)
    P0, P1 = difference(coeffs,loL), difference(coeffs,hiL)
    exact = P0.as_expr() + ((sharp-loL)/(hiL-loL))*(P1-P0).as_expr()
    at = {x:half, y:half, m:star}
    for expr in [exact]+[sp.diff(exact,t) for t in axes]:
        check(sp.simplify(expr.subs(at))==0)
    count = 0
    for p in [P0,P1]:
        hh = sp.hessian(p.as_expr(),axes)
        # A symmetric positive definite coefficient matrix at each
        # projective power gives positive definite H throughout the box.
        hs = [as_poly(e) for e in hh]
        box = [(q0,q1), (q0,q1), (r0,r1)]
        C = expand_on_box(tensor(hs),box)
        for col in C.reshape(9,-1).T:
            a,b,c,d,e,f,g,h,i = col
            check((b,c,f)==(d,g,h))
            # Positive pivots after eliminating coordinate 3 first.
            u,v,w = a*i-c*c, b*i-c*f, e*i-f*f
            check(i>0 and u>0 and w>0 and u*w>v*v)
            count += 1
    return count


def run():
    total = 0
    matrices = 0
    z,o,c,d = Q(0), Q(1), Q(1,8), Q(7,8)
    for low,high,coeffs in zip(bands,bands[1:],params):
        I = Q(low,1000), Q(high,1000)
        p = difference(coeffs,loL)
        check(as_poly(p.as_expr().xreplace({x:y,y:x}))==p)
        A = tensor([p])
        if coeffs is None:
            count = prove(A,[(z,o),(z,o),I])
        else:
            # Work with x<=y. Project the rectangle x<=1/8,y>=7/8
            # in two charts according as x>=1-y or x<=1-y.
            left = as_poly(p.as_expr().subs(y,1-x*y))
            right = as_poly(p.as_expr().subs(x,(1-y)*x))
            count = prove(tensor([left]),[(z,c),(z,o),I])
            count += prove(tensor([right]),[(z,o),(d,o),I])
            for bounds in ((z,half),(half,d)):
                count += prove(A,[(z,c),bounds,I])
            count += prove(A,[(d,o),(d,o),I])
            if low == 180:
                matrices += local_check(coeffs)
                # Cover the complement of the positive-Hessian box,
                # splitting first by m, then y, then x.
                for bounds in ((I[0],r0),(r1,I[1])):
                    count += prove(A,[(c,d),(c,o),bounds])
                for bounds in ((c,q0),(q1,o)):
                    count += prove(A,[(c,d),bounds,(r0,r1)])
                for bounds in ((c,q0),(q1,d)):
                    count += prove(A,[bounds,(q0,q1),(r0,r1)])
            else:
                count += prove(A,[(c,d),(c,o),I])
        total += count
        print(low,high,"per thousand:",count,"closed boxes",flush=True)
    print("PASS.",total,"boxes and",matrices,"positive definite matrices.")


if __name__ == "__main__":
    run()
