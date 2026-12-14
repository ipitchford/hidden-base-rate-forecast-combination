"""Exact certificate for the average prior rule. Python 3.9+, standard library.

Run: python3 verify_iid.py
Inputs are the five rational triples and the central polynomial below. No
files, optimisation software, floating-point arithmetic or randomness are used.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, lcm, prod

ROWS = [(0, 130, (51, 19, 68)), (130, 180, (54, 105, 82)),
        (180, 220, (100, 154, 79)), (220, 250, (156, 246, 74)),
        (250, 300, (185, 501, 71)), (300, 500, None)]
HALF = Q(1, 2)
LOW = Q(2254248593, 10**11)
HIGH = LOW + Q(1, 10**11)
D, E = HALF - Q(1, 128), HALF + Q(1, 128)
U, W = Q(188, 1000), Q(194, 1000)


def require(test, message):
    if not test:
        raise ArithmeticError(message)


class P(dict):
    """Sparse rational polynomials in x, y, m. Keys are exponent triples."""

    def __add__(self, other):
        out = P(self)
        for key, val in poly(other).items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = P()
        other = poly(other)
        for (i, j, k), u in self.items():
            for (a, b, c), v in other.items():
                key = i+a, j+b, k+c
                out[key] = out.get(key, 0) + u*v
        return P({k: v for k, v in out.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        return prod([self]*n, start=poly(1))

    def __truediv__(self, k):
        return self * Q(1, k)

    def diff(self, axis):
        out = P()
        for key, val in self.items():
            if key[axis]:
                t = list(key)
                t[axis] -= 1
                out[tuple(t)] = val * key[axis]
        return out

    def corner(self, first):
        # Transform (x,y) to (x,1-xy) or (x(1-y),y).
        out = P()
        for (i, j, k), val in self.items():
            n = j if first else i
            for a in range(n+1):
                key = (i+a, a, k) if first else (i, j+a, k)
                out[key] = out.get(key, 0) + val*comb(n, a)*(-1)**a
        return P({k: v for k, v in out.items() if v})


def poly(x):
    return x if isinstance(x, P) else P({(0, 0, 0): Q(x)})


def gap(row, ell):
    x, y, m = (P({key: Q(1)}) for key in [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
    X, Y = x*(1-x), y*(1-y)
    B = x*y*(1-m) + (1-x)*(1-y)*m
    Z = (X*Y*(x+y-2*m))**2
    if row is None:
        def f(z):
            q, t = z-HALF, m-HALF
            return (-105*q + 448*q**3 + t*(452-1140*q**2+797*q**4)
                    + t**2*(-1160*q+2166*q**3))/1000
        G = Q(215, 10000) + f(x)*(m-y) + f(y)*(m-x)
        return G*m*(1-m)*B*(X+Y)**2 - Z
    a, b, k = (Q(i, 1000) for i in row)

    def V(z):
        return (z-HALF)**2*(1-z)*(a*z+b*(z-HALF)**2)

    T = (x-HALF)**2 + (y-HALF)**2 + (4*m**2-6*m+1)**2/25
    G = (x*y*(ell-T/1000-k*(x-HALF)*(y-HALF))
         + x*V(x)*(m-y) + y*V(y)*(m-x))
    return G*(1-m)*B*(X+Y)**2 - m*Z


@lru_cache(None)
def matrix(n, left, right):
    """Convert powers to degree n Bernstein coefficients on [left,right].
    Clear a common positive denominator independent of polynomial entries.
    """
    den = lcm(left.denominator, right.denominator)
    a, b = int(left*den), int(right*den)
    C = lcm(*(comb(n, i) for i in range(n+1)))
    T = []
    for i in range(n+1):
        row = []
        for j in range(n+1):
            t = sum(comb(j, r)*comb(n-j, i-r)*a**(j-r)*b**r
                    for r in range(max(0, i+j-n), min(i, j)+1))
            row.append(t * den**(n-j) * (C//comb(n, i)))
        T.append(row)
    return T


@lru_cache(None)
def split(n):
    """Midpoint de Casteljau maps, each multiplied by 2**n."""
    L = [[comb(i, j) << (n-i) for j in range(n+1)] for i in range(n+1)]
    return L, [r[::-1] for r in L[::-1]]


def apply(net, shape, axis, T):
    step = prod(shape[axis+1:])
    jump = shape[axis]*step
    out = [0]*len(net)
    for r in range(0, len(net), jump):
        for j in range(r, r+step):
            vals = net[j:j+jump:step]
            out[j:j+jump:step] = [sum(a*b for a, b in zip(row, vals)) for row in T]
    return out


def nets(polys, box):
    # Crucial for the Hessian: identical degrees and scaling for every entry.
    shape = [1+max(k[i] for p in polys for k in p) for i in range(3)]
    den = lcm(*(v.denominator for p in polys for v in p.values()))
    arrays = []
    for p in polys:
        arr = [0]*prod(shape)
        for (i, j, k), v in p.items():
            arr[(i*shape[1]+j)*shape[2]+k] = int(den*v)
        for axis, (a, b) in enumerate(box):
            arr = apply(arr, shape, axis, matrix(shape[axis]-1, a, b))
        arrays.append(arr)
    return arrays, shape


def cover(p, box):
    (net,), shape = nets([p], box)

    def check(arr, depth):
        if min(arr) >= 0:
            return 1
        require(depth < 21, 'Uncertified box')
        axis = depth % 3
        return sum(check(apply(arr, shape, axis, T), depth+1)
                   for T in split(shape[axis]-1))
    return check(net, 0)


def local(row):
    # L is between LOW and HIGH. m* is the smaller root of 4m^2-6m+1.
    require((8*LOW+11)**2 < 125 < (8*HIGH+11)**2, 'L bracket')
    require((3-4*W)**2 < 5 < (3-4*U)**2 and W < HALF, 'm* bracket')
    matrices = 0
    for ell in (LOW, HIGH):
        p = gap(row, ell)
        H = [p.diff(i).diff(j) for i, j in combinations_with_replacement(range(3), 2)]
        arrays, shape = nets(H, [(D, E), (D, E), (U, W)])
        for a, b, c, d, e, f in zip(*arrays):
            det = a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b
            require(a > 0 and a*d > b*b and det > 0, 'Hessian control matrix')
            matrices += 1
    # At x=y=1/2 check value and three partial derivatives vanish exactly.
    # Differentiate before replacing L by (1-5m*)/2.
    p0, p1 = gap(row, 0), gap(row, 1)
    for axis in (None, 0, 1, 2):
        P0, P1 = (p if axis is None else p.diff(axis) for p in (p0, p1))
        z = P({(0, 0, 1): Q(1)})
        q = P0 + (P1-P0)*(1-5*z)/2
        coeff = [Q(0)]*(max(k for i, j, k in q)+1)
        for (i, j, k), v in q.items():
            coeff[k] += v*HALF**(i+j)
        while len(coeff) > 2:
            a = coeff.pop()
            coeff[-1] += 3*a/2
            coeff[-2] -= a/4
        require(not any(coeff), 'Stationarity at sharp point')
    return matrices


def verify():
    total = matrices = 0
    c = Q(1, 8)
    for lo, hi, row in ROWS:
        I = Q(lo, 1000), Q(hi, 1000)
        p = gap(row, LOW)
        require(all(p.get((j, i, k)) == v for (i, j, k), v in p.items()), 'Symmetry')
        if row is None:
            count = cover(p, [(0, 1), (0, 1), I])
        else:
            # By symmetry it suffices to cover x <= y.
            count = cover(p.corner(True), [(0, c), (0, 1), I])
            count += cover(p.corner(False), [(0, 1), (1-c, 1), I])
            boxes = [((0, c), (0, HALF), I), ((0, c), (HALF, 1-c), I),
                     ((1-c, 1), (1-c, 1), I)]
            if lo == 180:
                boxes += [((c, D), (c, 1), I), ((E, 1-c), (c, 1), I),
                          ((D, E), (c, D), I), ((D, E), (E, 1), I),
                          ((D, E), (D, E), (I[0], U)), ((D, E), (D, E), (W, I[1]))]
                matrices += local(row)
            else:
                boxes.append(((c, 1-c), (c, 1), I))
            count += sum(cover(p, box) for box in boxes)
        print(f'{lo} to {hi} thousandths: {count} nonnegative leaves')
        total += count
    print(f'PASS: {total} scalar leaves and {matrices} positive definite control matrices.')


if __name__ == '__main__':
    verify()
