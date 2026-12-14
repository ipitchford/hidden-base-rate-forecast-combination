"""Independent check for the identical-channel bound. Python 3.10+, no packages."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
from functools import cache


def require(truth, what):
    if not truth:
        raise ArithmeticError(what)


class P(dict):
    """Sparse polynomials. Last exponent records a factor of sqrt(5)."""
    def __init__(self, d):
        if isinstance(d, int):
            d = {(0,0,0,0): d}
        super().__init__((k,v) for k,v in d.items() if v)

    def __add__(self, other):
        d = self.copy()
        for k,v in P(other).items():
            d[k] = d.get(k,0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k:-v for k,v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        d = {}
        for (a,b,c,i),u in self.items():
            for (e,f,g,j),v in P(other).items():
                k = (a+e,b+f,c+g,i^j)
                d[k] = d.get(k,0) + (5 if i*j else 1)*u*v
        return P(d)

    __rmul__ = __mul__

    def __pow__(self,n):
        require(n >= 0, 'negative power')
        w = P(1)
        for _ in range(n):
            w *= self
        return w

    def degrees(self):
        return tuple(max(k[i] for k in self) for i in range(3))

    def swap(self):
        return P({(b,a,c,j):v for (a,b,c,j),v in self.items()})


R,S,T,Z = (P({k:1}) for k in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)))


def forms(r,s,t):
    # r=2x-1, s=2y-1, t=1-2p. Z=sqrt(5), tau=(Z-1)/2.
    D = (1+t)*(1+r*s+t*(r+s))*(2-r*r-s*s)**2
    # N = (1+r)(1+s)*A
    A = (1+r)*(1+s)*(1-r)**2*(1-s)**2*(r+s+2*t)**2
    N = (1+r)*(1+s)*A
    G = 5000*(5*Z-11) - 800*r*s - 10*(r*r+s*s+t*t+t*(1-Z))-5*(3-Z)
    B = 1250*(1-t)**2
    J = 10000*(1-t)
    low = D*((1+r)*(1+s)*G-B*((r+t)*(1+s)+(s+t)*(1+r))) - J*N
    mixed = D*((1+s)*G-B*(t+s)) - J*(1+s)*A
    high = D*G - J*A
    def h(z):
        return 15*t+6*z-2*t*z*z-5*z**3 + t*t*(t*(46-29*z*z)+11*z+2*z**3)
    upper = D*(1-t)*(223+50*((r+t)*h(s)+(s+t)*h(r))) - 2500*N
    return low, mixed, high, upper


def mixed_triangles():
    # R=1+r, S=1-s. On the rectangle 0<=R<=2/5, 0<=S<=8/5,
    # split along S=4R. Substitute (R,S)=(v,4vw) or (vw,4v).
    f = forms(R-1,1-S,T)[1]
    require(min(i+j for i,j,k,e in f) == 3, 'corner order')
    for axis in (1,0):
        # For fixed axis, (i+j,(i,j)[axis]) uniquely recovers i and j.
        yield P({(i+j-3,(i,j)[axis],k,e): v*4**j
                 for (i,j,k,e),v in f.items()})


def positive(a,b):
    """Strict sign of a+b*sqrt(5) by integer comparisons."""
    if a >= 0 and b >= 0:
        return a+b > 0
    if a <= 0 and b <= 0:
        return False
    return a*a > 5*b*b if a > 0 else a*a < 5*b*b


def pos_constant(f):
    require(f and f.degrees() == (0,0,0), 'constant expected')
    return positive(f.get((0,0,0,0),0),f.get((0,0,0,1),0))


def taylor(f, radius_den):
    # w=2t+1-Z. Clear the positive denominator 2^degree_t throughout.
    n = f.degrees()[2]
    g = sum(P({(i,j,0,e): v*2**(n-k)}) * (T+Z-1)**k
            for (i,j,k,e),v in f.items())
    require(all(i+j+k >= 2 for (i,j,k,e) in g), 'stationary zero')
    # The degree >= 3 terms are bounded by B/M times ||(r,s,w)||^2
    # when all three coordinates have modulus at most 1/radius_den.
    top = max(i+j+k for i,j,k,e in g)
    M = radius_den**(top-2)
    B = sum(abs(v)*(3**e)*radius_den**(top-i-j-k)
            for (i,j,k,e),v in g.items() if i+j+k >= 3)
    def quadratic(i,j,k):
        return P({(0,0,0,e):g.get((i,j,k,e),0) for e in (0,1)})
    # Twice M times the quadratic form minus 2B times identity.
    a,d,f = [2*(M*quadratic(*k)-B) for k in ((2,0,0),(0,2,0),(0,0,2))]
    b,c,e = [M*quadratic(*k) for k in ((1,1,0),(1,0,1),(0,1,1))]
    minors = a, a*d-b*b, a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b
    require(all(pos_constant(m) for m in minors), ('Taylor minor',radius_den,Q(B,M)))
    print("Stationary zero and Taylor test passed. Radius 1/%d, remainder multiplier <= %s" %
          (radius_den, Q(B,M)))


@cache
def lift(n,a,b):
    """Integer columns of (1+z)^n ((a+b*z)/(1+z))^i after clearing fractions."""
    d = lcm(a.denominator,b.denominator)
    A,B = int(a*d), int(b*d)
    return tuple(tuple(d**(n-i) * sum(
        comb(i,k)*A**(i-k)*B**k*comb(n-i,j-k)
        for k in range(max(0,j+i-n),min(j,i)+1))
        for i in range(n+1)) for j in range(n+1))


@cache
def children(n):
    """Homogeneous bisection by z->z/(2+z) and z->1+2*z respectively."""
    left = tuple(tuple(comb(n-i,j-i)*2**(n-j) if i<=j else 0 for i in range(n+1))
                 for j in range(n+1))
    right = tuple(tuple(comb(i,j)*2**j for i in range(n+1)) for j in range(n+1))
    return left,right


def change(data,matrix):
    # Leading axis moves to the end. Coefficients are integer pairs.
    width = len(matrix)
    stride = len(data)//width
    out = []
    for j in range(stride):
        line = data[j::stride]
        for row in matrix:
            a=b=0
            for c,(x,y) in zip(row,line):
                if c:
                    a += c*x
                    b += c*y
            out.append((a,b))
    return out


def cube(f,box):
    dims = f.degrees()
    data = [(f.get(k+(0,),0), f.get(k+(1,),0))
            for k in product(*(range(n+1) for n in dims))]
    for n,(a,b) in zip(dims,box):
        data = change(data,lift(n,a,b))
    return data


def inside(box,eps):
    if not all(-eps <= a <= b <= eps for a,b in box[:2]):
        return False
    a,b = box[2]
    return (2*a+1+eps)**2 >= 5 and 2*b+1-eps>0 and (2*b+1-eps)**2 <= 5


def certify(data,dims,box,eps,depth=0):
    if all(not positive(-a,-b) for a,b in data):
        return 1,0,depth
    if eps and inside(box,eps):
        return 0,1,depth
    require(depth<70, 'subdivision limit')
    i = depth%3
    a,b = box[i]
    mid = Q(a+b,2)
    kids = []
    for op,interval in zip(children(dims[0]), ((a,mid),(mid,b))):
        subbox = box[:i]+(interval,)+box[i+1:]
        kids.append(certify(change(data,op),dims[1:]+dims[:1],subbox,eps,depth+1))
    return (sum(x for x,y,d in kids), sum(y for x,y,d in kids),
            max(d for x,y,d in kids))


def run():
    f1,_,f3,f4 = forms(R,S,T)
    require(all(f==f.swap() for f in (f1,f3,f4)), 'expected symmetry')
    den = 10000
    taylor(f3,den)
    lower, higher, full = (-1,Q(-3,5)), (Q(-3,5),1), (-1,1)
    t1,t2 = (Q(13,25),1),(0,Q(13,25))
    f2a, f2b = mixed_triangles()
    cases = [
        ('small, small', f1, (lower,lower,t1), 0),
        ('triangle 1', f2a, ((0,Q(2,5)),(0,1),t1), 0),
        ('triangle 2', f2b, ((0,Q(2,5)),(0,1),t1), 0),
        ('large, large', f3, (higher,higher,t1), Q(1,den)),
        ('central priors', f4, (full,full,t2), 0)]
    total = 0
    for title, f, box, eps in cases:
        size = f.degrees()
        leaves, local, depth = certify(cube(f,box),size,box,eps)
        print(title, size, 'orthant',leaves,'Taylor',local,'max depth',depth,flush=True)
        total += leaves + local
    print('PASS',total,'leaves')


if __name__ == '__main__':
    run()
