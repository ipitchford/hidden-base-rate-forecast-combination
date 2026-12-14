"""Optional transcription, subdivision and negative-control tests. Standard library."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Q
from itertools import product
import check as ck

check = ck.require


def evaluate(f,r,s,t):
    return tuple(sum(v*r**i*s**j*t**k for (i,j,k,h),v in f.items() if h==e)
                 for e in (0,1))


def sample_forms():
    forms = ck.forms(ck.R,ck.S,ck.T)
    for x,y,p in product([Q(1,5),Q(1,7),Q(1,2),Q(5,6)], repeat=3):
        u,v,m = x*y, (1-x)*(1-y), (x+y)/2
        D = (1-p)*((1-p)*u+p*v)*((1-m)*u+m*v)**2
        N = u*u*v*v*(m-p)**2
        t = 1-2*p
        def H(z):
            q = 2*z-1
            return (15*t+46*t**3+(6+11*t**2)*q-(2*t+29*t**3)*q**2+(2*t*t-5)*q**3)/100
        # Test the two coordinates separately using the affine K interpolation.
        def expected(a):
            W = (x-Q(1,2))**2+(y-Q(1,2))**2+p*p+(Q(3,2)-2*p)*(1-2*a)/5-Q(1,4)
            G = a-Q(2,25)*(x-Q(1,2))*(y-Q(1,2))-W/1000
            return (D*(u*G+(p*p/8)*((p-x)*y+(p-y)*x))-p*N,
                    D*(y*G+(p*p/8)*(p-y))-p*N/x,
                    D*G-p*N/u,
                    p*D*(Q(223,10000)+(x-p)*H(y)+(y-p)*H(x))-N)
        for f,scale,a,b in zip(forms, (160000,80000,40000,20000),
                               expected(Q(-11,8)),expected(Q(-6,8))):
            check(evaluate(f,2*x-1,2*y-1,t)==(512*scale*a,512*scale*(b-a)),
                  'polynomial disagreement')
    print('Four transcriptions agree at all 64 rational triples.')


def subdivision():
    # Rebuild the children from interval endpoints, compare up to positive scale.
    for n in range(1,10):
        a,b = Q(-3,5),Q(14,19)
        m = (a+b)/2
        M = ck.lift(n,a,b)
        for T,(l,r) in zip(ck.children(n), ((a,m),(m,b))):
            direct = ck.lift(n,l,r)
            actual = [[sum(i*j for i,j in zip(row,col)) for col in zip(*M)] for row in T]
            check(actual[0][0]*direct[0][0]>0, 'scale sign')
            check(all(i*direct[0][0]==j*actual[0][0] for u,v in zip(actual,direct)
                      for i,j in zip(u,v)),'subdivision')
    print('Both child transforms agree with direct lifting in degrees 1 to 9.')


def controls():
    high = ck.forms(ck.R,ck.S,ck.T)[2]
    for candidate in (high-1, high+ck.R, high-10**9*ck.R**2):
        try:
            ck.taylor(candidate,10000)
        except ArithmeticError:
            continue
        raise ArithmeticError('failed negative control')
    print('Perturbed constant, linear and quadratic terms correctly rejected.')


if __name__ == '__main__':
    sample_forms()
    subdivision()
    controls()
