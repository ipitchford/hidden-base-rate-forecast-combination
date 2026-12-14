"""Rational enclosures of the finite bounds. Python 3.9+, standard library.
All interval endpoints are integers scaled by D. No calls to floating point.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Q
from math import isqrt

D = 10**30
def check(q):
    if not q:
        raise ArithmeticError("Verification failed")
def iv(a):
    a = Q(a)*D
    return a.__floor__(), a.__ceil__()
def mul(a,b):
    check(a[0]>=0 and b[0]>=0)
    return a[0]*b[0]//D, -((-a[1]*b[1])//D)
def div(a,b):
    check(a[0]>=0 and b[0]>0)
    return a[0]*D//b[1], -((-a[1]*D)//b[0])
def add(a,b):
    return a[0]+b[0], a[1]+b[1]
def root(a):
    return isqrt(a[0]*D), isqrt(a[1]*D)+1
def decay(x):
    # Bound exp(-x/1024) by rational Taylor bounds.
    t=div(x,iv(1024))
    check(0<=t[0]<=t[1]<D)
    # The even and odd truncations are upper and lower bounds.
    def approx(z,last):
        s=u=Q(1)
        for j in range(1,last+1):
            u*= -Q(z,D*j)
            s+=u
        return s
    a=iv(approx(t[1],13))[0],iv(approx(t[0],12))[1]
    for _ in range(10):
        a=mul(a,a)
    return a
def atan_inv(m,N):
    return sum((Q((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(N)),Q(0))
pi=(iv(16*atan_inv(5,32)-4*atan_inv(239,33))[0],
    iv(16*atan_inv(5,33)-4*atan_inv(239,32))[1])
def B(u):
    check(0<u<=13)
    h=Q(1,4000)
    # exp(-z^2/2) and exp(-sqrt(u) z) at z=h/2,3h/2,... .
    g=decay(iv(h*h/8))
    step_g=ratio=decay(iv(h*h))
    step_s=decay(mul(root(iv(u)),iv(h)))
    s=decay(mul(root(iv(u)),iv(h/2)))
    total=(0,0)
    for j in range(40000):
        term=mul(g,div(add(s,s),add(iv(1),mul(s,s))))
        total=add(total,term)
        g=mul(g,ratio)
        ratio=mul(ratio,step_g)
        s=mul(s,step_s)
    y=mul(total,iv(h))
    err=iv(10*25*h*h/24+Q(1,10**20))[1]
    factor=div(decay(iv(u/2)),mul(iv(2),root(mul(iv(2),pi))))
    return mul(factor,(y[0]-err,y[1]+err))

# Lower bounds rounded down, upper bounds up. Integer data in millionths.
rows=[(3,1443,23104,118118,111112),(5,1662,46840,145589,160000),(10,2091,85979,178817,202500),
      (25,2885,138784,211013,230400),(100,4523,199233,236361,240000),
      (1000,8090,240466,248031,249002),(10000,12195,248601,249745,249901)]
def run():
    for n,thousandths,low,iu,cu in rows:
        u=Q(thousandths,1000)
        obs=B(4*n*u/(n+1)**2)
        oracle=B(u)
        a,b=obs[0]-oracle[1],obs[1]-oracle[0]
        # Raise the positive iid bound to power n and compare integers.
        check((n*10**6)**n <= (n+1)*(4*(n+1)*iu)**n)
        upper=Q(n-1,2*n)**2 if n<100 else Q(1,4)-Q(n,(n+1)**2)
        if n==100:
            upper-=Q(2,10000)  # flag improvement in verify_mean.py
        check(upper<=Q(cu,10**6))
        print('n',n,'Gaussian enclosure in billionths',a*10**9//D,-(-b*10**9//D),
              'claimed interval endpoints in millionths',low,iu,cu,flush=True)
        check(a*10**6>=low*D)
    print('PASS: all finite bounds')
if __name__=='__main__':
    run()

