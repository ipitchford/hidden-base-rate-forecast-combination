"""Numerical diagnostics only. Exact verification is in the verify_*.py files."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import math
from math import sqrt, log, exp, pi
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from pathlib import Path
_sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rules import pair as two, average_prior
from panel_rules import crowd, crowd_summary, adjusted_mean, panel100
def adjust_mean(n, mean, identical=False):
    return adjusted_mean([mean]*n, identical=identical)

def check(test):
    if not test:
        raise ArithmeticError('Sanity check failed')

def sech(x):
    z=exp(-abs(x))
    return 2*z/(1+z*z)

def risk(u):
    if u == 0:
        return .25
    scale=min(sqrt(u),1.)
    a=quad(lambda x: exp(-.5*x*x*scale*scale/u)*sech(x*scale),
           0,math.inf,epsabs=2e-13,epsrel=2e-13)[0]
    return .5*exp(-u/2)*scale*a/sqrt(2*pi*u)

def other_risk(u):
    # Direct posterior variance conditional on the positive state.
    return quad(lambda z: exp(-z*z/2)*sech(u+sqrt(u)*z)**2,
                -18,18,epsabs=2e-14,epsrel=2e-14,points=[-sqrt(u)])[0]/(4*sqrt(2*pi))

def crowd_bounds(n):
    # Parametrise the finite Gaussian lower bound by u=(n+1)v.
    def lower(u): return risk(4*n*u/(n+1)**2)-risk(u)
    opt=minimize_scalar(lambda u:-lower(u),bounds=(1e-8,4*log(n)+12),method='bounded')
    check(opt.success)
    u=opt.x
    check(abs(lower(u)-(other_risk(4*n*u/(n+1)**2)-other_risk(u)))<1e-11)
    aux=minimize_scalar(lambda u:u+n*risk(u),bounds=(0.,4*log(n)+12),method='bounded')
    check(aux.success)
    upper_iid=n/(4*(n+1)**(1+1/n))
    upper_ci=((n-1)/(2*n))**2 if n<100 else .25-n/(n+1)**2
    if n==100: upper_ci-=.0002
    asympt=.25-(2*log(n)-log(log(n))+2+log(pi/256))/n
    check(lower(u)<=min(upper_iid,upper_ci) and max(upper_iid,upper_ci)<.25)
    return [n,u,lower(u),upper_iid,upper_ci,.25-aux.fun/n,asympt]

def sanity():
    m=(3-sqrt(5))/4
    L=(5*sqrt(5)-11)/8
    t=m/(1-m)
    check(abs(t*(.5-m)**2-L)<1e-15)
    check(abs(two(.6,.8)-54/73)<1e-15)
    check(abs(average_prior(3/25,.75)-339/977)<1e-15)
    for f in (two,average_prior):
        for x in (0.,1e-220,.01,.2,.5,.8,.999,1.):
            for y in (0.,1e-220,.01,.2,.5,.8,.999,1.):
                check(0<=f(x,y)<=1 and abs(f(x,y)-f(y,x))<1e-14)
                if x>=.01 and y>=.01:
                    check(abs(f(x,y)+f(1-x,1-y)-1)<1e-13)
                if x*y>1e-30 and x<1 and y<1:
                    r=x*y/((1-x)*(1-y))
                    val=r*(r+3)/(r*r+6*r+1) if f is two else x*y*(2-x-y)/(x*(1-x)+y*(1-y))
                    check(abs(f(x,y)-val)<1e-13)
        check(f(0,.2)==0 and f(1,.2)==1 and f(0,1)==.5)
        check(abs(f(.5,.5)-.5)<1e-14)
    for a in ([.3,.4,.5],[.1,.1,.9,.9],[.001]*13,[.999]*16,[.6,1,.2]):
        check(abs(crowd(a)+crowd([1-x for x in a])-1)<1e-13)
        z=[2*x-1 for x in a]
        n=len(z)
        ell=1+log(n)/10
        H=max(-ell**1.5,min(ell**1.5,sum(t**3 for t in z)-n*(sum(z)/n)**3))
        g=(2-ell**4/sqrt(n))*sum(z)/n+ell**3*H/n
        check(abs(crowd(a)-(1+max(-1,min(1,g)))/2)<1e-12)
        check(abs(crowd_summary(n,sum(z)/n,sum(t**3 for t in z)/n)-crowd(a))<1e-12)
    check(abs(adjust_mean(100,.505)-(.5+1/101))<1e-14)
    check(adjust_mean(101,.5,identical=True)==.5)
    check(panel100([.5]*100)==.5)
    check(abs(panel100([.985,.015]+[.5]*98)-.5)<1e-15)
    check(abs(panel100([.015,.985]+[.5]*98)-.5)<1e-15)
    check(abs(panel100([.985]+[.5]*99)-(.997*adjust_mean(100,.50485)+.003))<1e-15)
    k=((1-m)**2-.25)*t*(1-t)*sqrt(2*(1-m))
    print('K, p*, kappa, F(.6,.8)', *(f'{v:.10g}' for v in (L,m,k,two(.6,.8))))
    for eta in (.001,.0001,.00001,.000001):
        probs=[t*t,t*(1-t),t*(1-t),(1-t)**2]
        changes=[-eta,eta,eta,-eta]
        div=(1-m)*math.fsum((p+c)*math.log1p(c/p) for p,c in zip(probs,changes))
        q=(1-m)*(t*t-eta)
        val=(m+q)*(m/(m+q)-.5)**2
        print('eta, divergence, increment/sqrt(divergence)', *(f'{v:.6g}' for v in (eta,div,(val-L)/sqrt(div))))
    check(abs((val-L)/sqrt(div)-k)<1e-5)

if __name__=='__main__':
    sanity()
    print('n, chosen u, Gaussian lower, iid upper, CI upper, Gaussian proxy, asymptotic')
    for n in (2,3,5,10,25,100,1000,10000,1000000):
        print(', '.join(f'{x:.6g}' for x in crowd_bounds(n)))
