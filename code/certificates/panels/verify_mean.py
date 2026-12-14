"""Exact finite checks for sections 7 and 8. Standard library, rational arithmetic."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Q
from math import factorial
from itertools import product

def check(q):
    if not q:
        raise ArithmeticError('Mean certificate failed')

def exp_upper(x,N=30):
    x=Q(x)
    check(0<x<N+2)
    return sum(x**i/factorial(i) for i in range(N+1))+x**(N+1)/factorial(N+1)/(1-x/(N+2))

def grid(n):
    a=Q(2*n,n+1)
    k=(n+1)//2
    d=[Q(2*j-k+1,n-1) for j in range(k)]
    M=[Q(2*j-k,n) for j in range(k+1)]
    weights=[Q(1)]
    for j in range(1,k):
        weights.append(weights[-1]*(1+d[j-1])/(1-d[j])*(1-a*M[j])/(1+a*M[j]))
    total=sum(weights)
    weights=[p/total for p in weights]
    check(weights==weights[::-1])
    # Independently enumerate the two possible states at each prior.
    table={x:[Q(0),Q(0)] for x in M}
    for q,wt in zip(d,weights):
        gain=Q(0)
        for sign in [-1,1]:
            x=(sign+(n-1)*q)/n
            mass=(1+sign*q)/2
            table[x][int(sign==1)]+=mass*wt
            gain+=mass*(1-(sign-a*x)**2)
        check(gain==Q(4*n,(n+1)**2))
    risk=Q(0)
    endpoints=Q(0)
    for x,(p0,p1) in table.items():
        if p0*p1:
            check((p1-p0)/(p1+p0)==a*x)
        else:
            endpoints+=p0+p1
        risk+=p1*p0/(p0+p1)
    upper=Q(1,4)-Q(n,(n+1)**2)
    check(upper-risk==endpoints*(1-a*M[-1])**2/4)
    check(0<=upper-risk<=Q(2,4*(n+1)**2*2**(n//16)))
    if n%2:
        check(upper==risk)
    if n==100:
        check(Q('0.24019703950589')<risk<=upper<Q('0.24019703950594'))
        print('n=100 lower',risk,'upper',upper,'gap',upper-risk)
    print('n',n,'grid verified',k,'priors, scaled interval in units of 1e-15',
          (risk*10**15).__floor__(),(upper*10**15).__ceil__())

def sharp_oracle(m,ts):
    # Directly enumerate all events of Lemma 20 (fixed explained variances) in small panels.
    r=(1-m)/m
    w=4*m*(1-m)
    highs=[m+(1-m)*t for t in ts]
    conditional0=[m*(1-h)/((1-m)*h) for h in highs]
    n=len(ts)
    oracle=raw=Q(0)
    for bits in product([0,1],repeat=n):
        q0=1-m
        for b,z in zip(bits,conditional0):
            q0*= z if b else 1-z
        q1=m if all(bits) else 0
        x=sum(b*h for b,h in zip(bits,highs))/n
        raw+=q0*x**2+q1*(1-x)**2
        if q0+q1: oracle+=q0*q1/(q0+q1)
    S=sum(ts)
    check(4*raw==w*(1-2*S/n+(sum(t*(1-t) for t in ts)+S*S)/n**2))
    prod=Q(1)
    for t in ts: prod*=(1+r*t)/(1-t)
    check(4*oracle==w/(1-m+m*prod))
    check(raw-oracle<=Q(n-1,2*n)**2)

def verify_flag():
    z=Q('0.61')
    a,C=Q(200,101),Q(400,101**2)
    U=(1-C)/4
    w=1-z*z
    loss=Q('0.003')*Q('0.015')*Q('4.85')
    goal=Q('0.0002')
    check(Q('.039')<C<Q('.04') and U-goal<Q('.24'))
    check(((a*z-1)**2-C*w)/4>Q('.0032'))
    check(U-a*a*Q('.1')/4>Q('.0032'))
    check(w>Q('.62') and w/(Q('.97')-z)**2<Q('4.85'))
    for t in (Q('1.1'),Q(2),Q(90)):
        slack=Q('.039')*Q('.62')*(t-1-t*t/100)/4
        if t<=2:
            check(slack-loss*t>goal)
        if t>=2:
            check(slack>Q('.0032'))
    check(loss*Q('1.1')<Q('.00025'))
    p=Q('.008')/(1-Q('.97')**2)+Q('.015')*(1+Q('4.85')*Q('.108'))
    check(p<Q('.159') and Q('.003')*(U-Q('.159'))>goal)
    r=Q(161,39)
    check(1+(exp_upper(r*Q('1.011'))-1)/(1+r)<14)
    check(1+(exp_upper(r*Q('1.10'))-1)/(1+r)<20)
    check(Q('1.011')>Q(100,99))
    check(exp_upper(r*Q('.30'))<Q('3.5') and exp_upper(r*Q('.14'))<Q('1.8'))
    for prod,denom,cost in [(Q('.14'),14,C),(Q('.14'),20,0),
                (Q('.04')*Q('.70'),Q('3.5'),C),(Q('.008')*Q('.86'),Q('1.8'),C)]:
        check(Q('.62')*prod*(Q(1)/denom-cost)/4>Q('.00045'))
    print('PASS: ternary flag gives regret strictly below 0.2400 for 100 reports')

def run():
    verify_flag()
    check(exp_upper(Q(3,2))<Q(9,2) and exp_upper(Q(4,3))<4 and exp_upper(Q(1))<3)
    check(exp_upper(Q('3.04'))<21 and exp_upper(Q('4.2'))<70)
    check(Q(161,39)*Q(100,99)<Q('4.2'))
    check((Q(200,101)*Q('0.61')-1)**2>Q(400,101**2))
    check(Q(400,101**2)<Q(1,25))
    check(Q(200,101)*Q(3,8)>Q(5,7))
    # Bivariate expansion in the n=2 proof checked by interpolation,
    # after clearing denominators (degrees at most 4 in x, 3 in y).
    for x,y in product(range(5),range(4)):
        r=1+y
        s=Q(x,1+x)
        direct=(r-1)**2*(1+r*s*s)+4*r*s*s*(1+r*s*s)+4*r*(1-s)**2*(1-3*r*s*s)
        terms=[8*x**4+8*x**3-4*x*x+8*x+4,12*x**4+8*x**3-16*x*x+8*x+4,
               6*x**4+6*x**3-5*x*x+4*x+1,x*x*(1+x)**2]
        check((1+x)**4*direct==sum(t*y**i for i,t in enumerate(terms)))
    for n in (100,101,102,103,200,301,1000):
        grid(n)
    count=0
    for m in [Q(1,20),Q(1,4),Q(1,2)]:
        for n in range(2,6):
            for ts in product([Q(0),Q(1,5),Q(9,10)],repeat=n):
                sharp_oracle(m,ts)
                count+=1
    print('PASS: finite comparisons, n=2 polynomial, grid, and',count,'small-panel examples')
if __name__=='__main__':
    run()
