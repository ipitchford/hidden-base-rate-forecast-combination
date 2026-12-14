"""Optional exact risk of the average-prior rule without identical laws.
Run next to verify_average.py, whose central-prior bound is reused.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from itertools import combinations_with_replacement, product
from verify_average import (s, Q, var, x, y, p, u, D, N, H, half,
                            require, on_cube, bern, cover)

k_range = Q(2599235,10**8), Q(2599236,10**8)
a_range = Q(16405,10**6), Q(16406,10**6)
unit = (0,1)
reports = [(0,Q(1,5)), (Q(1,5),Q(2,5)), (Q(2,5),1)]
priors = [(0,Q(7,50)), (Q(7,50),Q(6,25))]
core = [(Q(11,100),Q(13,100)), (Q(73,100),Q(76,100)), (Q(11,100),Q(13,100))]


def check_zero():
    # Check all algebraic identities as polynomial remainders modulo f.
    f = 8*p**5-12*p**4+17*p**3-24*p**2+11*p-1
    b = (-64*p**4+48*p**3-100*p**2+117*p+6)/25
    k = (-182*p**4+109*p**3-300*p**2+271*p-27)/50
    a = (-12172*p**4+6904*p**3-19900*p**2+18916*p-1962)/1655
    left = Q(11974820040,10**11)
    right = Q(11974820041,10**11)
    require(f.subs(p,left)<0<f.subs(p,right))
    # Positive Bernstein coefficients on the isolating interval.
    for g, (l,h) in [(p,core[0]),(b,core[1]),(k,k_range),(a,a_range)]:
        for w in (g-l,h-g,f.diff(p)):
            require(bern(on_cube(w,[unit,unit,(left,right)])).min()>0)
    M = p*N/(u*D)
    T = s.cancel(M.subs(x,p))
    for g in [T-k,T.diff(p),T.diff(y),p*M.diff(x).subs(x,p)+a*(y-Q(2,5))]:
        num,den = s.cancel(g).as_numer_denom()
        require(s.rem(num.subs(y,b),f,p)==0)
        require(s.gcd(den.subs(y,b),f,p)==1)
    print('Stationary point and enclosures verified')


def penalty(z,i,j,a):
    if i == 2:
        return a*(z-Q(2,5))
    if i == 0 and j == 1:
        return (p-Q(7,50))**2/2
    return 0


def poly(i,l,j,k,a):
    return D*(u*k+(p-x)*y*penalty(y,l,j,a)+(p-y)*x*penalty(x,i,j,a))-p*N


def centre():
    for k,a in product(k_range,a_range):
        h = on_cube(s.cancel(poly(0,2,0,k,a)/y),core)
        degree = h.degree_list()
        a,b,c,d,e,f = [bern(h.diff(v,w), degree)
                       for i,v in enumerate(var) for w in var[i:]]
        for minor in (a, a*d-b*b, a*d*f+2*b*c*e-b*b*f-a*e*e-d*c*c):
            require(minor.min() > 0)
        print('Positive Hessian matrices',a.size)


def main():
    check_zero()
    centre()
    total = 0
    for i,l in combinations_with_replacement(range(3),2):
        for j in (0,1):
            for a in (a_range if l == 2 else [a_range[0]]):
                f = poly(i,l,j,k_range[0],a)
                B = [reports[i],reports[l],priors[j]]
                if i == l == 0:
                    f = f.xreplace({x:x/5,y:x*y/5})/x**3
                    B = [unit,unit,priors[j]]
                boxes = [B]
                if (i,l,j) == (0,2,0):
                    boxes = []
                    for n in range(3):
                        for strip in [(B[n][0],core[n][0]),(core[n][1],B[n][1])]:
                            boxes.append(core[:n]+[strip]+B[n+1:])
                counts = [cover(bern(on_cube(f,box))) for box in boxes]
                total += sum(counts)
                print('report regions, prior region, slope endpoint',i,l,j,a,'leaves',counts)
    F4 = p*D*(Q(223,10000)+(x-p)*H(y)+(y-p)*H(x))-N
    count = cover(bern(on_cube(F4,[unit,unit,(Q(6,25),half)])))
    print('Central-prior leaves',count)
    print('Total leaves',total+count)
    print('PASS')


if __name__ == '__main__':
    main()
