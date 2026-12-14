"""Exact identities and positivity tests for the two-expert theorem."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import sympy as s
def check(q):
    if not q:
        raise ArithmeticError("Failed exact check")
def zero(p):
    check(s.cancel(s.expand(p))==0)
r,t,x,y=s.symbols("r t x y",positive=True)
q=s.Rational
L=(5*s.sqrt(5)-11)/8
m=t/(1+t)
b=r/(r+t)
D=r**2+6*r+1
A=3*r+1-t*(r+3)
f=r*(r+3)/D
zero(f-(r/(r+3-2*s.sqrt(2))+r/(r+3+2*s.sqrt(2)))/2)
zero(f+f.subs(r,1/r)-1)
zero(s.diff(f,r).subs(r,1)-q(1,8))
zero(b-f-r*A/((r+t)*D))
a=(3*t-2)/(1+t)
P=((3*t-2)*t*t+(3-2*t)*r)*(r+t)*D**2-45*t*r**2*A**2
zero(45*t*(r+t)**2*D**2*((a*(1-b)/(1-m)+(1-a)*b/m)/45-(b-f)**2)-P)
check((11+q(8,45))**2<125)  # exact: L>1/45
Q=s.cancel(P.subs(t,(q(2,3)+y)/(1+y))*(1+y)**4*81)
for i,j,k in [(0,q(1,4),1),(q(1,4),1,4096),(1,4,1),(4,None,1)]:
    h=s.Poly(k*s.cancel(Q.subs(r,(i+j*x)/(1+x))*(1+x)**6 if j is not None else Q.subs(r,i+x)),x,y)
    check(h.degree_list()==(6,4))
    mins=[min(h.nth(a,b) for a in range(7)) for b in range(5)]
    check(min(mins)>=0)
    print("coefficient minima",i,j,k,mins)
H=t*r*A**2/((1+t)*(r+t)*D**2)
zero(H-m*(f-b)**2/b)
U=((1+t)*(r+t)-t*(r+t)-t*(1+t))*A-2*t*(1+t)*(r+t)*(r+3)
V=t*A*D+2*r*(r+t)*((3-t)*D-(2*r+6)*A)
zero(s.diff(H,t)-U*r*A/((1+t)**2*(r+t)**2*D**2))
zero(s.diff(H,r)-V*t*A/((1+t)*(r+t)**2*D**3))
J=15*t**7+61*t**6-5*t**5-223*t**4-123*t**3+255*t*t-47*t+3
zero(s.resultant(U,V,r)-16*t*(t*t-6*t+1)**2*(t*t+4*t-1)*J)
for i,j in [(0,q(1,6)),(q(1,6),q(2,3))]:
    co=s.Poly(s.cancel(J.subs(t,(i+j*x)/(1+x))*(1+x)**7),x).all_coeffs()
    check(len(co)==8 and min(co)>0)
    print("J",i,j,co)
u=3-2*s.sqrt(2)
v=s.sqrt(5)-2
z=(4*s.sqrt(2)-3)/5
zero(U.subs(t,u)-(-40+30*s.sqrt(2))*(r+u)*(r-z))
zero(V.subs(t,u)+4*s.sqrt(2)*(r+u)**2*(r*r+(q(3,2)-s.sqrt(2))*r-q(1,2)))
vv=s.expand(V.subs({t:u,r:z}))
ra,rb=vv.coeff(s.sqrt(2),0),vv.coeff(s.sqrt(2),1)
zero(vv-ra-rb*s.sqrt(2)); check(ra.is_Rational and rb.is_Rational and (ra!=0 or rb!=0) and ra*ra!=2*rb*rb)  # exact nonzero
zero(U.subs(t,v)-(-9+5*s.sqrt(5))*(r-1)*(r+(29-12*s.sqrt(5))/11))
zero(H.subs({t:v,r:1})-L)
zero(v*(q(1,2)-(3-s.sqrt(5))/4)**2-L)
X,Y=q(3,25),q(3,4)
f0=X*Y*(2-X-Y)/(X*(1-X)+Y*(1-Y))
check(f0==q(339,977) and (8*X/Y*(Y-f0)**2+11)**2>125)  # exact: exceeds L
print("PASS: affine majorant, critical points, lower bound, heterogeneous example")
