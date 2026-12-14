"""Independent numerical attack on the two-expert claims (lead's own code).
(1) Worst regret of the product rule F over heterogeneous CI experiments, via the
    exact reduction: for a rule of r = o(x)o(y), worst regret at prior m is the
    concave envelope at m of g_m(b) = (F(t*o(b)) - b)^2, t = o(m).
(2) Random-restart local maximisation of R(A) over identical discrete laws (k atoms)
    and over heterogeneous pairs with b1*b2 >= 0.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import sys
if sys.flags.optimize: raise SystemExit("run without -O")
import numpy as np
from scipy.optimize import minimize
K=(5*5**.5-11)/8
def F(r): return r*(r+3)/(r*r+6*r+1)
def worst_F(mgrid, bgrid):
    best=(0,None)
    for m in mgrid:
        t=m/(1-m)
        b=bgrid
        with np.errstate(divide='ignore',invalid='ignore'):
            r=np.where(b<1, t*b/(1-b), np.inf)
            Fr=np.where(np.isinf(r),1.0,F(np.where(np.isinf(r),1.0,r)))
        g=(Fr-b)**2
        lo=b<=m; hi=b>=m
        bl,gl=b[lo],g[lo]; bh,gh=b[hi],g[hi]
        # concave envelope at m = max over pairs of chords
        # vectorised: for each low point, best high point
        wl=(bh[None,:]-m)/(bh[None,:]-bl[:,None]+1e-300)
        val=wl*gl[:,None]+(1-wl)*gh[None,:]
        val=np.where(bh[None,:]>bl[:,None],val,-1)
        v=val.max()
        v=max(v, np.interp(m,b,g))
        if v>best[0]: best=(v,m)
    return best
mg=np.concatenate([np.linspace(0.001,0.5,600),[ (3-5**.5)/4 ]])
bg=np.unique(np.concatenate([np.linspace(0,1,2001),[1-(3-5**.5)/4]]))
v,m=worst_F(mg,bg)
print("F worst regret (grid lower estimate) %.6g at m=%.5g ; K=%.6g ; |diff|<1e-9: %s"%(v,m,K,abs(v-K)<1e-9))
assert v<=K+1e-9

def A(x,y):
    s=x*(1-x)+y*(1-y)
    with np.errstate(divide='ignore',invalid='ignore'):
        a=np.where(s>0, x*y*(2-x-y)/np.where(s>0,s,1), np.where((x+y)>1,1.0,0.0))
    a=np.where((x==0)&(y==1)|(x==1)&(y==0),0.5,a)
    return a
def regret(m, xs1,w1, xs2,w2, rule):
    X,Yv=np.meshgrid(xs1,xs2,indexing='ij'); W=np.outer(w1,w2)
    dens=(X*Yv/m + (1-X)*(1-Yv)/(1-m))   # joint density / (P1xP2)
    u=X*Yv*(1-m); v=(1-X)*(1-Yv)*m
    with np.errstate(divide='ignore',invalid='ignore'):
        Q=np.where(u+v>0,u/(u+v),0.5)
    return float(np.sum(W*dens*(rule(X,Yv)-Q)**2))
def law(params,m,k):
    # k atoms in (0,1); weights by softmax; then fix mean m by adding atom at 0 or 1 is messy;
    # instead: atoms x_j, weights w_j, and mean constraint via projection of last atom
    x=1/(1+np.exp(-params[:k])); w=np.exp(params[k:2*k]); w/=w.sum()
    return x,w
def fix_mean(x,w,m):
    # mix with an atom at 0 or 1 to hit mean m exactly
    mu=float(x@w)
    if mu>m:  # add atom at 0
        lam=m/mu; return np.append(x,0.0),np.append(w*lam,1-lam)
    else:
        lam=(1-m)/(1-mu); return np.append(x,1.0),np.append(w*lam,1-lam)
rng=np.random.default_rng(12345)
best=0;arg=None
for trial in range(400):
    k=rng.integers(1,4)
    p0=rng.normal(0,2,2*k+1)
    def obj(p):
        m=1/(1+np.exp(-p[-1])); m=min(max(m,1e-4),1-1e-4)
        x,w=law(p,m,k); x,w=fix_mean(x,w,m)
        return -regret(m,x,w,x,w,A)
    r=minimize(obj,p0,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-14})
    if -r.fun>best: best=-r.fun; arg=r.x
print("A identical-law search max %.6g (K=%.6g) ; exceeds K by more than 1e-9: %s"%(best,K,best-K>1e-9))
assert best<=K+1e-9
# heterogeneous search: F (must stay <= K), A unrestricted (ABS numerical ~0.0260), A with b1*b2>=0 (must stay <= K)
def Fsafe(X,Y):
    conflict=((X==0)&(Y==1))|((X==1)&(Y==0))
    one=(X==1)|(Y==1); zero=(X==0)|(Y==0)
    with np.errstate(divide='ignore',invalid='ignore'):
        r=X*Y/((1-X)*(1-Y))
        out=F(np.where(np.isfinite(r),r,1.0))
    out=np.where(one,1.0,out); out=np.where(zero,0.0,out); out=np.where(conflict,0.5,out)
    return out
bestF=0;bestA=0;bestAc=0
for trial in range(300):
    k1,k2=rng.integers(1,3,2)
    p0=rng.normal(0,2,2*k1+2*k2+1)
    def unpack(p):
        m=1/(1+np.exp(-p[-1])); m=min(max(m,1e-4),1-1e-4)
        x1,w1=law(p[:2*k1],m,k1); x1,w1=fix_mean(x1,w1,m)
        x2,w2=law(p[2*k1:2*k1+2*k2],m,k2); x2,w2=fix_mean(x2,w2,m)
        return m,x1,w1,x2,w2
    def objF(p):
        m,x1,w1,x2,w2=unpack(p); return -regret(m,x1,w1,x2,w2,Fsafe)
    def objA(p):
        m,x1,w1,x2,w2=unpack(p); return -regret(m,x1,w1,x2,w2,A)
    def objAc(p):
        m,x1,w1,x2,w2=unpack(p)
        R=regret(m,x1,w1,x2,w2,A)   # regret of the actual experiment
        if m>0.5: y1,y2,m2=1-x1,1-x2,1-m   # reflect only to evaluate the sign condition
        else: y1,y2,m2=x1,x2,m
        b1=float(w1@(y1*(y1-.5)))/m2; b2=float(w2@(y2*(y2-.5)))/m2
        pen=0 if b1*b2>=0 else 10*(-b1*b2)
        return -R+pen
    for obj,name in ((objF,'F'),(objA,'A'),(objAc,'Ac')):
        r=minimize(obj,p0,method='Nelder-Mead',options={'maxiter':3000})
        val=-r.fun
        if name=='F': bestF=max(bestF,val)
        elif name=='A': bestA=max(bestA,val)
        else:
            if val>bestAc: bestAc=val; argAc=unpack(r.x)
print("F heterogeneous search max %.6g ; exceeds K by more than 1e-9: %s"%(bestF,bestF-K>1e-9))
print("A heterogeneous unrestricted search max %.6g (Proposition 8: 0.0259924)"%bestA)
print("A heterogeneous with b1b2>=0 search max %.6g ; exceeds K by more than 1e-9: %s"%(bestAc,bestAc-K>1e-9))
assert bestF<=K+1e-9 and bestAc<=K+1e-9
