"""Participant sensitivity of F minus arithmetic mean and other contrasts.
Run python influence.py /path/to/data.txt from this folder. NumPy only.
No individual observations or identifiers are written. All 0/100 conflicts go to 1/2.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from pathlib import Path
from hashlib import sha256
import sys, csv
from collections import defaultdict
import numpy as np

digest='7ecfcaa45022d8a49818eb34c91fbb7d897dff76908ec61c117d8d2e55b207de'
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()==digest
data=defaultdict(dict)
for row in raw.decode().splitlines()[1:]:
    task,i,x,p,l,r,s,rt=row.split()
    i,x,p,l,r=map(int,(i,x,p,l,r))
    assert (i,s) not in data[p,l,r]
    data[p,l,r][i,s]=x
assert len(data)==729
methods=['F','arithmetic','average_prior','logit_5168','geometric_odds']
K=len(methods)
i,j=np.indices((101,101))
x=i/100
y=j/100
u=x*y
v=(1-x)*(1-y)
a=(x+y)/2
def ratio(r,s):
    return np.divide(r,r+s,out=np.full_like(r,.5),where=r+s>0)
pred=np.stack((ratio(u*(u+3*v),v*(v+3*u)),a,
    np.where(x==y,x,ratio(u*(1-a),v*a)),ratio(u**.5168,v**.5168),ratio(u**.5,v**.5)),axis=-1)
assert np.max(abs(pred+pred[::-1,::-1]-1))<1e-12
def group(key):
    g=data[key]
    ids=sorted(set(i for i,_ in g))
    return np.array(ids)-1,np.array([[g[i,s] for s in ('red','blue')] for i in ids])
results=[]
n=289
influence=np.zeros((n,K))
jack=np.zeros((n,K))
undefined=np.zeros(n,dtype=int)
lost=np.zeros((n,K))
total=0
deficit=0
for p in range(10,100,10):
    cases=sorted(k for k in data if k[0]==p)
    assert len(cases)==81
    for a1,g1 in enumerate(cases):
        i,x=group(g1)
        for g2 in cases[a1:]:
            j,y=group(g2)
            r,c=np.nonzero(i[:,None]!=j[None,:])
            aa,bb=i[r],j[c]
            M=len(r)
            total+=M
            ss=np.zeros((M,K))
            w=0.
            for m in range(2):
                for h in range(2):
                    l1,r1=np.array(g1[1:])/100
                    l2,r2=np.array(g2[1:])/100
                    if m: l1,r1=1-l1,1-r1
                    if h: l2,r2=1-l2,1-r2
                    u=p/100*l1*l2
                    v=(1-p/100)*r1*r2
                    weight=u+v
                    q=u/weight
                    w+=weight
                    ss+=weight*(pred[x[r,m],y[c,h]]-q)**2
            assert abs(w-1)<1e-12 and M
            mean=ss.mean(axis=0)
            results.append([*g1,*g2[1:],M,*mean])
            # For subject i, derivative of the cell-specific weighted mean when
            # the multiplicative weight for i alone is moved up from 1.
            ids,idx,counts=np.unique(np.r_[aa,bb],return_inverse=True,return_counts=True)
            residual=np.zeros((len(ids),K))
            np.add.at(residual,idx,np.vstack([ss-mean,ss-mean]))
            influence[ids]+=residual/M
            valid=counts<M
            jack[ids[valid]]-=residual[valid]/(M-counts[valid,None])
            lost[ids[~valid]]+=mean
            undefined[ids[~valid]]+=1
            if (counts==M).any():deficit+=1
D=len(results)
assert D==29889
print('designs, ordered participant pairs within designs, cells unavailable under at least one deletion',D,total,deficit)
print('participants whose deletion removes a design',np.sum(undefined>0),'most cells lost',undefined.max())
influence/=D
jack/=D
assert abs(influence.sum(axis=0)).max()<1e-10
scores=np.array(results)[:,6:]
with open('participant_sensitivity.csv','w') as o:
    writer=csv.writer(o)
    writer.writerow(['rule','mean','max','mean_minus_arithmetic','dispersion','min_paired_delete_delta','max_paired_delete_delta','design_fraction_better_than_arithmetic','min_post_delete_contrast','max_post_delete_contrast'])
    for z,name in enumerate(methods):
        avg=scores[:,z].mean()
        delta=avg-scores[:,1].mean()
        disp=np.linalg.norm(influence[:,z]-influence[:,1])
        # On deletion compare equally weighted designs that retain pairs in
        # both samples. A missing design is omitted from both sides.
        jd=(jack[:,z]-jack[:,1])*D/(D-undefined)
        post=jd+(D*delta-lost[:,z]+lost[:,1])/(D-undefined)
        vals=(avg,scores[:,z].max(),delta,disp,jd.min(),jd.max(),((scores[:,z]-scores[:,1])< -1e-13).mean(),post.min(),post.max())
        print(name,vals)
        writer.writerow([name,*('%.12f'%q for q in vals)])

