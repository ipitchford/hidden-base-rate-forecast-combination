"""Independent reconstruction of Kong, Wang & Wang (arXiv:2406.13490v1) Table 3.
Run python3 reconstruct.py /path/to/data.txt, requires NumPy.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import sys
import csv
import itertools
import hashlib
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np

BLOB = 'd1ba8a17ba552ce49e7be8724361c1ce3e02d404'
RULES = ['F','arithmetic','average_prior','geometric_odds','logit_5168'] + ['KWW_'+str(i) for i in range(1,10)]
MODES = ['pair_drop','half','event_drop','event_renorm','signal_mean']
GIVEN = dict(zip(RULES[5:]+['average_prior','arithmetic'],
                 zip((882,853,823,793,762,731,702,675,652,638,627),
                     (2929,2863,2792,2714,2630,2539,2443,2341,2269,2203,2155))))


def require(ok):
    if not ok:
        raise ArithmeticError('unexpected input or inconsistent intermediate result')


def read(path):
    raw = path.read_bytes()
    require(hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==BLOB)
    records = defaultdict(dict)
    lines = raw.decode().splitlines()
    require(lines[0].split()==['taskID','subjectID','prediction','mu','numLeft','numRight','signal','reactionTime'])
    for line in lines[1:]:
        task, sid, report, mu, left, right, colour, _ = line.split()
        k,a,b = (int(v)//10 for v in (mu,left,right))
        require((k*10,a*10,b*10)==tuple(map(int,(mu,left,right))))
        require(all(1<=v<=9 for v in (k,a,b)))
        require(colour in ('red','blue') and task==f'T{k}{a}{b}{colour[0]}')
        pair = records[k,a,b,int(sid)]
        require(colour not in pair and 0<=int(report)<=100)
        pair[colour]=int(report)
    counts = Counter(i for k,a,b,i in records)
    cells = Counter((k,a,b) for k,a,b,i in records)
    require(set(counts.values())=={30} and len(cells)==729 and min(cells.values())>=2)
    require(all(len(v)==2 for v in records.values()))
    print(f'{len(lines)-1} elicited reports, {len(counts)} participants, {len(cells)} cases, {min(cells.values())} to {max(cells.values())} participants per case')
    return np.array(sorted((k,a,b,i,v['red'],v['blue']) for (k,a,b,i),v in records.items()))


def lookup():
    # Index by integer report percentages. A contradictory pair is flagged separately.
    x,y = np.indices((101,101))
    m,n = x*y,(100-x)*(100-y)
    bad = (m+n==0)
    t = (x+y)/200
    def ratio(p,q):
        return np.divide(p,p+q,out=np.full_like(t,.5),where=(p+q)!=0)
    def kww(i):
        if i<5:
            return ratio(m*t**(1-i/5),n*(1-t)**(1-i/5))
        if i==5:
            return ratio(m,n)
        return ratio(m*(1-t)**(i/5-1),n*t**(i/5-1))
    # KWW with i>5 is 0/0 at equal certainties. Use the continuous limits.
    data = np.array([ratio(m*(m+3*n),n*(n+3*m)),t,kww(10),
                     ratio(np.sqrt(m),np.sqrt(n)),ratio(m**.5168,n**.5168)]
                    + [kww(i) for i in range(1,10)])
    data[:,0,0] = 0
    data[:,100,100] = 1
    require(np.all(np.isfinite(data)) and np.allclose(data,1-data[:,::-1,::-1],atol=1e-13,rtol=0))
    require(bad.sum()==2 and np.all(data[:,bad]==.5))
    return data.reshape(len(RULES),-1),bad.ravel()


def group(k, rows, table, invalid):
    # Each channel is labelled by its pair of conditional red rates.
    _,a,b,sid,red,blue = rows.T
    channel=9*(a-1)+(b-1)
    left,right=np.nonzero((channel[:,None]<=channel[None,:]) & (sid[:,None]!=sid[None,:]))
    index=81*channel[left]+channel[right]
    counts=np.bincount(index,minlength=81*81)
    used=np.nonzero(counts)[0]
    require(len(used)==3321)
    def avg(total,divisor):
        require((divisor[used]>0).all())
        return total[used]/divisor[used]
    def grouped(vals):
        return np.bincount(index,weights=vals,minlength=81*81)
    # Event-specific true posterior and mass. Every possible signal pair enters.
    events = []
    badcount = np.zeros(len(index),dtype=int)
    retained = np.ones(len(index))
    check = np.zeros(len(index),dtype=int)
    for (a1,b1,x),(a2,b2,y) in itertools.product(((a,b,red),(10-a,10-b,blue)), repeat=2):
        u=k*a1[left]*a2[right]
        v=(10-k)*b1[left]*b2[right]
        check += u+v
        w=(u+v)/1000
        target=u/(u+v)
        addr=101*x[left]+y[right]
        bad=invalid[addr]
        badcount += bad
        retained -= w*bad
        events.append((w,target,addr,bad))
    require(np.all(check==1000))
    keep=badcount==0
    m_pair = grouped(keep)
    active=retained>1e-10
    m_active = grouped(active)
    out = []
    for lookup_rule in table:
        score = np.zeros_like(retained)
        drop = np.zeros_like(retained)
        per_signal = np.zeros(len(used))
        for w,z,addr,bad in events:
            score_i=w*(lookup_rule[addr]-z)**2
            score += score_i
            valid = score_i*(~bad)
            drop += valid
            per_signal += avg(grouped(valid),grouped(~bad))
        norm = np.divide(drop,retained,out=np.zeros_like(drop),where=active)
        out.append([avg(grouped(score*keep),m_pair),avg(grouped(score),counts),
                    avg(grouped(drop),counts),avg(grouped(norm),m_active),per_signal])
    labels=np.stack([np.full(len(used),k),1+used//729,1+used//81%9,1+used%81//9,1+used%9],axis=1)
    audit = np.array([len(index),np.sum(~keep),badcount.sum(),np.sum(~active),
                      np.sum(channel[left]==channel[right]),np.sum(m_pair<counts)])
    return np.array(out),labels,audit


def model_round(labels,tab,step):
    # The same design with exact Bayesian reports rounded to integer multiples
    # of 'step' percentage points. Round nearest, breaking exact ties to even.
    k,a,b,c,d = labels.T
    def quantise(u,v):
        q,r = np.divmod(100*u,step*(u+v))
        denom = step*(u+v)
        up = (2*r>denom) | ((2*r==denom) & (q%2==1))
        return step*(q+up)
    score = 0
    for (A,B),(C,D) in itertools.product(((a,b),(10-a,10-b)),((c,d),(10-c,10-d))):
        x,y = quantise(k*A,(10-k)*B), quantise(k*C,(10-k)*D)
        u,v = k*A*C,(10-k)*B*D
        score += ((u+v)/1000)*(tab[:,101*x+y]-u/(u+v))**2
    return score


def main(path):
    data = read(path)
    tab,invalid = lookup()
    results=[group(k,data[data[:,0]==k],tab,invalid) for k in range(1,10)]
    risk = np.concatenate([entry[0] for entry in results],axis=-1)
    labels=np.concatenate([entry[1] for entry in results],axis=0)
    audit = np.sum([entry[2] for entry in results],axis=0)
    print('Assignments, contradictory assignments, contradictory events, empty after exclusions, same-channel assignments, affected structures')
    print(audit)
    require(risk.shape==(len(RULES),len(MODES),29889) and np.isfinite(risk).all())
    print('mode,rule,mean,maximum,published_mean,published_maximum,k,a,b,c,d')
    writer=csv.writer(sys.stdout,lineterminator='\n')
    for m, mode in enumerate(MODES):
        for i,rule in enumerate(RULES):
            row=risk[i,m,:]
            values=[f'{v/10000:.4f}' for v in GIVEN[rule]] if rule in GIVEN else ['','']
            writer.writerow([mode,rule,f'{row.mean():.10f}',f'{row.max():.10f}',*values,*labels[row.argmax()]])
    for step in (1,5,10):
        rounded = model_round(labels,tab,step)
        for i, rule in enumerate(RULES):
            row=rounded[i]
            writer.writerow([f'rounded_{step}',rule,f'{row.mean():.10f}',f'{row.max():.10f}','','',*labels[row.argmax()]])


if __name__=='__main__':
    main(Path(sys.argv[1]))
