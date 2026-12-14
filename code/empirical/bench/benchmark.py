"""Offline finite-design benchmark. Run with Python 3.10+ without -O."""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent
S = 10**22                 # forecast and squared-error resolution
BASE = 1000 * S            # total regret resolution
RULES = ("F", "arithmetic", "average_prior", "geometric_odds", "logit_5168",
         *(f"KWW_{i}" for i in range(1,10)))
DIGITS = range(1, 10)
CASES = tuple(product(DIGITS, repeat=2))


def odds(x):
    return x / (1-x)


def prob(m):
    return m / (1+m)


def bracket(z):
    """Floor and ceiling in units of 1/S."""
    return (z.numerator*S // z.denominator, -(-z.numerator*S // z.denominator))


@lru_cache(None)
def root_prob(a, b, n):
    """Enclose the forecast whose odds are (a/b)^(1/n) on a fixed lattice."""
    if n == 1:
        return bracket(Q(a, a+b))
    if a == b:
        return (S//2, S//2)
    if a > b:
        lo, hi = root_prob(b, a, n)
        return S-hi, S-lo
    # Decimal proposes an enclosure. Only exact integer comparisons certify it.
    with localcontext() as ctx:
        ctx.prec = 50
        r = (Decimal(a)/Decimal(b)) ** (Decimal(1)/n)
        guess = int(r*S/(1+r))
    def cmp(k):
        return b*k**n - a*(S-k)**n
    lo = max(0, guess-1)
    hi = min(S, guess+2)
    if cmp(lo)>0 or cmp(hi)<0:
        lo, hi = 0, S
    while hi-lo > 1:
        k = (lo + hi)//2
        if cmp(k) > 0:
            hi = k
        else:
            lo = k
    assert 0 <= lo <= hi <= S and cmp(lo) <= 0 <= cmp(hi)
    return lo, hi


def from_pow(v, n):
    return root_prob(v.numerator, v.denominator, n)


@lru_cache(None)
def forecasts(x, y):
    """Forecast intervals. All inputs in this design are interior."""
    t = (x+y)/2
    m = odds(x)*odds(y)
    f = m*(m+3)/(m*m + 6*m + 1)
    a = prob(m/odds(t))
    assert a == x*y*(2-x-y)/(x*(1-x)+y*(1-y))
    # The odds of KWW_i are m * odds(t)^(1-i/5).
    return (bracket(f), bracket(t), bracket(a), from_pow(m, 2),
            from_pow(m**323, 625),
            *(from_pow(m**5 * odds(t)**(5-i), 5) for i in DIGITS))


def regret(k, case1, case2):
    """Regret intervals in integer units 1/BASE. k and cases are in tenths."""
    L, H = [0]*len(RULES), [0]*len(RULES)
    one = total = 0
    for s, t in product((0,1), repeat=2):
        a,b = case1 if s else (10-case1[0],10-case1[1])
        c,d = case2 if t else (10-case2[0],10-case2[1])
        u,v = k*a*c, (10-k)*b*d
        w = u+v
        one += u
        total += w
        x = Q(k*a,k*a+(10-k)*b)
        y = Q(k*c,k*c+(10-k)*d)
        assert odds(x)*odds(y) / odds(Q(k,10)) == Q(u,v)
        for j,(lo,hi) in enumerate(forecasts(min(x,y),max(x,y))):
            # The target u/w may lie inside the forecast interval.
            p, q = w*lo-S*u, w*hi-S*u
            near, far = max(p,-q,0), max(abs(p),abs(q))
            # BASE*(w/1000)*(forecast-u/w)^2 is bounded exactly.
            L[j] += near*near // (S*w)
            H[j] += -(-far*far // (S*w))
    assert total == 1000 and one == 100*k
    assert all(0 <= l <= h <= BASE and h-l <= 2100 for l,h in zip(L,H))
    return tuple(zip(L,H))


def shown(lo,hi,den=BASE,digits=12):
    """Nearest decimal, ties to even. Certify both endpoints round alike."""
    p = 10**digits
    r = round(Q(lo*p,den))
    assert r == round(Q(hi*p,den)), (lo,hi,den,digits)
    return f"{r//p}.{r%p:0{digits}d}"


def write(name, rows):
    with (ROOT/name).open('w',newline='', encoding='utf8') as f:
        csv.writer(f,lineterminator='\n').writerows(rows)


def main():
    if not __debug__:
        raise RuntimeError("Run without optimisation to keep certificate checks enabled")
    groups = {name: [] for name in ('all','same_channel','different_channels',
                                     'both_informative','ordered')}
    for k in DIGITS:
        for (a,b),(c,d) in combinations_with_replacement(CASES, 2):
            row = (k,a,b,c,d), regret(k,(a,b),(c,d))
            groups['all'].append(row)
            groups['ordered'].append(row)
            if (a,b) == (c,d):
                groups['same_channel'].append(row)
            else:
                groups['different_channels'].append(row)
                groups['ordered'].append(row)
            if a!=b and c!=d:
                groups['both_informative'].append(row)
    sizes = [len(g) for g in groups.values()]
    assert sizes == [29889,729,29160,23652,59049], sizes
    table = [('group','N','rule','mean','maximum','k','a','b','c','d')]
    audit = [('rule','mean_4dp','max_4dp','G1_mean','G1_max','agreement')]
    # KWW Table G1, Bayesian posterior columns only. Integers in 10^-4 units.
    g1 = dict(zip((*RULES[5:],'average_prior','arithmetic'),
                  zip((225,205,184,163,141,120,100,83,73,76,91),
                      (488,450,411,371,330,289,254,237,221,210,400))))
    for group, rows in groups.items():
        n = len(rows)
        for j, rule in enumerate(RULES):
            lows, highs = zip(*(vals[j] for _,vals in rows))
            avg = sum(lows), sum(highs)
            top = max(lows), max(highs)
            # A reproducible row reaching the displayed maximum to 12 places.
            witness, vals = rows[lows.index(top[0])]
            assert shown(*vals[j]) == shown(*top)
            table.append((group,n,rule,shown(*avg,BASE*n),shown(*top),*witness))
            if group=='all' and rule in g1:
                obs = shown(*avg,BASE*n,4), shown(*top,BASE,4)
                exp = tuple(f"0.{v:04d}" for v in g1[rule])
                audit.append((rule,*obs,*exp,obs==exp))
    write('summary.csv',table)
    write('G1-check.csv',audit)
    examples = [('x','y',*RULES[:5],"KWW_9")]
    for a,b in ((70,70),(90,90),(90,20),(80,30),(90,10),(50,50),(80,50),(95,10)):
        x, y = Q(a,100), Q(b,100)
        vals = forecasts(x,y)
        examples.append((shown(*bracket(x),S,2),shown(*bracket(y),S,2),
                         *(shown(*l_h,S) for l_h in (*vals[:5],vals[-1]))))
    write('examples.csv',examples)
    matches = sum(row[-1] for row in audit[1:])
    print(f"Checked {sizes[0]} distinct design pairs. {matches}/11 Table G1 rules match at four decimals for both mean and maximum.")
    print("Rebuilt summary.csv, G1-check.csv and examples.csv.")
    assert matches==11


if __name__ == '__main__':
    main()
