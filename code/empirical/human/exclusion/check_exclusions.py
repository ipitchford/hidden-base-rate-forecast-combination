"""Sensitivity check for the 44 exclusions in Kong, Wang & Wang (2024), Table 3.

Usage: python3 check_exclusions.py /path/to/data.txt > comparison.csv
Requires Python 3.10+ and NumPy. No participant records are written.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

import numpy as np


DIGEST = '7ecfcaa45022d8a49818eb34c91fbb7d897dff76908ec61c117d8d2e55b207de'
# Published entries are encoded in units of 0.0001 in Table 3 column order.
PUBLISHED = dict(zip(
    [f'KWW_{i}' for i in range(1, 10)] + ['average_prior', 'arithmetic'],
    zip([882, 853, 823, 793, 762, 731, 702, 675, 652, 638, 627],
        [2929, 2863, 2792, 2714, 2630, 2539, 2443, 2341, 2269, 2203, 2155])))
RULES = list(PUBLISHED) + ['F', 'geometric_odds', 'logit_5168']


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read_data(path):
    raw = Path(path).read_bytes()
    check(sha256(raw).hexdigest() == DIGEST, 'Unexpected source checksum')
    cases = defaultdict(dict)
    for line in raw.decode().splitlines()[1:]:
        task, person, report, mu, left, right, colour, _ = line.split()
        k, a, b = (int(v) // 10 for v in (mu, left, right))
        check(task == f'T{k}{a}{b}{colour[0]}' and colour in {'red', 'blue'},
              'Unexpected task or colour')
        key = (k, a, b, int(person))
        check(colour not in cases[key] and 0 <= int(report) <= 100, 'Invalid report')
        cases[key][colour] = int(report)
    counts = Counter(key[-1] for key in cases)
    check(len(counts) == 289 and set(counts.values()) == {30}, 'Unexpected panel')
    check(all(len(value) == 2 for value in cases.values()), 'Incomplete colour pair')
    return np.array(sorted((*key, val['red'], val['blue']) for key, val in cases.items()))


def forecast_table():
    """Index valid forecasts by 101*x+y for percentage inputs x and y."""
    x, y = np.indices((101, 101)).reshape(2, -1) / 100.0
    arithmetic = (x+y)/2
    u, v = x*y, (1-x)*(1-y)
    interior = (u > 0) & (v > 0)
    # The four double endpoints are excluded before this table is used.
    # When just one report is an endpoint all rules except arithmetic agree.
    out = np.full((len(RULES), len(x)), np.nan)
    out[:, (u == 0) & (v > 0)] = 0
    out[:, (u > 0) & (v == 0)] = 1
    out[RULES.index('arithmetic')] = arithmetic
    log_product = np.log(u[interior]/v[interior])
    t = arithmetic[interior]
    prior_logit = np.log(t/(1-t))
    for i in range(1, 11):
        # i=10 is the average-prior rule.
        z = log_product + (1-i/5)*prior_logit
        out[i-1, interior] = 1/(1+np.exp(-z))
    m = np.exp(log_product)
    out[RULES.index('F'), interior] = m*(m+3)/(m*m+6*m+1)
    for name, power in [('geometric_odds', .5), ('logit_5168', .5168)]:
        out[RULES.index(name), interior] = 1/(1+np.exp(-power*log_product))
    endpoints = ((x == 0) | (x == 1)) & ((y == 0) | (y == 1))
    out[:, endpoints] = np.nan
    check(np.all(np.isfinite(out[:, ~endpoints])), 'Undefined single endpoint')
    return out


def analyse(k, rows, forecasts):
    _, a, b, person, red, blue = rows.T
    # Rows are sorted by channel and then participant. A strict upper triangle
    # gives a single assignment per unordered pair even on the same channel.
    i, j = np.triu_indices(len(rows), k=1)
    different = person[i] != person[j]
    i, j = i[different], j[different]
    channel = 9*(a-1)+b-1
    pair = 81*channel[i] + channel[j]
    codes, groups = np.unique(pair, return_inverse=True)
    check(len(codes) == 3321, 'Unexpected number of designs at this prior')
    diagonal = channel[i] == channel[j]
    same = np.zeros(len(i), dtype=int)
    opposite = np.zeros_like(same)
    for left, right in product((red, blue), repeat=2):
        x, y = left[i], right[j]
        both = ((x == 0) | (x == 100)) & ((y == 0) | (y == 100))
        same += both & (x == y)
        opposite += both & (x != y)
    drop = (same+opposite) > 0
    counts = Counter(
        assignments=len(i), same_channel=int(diagonal.sum()),
        matching=int((same > 0).sum()), opposite=int((opposite > 0).sum()),
        both_types=int(((same > 0) & (opposite > 0)).sum()),
        excluded=int(drop.sum()), excluded_same_channel=int((drop & diagonal).sum()),
        matching_events=int(same.sum()), opposite_events=int(opposite.sum()),
        affected_designs=len(np.unique(pair[drop])),
    )
    i, j, groups = (arr[~drop] for arr in (i, j, groups))
    n = np.bincount(groups, minlength=len(codes))
    check(n.min() > 0, 'Exclusions emptied at least one design')
    sums = np.zeros((len(RULES), len(codes)))
    total_mass = np.zeros(len(i), dtype=int)
    colours = [(a, b, red), (10-a, 10-b, blue)]
    for (a1, b1, x), (a2, b2, y) in product(colours, repeat=2):
        u, v = k*a1[i]*a2[j], (10-k)*b1[i]*b2[j]
        mass = u+v
        total_mass += mass
        q, weight = u/mass, mass/1000
        address = 101*x[i] + y[j]
        for idx, rule in enumerate(forecasts):
            losses = weight*(rule[address]-q)**2
            sums[idx] += np.bincount(groups, weights=losses, minlength=len(codes))
    check(np.all(total_mass == 1000), 'Colour probabilities do not sum to one')
    check(np.isfinite(sums).all(), 'A double endpoint survived exclusion')
    return counts, sums/n


def main(path):
    data = read_data(path)
    forecasts = forecast_table()
    audit = Counter()
    scores = []
    for k in range(1, 10):
        counts, result = analyse(k, data[data[:, 0] == k], forecasts)
        audit.update(counts)
        scores.append(result)
    risks = np.concatenate(scores, axis=1)
    check(risks.shape == (14, 29889), 'Unexpected output size')
    for key, value in sorted(audit.items()):
        print(f'{key} = {value}', file=sys.stderr)
    check((audit['assignments'], audit['same_channel'], audit['excluded'],
           audit['matching'], audit['opposite'], audit['both_types'],
           audit['excluded_same_channel'], audit['affected_designs'],
           audit['matching_events'], audit['opposite_events']) ==
          (4161284, 51615, 44, 21, 23, 0, 1, 39, 22, 32), 'Count mismatch')
    print('assignments retained =', audit['assignments']-audit['excluded'], file=sys.stderr)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(('rule', 'mean', 'maximum', 'table3_mean', 'table3_maximum',
                     'mean_matches_4dp', 'maximum_matches_4dp'))
    matched = [0, 0]
    for name, losses in zip(RULES, risks):
        values = (losses.mean(), losses.max())
        row = [name, *(f'{x:.10f}' for x in values)]
        if name in PUBLISHED:
            target = [f'{x/10000:.4f}' for x in PUBLISHED[name]]
            match = [f'{x:.4f}' == y for x, y in zip(values, target)]
            for j, yes in enumerate(match):
                matched[j] += int(yes)
            row.extend(target + match)
        else:
            row.extend(['']*4)
        writer.writerow(row)
    print(f'Table 3 matches at 4 decimals = {matched[0]}/11 means, '
          f'{matched[1]}/11 maxima', file=sys.stderr)
    check(matched == [0, 11], 'Unexpected Table 3 comparison')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python3 check_exclusions.py /path/to/data.txt > comparison.csv')
    main(sys.argv[1])
