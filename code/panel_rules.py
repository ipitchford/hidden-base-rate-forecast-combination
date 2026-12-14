"""Large-panel constructions from the accompanying paper (standard library only).

These functions implement the rules used in the proofs about many forecasters.
They are PROOF DEVICES, not recommended forecasting tools: their guarantees are
asymptotic (or, for adjusted_mean and panel100, finite but close to the trivial
value 1/4), and at small panels they can return extreme or coarse values.
Read Section 6 and 7 of the paper before using any of them.

All inputs are probabilities in [0,1].
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from math import fsum, isfinite, log, log1p, tanh

__all__ = ["crowd", "crowd_summary", "adjusted_mean", "panel100", "log_odds_summary_rule"]


def _reports(values, minimum=2):
    xs = []
    for x in values:
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(float(x)) or not 0 <= x <= 1:
            raise ValueError("Expected probabilities in [0,1].")
        xs.append(float(x))
    if len(xs) < minimum:
        raise ValueError("Expected at least %d reports." % minimum)
    return xs


def crowd_summary(n, mean_z, mean_z3):
    """Theorem 11 rule from the count n and the averages of z and z**3, z = 2x-1.

    g = (2-rho)*mean_z + (ell**3/n) * clip(n*(mean_z3 - mean_z**3), ell**1.5),
    ell = 1 + log(n)/10, rho = ell**4/sqrt(n); forecast (1 + clip(g,1))/2.
    Asymptotic guarantee only (n large).
    """
    if not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2")
    if not (-1 <= mean_z <= 1 and -1 <= mean_z3 <= 1):
        raise ValueError("Both summaries must lie in [-1,1].")
    ell = 1 + log(n) / 10
    rho = ell ** 4 / n ** 0.5
    cap = ell ** 1.5
    h = max(-cap, min(cap, n * (mean_z3 - mean_z ** 3)))
    g = (2 - rho) * mean_z + ell ** 3 * h / n
    return (1 + max(-1.0, min(1.0, g))) / 2


def crowd(reports):
    """Theorem 11 rule applied to a list of reports (uses only two averages)."""
    xs = _reports(reports)
    z = [2 * x - 1 for x in xs]
    n = len(z)
    return crowd_summary(n, fsum(z) / n, fsum(a ** 3 for a in z) / n)


def adjusted_mean(reports, identical=False):
    """Best-possible correction of the plain mean (Theorem 15).

    Heterogeneous panels: slope a = 2n/(n+1) about 1/2, exact for odd n >= 101
    and within 2^(1-n//16)/(4(n+1)^2) for even n >= 100 (raises for n < 100).
    identical=True uses slope 2 - n**(-1/16) (asymptotic construction only).
    """
    xs = _reports(reports)
    n = len(xs)
    if not identical and n < 100:
        raise ValueError("The heterogeneous guarantee is proved for n >= 100 only; use the plain mean below that.")
    a = 2 - n ** (-1 / 16) if identical else 2 * n / (n + 1)
    return max(0.0, min(1.0, 0.5 + a * (fsum(xs) / n - 0.5)))


def panel100(reports):
    """Proposition 16 rule for exactly 100 reports, averaged over the order of reports.

    Mix 0.997 of the adjusted mean with 0.003 of the share of extreme reports
    (<= 0.015 or >= 0.985) that point to the event.  Averaging the paper's
    fixed-order rule over all orders gives this formula; by convexity of
    squared loss the same guarantee (regret < 0.2400) holds.
    """
    xs = _reports(reports, 100)
    if len(xs) != 100:
        raise ValueError("Rule designed for exactly 100 reports.")
    base = adjusted_mean(xs)
    lo = sum(1 for x in xs if x <= 0.015)
    hi = sum(1 for x in xs if x >= 0.985)
    if lo + hi == 0:
        return base
    return 0.997 * base + 0.003 * hi / (lo + hi)


def log_odds_summary_rule(reports):
    """Theorem 12 rule: uses only the sum of report log-odds (n >= 3).

    Forecast 1/2 + clip(c*tanh(W/2), 1/4) with W the mean log-odds and
    c = 1 - 1/log(n)^2.  Its outputs never leave [1/4, 3/4]; it shows what the
    log-odds summary can guarantee in the worst case and is not a practical rule.
    """
    xs = _reports(reports, 3)
    n = len(xs)
    if 1.0 in xs and 0.0 in xs:
        return 0.5
    if 1.0 in xs:
        t = 1.0
    elif 0.0 in xs:
        t = -1.0
    else:
        t = tanh(fsum(log(x) - log1p(-x) for x in xs) / (2 * n))
    return 0.5 + min(0.25, max(-0.25, (1 - 1 / log(n) ** 2) * t))


if __name__ == "__main__":
    import random
    rnd = random.Random(20261214)
    for _ in range(2000):
        n = rnd.choice([3, 7, 100, 101, 250])
        xs = [rnd.random() for _ in range(n)]
        ys = [1 - x for x in xs]
        for f in (crowd, log_odds_summary_rule):
            assert abs(f(xs) + f(ys) - 1) < 1e-12
        if n >= 100:
            assert abs(adjusted_mean(xs) + adjusted_mean(ys) - 1) < 1e-12
        if n == 100:
            assert abs(panel100(xs) + panel100(ys) - 1) < 1e-12
            # order independence
            zs = xs[:]
            rnd.shuffle(zs)
            assert abs(panel100(xs) - panel100(zs)) < 1e-12
    print("panel_rules.py: state symmetry and order independence checked on 2,000 random panels.")
