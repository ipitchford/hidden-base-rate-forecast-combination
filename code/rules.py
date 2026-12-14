"""Two-expert aggregation rules from the accompanying paper (standard library only).

Model assumed by the guarantees: a yes/no event, two forecasters who report
Bayesian probabilities from a common prior (base rate) that the aggregator does
not know, and private evidence that is independent given the outcome.  The
guarantee is worst-case expected squared distance from the forecast of someone
who sees all the evidence; it is not a statement about typical accuracy and does
not hold for arbitrary human judgements.

    from rules import pair, average_prior
    pair(0.6, 0.8)            # 54/73 = 0.739726...
    pair(0.7, 0.7)            # 0.726209...
    average_prior(0.7, 0.7)   # 0.7

Exact reports of 0 or 1 are read literally (the event is then known).  A report
of 0 together with a report of 1 has probability zero under the model; by
default the rules return 0.5 there, or raise ValueError with conflict=None.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from math import fsum, isclose, isfinite, log, log1p, exp

__all__ = ["pair", "average_prior", "regret_scale"]


def _prob(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise TypeError("Expected a probability given as a number.")
    x = float(x)
    if not (isfinite(x) and 0.0 <= x <= 1.0):
        raise ValueError("Expected a probability between 0 and 1.")
    return x


def _endpoint(x, y, conflict):
    if 0.0 in (x, y) and 1.0 in (x, y):
        if conflict is None:
            raise ValueError("One report says the event is certain, the other that it is impossible.")
        return _prob(conflict)
    if 0.0 in (x, y):
        return 0.0
    if 1.0 in (x, y):
        return 1.0
    return None


def pair(x, y, conflict=0.5):
    """Minimax rule F for two conditionally independent forecasters (Theorem 2).

    With r the product of the two reported odds, F = r(r+3)/(r^2+6r+1).
    Equivalently: average the Bayesian updates under prior odds 3-2*sqrt(2)
    and 3+2*sqrt(2) (priors of about 14.6% and 85.4%).
    """
    x, y = _prob(x), _prob(y)
    e = _endpoint(x, y, conflict)
    if e is not None:
        return e
    log_r = fsum((log(x), -log1p(-x), log(y), -log1p(-y)))
    r = exp(-abs(log_r))           # evaluate on the side r <= 1 for accuracy
    f = r * (r + 3) / (1 + r * (6 + r))
    return 1 - f if log_r > 0 else f


def average_prior(x, y, conflict=0.5):
    """Average-prior rule A of Arieli, Babichenko and Smorodinsky (Theorem 6).

    Bayes' rule with the unknown prior replaced by (x+y)/2.  Minimax for two
    conditionally i.i.d. forecasters; worst case about 0.0260 for unequal ones.
    """
    x, y = _prob(x), _prob(y)
    e = _endpoint(x, y, conflict)
    if e is not None:
        return e
    a, b = x * (1 - x), y * (1 - y)
    return (a / (a + b)) * y + (b / (a + b)) * x


def regret_scale(regret):
    """Root-mean-square distance (in probability points) matching a regret value."""
    return 100 * regret ** 0.5


if __name__ == "__main__":
    assert pair(0, 1) == 0.5 and pair(1, 0.6) == 1 and average_prior(0, 0.3) == 0
    assert isclose(pair(0.6, 0.8), 54 / 73, abs_tol=1e-15)
    assert isclose(pair(0.7, 0.7), 0.726209048362, abs_tol=1e-12)
    assert average_prior(0.7, 0.7) == 0.7 or isclose(average_prior(0.7, 0.7), 0.7, abs_tol=1e-15)
    from fractions import Fraction as Fr
    worst = 0.0
    for i in range(1, 100):
        for j in range(1, 100):
            X, Y = Fr(i, 100), Fr(j, 100)
            r = X * Y / ((1 - X) * (1 - Y))
            fe = r * (r + 3) / (r * r + 6 * r + 1)
            ae = X * Y * (2 - X - Y) / (X * (1 - X) + Y * (1 - Y))
            assert isclose(pair(i / 100, j / 100), float(fe), abs_tol=2e-15)
            assert isclose(average_prior(i / 100, j / 100), float(ae), abs_tol=2e-15)
            assert isclose(pair(i / 100, j / 100) + pair(1 - i / 100, 1 - j / 100), 1, abs_tol=1e-14)
    try:
        pair(True, 0.5)
        raise AssertionError("booleans must be rejected")
    except TypeError:
        pass
    print("rules.py: 9,801 interior pairs agree with exact rational formulas; endpoint and symmetry checks pass.")
