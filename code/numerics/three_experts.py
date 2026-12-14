"""Numerical worst-case regret of a simple rule for three forecasters (Section 6.1).

The rule averages two plug-in Bayes updates of the product of odds r, at prior
log-odds +c and -c:  G(r) = [sigma(log r - c) + sigma(log r + c)] / 2.
(For two forecasters, c = log(3 + 2*sqrt(2)) gives the minimax rule F.)

For any rule of r alone, Lemma 1 of the paper reduces the worst regret at prior p
to the concave envelope at p of g(q) = (G(odds(p)^(n-1) * odds(q)) - q)^2, that is,
the maximum over two-point laws {q_lo, q_hi} with mean p.  This script
  1. chooses c by minimising a grid estimate of the worst regret,
  2. evaluates the worst regret for that c on a fine grid, and
  3. refines the best grid point by continuous local maximisation over (p, q_lo, q_hi).
Every value is a regret actually attained by an explicit experiment, hence a valid
LOWER estimate of this rule's worst case; the grid makes it plausible, not proved,
that the supremum is not much larger.  The result is therefore a numerical upper
estimate for the minimax regret R_3, not a certified bound.
Requires numpy and scipy.  Run:  python3 -B three_experts.py
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit, logit

N = 3
K = (5 * 5 ** 0.5 - 11) / 8


def rule(s, c):
    return 0.5 * (expit(s - c) + expit(s + c))


def worst_grid(c, n_prior, n_q, n=N):
    """Grid maximum of the regret over priors p <= 1/2 and two-point posterior laws."""
    lam = np.linspace(-7.0, 0.0, n_prior)
    q = np.concatenate([[0.0], expit(np.linspace(-16, 16, n_q)), [1.0]])
    with np.errstate(divide="ignore"):
        lq = np.log(q) - np.log1p(-q)
    best = (0.0, None)
    for L in lam:
        p = expit(L)
        g = (rule((n - 1) * L + lq, c) - q) ** 2
        lo, hi = q <= p, q >= p
        ql, gl, qh, gh = q[lo], g[lo], q[hi], g[hi]
        den = qh[None, :] - ql[:, None]
        w = np.where(den > 0, (qh[None, :] - p) / np.where(den > 0, den, 1.0), 0.0)
        val = np.where(den > 0, w * gl[:, None] + (1 - w) * gh[None, :], 0.0)
        i, j = np.unravel_index(np.argmax(val), val.shape)
        if val[i, j] > best[0]:
            best = (float(val[i, j]), (float(p), float(ql[i]), float(qh[j])))
    return best


def regret_two_point(p, ql, qh, c, n=N):
    """Exact regret of the experiment: one forecaster's posterior is ql or qh (mean p), others learn nothing."""
    if not (0 <= ql < p < qh <= 1):
        return 0.0
    w = (qh - p) / (qh - ql)
    L = logit(p)
    def g(q):
        if q == 0.0 or q == 1.0:
            return 0.0
        return (rule((n - 1) * L + logit(q), c) - q) ** 2
    return w * g(ql) + (1 - w) * g(qh)


def refine(c, start):
    p, ql, qh = start
    x0 = np.array([logit(p), logit(max(ql, 1e-12)), logit(min(qh, 1 - 1e-12))])
    f = lambda x: -regret_two_point(expit(x[0]), expit(x[1]), expit(x[2]), c)
    res = minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-15, "maxiter": 20000})
    # also allow the low point at zero (revealing report)
    f0 = lambda x: -regret_two_point(expit(x[0]), 0.0, expit(x[1]), c)
    res0 = minimize(f0, x0[[0, 2]], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-15, "maxiter": 20000})
    return max(-res.fun, -res0.fun)


if __name__ == "__main__":
    # sanity check: n = 2 with c = log(3 + 2 sqrt 2) reproduces K
    c2 = float(np.log(3 + 2 * 2 ** 0.5))
    v2, a2 = worst_grid(c2, 141, 801, n=2)
    assert abs(v2 - K) < 2e-5, v2
    print("n=2 check: grid worst regret of F %.6f (K = %.6f)" % (v2, K))
    opt = minimize_scalar(lambda c: worst_grid(c, 71, 401)[0], bounds=(1.0, 4.5), method="bounded",
                          options={"xatol": 1e-3})
    c = round(float(opt.x), 3)
    v, arg = worst_grid(c, 351, 2001)
    vr = refine(c, arg)
    assert vr >= v - 1e-12
    print("n=3: chosen c = %.3f (prior odds exp(+-c), i.e. priors %.4f and %.4f)" % (c, expit(-c), expit(c)))
    print("n=3: fine-grid worst regret %.5f at prior %.4f; locally refined %.5f" % (v, arg[0], vr))
    print("n=3: certified lower bound for R_3 (Table 4) 0.023104; plain-mean upper bound 1/9 = 0.111111")
