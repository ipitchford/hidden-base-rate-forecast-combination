"""Exact or high-precision values of scalar constants quoted in the paper's text.

Each line names where the value appears.  Exact checks use SymPy rationals and
algebraic numbers; decimals are printed to the precision quoted in the paper.
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from sympy import Rational as Q, sqrt, Poly, symbols, real_roots, N

s5 = sqrt(5)
K = (5 * s5 - 11) / 8
p_star = (3 - s5) / 4
t_star = s5 - 2
print("K (Theorem 2)", N(K, 12))
print("p_* (Theorem 2)", N(p_star, 10), " t_* = odds(p_*) - check:", (p_star / (1 - p_star) - t_star).simplify() == 0)
assert (p_star / (1 - p_star) - t_star).simplify() == 0

# F as an average of two plug-in Bayes updates at prior odds 3 -+ 2 sqrt 2 (Section 3)
r = symbols("r", positive=True)
F = r * (r + 3) / (r**2 + 6 * r + 1)
a, b = 3 - 2 * sqrt(2), 3 + 2 * sqrt(2)
assert (F - (r / (r + a) + r / (r + b)) / 2).simplify() == 0
print("priors of the two plug-in updates (Section 3)", N(a / (1 + a), 4), N(b / (1 + b), 4))
x, y = Q(3, 5), Q(4, 5)
rr = (x / (1 - x)) * (y / (1 - y))
print("F(0.6, 0.8) (Section 1)", F.subs(r, rr), N(F.subs(r, rr), 4))
assert F.subs(r, rr) == Q(54, 73)

# Proposition 4(b): geometric-odds rule, prior 2/5, reports 6/7 or 2/29 against an uninformative partner at 2/5
p = Q(2, 5)
o = lambda v: v / (1 - v)
def geo(u, v):
    m = sqrt(o(u) * o(v))
    return m / (1 + m)
reg = 0
for rep, w in ((Q(6, 7), Q(21, 50)), (Q(2, 29), Q(29, 50))):
    oracle = rep  # the partner is uninformative, so the full-information posterior is the informative report
    reg += w * (geo(rep, p) - oracle) ** 2
assert Q(21, 50) * Q(6, 7) + Q(29, 50) * Q(2, 29) == p  # calibration: the mean report is the prior
print("Proposition 4 example regret", reg, N(reg, 8), "exceeds K:", bool(reg > K))
assert reg == Q(8336, 368445) and reg > K

# Proposition 8: unequal-forecaster maximum of the average-prior rule
z = symbols("z")
roots = [rt for rt in real_roots(Poly(8*z**5 - 12*z**4 + 17*z**3 - 24*z**2 + 11*z - 1, z))
         if Q(11974820040, 10**11) < rt < Q(11974820041, 10**11)]
assert len(roots) == 1
al = roots[0]
val = (-182*al**4 + 109*al**3 - 300*al**2 + 271*al - 27) / 50
print("Proposition 8 maximum", N(val, 12))
print("Section 4.1: reduction of the unequal worst case by F, percent", N(100 * (1 - K / val), 4))

# Theorem 9: rounding coefficients and costs
c_id = p_star * (Q(1, 2) - p_star) / (1 - p_star)
c_un = (Q(1, 2) - p_star) / (4 * (1 - p_star) ** 2)
print("Theorem 9 coefficients", N(c_id, 6), N(c_un, 6))
for h in (Q(1, 100), Q(5, 100)):
    print("first-order cost at h =", h, N(c_id * h, 3), N(c_un * h, 3),
          "as percent of K", N(100 * c_id * h / K, 3), N(100 * c_un * h / K, 3))
ex = Q(986, 3969) * (Q(3969, 4930) - Q(1, 2)) ** 2
assert ex == Q(1131008, 48917925) and ex > K
print("rounding example", ex, N(ex, 6))
print("claim_values.py: all assertions passed")
