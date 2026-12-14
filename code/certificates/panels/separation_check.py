"""Exact check of the final inequality in Theorem 11(c): (5/28) * Fbound(5/8) > 0.0227 > K.

Fbound(s) = e^{-s} sqrt(pi) / (8 sqrt(s + pi^2/8 - 1)) is the lower bound for -d/dt B(2t)
derived in Appendix G.  We use only 3.14 < pi < 22/7 and e^{-5/8} > 8/15, the latter
from the degree-five Taylor polynomial of e^{5/8} (all later terms are positive, so
e^{5/8} < 15/8 must be checked with an explicit tail bound, done below).
All comparisons are made in exact rational arithmetic after squaring.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from fractions import Fraction as Fr
from math import factorial

s = Fr(5, 8)
# e^{5/8} < sum_{k<=5} s^k/k! + tail, tail <= s^6/6! * 1/(1 - s/7)
partial = sum(s**k / factorial(k) for k in range(6))
tail = s**6 / factorial(6) / (1 - s / 7)
assert partial + tail < Fr(15, 8), "e^{5/8} < 15/8 fails"
e_lo = Fr(8, 15)                          # e^{-5/8} > 8/15
pi_lo, pi_hi = Fr(314, 100), Fr(22, 7)
# lower bound L = (5/28) * e_lo * sqrt(pi_lo) / (8 sqrt(s + pi_hi^2/8 - 1)); show L > 227/10000 by squaring
den_sq = s + pi_hi**2 / 8 - 1
assert den_sq > 0
lhs_sq = (Fr(5, 28) * e_lo / 8) ** 2 * pi_lo / den_sq
assert lhs_sq > Fr(227, 10000) ** 2, "separation bound fails"
# 227/10000 > K = (5 sqrt 5 - 11)/8  <=>  8*0.0227 + 11 > 5 sqrt 5  <=> (8*0.0227+11)^2 > 125
assert (8 * Fr(227, 10000) + 11) ** 2 > 125
print("separation_check.py: (5/28)*Fbound(5/8) > 0.0227 > K verified exactly")
