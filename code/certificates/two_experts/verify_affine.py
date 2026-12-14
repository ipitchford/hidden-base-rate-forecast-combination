#!/usr/bin/env python3
"""Verify the affine log-odds lower bound using exact arithmetic.

Run with Python 3.8 or later. No third-party dependencies. The two independent
sign checks certify positivity on (0, m] and [m, infinity). The final upper
check concerns only the four specified information structures.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")

from fractions import Fraction as Q
from math import comb


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def verify_pair_identity():
    """Polynomial identity in w, d, v^2, by exact grid interpolation.

    After clearing the denominator the degrees are at most 6, 2, 2.
    The expressions below are polynomials even at w^2*v^2 = 1.
    """
    for w in range(-3, 4):
        for d in range(-1, 2):
            for V in range(3):
                den = 1 - w*w*V
                lhs = ((w*(1-V) - d*den)**2 + V*(1-w*w)**2
                       - (w-d)**2*den**2)
                rhs = ((1-w*w)*V *
                       (1-3*w*w+2*w*d+V*(w*w*(1-w*w)+2*w**3*(w-d))))
                check(lhs == rhs, "pair identity failed")


def verify():
    verify_pair_identity()
    t, r, k = Q(35, 8), Q(11, 10), 81
    mu, u = t/(1+t), r**k
    low, high = r/(r+t), u/(u+t)
    p = (high-mu)/(high-low)
    W = Q(225984, 10**7)
    m, n = Q(65657, 62500), 2*k+2
    check(0 < low < mu < high < 1 and low == Q(44, 219), "posterior order")
    check(p*low+(1-p)*high == mu and 0 < p < 1, "prior")
    check(t*low/(1-low) == r and t*high/(1-high) == u, "odds products")
    check((8*W+11)**2 > 125 and W > 0, "W must exceed L")
    check(Q(-3, 5) < 2*low-1 < 0, "low target bound")
    check((1-p)*(high-Q(1, 2))**2 > Q(19, 100), "small x")
    check(p*(Q(2, 3)-low)**2/2 > Q(25, 1000), "large x")
    check(p*(Q(53, 103)-low)**2 > Q(227, 10000) > W, "middle x")
    top = Q(53, 50)**k
    check(top/(1+top) < high, "high target bound")
    print("Pair identity, signal law and all scalar comparisons passed.")

    def coefficients(y):
        return y*y, -2*y*(1-y), (1-y)**2

    A, H, B = coefficients(low), coefficients(high), (1, 2, 1)
    c = {i+k*j: (p*A[i]*B[j] + (1-p)*B[i]*H[j] - W*B[i]*B[j])
         for i in range(3) for j in range(3)}
    check(len(c) == 9 and max(c) == n, "sparse polynomial support")
    for j in range(n+1):
        right = sum(v*comb(i, j)*m**(i-j) for i, v in c.items() if i >= j)
        left = sum(v*comb(n-i, j)*m**i for i, v in c.items() if n-i >= j)
        check(right > 0, f"nonpositive coefficient {j} on [m,infinity)")
        check(left > 0, f"nonpositive coefficient {j} on (0,m]")
    print(f"Both transformed polynomials have {n+1} positive coefficients.")

    def objective(x):
        return p*(x/(1+x)-low)**2+(1-p)*(x**k/(1+x**k)-high)**2

    # Confirm the cleared polynomial against the objective at n+1 points.
    for j in range(n+1):
        x = Q(j, 127)
        check(sum(v*x**i for i, v in c.items()) ==
              (1+x)**2*(1+x**k)**2*(objective(x)-W),
              f"polynomial identity at {x}")
    upper = Q(22598413, 10**9)
    check(1 < m < Q(53, 50), "split point")
    check(W < objective(m) < upper, "mixture upper witness")
    check(upper-W == Q(13, 10**9), "mixture bracket width")
    print("Worst-case regret of every affine log-odds rule exceeds 0.0225984.")
    print("Four-structure mixture optimum lies in (0.0225984, 0.022598413).")


if __name__ == "__main__":
    verify()
