"""Tabulate Gaussian lower bounds, proxies and a three-term approximation.

Run with Python 3 and mpmath. Produces CSV on standard output.
These numerical checks use high precision, not verified interval enclosures.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
import csv
import sys
from functools import lru_cache
import mpmath as mp

mp.mp.dps = 38
sizes = (2, 3, 5, 10, 20, 50, 100, 1000, 10**4, 10**6, 10**9, 10**12)

# Gauss-Legendre on intervals resolving the peak for large t.
nodes, weights = mp.gauss_quadrature(48, 'legendre')
quadrature = []
for lo, hi in ((0, 1), (1, 2), (2, 4), (4, 8), (8, 16)):
    for z, w in zip(nodes, weights):
        x = (lo + hi + z*(hi-lo))/2
        mass = (hi-lo)*w*mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
        quadrature.append((mp.sqrt(2)*x, mass))

@lru_cache(None)
def normal(t, derivative=False):
    """B(t), or -B'(t). The heat equation gives the cubic sech formula."""
    if t == 0:
        return mp.mpf('0.5') if derivative else mp.mpf('0.25')
    a = mp.sqrt(t)
    h = mp.fsum(w * mp.sech(a*z)**(3 if derivative else 1) for z, w in quadrature)
    return mp.exp(-t)*h/(2 if derivative else 4)

def fourier(t, derivative):
    """Independent adaptive quadrature via the Fourier transform of sech."""
    def integrand(w):
        l = 1 + w*w
        return mp.exp(-t*l)*mp.sech(mp.pi*w/2)*(l if derivative else 1)
    return mp.quad(integrand, [0, 1, 4, mp.inf])/4

def stationary(n, proxy):
    """Solve on a bracket, using the sign of the derivative at the boundary."""
    k = 4*mp.mpf(n)/(n+1)**2
    if proxy and n <= 4:
        return mp.mpf('0')
    def log_ratio(t):
        numerator = normal(t, True)
        denominator = mp.mpf(2)/n if proxy else k*normal(k*t, True)
        return mp.log(numerator/denominator)
    right = 2*mp.log(n)+2
    assert log_ratio(0) > 0 and log_ratio(right) < 0
    t = mp.findroot(log_ratio, (0, right), solver='anderson', tol=mp.mpf('1e-26'))
    assert 0 < t < right and abs(log_ratio(t)) < mp.mpf('1e-23')
    return t

def row(n):
    k = 4*mp.mpf(n)/(n+1)**2
    t = stationary(n, False)
    u = stationary(n, True)
    exact = normal(k*t) - normal(t)
    proxy = mp.mpf('0.25') - normal(u) - 2*u/n
    L = mp.log(n)
    asymptotic = mp.mpf('0.25') - (2*L-mp.log(L)+2*mp.log(mp.sqrt(mp.pi)/16)+2)/n
    error = max(abs(normal(v, d)/fourier(v, d)-1)
                for v in (k*t, t, u) for d in (False, True))
    assert error < mp.mpf('1e-20')
    assert 0 <= proxy <= exact < mp.mpf('0.25')
    fields = (t, exact, u, proxy, asymptotic, n*(mp.mpf('0.25')-exact))
    return [n] + [mp.nstr(x, 18) for x in fields] + [mp.nstr(error, 4)]

if __name__ == '__main__':
    output = csv.writer(sys.stdout, lineterminator='\n')
    output.writerow(('n', 'tau_gauss', 'gaussian_bound', 'tau_proxy', 'proxy_bound',
                     'three_term_approximation', 'n_times_gaussian_deficit',
                     'max_relative_quadrature_difference'))
    for n in sizes:
        output.writerow(row(n))
        sys.stdout.flush()
