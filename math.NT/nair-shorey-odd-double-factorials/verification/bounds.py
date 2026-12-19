"""Directed rational bounds. Adapted from Quanxi Ju, abc-cubic-certificate.
See LICENSE-Ju.txt for the original MIT license.

All logarithms in inequalities are bounded by rational intervals, and all
printed bounds use exact rational directed rounding. Python 3.10+, standard library.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import isqrt


def primes_up_to(n):
    composite = [False] * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if not composite[p]:
            for multiple in range(p * p, n + 1, p):
                composite[multiple] = True
    return [p for p in range(2, n + 1) if not composite[p]]


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def fmt_down(x, digits=10):
    """Format rational x rounded down (toward -infinity) to fixed decimal places."""
    x = Q(x)
    scale = 10**digits
    n = (x.numerator * scale) // x.denominator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // scale}.{n % scale:0{digits}d}"


def fmt_up(x, digits=10):
    """Format rational x rounded up (toward +infinity) to fixed decimal places."""
    x = Q(x)
    scale = 10**digits
    n = -((-x.numerator * scale) // x.denominator)
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // scale}.{n % scale:0{digits}d}"


def small_log(x):
    """1 <= x <= 2. Lower bound from 20 terms, upper via geometric tail."""
    check(1 <= x <= 2, "range reduction")
    z = (x-1)/(x+1)
    total = 2*sum(z**j/j for j in range(1, 40, 2))
    return total, total + 2*z**41/(41*(1-z*z))


@lru_cache(None)
def logs(x):
    x = Q(x)
    check(x > 0, "logarithm")
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**k:
        k -= 1
    lo, hi = small_log(x/Q(2)**k)
    a, b = small_log(Q(2))
    lo += min(k*a, k*b)
    hi += max(k*a, k*b)
    # Round outwards to keep denominators small.
    scale = 10**18
    return Q((lo*scale)//1, scale), Q(-((-hi*scale)//1), scale)


def low(x):
    return logs(x)[0]


def high(x):
    return logs(x)[1]


def F(x, upper):
    return 0 if not x else x*logs(x)[upper]


def gamma_bound():
    def atan(n, terms):
        return sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(terms))
    check(16*atan(5, 6)-4*atan(239, 3) > Q("3.14159"), "pi")
    g = sum(Q(1, i) for i in range(1, 101))-high(100)-Q(1, 200)+low(Q("6.28318"))
    check(g > Q("2.41508"), "Euler constant plus log(2 pi)")
    return Q("2.41508")


def line_integral(lines, left, right):
    """Lower integral of the minimum of a*z+b against dz/z^2."""
    points = [left, right]
    for (a, b), (c, d) in combinations(lines, 2):
        if a != c:
            x = Q(d-b, a-c)
            if left < x < right:
                points.append(x)
    points.sort()
    total = Q(0)
    for l, h in zip(points, points[1:]):
        if l == h:
            continue
        a, b = min(lines, key=lambda pair: pair[0]*(l+h) + 2*pair[1])
        total += a * (low(h/l) if a >= 0 else high(h/l)) + b*(1/l-1/h)
    return total
