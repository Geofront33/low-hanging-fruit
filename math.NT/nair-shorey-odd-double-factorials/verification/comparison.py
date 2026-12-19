"""Local coefficients at multiplicity 12 in Section 5.7.

Compare Ju, Hexagon 2612.03879v1, Table 3 (D) and Sections 5.4--6.2,
with the profile of Theorem 1.2. This calculation is separate from the
proof of the theorem. All bounds below use rational endpoints.
"""

from fractions import Fraction as Q

from bounds import fmt_down, fmt_up, high, low, primes_up_to
from common import WEIGHTS, check, order
from spectral import D, M, T, Z, bands, mass, s


def ju_profile():
    endpoints = list(map(Q, ("1", "4.72", "5.06", "6.94", "7.28", "11")))
    main = [(a, b, n, 0) for a, b, n in
            zip(endpoints, endpoints[1:], (1, 2, 3, 2, 1))]
    return main + [(Q(12*i+1), Q(12*i+11), 1, i) for i in range(1, 5)]


def pieces(a, b, n, i):
    """Yield the affine pieces of the sum over the two orderings."""
    check(n in (1, 2, 3) and (n == 1 or i == 0))
    center = 12*i+6
    # q = min(z, 2*center-z). Changes of slope occur at the center
    # and, for order 2 or 3, where q equals 11/2 or 5 respectively.
    delta = Q(n-1, 2)
    cuts = {a, b}
    for point in (center-delta, Q(center), center+delta):
        if a < point < b:
            cuts.add(point)
    cuts = sorted(cuts)
    for left, right in zip(cuts, cuts[1:]):
        z = (left+right)/2
        slope, intercept = (1, 0) if z < center else (-1, 2*center)
        q = slope*z+intercept
        if n == 2 and 2*q > 11:
            yield left, right, 0, 11
        elif n == 3 and q > 5:
            yield left, right, slope, intercept+9
        else:
            yield left, right, n*slope, n*intercept-int(n == 3)


def coefficient(profile, slope):
    total = sum(n*mass(a, b) for a, b, n, i in profile)
    degree = sum((12*i+1)*n*mass(a, b) for a, b, n, i in profile)/(12*total)
    rho = 2*slope-degree
    check(rho > 0)
    # First enclose 2 M g(12). The measured flag costs 2 log 2.
    lower, upper = -2*high(2), -2*low(2)
    for a, b, n, i in profile:
        for l, r, u, v in pieces(a, b, n, i):
            t = v*mass(l, r)
            lower += t+u*(low(r/l) if u >= 0 else high(r/l))
            upper += t+u*(high(r/l) if u >= 0 else low(r/l))
    lower, upper = lower/(2*total), upper/(2*total)
    check(lower <= upper)
    if profile == bands:
        check((total, degree, slope) == (M, D, s))
        # The general integrator may subdivide at extra intersections.
        original = (T(12)+Z(0))/2
        check(0 <= upper-original < Q(1, 10**14))
    return (12*slope-upper)/rho, (12*slope-lower)/rho


def run():
    p, a = 2221, 55079
    check(p in primes_up_to(p) and 23*p <= a < 25*p and a < p*p)
    check(order(a, p) == 12 and p > max(b for _, b, _, _ in bands))
    print("v_2221(55079!!) = 12")
    for name, profile, slope, left, right in [
        ("Ju D", ju_profile(), Q("0.10067176"), "1.3249", "1.3250"),
        ("Theorem 1.2", bands, s, "0.2101", "0.2102"),
    ]:
        lo, hi = coefficient(profile, slope)
        check(Q(left) < lo <= hi < Q(right), name)
        print(name, "coefficient at m=12 in",
              "["+fmt_down(lo, 9)+", "+fmt_up(hi, 9)+"]")
    check(Q("0.2102") < Q(WEIGHTS[12], 1000) == Q("0.212"))


if __name__ == "__main__":
    run()
