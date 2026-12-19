"""Search for the integer y=(x+1)/2 in prescribed residue classes."""

from bisect import bisect_left, bisect_right
from math import prod
from common import check, ceildiv


def sums(weights, k, modulus):
    values = [0]
    for w in weights:
        values = [(s+(1-2*j)*w) % modulus for j in range(k) for s in values]
    return values


def exact(moduli, k, lo, hi):
    """Yield every odd x in [lo,hi) satisfying one choice per modulus."""
    Q = prod(moduli)
    L, H = (lo+2)//2, hi//2
    check(1 <= L <= H < Q)
    terms = [(Q//q)*pow(2*(Q//q), -1, q) for q in moduli]
    mid = len(terms)//2
    left = sorted(sums(terms[:mid], k, Q))
    for t in sums(terms[mid:], k, Q):
        for shift in (-t, Q-t):
            low = bisect_left(left, L+shift)
            high = bisect_right(left, H+shift)
            for s in left[low:high]:
                yield 2*(s-shift)-1


def endpoint_checks():
    """Compare the exact search with direct divisibility for short ranges."""
    moduli = (3, 5, 7)
    for k in (2, 3, 4):
        for lo in (1, 5, 6, 62, 63):
            actual = set(exact(moduli, k, lo, 64))
            expected = {x for x in range(lo, 64) if x % 2 and
                        all(any((x+2*j) % q == 0 for j in range(k))
                            for q in moduli)}
            # 63*65 is divisible by all three moduli. The upper y=32 is a hit.
            check(actual == expected and 63 in actual, k, lo)


def exclude(moduli, k, U):
    """Require all choices to miss the necessary closed circular interval."""
    M = 1 << 112
    Q = prod(moduli)
    d = len(moduli)
    radius = ceildiv(M << (U-1), Q) + ceildiv(d*(2*k-3), 2)
    check(Q > (1 << U) and radius*2 < M)
    w = []
    for q in moduli:
        c = pow(2*(Q//q), -1, q)
        w.append((M*c+q//2)//q)
    left = sorted(sums(w[:d//2], k, M))
    left = [left[-1]-M] + left + [left[0]+M]
    for t in sums(w[d//2:], k, M):
        target = (-t) % M
        i = bisect_left(left, target)
        check(left[i]-target > radius and target-left[i-1] > radius, k, U)
