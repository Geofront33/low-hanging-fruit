"""All k >= 3 not covered by the dual certificates and the upper tails."""

from math import prod
from functools import lru_cache
from common import MAX_K, SCALE, check, ceildiv, factorial_order, order
from heights import P, LOW, HIGH, height
from congruences import endpoint_checks, exact, exclude

D = 22
orders = {a: [order(a, p) for p in P[:D]] for a in range(3, 2000, 2)}


@lru_cache(None)
def coefficients(b):
    """For every odd j <= b, HIGH[j] <= r v_3(j!!) + c v_p(j!!)."""
    pairs = []
    for i, p in enumerate(P[:D]):
        r = max([0] + [ceildiv(HIGH[j], orders[j][0]) for j in range(3, p, 2)])
        c = max(ceildiv(HIGH[j]-r*orders[j][0], orders[j][i]) for j in range(p, b+1, 2))
        c = max(1, c)
        check(all(HIGH[j] <= r*orders[j][0]+c*orders[j][i] for j in range(3, b+1, 2)))
        pairs.append((r, c))
    return pairs


def short_bands(k, last):
    a = 101
    while a <= last:
        b = min(last, a+2*(a//42))
        Y = max(0, LOW[a]//(k*SCALE)-1)
        top = height(k, a, b)
        while Y < top:
            U = min(top, Y+max(5, a//10))
            yield a, b, Y, U
            Y = U
        a = b+2


def short(k, last):
    bands = tests = hits = 0
    lost = [factorial_order(k-1, p) for p in P[:D]]
    for a, b, Y, U in short_bands(k, last):
        bands += 1
        pairs = coefficients(b)
        m = max(0, k*Y*SCALE-HIGH[b])
        # J=F/A!!. Cover the integer range of v_3(J), up to and including U+k.
        minimum = ceildiv(m, pairs[0][1])
        cuts = [0, 11, 14, 17, 21, 25, 31, 39, 52, 75, 100, 140]
        bounds = [min(U+k+1, max(minimum, ceildiv(i*m, 256*SCALE))) for i in cuts]
        bounds.append(U+k+1)
        for l, t in zip(bounds, bounds[1:]):
            u = t-1
            if l > u:
                continue
            need = [l]+[max(0, ceildiv(m-r*u, c)) for r, c in pairs[1:]]
            need = [v+w for v, w in zip(orders[a], need)]
            powers = sorted((p**(v-z) for p, v, z in zip(P, need, lost) if v > z),
                            reverse=True)
            Q = 1
            for d, q in enumerate(powers, 1):
                Q *= q
                if Q > (k**d << U):
                    break
            check(Q > (1 << (U-1)), a, k, Y)
            tests += 1
            L = max(a+2, 1 << Y)
            if L >= 1 << U:
                continue
            for x in exact(powers[:d], k, L, 1 << U):
                hits += 1
                f = prod(range(x, x+2*k, 2))
                if any(f % (p**v) for p, v in zip(P, need)):
                    continue
                if any(f % (p**order(a, p)) for p in P[D:] if p <= a):
                    continue
                for p in P:
                    if p > b or f == 1:
                        break
                    while f % p == 0:
                        f //= p
                check(f != 1, "survivor", k, x, a, b)
    return bands, tests, hits


def long():
    count = peak = 0
    for k in range(4, MAX_K+1):
        a = 1001
        while a <= 59999:
            b = min(59999, a+2*(a//40))
            U = height(k, a, b)
            powers = []
            Q = 1
            for p in P[:80]:
                e = order(a, p)-factorial_order(k-1, p)
                if e <= 0:
                    continue
                q = p**e
                Q *= q
                powers.append(q)
                if Q.bit_length()-1 >= U+(k**len(powers)).bit_length()+6:
                    break
            check(Q > (1 << U))
            exclude(powers, k, U)
            peak = max(peak, len(powers))
            count += 1
            a = b+2
    check((count, peak) == (1932, 14))
    print("Rounded CRT k=4..26: intervals", count, "max d", peak)


if __name__ == "__main__":
    endpoint_checks()
    print("Exact CRT: (height bands, searches, recovered residues)")
    three = short(3, 1999)
    check(three == (995, 8440, 115))
    print("k=3:", three)
    stats = [short(k, 999) for k in range(4, 12)]
    longer = tuple(map(sum, zip(*stats)))
    check(longer == (4213, 26999, 42))
    print("k=4..11:", longer)
    long()
