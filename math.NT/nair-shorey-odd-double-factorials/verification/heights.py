"""Bit-length enclosures, weighted heights and the high-index comparison."""

from functools import lru_cache
from math import isqrt, prod
from common import (MAX_A, MAX_K, DEN, OFFSET, SCALE, WEIGHTS, check,
                    ceildiv, order)


def build():
    # Each odd entry > 1 is left equal to one of its prime divisors.
    factor = list(range(MAX_A+1))
    for p in range(3, isqrt(MAX_A)+1, 2):
        if factor[p] == p:
            for j in range(p*p, MAX_A+1, 2*p):
                factor[j] = p
    primes = [p for p in range(3, MAX_A+1, 2) if factor[p] == p]
    logp = {p: (p**SCALE).bit_length() for p in primes}
    powers = dict.fromkeys(primes, 0)
    low = [0]*(MAX_A+1)
    high = low.copy()
    costs = low.copy()
    x = y = z = 0
    for a in range(3, MAX_A+1, 2):
        u = a
        while u > 1:
            p = factor[u]
            u //= p
            w = logp[p]
            x += w-1
            y += w
            j = powers[p]
            powers[p] += 1
            if p >= 5 and j < 24:
                z += w*(WEIGHTS[j+1]-WEIGHTS[j])
        low[a], high[a], costs[a] = x, y, z
    for p in primes:
        check(powers[p] == order(MAX_A, p))
    return primes, logp, low, high, costs


P, W, LOW, HIGH, COST = build()


@lru_cache(None)
def repeat(k):
    check(2 <= k <= MAX_K and P[12] > MAX_K)
    return sum(2850*(1+(k-1)//p)*W[p] for p in P[1:12] if p < k)


def height(k, a, b):
    """Return U with x < 2^U for every odd A in the inclusive interval [a,b]."""
    check(101 <= a <= b <= MAX_A and a % 2 == b % 2 == 1)
    return OFFSET + ceildiv(2*(max(COST[a:b+1:2])+repeat(k)), DEN*k)


def example():
    a = 55079
    coarse = OFFSET+ceildiv(2850*sum(W[p] for p in P if p <= a), DEN)
    weighted = height(2, a, a)
    check(coarse == 225447 and weighted == 196052 and LOW[a] > 2*196987*SCALE)
    print("Example A =", a, "coarse", coarse, "weighted", weighted,
          "half lower bound >", 196987)

    # At k = 2 the height bound applies to c = x + 2 itself. The
    # radical of 2*x*(x + 2) includes 2 as well as the odd primes.
    u = prod(range(3, a + 1, 2))
    radical = 2 * prod(p for p in P if p <= a)
    # The conditional comparison in Section 5.6 is in Baker's range.
    check(radical > 2 and radical % 6 == 0)
    lengths = (u.bit_length(), (radical**3).bit_length(),
               (radical**7).bit_length())
    check(lengths == (394003, 237167, 553388))
    check((1 << (2*197001)) < u)
    check(radical**3 < (1 << (2*118584)))
    check(radical**7 < (1 << (4*138347)))

    # Compare precisely the same primes with and without multiplicities.
    uniform = WEIGHTS[1] * sum(W[p] for p in P if 5 <= p <= a)
    fixed = OFFSET + ceildiv(uniform, DEN)
    check(fixed == 224810 and OFFSET*DEN + uniform < fixed*DEN)
    # The interval left by the fixed weight lies below the hypothesis
    # H >= 3 log R of Ju's Lemma 5.2, where R = radical.
    check(197001 < fixed < 237166 and 1 << 237166 < radical**3)
    check(OFFSET*DEN + COST[a] < weighted*DEN)
    print("Bit lengths of A!!, radical^3 and radical^7:", *lengths)
    print("Upper bounds on log2(x+2): fixed weight", fixed,
          "multiplicity weights", weighted)


def tails():
    # The right side k*(OFFSET+1) + 2(S+J_k) is increasing with k.
    for k, first, expected in [(2, 55003, (1916297548, 55079)),
                               (MAX_K, 60001, (790383792, 60169))]:
        gap, where = min((1000*LOW[a] - k*(OFFSET+1)*DEN
                          - 2*(COST[a]+repeat(k)), a)
                         for a in range(first, MAX_A+1, 2))
        check(gap > 0 and (gap, where) == expected, k, where)
        print("A >=", first, "k <=", k, "minimum scaled gap", gap, "at", where)


if __name__ == "__main__":
    tails()
    example()
