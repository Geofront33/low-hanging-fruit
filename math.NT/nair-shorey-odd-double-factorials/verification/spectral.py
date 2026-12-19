"""Rational verification of the two-layer comparison.

The polynomial and rectangular-integral routines are adapted from Quanxi Ju,
abc-cubic-certificate, commit 418a0ec9aee99c337aabee998c940bcd925df7c5.
See LICENSE-Ju.txt. Only arithmetic consequences of the stated spectral
inequality and the local estimates are verified here.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, lcm
from bounds import (F, fmt_down, fmt_up, gamma_bound, high, line_integral,
                    low, primes_up_to)
from common import check, WEIGHTS, OFFSET

N = 48
s = Q(167733, 1000000)
lo, hi = Q(17, 4), Q(31, 4)
# Each tuple consists of the two endpoints, the order and the index of the mark.
bands = [(Q(1), lo, 1, 0), (lo, hi, 2, 0), (hi, Q(11), 1, 0)]
bands += [(Q(12*i+1), Q(12*i+11), 1, i) for i in range(1, N+1)]


def mass(a, b):
    return 1/a - 1/b


M = sum(r * mass(a, b) for a, b, r, _ in bands)
M2 = sum(r*r * mass(a, b) for a, b, r, _ in bands)
gamma = [sum(r * mass(a, b) for a, b, r, j in bands if i == j) / M
         for i in range(N+1)]
D = sum((12*i+1) * g / 12 for i, g in enumerate(gamma))
rho = 2*s - D


def polynomial(i):
    v = [Q(1)]
    for j in range(1, i+1):
        k = i-j+1
        v.append(v[-1] * Q(k*(12*k-1), j*(12*j+1)))
    d = lcm(*(c.denominator for c in v))
    row = [int(c*d) for c in v]
    check(gcd(*row) == 1 and min(row) > 0)
    return row


def coprime(a, b):
    # A gcd test modulo a prime, with no degree drop in either polynomial.
    p = 65537
    check(all(p % i for i in range(2, 257)))
    a, b = [v % p for v in a], [v % p for v in b]
    check(a[-1] and b[-1])
    while b:
        while len(a) >= len(b):
            f = a[-1] * pow(b[-1], -1, p) % p
            for j in range(1, len(b)+1):
                a[-j] = (a[-j] - f*b[-j]) % p
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    return len(a) == 1


def marks():
    C = high(2) / 2
    for i in range(N+1):
        v = polynomial(i)
        check(coprime(v, v[::-1]))
        for k in range(2*i+2):
            t = sum(c*(comb(12*j+1, k) - comb(12*(i-j), k))
                    for j, c in enumerate(v))
            check((t == 0) == (k <= 2*i), i, k)
        C += gamma[i] * high(sum(v))
    print("Marks: 49 primitive pairs, gcd and contact orders 1,3,...,97 verified.")
    return C


def fees():
    # Reciprocal intervals in increasing order. F(x,1) bounds x log x above, F(x,0) below.
    I = [(1/b, 1/a, n, i) for a, b, n, i in reversed(bands)]
    G = gamma_bound()
    C0 = sum(Q(n*n, 2)*(F(b, 1) - F(a, 0) - F(b-a, 0) - (b-a)*G)
             for a, b, n, i in I)
    for (a, b, n, i), (c, d, m, j) in combinations(I, 2):
        k = int(i != j)
        C0 += (2*k-1)*Q(n*m, 2)*(F(d-a, k) - F(c-a, 1-k)
                                   - F(d-b, 1-k) + F(c-b, k))
    refl = sum(Q(n*m, 4)*(F(b+d, 1) - F(a+d, 0) - F(b+c, 0) + F(a+c, 1))
               for (a, b, n, i), (c, d, m, j) in product(I, repeat=2))
    finite = Q(0)
    powers = 0
    for p in primes_up_to(12*N+11):
        e = 2 if p in (2, 3) else 1
        step = p if e == 2 or p % 12 in (1, 11) else p*p
        q = step
        while q < 12*N+11:
            finite += high(p)/e * sum(n*m*max(0, min(b, d/q)-max(a, c/q))
                                    for (a, b, n, i), (c, d, m, j)
                                    in product(I, repeat=2))
            powers += 1
            q *= step
    check(powers == 71)
    phi = (C0 + refl + finite)/(2*M) + M2*high(12)/(8*M)
    print("Contact: 71 prime powers.")
    for name, value in [("C0", C0), ("D+", refl), ("Cf", finite), ("Phi", phi)]:
        print(name, "<=", fmt_up(value, 12))
    return phi


def T(h, loss=1):
    """Lower bound for measured gain including the flag charge."""
    w = Q(h, 6)
    total = -w * high(2)
    for a, b, r, i in bands:
        if r == 1:
            lines = [(w/2, 0), (-w/2, (2*i+1)*h)]
        else:
            lines = [(w, 0), (Q(0), h-loss), (-w, 2*h)]
        total += line_integral(lines, a, b)
    return total/M


def Z(d):
    return mass(lo, hi)*min(0, d)/M


def run():
    check(sum(gamma) == 1 and rho > Q("0.0305"))
    C = marks()
    phi = fees()
    for label, a in [("M", M), ("M2", M2), ("D", D), ("C_infty", C)]:
        print(label, "<=", fmt_up(a, 12))
    H = OFFSET * low(2)
    stability = (H-high(Q(25, 24))-high(3))/6 - (H/12+high(2))/3 - M/2
    increments = T(1, 0) - 2*s
    p2 = min(Z(Q(m, 12)-3) + 10*rho for m in [1, 2])
    p3 = [Z(-1) + 11*rho]
    p5 = []
    for m in range(1, 25):
        t = Q(m, 12)
        g3 = (Z(t-2) + (Z(-1) if m == 1 else T(m-1)))/2
        g5 = (Z(t-1) + T(m))/2
        p3.append(g3 - s*m + 11*rho)
        p5.append(g5 - s*m + rho*WEIGHTS[m]/1000)
    for name, val, threshold in [
        ("rho", rho, ".0305"), ("stability", stability, "11.93"),
        ("increment", increments, ".00000540"), ("p=2", p2, ".0185"),
        ("p=3", min(p3), ".0245"), ("p>=5", min(p5), ".0000317")
    ]:
        check(val > Q(threshold), name)
        print(name, ">=", fmt_down(val, 13))
    B = ((C+phi+s*high(Q(25, 24)))/rho + 10*high(2) + 11*high(3))/low(2)
    check(B <= Q("133.8477013611") < OFFSET)
    print("Additive constant <=", fmt_up(B, 10))


if __name__ == "__main__":
    run()
