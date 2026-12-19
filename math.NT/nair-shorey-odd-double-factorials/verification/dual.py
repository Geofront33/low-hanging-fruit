"""Integer dual certificates. No lattice reduction or real arithmetic is used.

A header gives lower index, upper index and dimension, followed by d integers.
All odd prime powers, heights, CRT coefficients, error bounds and ranks are
reconstructed here.
"""

from math import isqrt, prod
from common import check, DATA, ceildiv, order
from heights import P, height

MOD = 2147483647
UNIT = 1 << 128


def nonsingular(rows):
    """Gaussian elimination over the prime field, with row pivoting."""
    n = len(rows)
    for j in range(n):
        i = next((i for i in range(j, n) if rows[i][j]), None)
        check(i is not None, "singular", j)
        rows[i], rows[j] = rows[j], rows[i]
        inv = pow(rows[j][j], -1, MOD)
        pivot = [x*inv % MOD for x in rows[j][j+1:]]
        for i in range(j+1, n):
            f = rows[i][j]
            if f:
                rows[i][j+1:] = [(x-f*y) % MOD
                                  for x, y in zip(rows[i][j+1:], pivot)]


def run(k, first, last):
    worst = size = count = 0
    with (DATA / f"dual{k}.txt").open() as stream:
        for header in stream:
            a, b, d = map(int, header.split())
            check(a == first and a <= b <= last and b % 2 == 1)
            check(2 <= d <= len(P) and P[d-1] <= a)
            first = b+2
            Z = (1 << height(k, a, b)) + 2*k-2
            powers = [p**order(a, p) for p in P[:d]]
            Q = prod(powers)
            coefs = []
            for q in powers[1:]:
                check(q > 1)
                t = (Q//q) % q
                u = -2*pow(t, -1, q)
                check((t*u+2) % q == 0)
                coefs.append((u, q))
            rows = []
            for j in range(d):
                m = int(next(stream))
                check(m != 0)
                row = [m % MOD]
                err = ceildiv(UNIT*abs(m)*Z, Q)
                for u, q in coefs:
                    r, s = divmod(m*u, q)
                    if 2*s > q:
                        r += 1
                        s -= q
                    row.append(r % MOD)
                    err += (k-1)*ceildiv(UNIT*abs(s), q)
                check(err < UNIT, k, a, j)
                worst = max(worst, err)
                rows.append(row)
            nonsingular(rows)
            count += 1
            size = max(size, d)
    check(first == last+2)
    print("Dual k =", k, "intervals", count, "max d", size,
          "max error <=", ceildiv(10**6 * worst, UNIT), "/ 1000000", flush=True)


if __name__ == "__main__":
    check(all(MOD % i for i in range(2, isqrt(MOD)+1)))
    run(2, 5001, 55001)
    run(3, 2001, 59999)
