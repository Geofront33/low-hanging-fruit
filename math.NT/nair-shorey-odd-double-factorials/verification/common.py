"""Constants, exact division, and common checks for the odd double factorial paper."""

from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
OFFSET = 134
# Entries after the initial zero are 1000 w_m.  Saturate at m = 24.
WEIGHTS = (0, 2842, 2463, 2084, 1727, 1456, 1233,
           1036, 856, 686, 523, 365, 212,
           195, 181, 169, 158, 149, 140,
           133, 126, 120, 114, 109, 105)
SCALE = 1024
DEN = 1000 * SCALE
MAX_A = 599999
MAX_K = 26


def check(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def ceildiv(n, d):
    if d <= 0:
        raise ArithmeticError(d)
    return -((-n) // d)


def factorial_order(n, p):
    """v_p(n!)."""
    s = 0
    while n:
        n //= p
        s += n
    return s


def order(a, p):
    """v_p(a!!) for a odd, p odd."""
    return factorial_order(a, p) - factorial_order(a // 2, p)


check(len(WEIGHTS) == 25 and WEIGHTS[0] == 0 and WEIGHTS[1] <= 2850)
check(all(x >= y > 0 for x, y in zip(WEIGHTS[1:], WEIGHTS[2:])))
