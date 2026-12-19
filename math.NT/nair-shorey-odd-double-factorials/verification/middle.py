"""Reconstruct every k=2 intermediate interval and both children of every cut.

The file supplies division points only. All bounds on exponents are computed
here, as are all intervals. The output rows are consumed by signs.cpp.
"""

import sys
from common import DATA, SCALE, ceildiv, check
from heights import HIGH, LOW, P, W, height
from support import R, D, V, supporting, improve

DEPTH = 14
PIVOT = P[D-1]


def intervals():
    indices = range(101, 5000, 2)
    heights = {a: height(2, a, a) for a in indices}
    top = max(heights.values())
    check(LOW[101] > 202*SCALE and PIVOT == 179 and top == 17755)
    Y = 100
    while Y < top:
        U = min(top, Y+max(1, Y//50))
        # Outside [a,b] either x < 2^Y or A!! >= 2^(2(U+1)).
        a = min(j for j in indices if heights[j] > Y)
        b = max((j for j in indices if LOW[j] < 2*(U+1)*SCALE), default=0)
        if a <= b:
            yield Y, U, a, b
        Y = U


def groups(Y, a, b):
    f = 2*Y*SCALE
    if a < PIVOT:
        yield b, f, [0]*D, V[a].copy()
        return
    big = range(PIVOT, b+1, 2)
    rates = [max(ceildiv(R*HIGH[j], V[j][i]) for j in big) for i in range(D)]
    check(all(rates[i]*V[j][i] >= R*HIGH[j] for j in big for i in range(D)))
    last = max(0, f-HIGH[a])
    m = 0
    while m <= last:
        end = min(last, m+(Y*SCALE)//50+m//16)
        base = [max(z, ceildiv(R*(f-end), c)) for z, c in zip(V[a], rates)]
        yield PIVOT-2, m, base, base.copy()
        m = end+1


def replay(tokens, U, terms, base, m, lo, up):
    token = next(tokens)
    if token == "L":
        check(improve(terms, lo, up, base, m, DEPTH))
        # An integer lower estimate suffices to find a long enough prefix.
        check(any(sum((W[p]-1)*e for p, e in zip(P, lo[:d]))
                  >= (U+d+16)*SCALE for d in range(1, D+1)))
        print(U, *lo)
        return 1
    i, value = map(int, token.split(","))
    check(0 <= i < D and lo[i] < value and (up[i] is None or value <= up[i]))
    upper = up.copy()
    upper[i] = value-1
    left = replay(tokens, U, terms, base, m, lo.copy(), upper)
    lo[i] = value
    return left+replay(tokens, U, terms, base, m, lo, up)


def run():
    bands = roots = leaves = 0
    with (DATA/"splits.txt").open("r", encoding="ascii") as stream:
        for Y, U, a, b in intervals():
            bands += 1
            for last, m, base, lo in groups(Y, a, b):
                roots += 1
                terms = supporting(last, D, DEPTH)
                # Only factors in J enter the inequalities in (7.1).
                check(all(P[i] <= last for h, i, q, c in terms))
                tokens = iter(next(stream).split())
                check(tuple(int(next(tokens)) for _ in range(3)) == (Y, U, m))
                leaves += replay(tokens, U, terms, base, m, lo, [None]*D)
                check(next(tokens, None) is None)
        check(next(stream, None) is None)
    check((bands, roots, leaves) == (259, 3599, 13853))
    print("Intermediate k=2 bands", bands, "roots", roots, "cuts", leaves-roots,
          "leaves", leaves, file=sys.stderr)


if __name__ == "__main__":
    run()
