"""Optional discovery routines for all data files. Not imported by verify.sh.

The ordinary checks use just Python's standard library, GMP and C++17. Only
the optional dual search uses python-flint. LLL output can depend on version.
Run this file with argument splits, dual2 or dual3, redirecting standard
output to a NEW file. No existing certificate is read or written here.
"""

import sys
from math import isqrt, prod
from common import SCALE, check, ceildiv, order
from heights import P, W
from middle import DEPTH, intervals, groups
from support import D, supporting, improve


# Interval endpoints for the dual searches, all indices odd and inclusive.
ENDS = {
    2: (5117, 5277, 5447, 5651, 5849, 6099, 6341, 6651, 6965, 7331,
        7575, 7851, 8169, 8525, 8861, 9225, 9617, 10059, 10367, 10727,
        11117, 11585, 12099, 12587, 13107, 13691, 14367, 15071, 15735,
        16451, 17291, 18131, 19137, 20145, 21225, 22305, 23529, 24839,
        26235, 27761, 29331, 31119, 32967, 34847, 36897, 39137, 41547,
        44051, 46805, 49739, 52881, 55001),
    3: (2141, 2331, 2549, 2787, 3065, 3305, 3545, 3801, 4091, 4439,
        4799, 5207, 5657, 6149, 6699, 7319, 8009, 8777, 9599, 10499,
        11517, 12635, 13875, 15267, 16809, 18441, 20325, 22367, 24609,
        27075, 29861, 32937, 36317, 40035, 44121, 48731, 53771, 59181, 59999)
}


def multipliers(k, a, d):
    from flint import fmpz_mat
    qs = [p**order(a, p) for p in P[:d]]
    Q = prod(qs)
    h = 21*d//2 if k == 2 else 8*d
    M = 1 << h
    w = [(M*((-2*pow(Q//q, -1, q)) % q)+q//2)//q for q in qs[1:]]
    mat = fmpz_mat(d, d)
    if k == 3:
        # Direct simultaneous approximation lattice.
        for i in range(d-1):
            mat[i, i] = M
            mat[d-1, i] = w[i]
        mat[d-1, d-1] = d
        return [int(row[-1])//d for row in mat.lll(delta=0.98).tolist()]

    # First reduce a primal basis. Reduce an approximation of its dual
    # again, carrying the exact multiplier column through the row operations.
    scale = isqrt(d)
    for i in range(d-1):
        mat[i, i] = scale
        mat[i, d-1] = w[i]
    mat[d-1, d-1] = M
    dual = mat.lll(delta=0.91).inv().transpose().tolist()[::-1]
    ms = [int(row[-1]*M) for row in dual]
    approx = fmpz_mat([[int(x*scale*M) >> (h-65) for x in row] for row in dual])
    _, transform = approx.lll(delta=0.992, transform=True)
    return [int(row[0]) for row in (transform*fmpz_mat(d, 1, ms)).tolist()]


def dual(k):
    a = 5001 if k == 2 else 2001
    for b in ENDS[k]:
        if k == 2:
            d = 145 if b <= 7331 else 128 if b <= 10059 else 121
        else:
            d = 65 if b <= 3065 else 56
        ms = multipliers(k, a, d)
        print(a, b, d)
        print(*ms, sep="\n", flush=True)
        a = b+2


WEIGHT = [W[p]-1 for p in P[:D]]


def margin(U, lo):
    """Surplus of a lower bound for log2(Q) over U+d+16, scaled by 1024."""
    s = -(U+16)*SCALE
    best = s
    for w, e in zip(WEIGHT, lo):
        s += w*e-SCALE
        best = max(best, s)
    return best


def propose(U, terms, base, m, lo, up):
    check(improve(terms, lo, up, base, m, DEPTH))
    deficit = -margin(U, lo)
    if deficit <= 0:
        yield "L"
        return
    # Prefer a cut improving the smaller of the two new margins.
    best = None
    for i in range(DEPTH):
        high = lo[i]+ceildiv(deficit, WEIGHT[i])
        if up[i] is not None:
            high = min(up[i], high)
        for j in range(1, 9):
            t = lo[i]+ceildiv(j*(high-lo[i]), 8)
            if t <= lo[i]:
                continue
            below, cap = lo.copy(), up.copy()
            cap[i] = t-1
            improve(terms, below, cap, base, m, DEPTH)
            above = lo.copy()
            above[i] = t
            x, y = min(0, margin(U, below)), min(0, margin(U, above))
            quality = 8*min(x, y)+max(x, y)
            if best is None or quality > best[0]:
                best = (quality, i, t)
        if up[i] is None:
            break
    check(best is not None)
    _, i, t = best
    yield f"{i},{t}"
    cap = up.copy()
    cap[i] = t-1
    yield from propose(U, terms, base, m, lo.copy(), cap)
    lo[i] = t
    yield from propose(U, terms, base, m, lo, up)


def splits():
    for Y, U, a, b in intervals():
        for last, m, base, lo in groups(Y, a, b):
            terms = supporting(last, D, DEPTH)
            print(Y, U, m, *propose(U, terms, base, m, lo, [None]*D))


if __name__ == "__main__":
    if sys.argv[1:] == ["splits"]:
        splits()
    elif sys.argv[1:] in (["dual2"], ["dual3"]):
        dual(int(sys.argv[1][-1]))
    else:
        raise SystemExit("usage: python3 rebuild.py {splits|dual2|dual3}")
