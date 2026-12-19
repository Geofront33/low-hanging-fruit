"""Linear majorants for the weighted sizes of products of odd double factorials."""

from functools import lru_cache
from common import check, ceildiv, order
from heights import HIGH, P, W

R = 1 << 20
D = 40
V = {j: [order(j, p) for p in P[:D]] for j in range(3, 5000, 2)}


@lru_cache(None)
def supporting(last, dim, depth):
    """Return (h,i,q,c) with R B(j!!) <= q B_h(j!!) + c v_i(j!!)."""
    prefix = {j: [0] for j in range(3, last+1, 2)}
    for j, row in prefix.items():
        for p, v in zip(P[:depth], V[j]):
            row.append(row[-1]+W[p]*v)
    terms = []
    for i, p in enumerate(P[:dim]):
        if p > last:
            continue
        for h in (range(1, min(depth, i)+1) if i else (0,)):
            q = max([0]+[ceildiv(R*HIGH[j], prefix[j][h]) for j in range(3, p, 2)])
            c = max([1]+[ceildiv(R*HIGH[j]-q*prefix[j][h], V[j][i])
                         for j in range(p, last+1, 2)])
            check(all(R*HIGH[j] <= q*prefix[j][h]+c*V[j][i] for j in prefix))
            terms.append((h, i, q, c))
    return sorted(terms)


def improve(terms, lo, up, base, m, depth):
    """Update lower bounds in place. A None entry denotes no finite upper bound."""
    cost = [0]
    for i in range(depth):
        if up[i] is None:
            break
        if up[i] < base[i]:
            return False
        cost.append(cost[-1]+W[P[i]]*(up[i]-base[i]))
    for h, i, q, c in terms:
        if h >= len(cost):
            break
        e = R*m-q*cost[h]
        if e > 0:
            lo[i] = max(lo[i], base[i]+ceildiv(e, c))
    return all(b is None or a <= b for a, b in zip(lo, up))
