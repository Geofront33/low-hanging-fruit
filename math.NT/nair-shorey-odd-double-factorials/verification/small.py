"""All A <= 99, allowing arbitrarily many repeated factors."""

from math import prod
from common import OFFSET, SCALE, ceildiv, check, factorial_order, order
from congruences import exact
from heights import P
from support import supporting, improve

primes = [p for p in P if p < 100]
n = len(primes)
atoms = [prod(range(3, j+1, 2)) for j in range(3, 100, 2)]
primorial = prod(primes)
terms = supporting(99, n, n-1)


def smooth(t):
    for p in primes:
        while t % p == 0:
            t //= p
    return t == 1


def parts(t, j):
    if t == 1:
        yield ()
    elif t % 3 == 0:
        for i in range(j+1):
            if atoms[i] > t:
                break
            if t % atoms[i] == 0:
                for seq in parts(t//atoms[i], i):
                    yield (2*i+3,)+seq


def run():
    found = set()
    eligible = set()
    hits = calls = 0
    for j, u in enumerate(atoms):
        check(u <= 3**(7*order(2*j+3, 3)))
    check(2**14*3**343 < 100**86)

    def test(x, k):
        nonlocal hits
        hits += 1
        if not all(smooth(v) for v in range(x, x+2*k, 2)):
            return
        f = prod(range(x, x+2*k, 2))
        # A separate, weaker filter leaves just two pairs for the hand proof.
        largest = max(p for p in primes if f % p == 0)
        if largest <= x-2 and f % atoms[(largest-3)//2] == 0:
            eligible.add((x, k))
        # Enumerate the factorizations independently of this filter.
        for seq in parts(f, min(len(atoms)-1, (x-5)//2)):
            found.add((x+2*k-2, x-2, *seq))

    # The first failure of smoothness persists for all longer blocks.
    for x in range(5, 2**14, 2):
        if not smooth(x):
            continue
        for k in range(2, 50):
            if x <= 2*k+2 or not smooth(x+2*k-2):
                break
            test(x, k)
    check(hits == 1168)
    print("Small indices below 2^14: smooth blocks", hits)
    hits = 0
    for k in range(2, 50):
        D = prod(range(1, k)) >> factorial_order(k-1, 2)
        top = OFFSET + ceildiv(570*(primorial*D).bit_length(), 100*k)
        if k > 7:
            top = min(top, ceildiv((2**14*3**(7*(k-1))).bit_length(), 2*(k-7)))
        loss = [factorial_order(k-1, p) for p in primes]
        for Y in range(14, top):
            U = Y+1

            def branch(lo, up):
                nonlocal calls
                if not improve(terms, lo, up, [0]*n, k*Y*SCALE, n-1):
                    return
                powers = sorted((p**(a-z) for p, a, z in zip(primes, lo, loss)
                                 if a > z), reverse=True)
                Q = 1
                for d, q in enumerate(powers, 1):
                    Q *= q
                    if Q > (k**d << (U+1)):
                        break
                if Q > 1 << (U-1):
                    calls += 1
                    for x in exact(powers[:d], k, 1 << Y, 1 << U):
                        test(x, k)
                    return
                for j, p in enumerate(primes):
                    if up[j] is None:
                        a = 0
                        while p**(a+1) < 1 << (U+1):
                            a += 1
                        up[j] = a+loss[j]
                    if lo[j] > up[j]:
                        return
                    if lo[j] < up[j]:
                        mid = (lo[j]+up[j])//2
                        branch(lo.copy(), up[:j]+[mid]+up[j+1:])
                        lo[j] = mid+1
                        branch(lo.copy(), up.copy())
                        return
                # All valuations are fixed. Every feasible product is smooth.
                check(prod(p**a for p, a in zip(primes, lo)) < 1 << (Y*k))

            branch([0]*n, [None]*n)
    check((calls, hits) == (127853, 174588))
    print("Small indices at or above 2^14: CRT calls", calls, "residues", hits)
    check(eligible == {(25, 2), (243, 2)}, eligible)
    print("After largest prime test:", sorted(eligible))
    check(found == {(27, 23, 5, 5, 3)}, found)
    print("Solutions:", sorted(found))


if __name__ == "__main__":
    run()
