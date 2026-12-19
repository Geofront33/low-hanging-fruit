"""Elementary estimates in the reduction to a finite set of (A,k)."""

from fractions import Fraction as Q
from math import isqrt
from bounds import low, high, fmt_down
from common import MAX_K, MAX_A, OFFSET, ceildiv, check, factorial_order, order


def small_ratios():
    # e < 11/4 follows, for example, by bounding the tail after 1/3!.
    f = 1
    R = peak = 0
    check(3**1000 > 2**1584 and high(1000) < 7)
    for a in range(3, 1000, 2):
        f *= a
        v = order(a, 3)
        check(f * 11**v <= (4 * max(101, a)**2)**v)
        R = max(R, ceildiv((f**32).bit_length(), v))
        if a >= 101:
            lower = ((a+2)**1000).bit_length()-1
            for k in range(2, 197):
                t = factorial_order(k-1, 3)
                B = max(lower, 1584*(v-t)-1000)
                # k < (R/32) * (1000 t/B + (1000/1584)(1+1000/B))
                if k*32*B*1584 < R*(1584*1000*t+1000*(B+1000)):
                    peak = max(peak, k)
    check(peak == 11)
    print("A=101..999: largest k passing the size test", peak)


def analytic():
    check(8*high(1002)**2 < 998*low(3) and 16*high(1002)/1002 < low(3))
    check(low(101)*(low(3)-1) > high(2)-low(3)/2)
    a = 1001
    L = high(a)
    for bound, c, target in [(2*L*L, Q(".14"), Q("1.7")),
                             (2*L, Q(".24"), Q(1))]:
        z = (Q(a, 4)-bound)*low(3) - high(a+1) - high(2)
        v = bound/(c*a)+(1+high(2)/(c*a))/low(3)
        check(z > c*a and v < target)
    check(2*high(MAX_A+1) < MAX_K+1)
    for a, b in [(MAX_A+1, Q("1.05")), (2**25, high(4))]:
        L = high(a)
        check(2*L < a)
        loss = (2*L/a)*(Q("5.70")*L+(OFFSET+1)*high(2))
        margin = (low(a)-1)/2 - Q("5.70")*b - loss
        check(margin > (Q("0.159") if a == MAX_A+1 else Q("0.262")))
        print("Cutoff at", a, "margin >=", fmt_down(margin, 12))


def theta():
    lower, upper = MAX_A+1, 2**25
    table = bytearray(b"\x01")*(upper+1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(upper)+1):
        if table[p]:
            table[p*p::p] = bytes((upper-p*p)//p+1)
    check(high(2) < Q("0.7"))
    B = 0
    margin = 105*lower
    for p in range(2, upper+1):
        if table[p]:
            B += (p*p).bit_length()
        if p >= lower and (table[p] or p == lower):
            margin = min(margin, 105*p - 35*B)
    check(margin == 1600375)
    print("Theta test: min(105 A - 35 B) =", margin)


if __name__ == "__main__":
    small_ratios()
    analytic()
    theta()
