"""Exact coefficients c_j(r,k) of the corrected interface drift (see the paper).

State: gaps (a_1..a_W, h, c_1..c_W).  Births have rates 1/2 (type 1) and r/2
(type 2) per parent; deaths have rate 1, except that the leftmost 2 dies at
rate k when h = 0.  F_0 = p*kappa(h)*(1+c_1) - q*(1+a_1), p=1/(1+r), q=r/(1+r).
U(RF) = -(F-F(0)), RF(0)=0, F_{j+1} = V R F_j, c_j = F_j(0).
Usage: coefficients.py [W] [jmax]
"""
import sys
from fractions import Fraction
from functools import lru_cache
from ratfun import Rat

W = int(sys.argv[1]) if len(sys.argv) > 1 else 4
J = int(sys.argv[2]) if len(sys.argv) > 2 else 3
r = Rat({(1, 0): Fraction(1)})
k = Rat({(0, 1): Fraction(1)})
one = Rat.const(1)
p = one.over(1, 1, Fraction(1))
q = r.over(1, 1, Fraction(1))
ZERO = ((0,) * W, 0, (0,) * W)


def births(s):
    """list of (type of the parent, new state)"""
    a, h, c = s
    out = []
    for side, g in ((1, a), (2, c)):
        for i in range(W):
            if g[i] > 0:
                for new in ((0, g[i] - 1), (g[i] - 1, 0)):
                    g2 = (g[:i] + new + g[i + 1:])[:W]
                    out.append((side, (g2, h, c) if side == 1 else (a, h, g2)))
    if h > 0:
        out.append((1, (((0,) + a)[:W], h - 1, c)))
        out.append((2, (a, h - 1, ((0,) + c)[:W])))
    return out


def deaths(s):
    a, h, c = s
    out = [(one, (a[1:] + (0,), h + 1 + a[0], c)),
           (k if h == 0 else one, (a, h + 1 + c[0], c[1:] + (0,)))]
    for i in range(W - 1):
        out.append((one, (a[:i] + (a[i] + a[i + 1] + 1,) + a[i + 2:] + (0,), h, c)))
        out.append((one, (a, h, c[:i] + (c[i] + c[i + 1] + 1,) + c[i + 2:] + (0,))))
    return out


@lru_cache(maxsize=None)
def F(j, s):
    if j == 0:
        a, h, c = s
        return p * (k if h == 0 else one) * Rat.const(1 + c[0]) - q * Rat.const(1 + a[0])
    base = R(j - 1, s)
    tot = Rat.const(0)
    for rate, t in deaths(s):
        tot = tot + rate * (R(j - 1, t) - base)
    return tot


@lru_cache(maxsize=None)
def R(j, s):
    if s == ZERO:
        return Rat.const(0)
    num = F(j, s) - F(j, ZERO)
    n = [0, 0]
    half = Rat.const(Fraction(1, 2))
    for side, t in births(s):
        n[side - 1] += 1
        num = num + half * (one if side == 1 else r) * R(j, t)
    return num.over(n[0], n[1], Fraction(1, 2))


def poly(coeffs):
    """polynomial in r from the highest coefficient down"""
    d = len(coeffs) - 1
    return Rat({(d - i, 0): Fraction(v) for i, v in enumerate(coeffs) if v})


def main():
    c = []
    for j in range(J + 1):
        c.append(F(j, ZERO))
        print("c%d(r,k) =" % j, c[-1], flush=True)
    at = [x.k_to_r() for x in c]
    root = lambda s: Rat.const(-1) * (one + r) * s
    k1 = root(at[1])
    c1p, c1pp = c[1].dk().k_to_r(), c[1].dk().dk().k_to_r()
    k2 = root(c1p * k1 + at[2])
    print("gamma_1 =", Rat.const(2) * k1)
    print("gamma_2 =", Rat.const(2) * k2)
    f = lambda *a: Fraction(1)
    c2claim = (poly([1, -1]) * poly([3, -13, -4])).over(0, 1, f()).over(1, 1, f()).over(1, 1, f())
    print("c2(r,r) as stated:", (at[2] - c2claim).zero())
    if J >= 3:
        c2p = c[2].dk().k_to_r()
        print("c2'(r) =", c2p)
        print("c3(r,r) =", at[3])
        k3 = root(c1p * k2 + c1pp * k1 * k1 * Rat.const(Fraction(1, 2)) + c2p * k1 + at[3])
        g3 = Rat.const(2) * k3
        print("gamma_3 =", g3)
        v = poly([1, -1]) * poly([333, 1476, 1673, 469, 98, 15]) * Rat.const(Fraction(1, 2))
        for a, b in ((0, 1), (0, 1), (1, 1), (3, 1), (1, 3)):
            v = v.over(a, b, f())
        print("gamma_3 as stated:", (g3 - v).zero())
        c3 = Rat.const(Fraction(-1, 4)) * poly([1, -1]) * poly([153, 153, -623, 1158, 1619, 705, 99])
        for a, b in ((0, 1), (0, 1), (1, 1), (1, 1), (1, 1), (3, 1), (1, 3)):
            c3 = c3.over(a, b, f())
        print("c3 as stated:", (at[3] - c3).zero())
        d2 = poly([13, -19, -13, 5, 2])
        for a, b in ((0, 1), (0, 1), (1, 1), (1, 1), (1, 1)):
            d2 = d2.over(a, b, f())
        print("c2' as stated:", (c2p - d2).zero())
    print("window W=%d, states visited with R: %d" % (W, R.cache_info().currsize))


if __name__ == "__main__":
    main()
