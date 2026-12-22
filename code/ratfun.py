"""Exact elements of Q[r,k] divided by products of linear forms n1 + n2*r.

num: dict (i,j) -> Fraction, meaning r^i k^j.   den: dict (n1,n2) -> exponent.
Common factors are cancelled by exact division after every operation.
"""
from fractions import Fraction
from math import gcd


def padd(a, b, s=1):
    c = dict(a)
    for m, v in b.items():
        t = c.get(m, 0) + s * v
        if t:
            c[m] = t
        else:
            c.pop(m, None)
    return c


def pmul(a, b):
    c = {}
    for (i, j), u in a.items():
        for (m, n), v in b.items():
            key = (i + m, j + n)
            c[key] = c.get(key, 0) + u * v
    return {m: v for m, v in c.items() if v}


def lin(f):
    return {(i, 0): Fraction(v) for i, v in enumerate(f) if v}


def divide(num, f):
    """num / (n1+n2 r) if exact, else None."""
    n1, n2 = f
    cols = {}
    for (i, j), v in num.items():
        cols.setdefault(j, {})[i] = v
    out = {}
    for j, col in cols.items():
        if n2 == 0:
            for i, v in col.items():
                out[(i, j)] = v / n1
            continue
        d = max(col)
        carry = Fraction(0)
        for i in range(d, 0, -1):
            top = col.get(i, 0) - carry
            c = top / n2
            if c:
                out[(i - 1, j)] = c
            carry = c * n1
        if col.get(0, 0) - carry != 0:
            return None
    return out


class Rat:
    __slots__ = ("num", "den")

    def __init__(self, num, den=None):
        self.num = num
        self.den = dict(den or {})
        for f in list(self.den):
            while self.den.get(f, 0) > 0:
                q = divide(self.num, f)
                if q is None:
                    break
                self.num = q
                self.den[f] -= 1
            if self.den.get(f) == 0:
                del self.den[f]

    @staticmethod
    def const(v):
        return Rat({(0, 0): Fraction(v)} if v else {})

    def __add__(self, o, s=1):
        den = {f: max(self.den.get(f, 0), o.den.get(f, 0)) for f in {**self.den, **o.den}}

        def lift(x):
            n = x.num
            for f, e in den.items():
                for _ in range(e - x.den.get(f, 0)):
                    n = pmul(n, lin(f))
            return n
        return Rat(padd(lift(self), lift(o), s), den)

    def __sub__(self, o):
        return self.__add__(o, -1)

    def __mul__(self, o):
        den = dict(self.den)
        for f, e in o.den.items():
            den[f] = den.get(f, 0) + e
        return Rat(pmul(self.num, o.num), den)

    def over(self, n1, n2, scale):
        """self / (scale*(n1+n2 r)), scale a Fraction."""
        g = gcd(n1, n2)
        f = (n1 // g, n2 // g)
        c = Fraction(1) / (scale * g)
        num = {m: v * c for m, v in self.num.items()}
        den = dict(self.den)
        if f[1] == 0:
            num = {m: v / f[0] for m, v in num.items()}
        else:
            den[f] = den.get(f, 0) + 1
        return Rat(num, den)

    def dk(self):
        return Rat({(i, j - 1): v * j for (i, j), v in self.num.items() if j}, self.den)

    def k_to_r(self):
        n = {}
        for (i, j), v in self.num.items():
            n[(i + j, 0)] = n.get((i + j, 0), 0) + v
        return Rat({m: v for m, v in n.items() if v}, self.den)

    def __call__(self, r, k=0):
        r, k = Fraction(r), Fraction(k)
        v = sum(c * r**i * k**j for (i, j), c in self.num.items())
        for (a, b), e in self.den.items():
            v /= (a + b * r) ** e
        return Fraction(v)

    def zero(self):
        return not self.num

    def __repr__(self):
        t = " + ".join("%s*r^%d*k^%d" % (v, i, j) for (i, j), v in sorted(self.num.items(), reverse=True))
        d = "".join("(%d+%dr)^%d" % (a, b, e) for (a, b), e in sorted(self.den.items()))
        return "[%s] / %s" % (t or "0", d or "1")
