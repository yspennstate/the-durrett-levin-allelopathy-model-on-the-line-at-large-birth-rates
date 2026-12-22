"""Stationary speed of the interface at finite A in a truncated moving frame.

Keeps w gaps per side and at most h holes (a death that would exceed h is
suppressed).  Prints A^3 * speed at gamma = Gamma_2(A) + v/A^3 for v=0, v*, 2v*
next to the predicted (v - v*)/(2(1+r)).
"""
import numpy as np

w, hmax = 4, 5


def compositions(n, parts):
    if parts == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, parts - 1):
            yield (i,) + rest


S = [s for n in range(hmax + 1) for s in compositions(n, 2 * w + 1)]
ix = {s: i for i, s in enumerate(S)}


def moves(s, r, k):
    a, h, c = s[:w], s[w], s[w + 1:]
    for t, g in ((1.0, a), (r, c)):
        for i in range(w):
            if g[i] > 0:
                for new in ((0, g[i] - 1), (g[i] - 1, 0)):
                    g2 = (g[:i] + new + g[i + 1:])[:w]
                    yield 1, t / 2, (g2 + (h,) + c if g is a else a + (h,) + g2)
    if h:
        yield 1, .5, ((0,) + a)[:w] + (h - 1,) + c
        yield 1, r / 2, a + (h - 1,) + ((0,) + c)[:w]
    yield 0, 1.0, a[1:] + (0,) + (h + 1 + a[0],) + c
    yield 0, (k if h == 0 else 1.0), a + (h + 1 + c[0],) + c[1:] + (0,)
    # the gap beyond the last tracked particle is taken to be 0
    yield 0, 1.0, a[:-1] + (a[-1] + 1, h) + c
    yield 0, 1.0, a + (h,) + c[:-1] + (c[-1] + 1,)
    for i in range(w - 1):
        yield 0, 1.0, a[:i] + (a[i] + a[i + 1] + 1,) + a[i + 2:] + (0, h) + c
        yield 0, 1.0, a + (h,) + c[:i] + (c[i] + c[i + 1] + 1,) + c[i + 2:] + (0,)


def speed(A, r, gam):
    k = 1 + gam / 2
    n = len(S)
    Q = np.zeros((n, n))
    for i, s in enumerate(S):
        for birth, rate, t in moves(s, r, k):
            if t in ix:
                rate *= A if birth else 1.0
                Q[i, ix[t]] += rate
                Q[i, i] -= rate
    M = Q.T.copy()
    M[0, :] = 1.0
    b = np.zeros(n)
    b[0] = 1.0
    pi = np.linalg.solve(M, b)
    p, q = 1 / (1 + r), r / (1 + r)
    f = np.array([p * (k if s[w] == 0 else 1.0) * (1 + s[w + 1]) - q * (1 + s[0]) for s in S])
    return float(pi @ f)


for r in (4 / 3, 2.0):
    R = r - 1
    v = R * (333 * r**5 + 1476 * r**4 + 1673 * r**3 + 469 * r**2 + 98 * r + 15) / (2 * r**2 * (r + 1) * (r + 3) * (3 * r + 1))
    for A in (128, 512):
        G2 = 2 * R + 6 * R / A + 2 * R * (9 * r + 1) / (r * A * A)
        for m in (0, 1, 2):
            print("r=%.4f A=%d v=%d v*: A^3*speed = %.4f, predicted %.4f" % (
                r, A, m, A**3 * speed(A, r, G2 + m * v / A**3), (m - 1) * v / (2 * (1 + r))), flush=True)
