"""Second computation of c_j(r,k), by a different route.

Frame: the rightmost 1 sits at 0; a state is the finite set of vacant sites.
The stationary law seen from the front is expanded as pi_0 + pi_1/A + ...,
pi_{j+1} U = -pi_j V, and c_j is the coefficient of A^-j in the mean velocity
of the rightmost 1 itself (births at rate A/2 when site 1 is vacant, minus the
jumps at its death).  Deaths are kept in |x| <= N.  Compared with coefficients.py.
"""
import sys
from fractions import Fraction as Fr
from collections import defaultdict
import coefficients as cf

N = int(sys.argv[1]) if len(sys.argv) > 1 else 6
JM = 3


def births(s, r):
    out = []
    for x in s:
        t = s - {x}
        if x < 0:
            for y in (x - 1, x + 1):
                if y not in s:
                    out.append((Fr(1, 2), t))
        else:
            if x + 1 not in s:
                out.append((r / 2, t))
            if x == 1:                      # the 1 at 0 gives birth, front moves to 1
                out.append((Fr(1, 2), frozenset(z - 1 for z in t)))
            elif x - 1 not in s:
                out.append((r / 2, t))
    return out


def deaths(s, r, k):
    out = []
    d = 1
    while -d in s:
        d += 1
    # the 1 at 0 dies: front jumps to -d; sites -d+1..0 are vacant
    out.append((Fr(1), frozenset({z + d for z in s if z != 0 and not (-d < z < 0)} | set(range(1, d + 1))), d))
    for x in range(-N, N + 1):
        if x != 0 and x not in s:
            rate = k if (x == 1) else Fr(1)
            out.append((rate, s | {x}, 0))
    return out


def coeffs(r, k):
    pi = {frozenset(): Fr(1)}
    c = []
    for j in range(JM + 1):
        src = defaultdict(Fr)               # pi_j V
        jump = Fr(0)
        for s, m in pi.items():
            for rate, t, d in deaths(s, r, k):
                src[t] += m * rate
                src[s] -= m * rate
                jump += m * rate * d
        layers = defaultdict(set)
        for s in src:
            layers[len(s)].add(s)
        new, inflow = {}, defaultdict(Fr)
        for n in range(max(layers), 0, -1):
            for s in list(layers[n]):
                b = births(s, r)
                tot = sum(x for x, _ in b)
                m = (inflow[s] + src[s]) / tot
                if m:
                    new[s] = m
                    for rate, t in b:
                        inflow[t] += m * rate
                        layers[n - 1].add(t)
        new[frozenset()] = -sum(new.values())
        c.append(sum(m for s, m in new.items() if 1 in s) / 2 - jump)
        pi = new
    return c


if __name__ == "__main__":
    sym = [cf.F(j, cf.ZERO) for j in range(JM + 1)]
    for r, k in ((Fr(2), Fr(2)), (Fr(3, 2), Fr(3, 2)), (Fr(3), Fr(3)), (Fr(3, 2), Fr(7, 4)), (Fr(5, 3), Fr(1, 2))):
        a = coeffs(r, k)
        b = [x(r, k) for x in sym]
        print("r=%s k=%s N=%d" % (r, k, N), [str(x) for x in a], "agree:", a == b, flush=True)
