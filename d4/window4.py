"""Outward 160-bit arithmetic for the dimension-four positive window."""

from fractions import Fraction as Q
from math import factorial

S = 1 << 160
ETA = Q(561, 1000)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def no_duplicates(pairs):
    out = {}
    for key, val in pairs:
        require(key not in out, "duplicate JSON key")
        out[key] = val
    return out


def ceildiv(a, b):
    return -((-a) // b)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def scale(x, p, d=1):
    if p < 0:
        x = x[::-1]
    return x[0] * p // d, ceildiv(x[1] * p, d)


def mul(x, y):
    corners = [a * b for a in x for b in y]
    return min(corners) // S, ceildiv(max(corners), S)


def div(x, y):
    require(y[0] > 0, "divisor must be positive")
    return (
        min(a * S // b for a in x for b in y),
        max(ceildiv(a * S, b) for a in x for b in y),
    )


def pi_interval():
    def inverse_atan(q):
        lo = hi = 0
        for j in range(52):
            d = (2 * j + 1) * q ** (2 * j + 1)
            a = (-1) ** j * S
            lo += a // d
            hi += ceildiv(a, d)
        require(105 * q**105 > S, "arctangent remainder")
        return lo, hi + 1

    return add(scale(inverse_atan(5), 16), scale(inverse_atan(239), -4))


def trig(x, start):
    """Enclose sin (start=1) or cos (start=0) using 100 Taylor terms."""
    require(0 <= x[0] <= x[1] < 4 * S, "trigonometric argument")
    term = x if start else (S, S)
    xx = mul(x, x)
    y = (0, 0)
    for j in range(100):
        y = add(y, term if j % 2 == 0 else neg(term))
        k = 2 * j + start
        term = scale(mul(term, xx), 1, (k + 1) * (k + 2))
    require(S * 4 ** (200 + start) < factorial(200 + start), "trigonometric remainder")
    return y[0], y[1] + 1


def window(m, pi):
    """Linearize U_a U_b using a difference array for each parity."""
    v = [trig(scale(pi, j, m + 2), 1) for j in range(1, m + 2)]
    total = (0, 0)
    diff = [(0, 0)] * (2 * m + 3)
    for a, x in enumerate(v):
        total = add(total, mul(x, x))
        for b in range(a + 1):
            z = scale(mul(x, v[b]), 1 if a == b else 2)
            lo, hi = a - b, a + b + 2
            diff[lo] = add(diff[lo], z)
            diff[hi] = add(diff[hi], neg(z))
    odd_even = [(0, 0), (0, 0)]
    mu = []
    for n, z in enumerate(diff[: 2 * m + 1]):
        odd_even[n % 2] = add(odd_even[n % 2], z)
        mu.append(div(odd_even[n % 2], scale(total, n + 1)))
    return trig(scale(pi, 1, m + 2), 0), mu


def eta_check(pi):
    x = Q(pi[1], S) * ETA / 2
    require(x < 1, "argument of the local-column lemma")
    upper = sum(x**j / factorial(j) for j in range(1, 26, 2))
    upper += Q(1, factorial(27)) / (1 - Q(1, 28 * 29))
    require(upper < 1, "sinh(s) < 1")


def upper_decimal(x):
    q = ceildiv(x.numerator * 10**12, x.denominator)
    return f"{q // 10**12}.{q % 10**12:012d}"
