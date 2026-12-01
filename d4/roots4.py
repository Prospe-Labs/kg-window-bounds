"""Outward 192-bit arithmetic for roots of unity and Laurent checks."""

from fractions import Fraction as F
from math import factorial

S = 1 << 192
ZERO = (0, 0)
ONE = (S, S)


def enclose(x):
    x = F(x) * S
    return (x.numerator // x.denominator, -((-x.numerator) // x.denominator))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[1], -a[0]


def times(a, k):
    return (a[0] * k, a[1] * k) if k >= 0 else (a[1] * k, a[0] * k)


def over(a, k):
    assert k > 0
    return a[0] // k, -((-a[1]) // k)


def prod(a, b):
    v = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(v) // S, -((-max(v)) // S)


def invpos(a):
    assert a[0] > 0
    return S * S // a[1], -((-S * S) // a[0])


def atan_inv(q):
    partial = F(0)
    for j in range(300):
        term = F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1))
        if abs(term) * S < 1:
            a, b = sorted((partial, partial + term))
            return enclose(a)[0], enclose(b)[1]
        partial += term
    raise ArithmeticError("atan")


PI = add(times(atan_inv(5), 16), times(atan_inv(239), -4))


def cis(t):
    bound = max(abs(t[0]), abs(t[1]))
    halvings = max(0, bound.bit_length() - S.bit_length() + 1)
    y = over(t, 1 << halvings)
    assert max(abs(y[0]), abs(y[1])) <= S
    # Taylor expansion of exp(iy); each component remainder is at most 1/57!.
    re, im = ONE, ZERO
    term = ONE
    for j in range(1, 57):
        term = over(prod(term, y), j)
        if j % 4 >= 2:
            part = neg(term)
        else:
            part = term
        if j % 2:
            im = add(im, part)
        else:
            re = add(re, part)
    eps = enclose(F(1, factorial(57)))[1]
    z = (add(re, (-eps, eps)), add(im, (-eps, eps)))
    for _ in range(halvings):
        z = cmul(z, z)
    return z


def cmul(z, w):
    return (
        add(prod(z[0], w[0]), neg(prod(z[1], w[1]))),
        add(prod(z[0], w[1]), prod(z[1], w[0])),
    )
