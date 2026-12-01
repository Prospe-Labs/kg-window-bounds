"""Compare the certificate with the intervals of a second, independent program.

Standard library only.  Usage:  python -I -B cross_check4.py [certificate] [second-enclosure]

Checks that the 161 pairs of intervals intersect, counts how many of the second lie inside the first, and
evaluates the window bound from the second set of intervals with the window stored in the certificate
(exact fractions, eta = 561/1000).
"""

import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ETA = Fraction(561, 1000)


def maxabs(box):
    return max(abs(box[0]), abs(box[1]))


def decimal_up(x, digits=13):
    q = -((-x.numerator * 10**digits) // x.denominator)
    return f"{q // 10**digits}.{q % 10**digits:0{digits}d}"


def bound(boxes, t, mu):
    gamma = sum(maxabs(c) * maxabs(z) for c, z in zip(boxes[1:], mu[1:], strict=True)) / ETA
    assert t[0] > 0 and boxes[0][0] > 0
    return (1 + gamma) / (t[0] * boxes[0][0])


def main():
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results4" / "G1-321.json"
    second_path = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results4" / "second-enclosure.json"
    cert = json.loads(cert_path.read_bytes())
    second = json.loads(second_path.read_bytes())

    scale = 1 << cert["bits"]
    degrees = list(range(1, cert["L"] + 1, 2))
    assert [n for n, a, b in cert["coeff"]] == degrees
    first = [(Fraction(a, scale), Fraction(b, scale)) for n, a, b in cert["coeff"]]
    assert [n for n, lo, hi in second["intervals"]] == degrees
    other = [(Fraction(lo), Fraction(hi)) for n, lo, hi in second["intervals"]]
    assert all(a <= b for a, b in first) and all(a <= b for a, b in other)

    meet = sum(max(x[0], y[0]) <= min(x[1], y[1]) for x, y in zip(first, other))
    inside = sum(x[0] <= y[0] and y[1] <= x[1] for x, y in zip(first, other))

    win = cert["janela"]
    m, ws = win["m"], win["window_scale"]
    t = (Fraction(win["t"][0], ws), Fraction(win["t"][1], ws))
    mu = [(Fraction(a, ws), Fraction(b, ws)) for a, b in win["mu"]]
    assert len(mu) == m <= len(first)

    print("degrees compared (odd, 1 to %d): %d" % (cert["L"], len(degrees)))
    print("pairs of intervals that intersect: %d" % meet)
    print("intervals of the second enclosure inside those of the certificate: %d" % inside)
    print("largest radius, certificate: %.3e" % float(max((b - a) / 2 for a, b in first)))
    print("largest radius, second enclosure: %.3e" % float(max((b - a) / 2 for a, b in other)))
    print("window index m' = %d, eta = 561/1000" % m)
    print("bound from the certificate intervals:      K_G(4) <= " + decimal_up(bound(first[:m], t, mu)))
    print("bound from the second enclosure intervals: K_G(4) <= " + decimal_up(bound(other[:m], t, mu)))
    if meet != len(degrees):
        raise SystemExit("some intervals are disjoint")


if __name__ == "__main__":
    main()
