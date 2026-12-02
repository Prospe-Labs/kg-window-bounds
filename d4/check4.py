"""Rebuild the dimension-four window and its quotient with Python integers.

The input moments are the signed dyadic intervals written by verify4.py.
The window is built from Laurent convolutions independently of window4.py.
"""
import argparse
import json
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import roots4 as fx
import window4

G2_SHA256 = "91e2e00a18b1fb42a0e15eb48bc9962dcc5987eb8477fa979af2021d21478b77"
ETA = Fraction(561, 1000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_interval(box, scale):
    a, b = box
    require(type(a) is int and type(b) is int and a <= b and scale > 0, "invalid interval")
    return Fraction(a, scale), Fraction(b, scale)


def maxabs(box):
    return max(map(abs, box))


def decimal_up(x):
    n = -((-x.numerator * 10**12) // x.denominator)
    return f"{n // 10**12}.{n % 10**12:012d}"


def laurent(m):
    t = fx.cis(fx.over(fx.PI, m + 2))[0]
    v = [fx.cis(fx.over(fx.times(fx.PI, j + 1), m + 2))[1] for j in range(m + 1)]
    require(all(a > 0 for a, b in v), "positive sine coefficients required")
    coefficients = {}
    for k in range(-m, m + 1):
        terms = v[abs(k)::2]
        coefficients[k] = tuple(sum(z[h] for z in terms) for h in (0, 1))

    def convolution(n):
        terms = [fx.prod(a, coefficients[n-k]) for k, a in coefficients.items() if n-k in coefficients]
        return tuple(sum(z[h] for z in terms) for h in (0, 1))

    def h(n):
        return fx.add(convolution(n), fx.neg(convolution(n + 2)))

    norm = h(0)
    require(norm[0] > 0, "positive kernel mass required")
    inverse = fx.invpos(norm)
    mu = [fx.over(fx.prod(h(n), inverse), n+1) for n in range(1, 2*m, 2)]
    return read_interval(t, fx.S), [read_interval(z, fx.S) for z in mu]


def quotient(moments, t, mu):
    gamma = sum(maxabs(x)*maxabs(y) for x, y in zip(moments[1:], mu[1:], strict=True)) / ETA
    require(t[0] > 0 and moments[0][0] > 0, "positive denominator required")
    return gamma, (1+gamma) / (t[0]*moments[0][0])


def absolute_interval(box):
    lo, hi = box
    return max(Fraction(0), lo, -hi), maxabs(box)


def recipe_gap_lower(moments, competitor, best):
    """Lower bound the difference with a common unknown moment at each degree."""
    root, weights = competitor
    best_root, best_weights = best
    difference = 1/root[1] - 1/best_root[0]
    for i in range(1, len(best_weights)):
        weight_lo = weights[i][0] if i < len(weights) else 0
        delta = weight_lo - best_weights[i][1]
        lo, hi = absolute_interval(moments[i])
        difference += delta * (lo if delta >= 0 else hi) / ETA
    return difference / (moments[0][1] if difference >= 0 else moments[0][0])


def compare_windows(moments):
    """Use the same moment intervals for four independently constructed windows."""
    pi = window4.pi_interval()
    window4.eta_check(pi)
    ceilings = {}
    windows = {}
    for index in (161, 201, 241, 281):
        root, multipliers = window4.window(index, pi)
        t = read_interval(root, window4.S)
        mu = [read_interval(multipliers[n], window4.S) for n in range(1, 2*index, 2)]
        other_t, other_mu = laurent(index)
        for outer, inner in zip([t]+mu, [other_t]+other_mu, strict=True):
            require(outer[0] <= inner[0] <= inner[1] <= outer[1], "Laurent enclosure mismatch")
        _, primary_bound = quotient(moments[:index], t, mu)
        _, other_bound = quotient(moments[:index], other_t, other_mu)
        require(decimal_up(primary_bound) == decimal_up(other_bound), "decimal ceilings differ")
        ceilings[index] = primary_bound
        absolute = [absolute_interval(box) for box in mu]
        windows[index] = (t, [(lo/t[1], hi/t[0]) for lo, hi in absolute])
        print(f"Window {index}: {decimal_up(primary_bound)} (both ceilings)")
    require(min(ceilings, key=ceilings.get) == 281, "window ordering changed")
    print("Smallest of the four upper bounds at window:", 281)
    for index in (161, 201, 241):
        lower = recipe_gap_lower(moments, windows[index], windows[281])
        require(lower > Fraction("0.000028219719"), "insufficient recipe gap")
        units = lower * 10**12
        whole = units.numerator // units.denominator
        print(f"Recipe gap {index} minus 281, rounded down: {whole//10**12}.{whole%10**12:012d}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", nargs="?", type=Path, default=HERE/"results4"/"G2-561.json")
    args = parser.parse_args()
    model_bytes = (HERE/"model"/"G2.json").read_bytes()
    digest = sha256(model_bytes).hexdigest()
    data = json.loads(args.certificate.read_bytes())
    require(digest == data["sha256"] == G2_SHA256, "model hash mismatch")
    model = json.loads(model_bytes)
    weights = [Fraction(p["peso"]) for p in model["pares"]]
    require(len(weights) == 8 and min(weights) > 0 and sum(weights) == 1, "invalid mixture")
    require(Fraction(data["massa_entrada"]) == Fraction(data["massa_usada"]) == 1, "certificate mass mismatch")
    scale = 1 << data["bits"]
    rows = data["coeff"]
    require([n for n, a, b in rows] == list(range(1, data["L"]+1, 2)), "missing harmonic degree")
    boxes = [read_interval((a, b), scale) for n, a, b in rows]
    require(max((b-a)/2 for a, b in boxes) == Fraction(data["raio_maximo"]), "radius mismatch")
    win = data["janela"]
    m = win["m"]
    require(1 <= m <= len(boxes) and len(win["mu"]) == m, "incomplete window")
    t2, mu2 = laurent(m)
    t1 = read_interval(win["t"], win["window_scale"])
    mu1 = [read_interval(z, win["window_scale"]) for z in win["mu"]]
    count = 0
    for w, z in zip([t1]+mu1, [t2]+mu2, strict=True):
        require(max(w[0], z[0]) <= min(w[1], z[1]), "disjoint window intervals")
        count += int(w[0] <= z[0] <= z[1] <= w[1])
    gamma1, k1 = quotient(boxes[:m], t1, mu1)
    gamma2, k2 = quotient(boxes[:m], t2, mu2)
    require(gamma1 == Fraction(win["Gamma_sup"]) and k1 == Fraction(win["K_sup"]), "stored quotient mismatch")
    require(decimal_up(k1) == win["decimal_sup"], "stored decimal is not the directed ceiling")
    print("Model SHA-256:", digest)
    print("Odd moments:", len(boxes), "window index:", m)
    print("Intersecting window intervals (root and odd multipliers):", m+1)
    print("Laurent intervals contained in primary intervals:", count)
    print("Primary Gamma upper bound:", gamma1)
    print("Primary rational upper bound:", k1)
    print("Independent Laurent Gamma upper bound:", gamma2)
    print("Independent Laurent rational upper bound:", k2)
    print("Primary and Laurent decimal ceilings:", decimal_up(k1), decimal_up(k2))
    if len(boxes) >= 281:
        compare_windows(boxes)


if __name__ == "__main__":
    main()
