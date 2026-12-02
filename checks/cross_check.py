#!/usr/bin/env python3
"""Compare every enclosure of the coefficients c_n in this repository, for K_G(3) and for K_G(4).

Standard library only, exact fractions.  Usage (from anywhere):  python -I -B checks/cross_check.py

For each constant it reads the certificate of the verifier distributed here and the interval files of the other
programs, checks that every pair of intervals intersects, reports which sets are nested, and evaluates the window
bound from each set of intervals with the kernel data of the distributed verifier (eta = 561/1000).
"""
import csv
import json
import re
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ETA = Fr(561, 1000)


def dec_up(x, digits=13):
    n = -((-x.numerator * 10 ** digits) // x.denominator)
    s = str(n).rjust(digits + 1, '0')
    return s[:-digits] + '.' + s[-digits:]


def read_csv(path):
    rows = list(csv.reader(open(path, encoding='utf-8')))[1:]
    return {int(r[0]): (Fr(r[1]), Fr(r[2])) for r in rows if r}


def read_triples(path):
    """A JSON list of [n, lo, hi] whose endpoints are decimal numbers or decimal strings; decimals are read exactly."""
    text = open(path, encoding='utf-8').read()
    found = re.findall(r'\[\s*(\d+)\s*,\s*"?(-?[0-9.]+(?:[eE][-+]?\d+)?)"?\s*,\s*"?(-?[0-9.]+(?:[eE][-+]?\d+)?)"?\s*\]', text)
    return {int(n): (Fr(a), Fr(b)) for n, a, b in found}


def meet(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])


def inside(x, y):
    return y[0] <= x[0] and x[1] <= y[1]


def report(title, sets, degrees, bound, name_of_constant):
    print(title)
    names = list(sets)
    for name in names:
        s = sets[name]
        assert all(a <= b for a, b in s.values()), name
        common = [n for n in degrees if n in s]
        print('  %-28s degrees %4d   largest radius %.3e' % (name, len(common), float(max((s[n][1] - s[n][0]) / 2 for n in common))))
    bad = 0
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            common = [n for n in degrees if n in sets[a] and n in sets[b]]
            m = sum(meet(sets[a][n], sets[b][n]) for n in common)
            ab = sum(inside(sets[a][n], sets[b][n]) for n in common)
            ba = sum(inside(sets[b][n], sets[a][n]) for n in common)
            bad += len(common) - m
            print('  %s x %s: intersect %d of %d; first inside second %d; second inside first %d' % (a, b, m, len(common), ab, ba))
    for name in names:
        if all(n in sets[name] for n in degrees):
            print('  bound from %-28s %s <= %s' % (name + ':', name_of_constant, dec_up(bound(sets[name]))))
    return bad


def kg3():
    c = {}
    for ln in open(ROOT / 'results' / 'c-1201.csv').read().split('\n')[1:]:
        if ln.strip():
            n, a, e = ln.split(',')
            c[int(n)] = (Fr(float(a)) - Fr(float(e)), Fr(float(a)) + Fr(float(e)))
    d = json.load(open(ROOT / 'results' / 'second-enclosure.json'))
    sc = 1 << d['bits']
    second = {n: (Fr(lo, sc), Fr(hi, sc)) for n, lo, hi in d['coeff']}
    third = {n: (Fr(float(a)), Fr(float(b))) for n, (a, b) in
             ((int(r[0]), (r[1], r[2])) for r in list(csv.reader(open(ROOT / 'checks' / 'kg3-enclosure-3.csv')))[1:])}
    ball = read_triples(ROOT / 'checks' / 'kg3-enclosure-4-ball-arithmetic.json')
    adaptive = read_csv(ROOT / 'checks' / 'kg3-adaptive-quadrature-c1-c3.csv')
    m = json.load(open(ROOT / 'results' / 'mu-601.json'))
    mp, g = m['mprime'], m['scale_bits']
    t_lo = Fr(int(m['t_lo']), 2 ** g)
    mu = {n: max(abs(Fr(int(v), 2 ** g)) for v in m['mu'][str(n)]) for n in range(3, 2 * mp, 2)}
    degrees = list(range(1, 2 * mp, 2))
    assert sorted(c) == sorted(second) == sorted(third) == sorted(ball) == degrees and sorted(adaptive) == [1, 3]

    def bound(s):
        gam = sum(mu[n] * max(abs(s[n][0]), abs(s[n][1])) for n in degrees[1:]) / ETA
        assert s[1][0] > 0 and t_lo > 0
        return (1 + gam) / (t_lo * s[1][0])

    sets = {'1 (verify/, results/)': c, '2 (results/second-enclosure)': second, '3 (kg3-enclosure-3)': third,
            '4 (ball arithmetic)': ball, 'adaptive quadrature (c1, c3)': adaptive}
    return report("K_G(3), model J8b, odd degrees 1 to %d, m' = %d" % (degrees[-1], mp), sets, degrees, bound, 'K_G(3)')


def kg4():
    d = json.loads((ROOT / 'd4' / 'results4' / 'G2-561.json').read_bytes())
    sc = 1 << d['bits']
    first = {n: (Fr(a, sc), Fr(b, sc)) for n, a, b in d['coeff']}
    second = read_csv(ROOT / 'checks' / 'kg4-enclosure-2.csv')
    third = read_triples(ROOT / 'checks' / 'kg4-enclosure-3.json')
    w = d['janela']
    m, ws = w['m'], w['window_scale']
    t_lo = Fr(w['t'][0], ws)
    mu = [max(abs(Fr(a, ws)), abs(Fr(b, ws))) for a, b in w['mu']]
    degrees = list(range(1, 2 * m, 2))
    assert sorted(first) == sorted(second) == sorted(third) == degrees and len(mu) == m

    def bound(s):
        gam = sum(z * max(abs(s[n][0]), abs(s[n][1])) for n, z in zip(degrees[1:], mu[1:])) / ETA
        assert s[1][0] > 0 and t_lo > 0
        return (1 + gam) / (t_lo * s[1][0])

    sets = {'1 (d4/)': first, '2 (kg4-enclosure-2)': second, '3 (kg4-enclosure-3)': third}
    return report("K_G(4), model G2, odd degrees 1 to %d, m' = %d" % (degrees[-1], m), sets, degrees, bound, 'K_G(4)')


if __name__ == '__main__':
    bad = kg3()
    print()
    bad += kg4()
    print()
    print('disjoint pairs of intervals in total: %d' % bad)
    if bad:
        raise SystemExit(1)
