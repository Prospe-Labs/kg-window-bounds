#!/usr/bin/env python3
"""cross_check.py -- compares our enclosures of the coefficients c_l (smooth.py) with the second enclosure, and recomputes
the bound from each set of intervals with our multipliers.  Exact fractions.
Usage: cross_check.py c.csv second-enclosure.json mu.json"""
import sys, json
from fractions import Fraction as Fr
import bound
c = bound.read_c(sys.argv[1]); A = {l: (a - e, a + e) for l, (a, e) in c.items()}
D = json.load(open(sys.argv[2])); sc = 1 << D['bits']; B = {l: (Fr(lo, sc), Fr(hi, sc)) for l, lo, hi in D['coeff']}
M = json.load(open(sys.argv[3])); mp = M['mprime']; G = M['scale_bits']; t_lo = Fr(int(M['t_lo']), 2 ** G); eta = Fr(561, 1000)
ls = sorted(A); assert ls == sorted(B) and ls == list(range(1, ls[-1] + 1, 2))
print(f'model sha256 recorded in the second enclosure: {D["sha256"]}')
print(f'degrees: {len(ls)} (odd, 1 to {ls[-1]})')
print(f'pairs of intervals that intersect: {sum(max(A[l][0], B[l][0]) <= min(A[l][1], B[l][1]) for l in ls)} of {len(ls)}')
print(f'ours inside the second: {sum(B[l][0] <= A[l][0] and A[l][1] <= B[l][1] for l in ls)} of {len(ls)}')
print(f'largest distance between centres: {float(max(abs((A[l][0] + A[l][1]) / 2 - (B[l][0] + B[l][1]) / 2) for l in ls)):.2e}')
for name, X in (('ours', A), ('second', B)):
    print(f'{name}: largest radius {float(max((X[l][1] - X[l][0]) / 2 for l in ls)):.3e}; intervals for l >= 3 that contain zero: {sum(X[l][0] <= 0 <= X[l][1] for l in ls[1:])}')
    gam = Fr(0)
    for l in range(3, 2 * mp, 2):
        lo, hi = (Fr(int(v), 2 ** G) for v in M['mu'][str(l)]); gam += max(abs(lo), abs(hi)) * max(abs(X[l][0]), abs(X[l][1]))
    print(f"{name}: bound for m' = {mp} from these intervals: K_G(3) <= {bound.dec_up((1 + gam / eta) / (t_lo * X[1][0]), 13)}")
