#!/usr/bin/env python3
"""bound.py -- step 3: the final upper bound with EXACT fractions.

    K_G(3) <= (1 + Gamma) / (t* c_1),    Gamma = (1/eta) sum_{l odd, 3 <= l <= 2m'-1} |mu_l| |c_l|,    eta = 561/1000.

Inputs: c-L.csv (float centre and error bound, step 1) and mu-m'.json (step 2).
Uses:  c_1 >= centre - error;  |c_l| <= |centre| + error;  |mu_l| <= max(|lo|, |hi|);  t* >= t_lo.
Also checks  eta <= (2/pi) ln(1 + sqrt 2)  (equivalent to sinh(eta pi/2) <= 1) with fractions.
Usage: bound.py c.csv mu.json [output.json]"""
import sys, json
from fractions import Fraction as Fr

def read_c(f):
    c = {}
    for ln in open(f).read().split('\n')[1:]:
        if ln.strip():
            l, a, b = ln.split(','); c[int(l)] = (Fr(float(a)), Fr(float(b)))      # float -> fraction is exact
    return c

def krivine_ok(eta=Fr(561, 1000)):
    pi_hi = Fr(31415927, 10 ** 7)                                                   # pi < 3.1415927
    x = eta * pi_hi / 2; s = Fr(0); term = x; N = 12
    for k in range(N): s += term; term = term * x * x / ((2 * k + 2) * (2 * k + 3))
    rest = term / (1 - x * x / ((2 * N + 2) * (2 * N + 3)))                         # geometric tail
    return s + rest < 1, float(s + rest)

def dec_up(x, digits=16):
    n = -((-x.numerator * 10 ** digits) // x.denominator); s = str(n).rjust(digits + 1, '0'); return s[:-digits] + '.' + s[-digits:]
def dec_down(x, digits=16):
    n = (x.numerator * 10 ** digits) // x.denominator; s = str(n).rjust(digits + 1, '0'); return s[:-digits] + '.' + s[-digits:]

def final(cf, muf):
    c = read_c(cf); M = json.load(open(muf)); mp = M['mprime']; G = M['scale_bits']; eta = Fr(561, 1000)
    ok, sh = krivine_ok(eta); assert ok
    t_lo = Fr(int(M['t_lo']), 2 ** G); c1_lo = c[1][0] - c[1][1]; assert c1_lo > 0 and t_lo > 0
    gam = Fr(0); gam1 = Fr(0); sum_c = Fr(0)
    for l in range(3, 2 * mp, 2):
        assert l in c, f'c_{l} is missing'
        cb = abs(c[l][0]) + c[l][1]; lo, hi = (Fr(int(v), 2 ** G) for v in M['mu'][str(l)]); assert lo <= hi
        mub = max(abs(lo), abs(hi)); assert mub <= 1 + Fr(1, 10 ** 30)
        gam += mub * cb; gam1 += cb; sum_c += cb
    gam /= eta; gam1 /= eta
    K = (1 + gam) / (t_lo * c1_lo); K1 = (1 + gam1) / (t_lo * c1_lo)
    return dict(mprime=mp, eta='561/1000', sinh_eta_pi_over_2_upper=sh, t_lo=dec_down(t_lo, 30), c1_lo=dec_down(c1_lo, 20),
                sum_of_c_bounds=dec_up(sum_c, 24), Gamma=dec_up(gam, 24), Gamma_with_mu_equal_1=dec_up(gam1, 24),
                K_upper=dec_up(K, 16), K_upper_with_mu_equal_1=dec_up(K1, 16), K_float=float(K), K1_float=float(K1))

if __name__ == '__main__':
    r = final(sys.argv[1], sys.argv[2]); print(json.dumps(r, indent=1))
    if len(sys.argv) > 3: json.dump(r, open(sys.argv[3], 'w'), indent=1)
