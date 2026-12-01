#!/usr/bin/env python3
"""kernel.py -- step 2: rigorous enclosures of t* and of the multipliers mu_l of the Szego kernel.

n = m' + 1;  q(t) = P_n(t)/(t - t*), t* = largest zero of the Legendre polynomial P_n;  kernel k = q^2
(degree 2n - 2 = 2m', k >= 0);  mu_l = int k P_l / int k.

(a) t*: Newton approximation (not rigorous), then a PROOF by Sturm counting with EXACT integers:
    S_j = j! 2^{qj} P_j(A/2^q):  S_{j+1} = (2j+1) A S_j - j^2 2^{2q} S_{j-1}.  The number of sign changes of
    (S_0..S_n) is the number of zeros of P_n larger than the point.  V(a) = 1 and V(b) = 0  =>  t* in (a, b).
(b) e_l = int P_n^2 P_l = 2 (n n l; 0 0 0)^2  (exact rational, closed form; even l only):
    e_0 = 2/(2n+1),   e_{2g+2}/e_{2g} = (2g+1)^2 (n+g+1)(n-g) / [(g+1)^2 (2n-2g-1)(2n+2g+3)].
(c) d_l = int P_n q P_l,  b_l = int q^2 P_l.  From (t - t*) q = P_n and (2l+1) t P_l = (l+1) P_{l+1} + l P_{l-1}:
    (l+1) d_{l+1} = (2l+1)(e_l + t* d_l) - l d_{l-1},   d_0 = 0
    (l+1) b_{l+1} = (2l+1)(d_l + t* b_l) - l b_{l-1},   b_0 = 2/(1 - t*^2)   (Gauss rule with the n zeros of P_n: q vanishes at all nodes but t*)
    mu_l = b_l / b_0.    (This also gives mu_1 = t*, and b_l = 0 for l >= 2n - 1: used as a built-in check.)
Arithmetic: fixed-point intervals on integers (B bits); t* enclosed with width 2^-(q-2).
Usage: kernel.py m' [output.json]"""
import sys, json, math, time
from fractions import Fraction

def sturm(n, A, q):
    """number of sign changes of P_0..P_n at the point A/2^q (exact)"""
    s0 = 1; s1 = A; changes = 0; sign = 1; Q2 = 1 << (2 * q)
    assert s1 != 0
    if s1 < 0: changes += 1; sign = -1
    for j in range(1, n):
        s0, s1 = s1, (2 * j + 1) * A * s1 - j * j * Q2 * s0
        assert s1 != 0
        sg = 1 if s1 > 0 else -1
        if sg != sign: changes += 1; sign = sg
    return changes

def newton(n, B=600):
    """approximation of the largest zero of P_n in fixed point (not rigorous)"""
    ONE = 1 << B; t = int(math.cos(2.404825557695773 / (n + 0.5)) * 2 ** 60) << (B - 60)
    for _ in range(12):
        p0, p1 = ONE, t
        for j in range(1, n): p0, p1 = p1, ((2 * j + 1) * ((t * p1) >> B) - j * p0) // (j + 1)
        dp = (n * (((t * p1) >> B) - p0) << B) // (((t * t) >> B) - ONE)          # P_n' = n (t P_n - P_{n-1})/(t^2 - 1)
        t = t - (p1 << B) // dp
    return t, B

def multipliers(mprime, q=1800, B=3400):
    n = mprime + 1; T0 = time.time()
    t, Bn = newton(n, q + 64); A0 = t >> (Bn - q)
    a = A0 - 2; b = A0 + 2                                                 # rational end points a/2^q, b/2^q
    Va, Vb = sturm(n, a, q), sturm(n, b, q); assert Va == 1 and Vb == 0, (Va, Vb)
    ONE = 1 << B; tl = a << (B - q); th = b << (B - q)                      # t* in [tl, th]/2^B, 0 < tl
    e = [Fraction(0)] * (2 * n + 3); e[0] = Fraction(2, 2 * n + 1)          # exact e_l -> intervals
    for g in range(0, n):
        e[2 * g + 2] = e[2 * g] * Fraction((2 * g + 1) ** 2 * (n + g + 1) * (n - g), (g + 1) ** 2 * (2 * n - 2 * g - 1) * (2 * n + 2 * g + 3))
    assert e[2 * n] > 0
    eI = [((x.numerator << B) // x.denominator, -((-(x.numerator << B)) // x.denominator)) for x in e]
    def mul_t(lo, hi):                                                   # [lo,hi] * [tl,th], t > 0
        return ((lo * (tl if lo >= 0 else th)) >> B, -((-(hi * (th if hi >= 0 else tl))) >> B))
    Lmax = 2 * n + 2
    d = [(0, 0)]; x = mul_t(*d[0]); d.append((eI[0][0] + x[0], eI[0][1] + x[1]))
    for l in range(1, Lmax):
        x = mul_t(*d[l]); lo = (2 * l + 1) * (eI[l][0] + x[0]) - l * d[l - 1][1]; hi = (2 * l + 1) * (eI[l][1] + x[1]) - l * d[l - 1][0]
        d.append((lo // (l + 1), -((-hi) // (l + 1))))
    u_lo = ONE - (((th * th) >> B) + 1); u_hi = ONE - ((tl * tl) >> B); assert u_lo > 0            # b_0 = 2/(1 - t*^2)
    b0 = ((2 * ONE << B) // u_hi, -((-(2 * ONE << B)) // u_lo))
    bb = [b0]; x = mul_t(*b0); bb.append((d[0][0] + x[0], d[0][1] + x[1]))
    for l in range(1, Lmax):
        x = mul_t(*bb[l]); lo = (2 * l + 1) * (d[l][0] + x[0]) - l * bb[l - 1][1]; hi = (2 * l + 1) * (d[l][1] + x[1]) - l * bb[l - 1][0]
        bb.append((lo // (l + 1), -((-hi) // (l + 1))))
    mu = []                                                              # mu_l = b_l/b_0 (b_0 > 0)
    for l in range(0, Lmax + 1):
        lo, hi = bb[l]
        mlo = (lo << B) // (b0[1] if lo >= 0 else b0[0]); mhi = -((-(hi << B)) // (b0[0] if hi >= 0 else b0[1]))
        mu.append((mlo, mhi))
    width = max(h - l for l, h in mu)
    # built-in checks: mu_0 = 1, mu_1 = t*, mu_l = 0 for l >= 2n - 1
    assert mu[0][0] <= ONE <= mu[0][1] and mu[1][0] <= th and mu[1][1] >= tl
    for l in range(2 * n - 1, Lmax + 1): assert mu[l][0] <= 0 <= mu[l][1] and (mu[l][1] - mu[l][0]).bit_length() < B - 200, l
    G = 260                                                               # binary digits kept in the output
    def down(v): return v >> (B - G)
    def up(v): return -((-v) >> (B - G))
    return dict(mprime=mprime, n=n, q=q, B=B, scale_bits=G, t_lo=str(down(tl)), t_hi=str(up(th)), sturm=[Va, Vb],
                max_width_bits=width.bit_length() - B, seconds=time.time() - T0,
                mu={str(l): [str(down(mu[l][0])), str(up(mu[l][1]))] for l in range(0, 2 * n)})

if __name__ == '__main__':
    mp = int(sys.argv[1]); o = multipliers(mp); G = o['scale_bits']
    json.dump(o, open(sys.argv[2] if len(sys.argv) > 2 else f'mu-{mp}.json', 'w'))
    f = lambda s: int(s) / 2 ** G
    print(f"m' = {mp}: t* in [{f(o['t_lo']):.17f}, ...] (width 2^-{o['q'] - 2}); Sturm counts {o['sturm']}; largest width of the mu: 2^{o['max_width_bits']}; {o['seconds']:.1f}s")
