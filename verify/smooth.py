#!/usr/bin/env python3
"""smooth.py -- step 1: rigorous enclosures of the zonal coefficients c_l (l odd, l <= L) of a mixture of pairs of
"wavy hemispheres" on the sphere S^2.  Standard library + numpy.  The derivation of every bound is in PROOF.md, section 5.

Model.  A side is the function a(theta, phi) = +1 if theta < pi/2 + q(phi), -1 otherwise, with
    q(phi) = sum_k A_k cos(k phi) + B_k sin(k phi),   k odd, rational A_k, B_k     (so q(phi + pi) = -q(phi) and a is odd).
A pair is two sides (Alice, Bob) and a rational weight > 0; the weights sum to at most 1.

Formulas (exact).  With w = e^{it}, the normalised associated Legendre function is, up to a phase common to both sides,
    Pbar_n^m(cos t) = sqrt(rho_nm) sum_k V_n[k] w^k,   V_m = (w - 1/w)^m,
    V_{n+1} = (2n+1)(w + 1/w) V_n - 4 (n+m)(n-m) V_{n-1}   (integers),   rho_nm = (2n+1) ((2m-1)!!)^2 / (4^n (n+m)! (n-m)!).
For l odd and 0 <= m <= l the harmonic coefficient of a side is, up to that phase,
    a_lm = sum_{s=1}^{(l+1)/2} kappa_s W_{2s,m}  -  [m = 0] sum_s (-1)^s kappa_s  +  [m odd] i d_1 qhat_m,
    kappa_s = (-1)^s sqrt(rho_lm) (V_l[2s+1] - V_l[2s-1]) / (2s),   d_1 = sqrt(rho_lm) V_l[1],   qhat_m = (A_m - i B_m)/2,
    W_{2s,m} = mean over phi of e^{2 i s q(phi)} e^{-i m phi},
and  c_l = sum_pairs weight * [ a_l0 conj(b_l0) + 2 sum_{m=1}^{l} Re(a_lm conj(b_lm)) ].

Numerics.  W by the trapezoid rule with N = 2^p nodes; its error is bounded through the analyticity of q in the strip
|Im phi| <= 1/50.  The nodes q(phi_j) and e^{2 i q(phi_j)} are enclosed with integer interval arithmetic and then rounded to
binary64; powers, sums and products are done in binary64 with a-priori error bounds (gamma_n = n u/(1 - n u), u = 2^-53).
The recurrence for V and rho is exact (integers and fractions).
Output: CSV with  l, centre (binary64), error bound:  |c_l - centre| <= error bound.
Usage: smooth.py model.json L N output.csv"""
import sys, json, math, time, numpy as np
from fractions import Fraction as Fr
from math import isqrt
U = 2.0 ** -53; INF = 1.000001
def gam(n): return n * U / (1 - n * U)

def unit_roots(N, B):
    """integer intervals (fixed point, B bits) for cos and sin of 2 pi k/N, k < N; N a power of two"""
    ONE = 1 << B; c = (0, 0); s = (ONE, ONE); q = N // 4
    for _ in range(q.bit_length() - 1):                                  # half-angle formulas, from pi/2 down to 2 pi/N
        cl = isqrt((ONE + c[0]) << (B - 1)); ch = isqrt((ONE + c[1]) << (B - 1)) + 1
        sl = isqrt((ONE - c[1]) << (B - 1)); sh = isqrt((ONE - c[0]) << (B - 1)) + 1
        c = (cl, ch); s = (sl, sh)
    C = [(ONE, ONE)]; S = [(0, 0)]
    for k in range(1, q + 1):                                            # angle addition, first quadrant, outward rounding
        (al, ah), (bl, bh) = C[-1], S[-1]; assert al >= 0 and bl >= 0
        C.append(((al * c[0] - bh * s[1]) >> B, -((-(ah * c[1] - bl * s[0])) >> B)))
        S.append(((al * s[0] + bl * c[0]) >> B, -((-(ah * s[1] + bh * c[1])) >> B)))
    assert C[q][0] <= 0 <= C[q][1] and S[q][0] <= ONE <= S[q][1]
    C[q] = (0, 0); S[q] = (ONE, ONE); neg = lambda t: (-t[1], -t[0]); cosI = []; sinI = []
    for k in range(N):
        if k <= q: a, b = C[k], S[k]
        elif k <= 2 * q: a, b = neg(C[2 * q - k]), S[2 * q - k]
        elif k <= 3 * q: a, b = neg(C[k - 2 * q]), neg(S[k - 2 * q])
        else: a, b = C[N - k], neg(S[N - k])
        cosI.append(a); sinI.append(b)
    return cosI, sinI

def imul(fr, I):
    """exact fraction times integer interval, rounded outwards"""
    p, q = fr.numerator, fr.denominator
    if p >= 0: return (p * I[0]) // q, -((-p * I[1]) // q)
    return (p * I[1]) // q, -((-p * I[0]) // q)

def cos_sin(xl, xh, B, K=64):
    """integer intervals for cos x and sin x, x in [xl, xh]/2^B, |x| < 1.2: Taylor at the midpoint + Lipschitz + remainder"""
    ONE = 1 << B; xm = (xl + xh) >> 1; w = (xh - xl) + 2
    assert abs(xm) < (12 * ONE) // 10
    assert (12 ** K) << B < 10 ** K * math.factorial(K)                  # remainder 1.2^K/K! is below one unit of 2^-B
    t = ONE; c = 0; s = 0                                                # t = x^k/k!, truncated; error <= 4 units per term
    for k in range(K):
        if k % 4 == 0: c += t
        elif k % 4 == 1: s += t
        elif k % 4 == 2: c -= t
        else: s -= t
        t = (t * xm >> B) // (k + 1)
    e = 4 * K + w + 2                                                    # truncations, width of x, remainder
    return (c - e, c + e), (s - e, s + e)

def nodes(side_a, side_b, ms, N, cosI, sinI, B):
    """E_j = e^{2 i q(phi_j)} in binary64 for j < N/2, and max |q(phi_j)|; the enclosure widths are asserted below 2^-100"""
    half = N // 2; ONE = 1 << B; Ef = np.empty(half, complex); qmax = 0; wmax = 0
    coef = [(m, Fr(a), Fr(b)) for m, a, b in zip(ms, side_a, side_b)]; coef = [(m, a, b) for m, a, b in coef if a != 0 or b != 0]
    for j in range(half):
        lo = hi = 0
        for m, a, b in coef:
            k = (m * j) % N
            if a != 0: l1, h1 = imul(a, cosI[k]); lo += l1; hi += h1
            if b != 0: l1, h1 = imul(b, sinI[k]); lo += l1; hi += h1
        qmax = max(qmax, abs(lo), abs(hi))
        (cl, ch), (sl, sh) = cos_sin(2 * lo, 2 * hi, B); wmax = max(wmax, ch - cl, sh - sl)
        Ef[j] = complex(float(Fr(cl + ch, 2 * ONE)), float(Fr(sl + sh, 2 * ONE)))
    assert wmax < ONE >> 100
    return Ef, qmax / ONE

def strip(sides, ms, a_inv=50):
    """rational upper bounds for sup |Im q| on the strip |Im phi| <= 1/a_inv (over all sides) and for the sum of |coefficients|"""
    def sinh_up(x): return sum(x ** k / math.factorial(k) for k in range(1, 40, 2)) + x ** 41 / math.factorial(41) / (1 - x * x / (42 * 43))
    sh = [sinh_up(Fr(m, a_inv)) for m in ms]; worst = Fr(0); total = Fr(0)
    for la, lb in sides:
        mag = [abs(Fr(x)) + abs(Fr(y)) for x, y in zip(la, lb)]
        worst = max(worst, sum(v * h for v, h in zip(mag, sh))); total = max(total, sum(mag))
    return worst, total

def verify(model, L, N, out, B=200):
    T0 = time.time(); M = json.load(open(model)); ms = M['ms']; P = M['pares']; ns = len(P)
    assert all(p['S'] == 1 for p in P) and N & (N - 1) == 0 and N >= 16384
    wfr = [Fr(p['peso']) for p in P]; Wsum = sum(wfr); assert all(w > 0 for w in wfr) and Wsum <= 1
    ws = np.array([float(w) for w in wfr]); aw = np.abs(ws)
    sides = []
    for p in P: sides.append((p['alice_a'], p['alice_b'])); sides.append((p['bob_a'], p['bob_b']))
    for la, lb in sides: assert len(la) == len(lb) == len(ms)
    assert all(m % 2 == 1 and m > 0 for m in ms) and len(set(ms)) == len(ms) and max(ms) < 2000   # odd waves: q(phi + pi) = -q(phi)
    Qi, total = strip(sides, ms); assert total < 1 and L % 2 == 1
    S = (L + 1) // 2; half = N // 2
    # aliasing: exponent <= 2 S Qi + L/50 - N/50 must be <= -100  (e^-100 < 2^-144);  1/(1 - e^{-N/50}) < 1.0001
    expo = 2 * S * Qi + Fr(L, 50) - Fr(N, 50); assert expo <= -100, float(expo)
    ALIAS = 2.0002 * 2.0 ** -144
    cosI, sinI = unit_roots(N, B); ONE = 1 << B
    assert max(h - l for l, h in cosI + sinI) < ONE >> 150
    tab = lambda I: np.array([float(Fr(l + h, 2 * ONE)) for l, h in I])    # error <= u |value| + 2^-150
    cosf, sinf = tab(cosI), tab(sinI)
    jj = np.arange(half); mm = np.arange(L + 1); K = (jj[:, None] * mm[None, :]) % N
    Ct = cosf[K]; St = sinf[K]                                              # [j, m]
    ev = mm[mm % 2 == 0]; od = mm[mm % 2 == 1]
    nb = 64; bs = half // nb; assert bs * nb == half
    print(f'[{time.time()-T0:6.1f}s] constants: Qi <= {float(Qi):.4f}, sum |coef| <= {float(total):.4f}, aliasing exponent <= {float(expo):.1f}', flush=True)
    # ---- W[side, s, m]
    nl = 2 * ns + 1                                                         # the last "side" is the plain hemisphere (a control)
    W = np.zeros((nl, S, L + 1), complex); qmax = 0.0
    eE = 1.5 * U * 1.001                                                    # |E_f - E|
    mu_c = 3.0 * U                                                          # one complex product: relative error
    es = np.arange(1, S + 1) * (eE + mu_c) * 1.001                          # |fl(E_f^s) - E^s|
    for li in range(nl):
        if li < 2 * ns:
            Ef, qm = nodes(sides[li][0], sides[li][1], ms, N, cosI, sinI, B); qmax = max(qmax, qm)
        else: Ef = np.ones(half, complex)
        Pw = np.ones(half, complex); Rre = np.empty((S, half)); Rim = np.empty((S, half))
        for s in range(S):
            Pw = Pw * Ef; Rre[s] = Pw.real; Rim[s] = Pw.imag
        acc = lambda R, T: sum(R[:, b * bs:(b + 1) * bs] @ T[b * bs:(b + 1) * bs] for b in range(nb))     # blocks of bs, then nb terms
        W[li][:, ev] = (2.0 / N) * (acc(Rre, Ct[:, ev]) - 1j * acc(Rre, St[:, ev]))
        W[li][:, od] = (2.0 / N) * (acc(Rim, St[:, od]) + 1j * acc(Rim, Ct[:, od]))
        if li % 10 == 0: print(f'[{time.time()-T0:6.1f}s] side {li}: nodes and sums done', flush=True)
    assert qmax < 0.6
    EW = INF * (es * 1.0001 + 3 * U + (gam(bs + 2) + gam(nb + 2)) * 1.01 + ALIAS)   # bound for |W_f - W| (modulus)
    qhat = np.zeros((nl, L + 1), complex)
    for li, (la, lb) in enumerate(sides):
        for m, a, b in zip(ms, la, lb):
            if m <= L: qhat[li, m] = complex(float(Fr(a) / 2), -float(Fr(b) / 2))
    print(f'[{time.time()-T0:6.1f}s] W done; max |q| at the nodes = {qmax:.4f}; largest EW = {EW.max():.2e}', flush=True)
    # ---- integer recurrence in the degree, contraction and mixture
    nk = (L + 1) // 2; c = np.zeros(nk); Ec = np.zeros(nk); Sabs = np.zeros(nk); hdev = 0.0
    aW = np.abs(W)
    for m in range(L + 1):
        # V as a dictionary k -> integer, only k >= 0 (V[-k] = (-1)^m V[k]); k has the parity of n
        Vp = {}; V = {}
        for j in range(m + 1):
            k = 2 * j - m
            if k >= 0: V[k] = math.comb(m, j) * (-1) ** (m - j)
        sgn = (-1) ** m
        df = 1
        for t in range(1, 2 * m, 2): df *= t
        rho = Fr((2 * m + 1) * df * df, 4 ** m * math.factorial(2 * m))     # rho_mm
        n = m
        while True:
            if n % 2 == 1:
                l = n; Sl = (l + 1) // 2
                SB = 200 + max(0, (rho.denominator.bit_length() - rho.numerator.bit_length()) // 2 + 1)   # rho is tiny for large n: adapted scale
                r = isqrt((rho.numerator << (2 * SB)) // rho.denominator); assert r.bit_length() >= 190    # sqrt(rho) 2^SB with at least 190 significant bits
                dV = [V.get(2 * s + 1, 0) - V[2 * s - 1] for s in range(1, Sl + 1)]
                kap = np.array([((-1) ** s * r * dV[s - 1]) / ((2 * s) << SB) for s in range(1, Sl + 1)])   # Python int/int: correctly rounded
                d1 = (r * V[1]) / (1 << SB); k0 = float(Fr(r * sum(Fr(dV[s - 1], 2 * s) for s in range(1, Sl + 1)), 1 << SB)) if m == 0 else 0.0
                akap = np.abs(kap); Wl = W[:, :Sl, m]; aWl = aW[:, :Sl, m]
                a = Wl @ kap; body = aWl @ akap
                Ea = INF * (1.5 * (gam(Sl + 3) + 2 * U) * body + 1.01 * (akap @ EW[:Sl])) + 1e-300
                if m == 0: a = a - k0; Ea = Ea + INF * 4 * U * (abs(k0) + np.abs(a))
                if m % 2 == 1:
                    ex = 1j * d1 * qhat[:, m]; a = a + ex; Ea = Ea + INF * 6 * U * (np.abs(ex) + np.abs(a))
                # control with the plain hemisphere (last side): a_l0 = h_l in closed form, a_lm = 0 for m > 0
                if m == 0:
                    j = (l - 1) // 2; H = (-1) ** j * Fr(math.comb(2 * j, j), 4 ** j * (2 * j + 2)); hdev = max(hdev, abs(abs(a[-1]) - abs(float(H)) * math.sqrt(2 * l + 1)))
                else: hdev = max(hdev, abs(a[-1]))
                A = a[0:2 * ns:2]; Bv = a[1:2 * ns:2]; EA = Ea[0:2 * ns:2]; EB = Ea[1:2 * ns:2]
                T = A.real * Bv.real + A.imag * Bv.imag
                ET = INF * (np.abs(A) * EB + np.abs(Bv) * EA + EA * EB + 3 * U * (np.abs(A.real * Bv.real) + np.abs(A.imag * Bv.imag))) * 1.5 + 1e-300
                v_ = float(T @ ws); Ev = INF * (float(ET @ aw) * (1 + U) + (gam(ns + 2) + U) * float(np.abs(T) @ aw))
                f = 1.0 if m == 0 else 2.0; i = (l - 1) // 2
                c[i] += f * v_; Ec[i] += f * Ev; Sabs[i] += f * abs(v_)
            if n == L: break
            cf = 2 * n + 1; c2 = 4 * (n + m) * (n - m); Vn = {}                # V_{n+1} = (2n+1)(w + 1/w) V_n - 4 (n+m)(n-m) V_{n-1}
            for k in range((n + 1) % 2, n + 2, 2):
                up = V.get(k + 1, 0); dn = V.get(k - 1, 0) if k >= 1 else sgn * V.get(1, 0)
                Vn[k] = cf * (up + dn) - c2 * Vp.get(k, 0)
            Vp, V = V, Vn
            rho = rho * Fr((2 * n + 3), (2 * n + 1) * 4 * (n + 1 + m) * (n + 1 - m)); n += 1
        if m % 50 == 0: print(f'[{time.time()-T0:6.1f}s] m = {m} done', flush=True)
    Ec = INF * (Ec + (gam(L + 3) + 4 * U) * Sabs) + 1e-290
    ls = np.arange(1, L + 1, 2)
    with open(out, 'w') as fo:
        fo.write('l,c_l_float,error_bound\n')
        for l, a_, b_ in zip(ls, c, Ec): fo.write(f'{l},{float(a_)!r},{float(b_)!r}\n')
    info = dict(L=L, N=N, pairs=ns, sum_of_weights=str(Wsum), Qi=float(Qi), aliasing_exponent=float(expo), max_q=qmax, c1=repr(float(c[0])), E1=repr(float(Ec[0])),
                largest_error_bound=float(Ec.max()), hemisphere_control=hdev, seconds=time.time() - T0)
    json.dump(info, open(out.replace('.csv', '.json'), 'w'), indent=1); print(json.dumps(info, indent=1))
    return ls, c, Ec, info

if __name__ == '__main__':
    verify(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
