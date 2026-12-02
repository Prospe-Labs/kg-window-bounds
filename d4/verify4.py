"""Verify the Prospe Labs G2 upper bound for the real Grothendieck constant in dimension four.

Run python verify4.py --help for options. The wire format retains the original
Portuguese model and certificate keys. See PROOF-d4.md for arithmetic assumptions.
"""

import argparse
import json
import os
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial, isqrt
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import roots4
import window4
import numpy as np

G2_SHA256 = "91e2e00a18b1fb42a0e15eb48bc9962dcc5987eb8477fa979af2021d21478b77"
EPS = F(1, 2**53)


def require(x, msg):
    if not x:
        raise ValueError(msg)


def ceil(x):
    return -((-x.numerator) // x.denominator)


def sqrtup(x):
    return F(isqrt((x.numerator << 120) // x.denominator) + 1, 1 << 60)


def model(path):
    raw = path.read_bytes()
    data = json.loads(raw, parse_float=F, object_pairs_hook=window4.no_duplicates)
    degrees = data["graus"]
    require(
        isinstance(degrees, list)
        and len(degrees) == len(set(degrees))
        and all(type(l) is int and 1 <= l <= 9 and l % 2 for l in degrees),
        "boundary degrees",
    )

    def side(terms):
        coeff = {}
        for t in terms:
            l, m, typ = t["l"], t["m"], t["tipo"]
            key = l, m, typ
            require(
                type(l) is int
                and type(m) is int
                and l in degrees
                and 0 <= m <= l
                and (typ == "cos" or (typ == "sen" and m > 0))
                and key not in coeff,
                "boundary term",
            )
            require(not isinstance(t["valor"], bool), "invalid coefficient")
            coeff[key] = F(t["valor"])
        return {k: v for k, v in coeff.items() if v}

    pairs = []
    for p in data["pares"]:
        require(not isinstance(p["peso"], bool), "invalid weight")
        w = F(p["peso"])
        require(w >= 0, "negative weight")
        a, b = side(p["alice"]), side(p["bob"])
        if w:
            pairs.append((w, a, b))
    W = sum((v for v, _, _ in pairs), F(0))
    require(W > 0, "zero mass")
    return sha256(raw).hexdigest(), W, [(w / W, a, b) for w, a, b in pairs]


@lru_cache(None)
def roots(n):
    require(n > 0 and n & (n - 1) == 0 and n <= 2**20, "unsupported root order")
    S = roots4.S
    c, s = roots4.cis(roots4.over(roots4.times(roots4.PI, 2), n))
    require(max(b - a for a, b in (c, s)) < S >> 130, "phase interval too wide")
    v, w = sum(c) // 2, sum(s) // 2
    x, y = S, 0
    z = np.empty(n, complex)
    for j in range(n):
        z[j] = complex(x / S, y / S)
        x, y = (x * v - y * w) // S, (x * w + y * v) // S
    return z


def scaled(values, norm2):
    # sqrt(norm2) times exact integer, quantized on a 2^-62 grid before binary64.
    maxnum = max((abs(v) for v in values), default=0)
    k = int(maxnum).bit_length() + 70
    num = isqrt((norm2.numerator << (2 * k)) // norm2.denominator)
    return ((values * num) >> (k - 62)).astype(np.float64) * 2.0**-62


def add_shift(row, older, c, b, d):
    new = np.zeros(len(row) + 1, dtype=object)
    new[:-1] = row * c
    new[1:] += row * c
    if len(older):
        new[1:-1] -= older * b
    return new // d


class Tables:
    def __init__(self, L, D):
        self.L = L
        self.A = {}
        for m in range(max(L, D) + 1):
            top = max(L, D)
            for p in (0, 1):
                ls = np.arange(m + (m % 2 != p), top + 1, 2)
                self.A[m, p] = np.zeros((len(ls), len(range(p, top + 1, 2))))
            base = (2**m) * (factorial(2 * m) // (2**m * factorial(m)))
            row = np.array(
                [(-1) ** (m - j) * comb(m, j) * base for j in range(m + 1)],
                dtype=object,
            )
            old = np.array([], dtype=object)
            for l in range(m, top + 1):
                p = l % 2
                v = row[(l + 1) // 2 :].copy() * ((1, 1, -1, -1)[m % 4] * 2)
                if not p:
                    v[0] //= 2
                coeff = scaled(
                    v, F((2 * l + 1) * factorial(l - m), factorial(l + m) * 16**l)
                )
                self.A[m, p][(l - m) // 2, : len(v)] = coeff
                require(
                    np.sum(abs(coeff)) <= 2 * np.sqrt(2 * l + 1),
                    "angular Fourier row norm",
                )
                if l < top:
                    old, row = (
                        row,
                        add_shift(row, old, 2 * (2 * l + 1), 16 * (l + m), l + 1 - m),
                    )
        self.rad = []
        R = (L + 3) // 2
        for l in range(L + 1):
            first = l if l % 2 else l + 1
            table = np.zeros((len(range(first, L + 1, 2)), R))
            h = l + 2
            row = np.array(
                [(-1) ** (h - j) * comb(h, j) for j in range(h + 1)], dtype=object
            )
            old = np.array([], dtype=object)
            for n in range(l, L + 1):
                if n % 2:
                    v = row[(len(row) + 1) // 2 :]
                    norm = F(
                        (n + 1) * factorial(n - l) * factorial(l) ** 2,
                        factorial(n + l + 1),
                    )
                    x = scaled(v, norm)
                    j = np.arange(len(v))
                    coeff = (
                        x
                        * ((2 / np.pi) * (1, 1, -1, -1)[h % 4])
                        * (1 - 2 * (j % 2))
                        / (2 * j + 1)
                    )
                    table[(n - first) // 2, : len(v)] = coeff
                    require(np.sum(abs(coeff)) < 1.42, "radial Fourier row norm")
                k = n + 1 - l
                if n < L:
                    old, row = row, add_shift(row, old, k + l, k + 2 * l, k)
            self.rad.append(table)


def low_field(t, U, tables, first=0, last=None):
    V = U
    j = np.arange(first, U // 2 if last is None else last)
    th = roots(4 * U)
    ph = roots(V)
    q = np.zeros((len(j), V))
    mass = F(0)
    D = max((l for l, m, t in t), default=1)
    for (l, m, typ), v in t.items():
        k = np.arange(l % 2, l + 1, 2)
        A = tables.A[m, l % 2][(l - m) // 2, : len(k)]
        z = th[((2 * j[:, None] + 1) * k) % (4 * U)]
        P = (z.imag if m % 2 else z.real) @ A
        angles = ph[(np.arange(V) * m) % V]
        q += float(v) * P[:, None] * (angles.real if typ == "cos" else angles.imag)
        mass += abs(v) * (2 * l + 2)
    error = EPS * (len(t) + 4 * D + 40) * mass + F(1, 2**400)
    return q, error


def geometry(t, tables):
    D = max((l for l, m, k in t), default=1)
    A = sum(
        (
            sqrtup(
                (2 * l + 1)
                * sum(
                    v * v / (1 if m == 0 else 2)
                    for (ll, m, _), v in t.items()
                    if l == ll
                )
            )
            for l in set(k[0] for k in t)
        ),
        F(0),
    )
    # On the northern half; |q| has antipodal symmetry. Periodic extension in both angles.
    for U in (64, 128, 256, 512, 1024):
        q, err = low_field(t, U, tables)
        # Hessian entries <= D^2 ||q||_infty by Bernstein in both real angles.
        h = F(22, 7) * 3 / (2 * U)
        loss = (D * h) ** 2 / 2
        if loss < 1:
            A = min(A, (F(float(np.max(abs(q)))) + err) / (1 - loss))
        if A < F(roots4.PI[0], 2 * roots4.S):
            return D, F(ceil(A * 2**20), 2**20), err
    raise ValueError("Could not separate the boundary from the poles.")


@lru_cache(None)
def quadrature(D, amplitude, L, r, bits):
    # All grid decisions use integer comparisons. First find minimal power of two.
    U = 1
    while U < 2 * L + 1:
        U *= 2
    while U <= 2**18:
        j = (U - 1 - L) // D
        for h in (F(3, 2), F(2), F(5, 2), F(3), F(4), F(5), F(6)):
            y = r * amplitude * (h - 1 / h) / 2
            k = ceil(y * F(1000, 693))
            if F(2 ** (k + 1 + bits), 1) <= (h - 1) * h**j:
                return U
        U *= 2
    raise ValueError("Grid exceeds the supported root orders.")


@lru_cache(None)
def weights(U):
    # Return U times north weights (mass two for antipodal folding).
    theta = roots(4 * U).real
    k = np.arange(1, U // 2)
    a = 2.0 / (4 * k.astype(float) ** 2 - 1)
    w = np.empty(U // 2)
    for i in range(U // 2):
        z = a * theta[(2 * k * (2 * i + 1)) % (4 * U)]
        # Explicit balanced sum, for a bound logarithmic in U.
        pad = np.zeros(U // 2)
        pad[: len(z)] = z
        while len(pad) > 1:
            pad = pad[::2] + pad[1::2]
        w[i] = 2 * (1 - pad[0])
    require(np.all(w > 0) and np.max(w) < 4, "latitude weights")
    return w


@lru_cache(None)
def kernel(a):
    j = np.arange(a)
    return roots(a)[(-j[:, None] * j) % a] / a


@lru_cache(None)
def twist(n, a):
    b = n // a
    return roots(n)[(-np.arange(a)[:, None] * np.arange(b)) % n]


def fft(x):
    """Normalized DFT along last index; only elementary binary64 operations and BLAS."""
    n = x.shape[-1]
    if n <= 16:
        return (
            np.ascontiguousarray(x)
            .reshape(-1, n)
            .__matmul__(kernel(n))
            .reshape(x.shape)
        )
    a = 8 if n in (32, 64, 512) else 16
    b = n // a
    t = np.ascontiguousarray(x.reshape(-1, a, b).transpose(0, 2, 1))
    y = (t.reshape(-1, a) @ kernel(a)).reshape(-1, b, a).transpose(0, 2, 1)
    z = fft(y * twist(n, a))
    return np.ascontiguousarray(z.transpose(0, 2, 1)).reshape(x.shape)


def phase(q):
    x = q * q

    def poly(p):
        v = np.zeros_like(q)
        for j in range(24 + p, p - 1, -2):
            v *= x
            v += (-1) ** (j // 2) / factorial(j)
        return v * q if p else v

    return poly(0) + 1j * poly(1)


def intpower(z, n):
    out = np.ones_like(z)
    while n:
        if n % 2:
            out *= z
        n //= 2
        if n:
            z = z * z
    return out


def grid_plan(D, Q, L, bits):
    gs = {}
    for r in range(1, L + 3, 2):
        gs.setdefault(quadrature(D, Q, L, r, bits), []).append(r)
    return gs


def project(side, geo, tab, bits, stream_limit=4096):
    L = tab.L
    R = (L + 3) // 2
    D, Q, eq = geo
    plans = grid_plan(D, Q, L, bits)
    require(
        (L + 2) * (eq + 128 * EPS) < F(1, 100000),
        "boundary phase uncertainty too large",
    )
    Y = [np.zeros((R, l + 1), complex) for l in range(L + 1)]
    times = dict(preparacao=0.0, azimute=0.0, latitude=0.0, radial=0.0)
    batches = 8
    for U, rr in plans.items():
        start = perf_counter()
        # On large grids recompute phases in latitude strips for each radial batch.
        # This bounds the temporary storage needed for the phase.
        streamed = U > stream_limit

        def initialise(first, last, r):
            q, e = low_field(side, U, tab, first, last)
            require(e == eq and np.max(abs(q)) < 1.59, "boundary evaluation")
            z = phase(q)
            return intpower(z, r), z * z

        if not streamed:
            power, step = initialise(0, U // 2, rr[0])
        W = weights(U)
        theta = roots(4 * U)
        modes = np.arange(L + 1)
        half = U // 2
        times["preparacao"] += perf_counter() - start
        for t in range(0, len(rr), batches):
            band = rr[t : t + batches]
            nr = len(band)
            t0 = perf_counter()
            plus = np.empty((nr, L + 1, half), complex)
            minus = np.empty_like(plus)
            slab = max(1, 65536 // U)
            if streamed:
                for a in range(0, half, slab):
                    b = min(half, a + slab)
                    tile, increment = initialise(a, b, band[0])
                    for j in range(nr):
                        ff = fft(tile)
                        plus[j, :, a:b] = ff[:, : L + 1].T
                        minus[j, :, a:b] = ff[:, (-modes) % U].conj().T
                        tile *= increment
            else:
                for j in range(nr):
                    for a in range(0, half, slab):
                        b = min(half, a + slab)
                        ff = fft(power[a:b])
                        plus[j, :, a:b] = ff[:, : L + 1].T
                        minus[j, :, a:b] = ff[:, (-modes) % U].conj().T
                    power *= step
            times["azimute"] += perf_counter() - t0
            t0 = perf_counter()
            for p in (0, 1):
                ks = np.arange(p, L + 1, 2)
                jj = ks // 2
                jneg = -jj - p
                posphase = theta[(2 * jj) % (4 * U)]
                negphase = theta[(2 * jneg) % (4 * U)]
                mult = W if not p else W * theta[2 * np.arange(half) + 1]
                for m0 in range(0, L + 1, 12):
                    m1 = min(L + 1, m0 + 12)
                    fp = plus[:, m0:m1]
                    fm = minus[:, m0:m1]
                    field = (fp + fm) * 0.5 if not p else (fp - fm) * (-0.5j)
                    full = np.zeros((nr, m1 - m0, U), complex)
                    full[:, :, :half] = field * mult
                    ff = fft(full)
                    pos = ff[:, :, (-jj) % U] * posphase
                    neg = ff[:, :, (-jneg) % U] * negphase
                    for j, m in enumerate(range(m0, m1)):
                        l0 = m + (m % 2 != p)
                        if l0 > L:
                            continue
                        mom = (
                            (pos[:, j] + neg[:, j]) * 0.5
                            if not m % 2
                            else (pos[:, j] - neg[:, j]) * (-0.5j)
                        )
                        coeff = tab.A[m, p][: len(range(l0, L + 1, 2)), : len(ks)]
                        angular = mom @ coeff.T
                        for k, l in enumerate(range(l0, L + 1, 2)):
                            Y[l][band[0] // 2 : band[-1] // 2 + 1, m] = angular[:, k]
            times["latitude"] += perf_counter() - t0
        if not streamed:
            del power, step
    start = perf_counter()
    result = [b @ v for b, v in zip(tab.rad, Y)]
    times["radial"] += perf_counter() - start
    return result, max(plans), times, {str(u): len(rs) for u, rs in plans.items()}


def vector_errors(L, U, err, bits):
    T = U.bit_length() - 1
    # Every integer and square root in this bound is rounded outward.
    fft_err = (192 * T + 32) * EPS
    out = []
    for n in range(1, L + 1, 2):
        R = (n + 3) // 2
        # Includes angular and radial table quantization, Fourier contractions and grid error.
        e = (
            4 * F(1, 2**bits)
            + 2 * sqrtup(F(R)) * (err + 128 * EPS)
            + (16 * sqrtup(F(2 * n + 1)) + 24) * (fft_err + (4 * n + 8 * T + 120) * EPS)
        )
        out.append((n + 1) * e)
    return out


def pair_boxes(A, B, da, db, L):
    K = (L + 1) // 2
    pos = np.zeros(K)
    aa = np.zeros(K)
    bb = np.zeros(K)

    def row(x, y):
        p = (x * y.conj()).real
        return p[:, 0] + 2 * p[:, 1:].sum(axis=1)

    for l, (a, b) in enumerate(zip(A, B)):
        off = l // 2
        pos[off:] += row(a, b)
        aa[off:] += row(a, a)
        bb[off:] += row(b, b)
    boxes = []
    for i, n in enumerate(range(1, L + 1, 2)):
        ea, eb = da[i], db[i]
        na = sqrtup(F(float(aa[i])) * (1 + F(1, 2**35)) + F(1, 2**440))
        nb = sqrtup(F(float(bb[i])) * (1 + F(1, 2**35)) + F(1, 2**440))
        ev = min(ea + eb, na * eb + nb * ea) + ea * eb
        ev += (8 * n + 100) * EPS * (1 + ea) * (1 + eb) + F(1, 2**440)
        c = F(float(pos[i]))
        boxes.append((c - ev, c + ev))
    return boxes


def window_bounds(coeff, m, S):
    require(1 <= m <= len(coeff), "insufficient moments for this window")
    pi = window4.pi_interval()
    window4.eta_check(pi)
    t, mus = window4.window(m, pi)
    T = window4.S
    require(
        t[0] > 0
        and mus[0][0] <= T <= mus[0][1]
        and max(t[0], mus[1][0]) <= min(t[1], mus[1][1]),
        "window normalization",
    )
    gamma = (
        sum(
            F(max(abs(a), abs(b)), S) * F(max(map(abs, mus[n])), T)
            for n, a, b in coeff[1:m]
        )
        / window4.ETA
    )
    lo = F(coeff[0][1], S)
    rec = dict(
        m=m,
        t=t,
        mu=[mus[n] for n in range(1, 2 * m, 2)],
        window_scale=T,
        Gamma_sup=str(gamma),
    )
    if lo > 0:
        k = (1 + gamma) / (F(t[0], T) * lo)
        rec.update(K_sup=str(k), decimal_sup=window4.upper_decimal(k))
    else:
        rec.update(
            K_sup=None,
            decimal_sup=None,
            motivo="The dipole has no positive lower bound.",
        )
    return rec


def emit(path, data):
    require(not path.exists(), "output already exists")
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf8", dir=path.parent, delete=False
    ) as f:
        tmp = Path(f.name)
        try:
            json.dump(data, f, indent=1, allow_nan=False)
        except BaseException:
            f.close()
            tmp.unlink()
            raise
    try:
        if os.name == "nt":
            os.rename(tmp, path)
        else:
            os.link(tmp, path)
            tmp.unlink()
    finally:
        if tmp.exists():
            tmp.unlink()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--model", type=Path, default=HERE / "model" / "G2.json")
    cli.add_argument(
        "--output",
        type=Path,
        default=Path("G2-recomputed.json"),
        help="new output file",
    )
    cli.add_argument("--L", type=int, default=561, help="largest odd harmonic degree")
    cli.add_argument("--m", type=int, help="window index (default: (L+1)/2)")
    cli.add_argument(
        "--bits-cubature",
        type=int,
        default=50,
        help="uniform approximation tolerance in bits",
    )
    args = cli.parse_args()
    require(np.finfo(np.float64).eps == 2.0**-52, "binary64 required")
    L = args.L
    require(1 <= L <= 1023 and L % 2, "L must be odd and between 1 and 1023")
    bits = args.bits_cubature
    require(24 <= bits <= 90, "cubature bits must be in 24..90")
    m = (L + 1) // 2 if args.m is None else args.m
    require(1 <= m <= (L + 1) // 2, "window exceeds cutoff")
    require(
        not args.output.exists() and args.output.parent.is_dir(),
        "output path unavailable",
    )
    start = perf_counter()
    digest, mass, pairs = model(args.model)
    require(digest == G2_SHA256, "G2 SHA-256 mismatch")
    require(mass == 1 and len(pairs) == 8, "expected eight pairs with total mass one")
    D = max((l for w, a, b in pairs for side in (a, b) for l, _, _ in side), default=1)
    tab = Tables(L, D)
    prep = perf_counter() - start
    print(
        "L",
        L,
        "pairs",
        len(pairs),
        "mass",
        mass,
        "table_seconds",
        round(prep, 3),
        flush=True,
    )
    logs = []
    total = [[F(0), F(0)] for n in range(1, L + 1, 2)]
    for i, (w, a, b) in enumerate(pairs, 1):
        begin = perf_counter()
        both = []
        errors = []
        log = []
        for side in (a, b):
            geo = geometry(side, tab)
            v, U, times, grids = project(side, geo, tab, bits)
            both.append(v)
            errors.append(vector_errors(L, U, geo[2], bits))
            log.append(
                dict(
                    D=geo[0],
                    Q=str(geo[1]),
                    erro_q=str(geo[2]),
                    grelhas=grids,
                    tempos=times,
                )
            )
            del v
        boxes = pair_boxes(*both, *errors, L)
        del both
        for acc, (lo, hi) in zip(total, boxes):
            acc[0] += w * lo
            acc[1] += w * hi
        sec = perf_counter() - begin
        logs.append(dict(par=i, segundos=sec, lados=log))
        print(
            "pair",
            i,
            "seconds",
            round(sec, 3),
            "grids",
            log[0]["grelhas"],
            log[1]["grelhas"],
            flush=True,
        )
    S = 1 << 60
    coeff = [
        [2 * i + 1, int((lo * S).__floor__()), ceil(hi * S)]
        for i, (lo, hi) in enumerate(total)
    ]
    window = window_bounds(coeff, m, S)
    seconds = perf_counter() - start
    radius = max(F(b - a, 2 * S) for n, a, b in coeff)
    data = dict(
        sha256=digest,
        L=L,
        massa_entrada=str(mass),
        massa_usada="1",
        bits=60,
        coeff=coeff,
        bits_cubatura=bits,
        janela=window,
        raio_maximo=str(radius),
        segundos=seconds,
        tabelas_segundos=prep,
        pares=logs,
    )
    emit(args.output, data)
    print(
        "maximum radius",
        float(radius),
        "upper bound",
        window["decimal_sup"],
        "seconds",
        seconds,
        flush=True,
    )


if __name__ == "__main__":
    main()
