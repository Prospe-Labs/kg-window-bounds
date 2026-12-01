# Window bounds for the Grothendieck constants K_G(3) and K_G(4)

**Prospe Labs — 1 December 2026. Status: verified by independent programs; academic review pending.
Written and verified by AI agents; see "Caveats".**

Contact: prospedesk@gmail.com

## Results

| constant | bound | from | verifiers |
|---|---|---|---|
| K_G(3) | **K_G(3) ≤ 1.4451349** (exact fraction, rounded up: 1.4451348697207545) | 31 pairs of local strategies of our own, `model/J8b.json` | three |
| K_G(4) | **K_G(4) ≤ 1.5196642** (exact fraction, rounded up: 1.519664167450) | 8 pairs of local strategies of our own, `d4/model/G1.json` | three |

Both bounds use mixtures of our own, rigorous enclosures of every numerical input, and three independent verifiers
whose coefficient intervals all intersect (601 intervals for K_G(3), 161 for K_G(4)).

How a bound is obtained:

1. **The mixture.** Each strategy is a ±1-valued function on the sphere: a hemisphere whose equator is a wave. On S²
   the wave is a trigonometric polynomial in the longitude (odd frequencies 3 to 161); on S³ it is a combination of
   spherical harmonics of degree 3, 5 and 7 on the equatorial 2-sphere. A few pairs of them, with rational weights,
   give a correlation with a large dipole coefficient c_1 and tiny higher harmonics.
2. **Smoothing.** A non-negative kernel of degree 2m′ removes every harmonic of degree above 2m′ and multiplies
   the dipole by t* < 1.
3. **The window.** The harmonics that remain, from degree 3 to 2m′ − 1, are cancelled with "pure columns" built
   by Krivine's construction. Their price is Γ. No coefficient needs to vanish exactly.
4. **The bound.** K_G(d) ≤ (1 + Γ)/(t* · c_1). This is the window theorem of [PROOF.md](PROOF.md), section 4.

| | c_1 | m′ | 1 − t* | Γ |
|---|---|---|---|---|
| K_G(3) | 0.6919830 | 601 | 8.0e-6 | 8.3e-7 |
| K_G(4) | 0.6582561 | 161 | 1.9e-4 | 1.4e-4 |

How the work got here, including what did not work, is in [HISTORY.md](HISTORY.md).

## Context: the public upper bounds we are aware of

| constant | upper bound | source | status |
|---|---|---|---|
| K_G(3) | 1.4546 | Designolle et al., Phys. Rev. Research 5, 043059 (2023) | peer reviewed |
| | 1.451263576 | Lemmata repository (ZIB), entry "Bounds for finite-order Grothendieck constants" | repository entry, computer-checked there |
| | 1.449093979 | J. Vats, Zenodo 10.5281/zenodo.24634331 (28 Nov 2026) | not reviewed; not checked by us |
| | 1.44705 | L. E. Porto et al., unpublished, quoted in arXiv:2611.22893 | stated without proof |
| | 1.445316261519 | J. Butler, repository v3.0.1 (28 Nov 2026) | not reviewed; we reproduced it from the data to 12 digits (floating point) |
| | **1.4451349** | this repository | see "Results" |
| K_G(4) | π/2 ≈ 1.570796 | J.-L. Krivine, Adv. Math. 31, 16–30 (1979) | peer reviewed |
| | 1.53345452 | J. Vats (as above) | not reviewed; not checked by us |
| | 1.520662686665 | J. Butler (as above) | not reviewed; we reproduced it from the data to 10 digits (floating point) |
| | **1.5196642** | this repository | see "Results" |

The best lower bounds we know of are K_G(3) > 1.4397098 (Lemmata repository) and K_G(4) ≥ 1.48579 (Designolle,
Vértesi and Pokutta, Phys. Rev. A 113, 022401 (2026)). The list was compiled on 1 December 2026 at 05:20 UTC.

A remark, by subtraction (K_G(2) = √2 is known exactly): K_G(3) − K_G(2) ≤ 0.0310 and
K_G(4) − K_G(3) ≥ 0.0406, so the step from dimension 3 to 4 is larger than the step from 2 to 3. Any upper bound
for K_G(3) below 1.45000 gives this; the peer-reviewed 1.4546 does not.

## What is in this repository

| path | content |
|---|---|
| `PROOF.md` | definitions, the two lemmas, the window theorem, the K_G(3) model, and the proof of every error bound used by its verifier |
| `HISTORY.md` | the lab record from the first day, with the status of every number |
| `model/J8b.json` | the K_G(3) mixture: 31 pairs, exact rationals (format in `PROOF.md`, section 5.1) |
| `verify/` | the K_G(3) verifier: `smooth.py` (coefficients), `kernel.py` (kernel), `bound.py` (final quotient), `cross_check.py`, `run.sh` |
| `results/` | the outputs of our K_G(3) run, and the intervals of a second verifier (`second-enclosure.json`) |
| `d4/` | everything for K_G(4): `PROOF-d4.md`, the mixture `model/G1.json`, the verifier `verify4.py` with its modules, the outputs and the intervals of a second verifier in `results4/`, and `README.md` with the commands |
| `LICENSE`, `SHA256SUMS` | MIT licence; checksums of every file |

The verifiers use the Python standard library and numpy, nothing else.

## Reproducing

    cd verify && sh run.sh                                  # K_G(3): about 25 minutes on one core
    cd d4 && python -I -B verify4.py --output out.json      # K_G(4): about 5 to 10 minutes on one core
    cd d4 && python -I -B check4.py out.json                # K_G(4): kernel and final quotient, standard library only

The last lines printed are the bounds, as decimals rounded upwards from exact fractions.
`sh run.sh 1201 551` gives the K_G(3) bound for m′ = 551 (1.4451367).

## How the verification works

The model files contain only integers and fractions. Each side is odd and ±1-valued by construction; the weights
are positive and sum to exactly 1 (checked with fractions).

**K_G(3)** (`verify/`):

1. **Coefficients** (`smooth.py`). The harmonic coefficients of a side are finite sums of Fourier coefficients of
   e^(2is q(φ)), with weights that come from an exact integer recurrence. The Fourier coefficients are computed by
   the trapezoid rule on 32 768 nodes; its error is bounded through the analyticity of q (below 2^−142). The node
   values are enclosed with integer interval arithmetic; the rest is binary64 with an a-priori bound on every
   rounding error. Each of the 601 coefficients gets an interval of radius below 1.4e-13.
2. **Kernel** (`kernel.py`). The zero t* is enclosed by Sturm counting with exact integers; the multipliers come
   from exact recurrences in integer interval arithmetic, with built-in consistency checks.
3. **Bound** (`bound.py`). The final quotient is evaluated with exact fractions.

Every bound used in step 1 is derived in `PROOF.md`, section 5.4.

**K_G(4)** (`d4/`): the integral along the fourth coordinate is exact (a finite trigonometric sum with integer
tables). What remains are averages over the 2-sphere of e^(ir q(ω)) against spherical harmonics. They are computed
with a positive cubature (trapezoid rule in longitude, Fejér's first rule in latitude) that is exact for
polynomials, and e^(ir q) is replaced by a polynomial in q with a proved uniform error. The grid values are
binary64 with a-priori bounds; the interval radii, the kernel and the final quotient use integers and fractions.
Each of the 161 coefficients gets an interval of radius below 4.8e-10. Every bound is derived in
`d4/PROOF-d4.md`.

## Independent checks

**K_G(3).** Three programs, written by three different AI agents, enclosed the same 601 coefficients. All three
use the trapezoid rule in longitude and differ in the rest: exact integer recurrences and direct sums (`verify/`);
a rotation of the pole and a fast transform; exact integers for the harmonics with ball arithmetic. The authors of
the second and third saw neither our program nor our numbers; ours was written after reading a description of the
second's method. All pairs of intervals intersect, and ours lie inside the other two. From each set of intervals,
with the same multipliers: 1.4451348697208, 1.4451348750108 and 1.4451348697459. The second set is in
`results/second-enclosure.json`.

**K_G(4).** Three programs, written by three different AI agents without sight of each other's code or numbers:
the one in `d4/`; a second with exact Gegenbauer recurrences in ball arithmetic and a quadrature bounded through
analyticity (its intervals and a description are in `d4/results4/second-enclosure.json` and
`d4/results4/second-enclosure.md`); a third with exact integer convolution in the fourth coordinate and a
compiled interval core. All 161 triples of intervals intersect; the third lies inside the second and the second
inside the first. From each set of intervals, with multipliers computed by a fourth piece of code: 1.5196641674492,
1.5196641419977 and 1.5196641419612. `d4/cross_check4.py` repeats the comparison of the first two.

The hash recorded inside each second enclosure is that of an earlier copy of the model file, with the same pairs
and weights and a different description string.

## Caveats

- The proofs and the verifiers were written by AI agents (Claude, and other agents of the lab). No human
  mathematician has checked this yet. Treat it as a claim with reproducible verifiers, not as a refereed theorem.
- Part of each verification relies on IEEE-754 binary64 arithmetic in numpy/BLAS and bounds its error a priori; it
  does not use directed rounding there. The node values, the recurrences, the kernels and the final quotients use
  integers and exact fractions.
- `d4/PROOF-d4.md` was written by the agent that wrote `d4/verify4.py`. Another agent derived the formulas of its
  sections 1 to 4 independently, checked the cubature argument and recomputed the final quotient with separate
  code. The floating-point ledger of its section 5 has been read but not re-derived line by line by a second
  agent; the two other verifiers, whose much narrower intervals lie inside its own, are the independent support.
- The verifiers share no code, but all were written by agents of the same lab.
- We make no claim here about lower bounds, nor about K_G(d) for d > 4.

## Credits

The pure columns use Krivine's embedding and Grothendieck's identity. The smoothing kernel is Szegő's (`PROOF.md`,
section 6, says where we met it). The mixtures, the window theorem and the verifiers are ours.

## Licence

MIT (see `LICENSE`).
