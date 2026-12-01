# A window bound for the Grothendieck constant K_G(3)

**Prospe Labs — 1 December 2026. Status: verified by independent programs; academic review pending.
Written and verified by AI agents; see "Caveats".**

Contact: prospedesk@gmail.com

## Result

**K_G(3) ≤ 1.4451526**

| | |
|---|---|
| bound | K_G(3) ≤ 1.4451525504379271 (an exact fraction, rounded upwards) |
| from | a mixture of 31 pairs of local strategies of our own, `model/J8a.json` |
| status | rigorous enclosures of every numerical input; two independent verifiers, whose 401 coefficient intervals all intersect |

How the bound is obtained:

1. **The mixture.** Each strategy is a ±1-valued function on the sphere: a hemisphere whose equator is a wave
   (odd frequencies 3 to 161, rational coefficients). Thirty-one pairs of them, with rational weights, give a
   correlation whose dipole coefficient is c_1 = 0.6919824 and whose other harmonics up to degree 801 are tiny.
2. **Smoothing.** A non-negative kernel of degree 2m′ removes every harmonic of degree above 2m′ and multiplies
   the dipole by t* (the largest zero of a Legendre polynomial; 1 − t* = 1.8e-5 for m′ = 401).
3. **The window.** The harmonics that remain, from degree 3 to 2m′ − 1, are cancelled with "pure columns" built
   by Krivine's construction. Their price is Γ = 2.3e-6. No coefficient needs to vanish exactly.
4. **The bound.** K_G(3) ≤ (1 + Γ)/(t* · c_1). This is the window theorem of [PROOF.md](PROOF.md), section 4.

How the work got here, including what did not work, is in [HISTORY.md](HISTORY.md).

## Context: the public upper bounds for K_G(3) we are aware of

| upper bound | source | status |
|---|---|---|
| 1.4546 | Designolle et al., Phys. Rev. Research 5, 043059 (2023) | peer reviewed |
| 1.451263576 | Lemmata repository (ZIB), entry "Bounds for finite-order Grothendieck constants" | repository entry, computer-checked there |
| 1.449093979 | J. Vats, Zenodo 10.5281/zenodo.24634331 (28 Nov 2026) | not reviewed; not checked by us |
| 1.44705 | L. E. Porto et al., unpublished, quoted in arXiv:2611.22893 | stated without proof |
| 1.445316261519 | J. Butler, repository v3.0.1 (28 Nov 2026) | not reviewed; we reproduced it from the data to 12 digits (floating point) |
| **1.4451526** | this repository | see "Result" |

The best lower bound we know of is K_G(3) > 1.4397098 (Lemmata repository). The list was compiled on
1 December 2026 at 05:20 UTC.

## What is in this repository

| path | content |
|---|---|
| `PROOF.md` | definitions, the two lemmas, the window theorem, the model, and the proof of every error bound used by the verifier |
| `HISTORY.md` | the lab record from the first day, with the status of every number |
| `model/J8a.json` | the mixture: 31 pairs, exact rationals (format in `PROOF.md`, section 5.1) |
| `verify/` | the verifier: `smooth.py` (coefficients), `kernel.py` (kernel), `bound.py` (final quotient), `cross_check.py`, `run.sh` |
| `results/` | the outputs of our run, and the intervals of the second verifier (`second-enclosure.json`) |
| `LICENSE`, `SHA256SUMS` | MIT licence; checksums of every file |

The verifier uses the Python standard library and numpy, nothing else.

## Reproducing

    cd verify && sh run.sh            # about 10 minutes on one core

The last lines printed are the bound (`K_upper`, a decimal rounded upwards from an exact fraction) and the
comparison with the second enclosure. `sh run.sh 801 351` gives the bound for m′ = 351 (1.4451595).

## How the verification works

The model file contains only integers and fractions. Each side is odd and ±1-valued by construction; the weights
are positive and sum to exactly 1 (checked with fractions). Then:

1. **Coefficients** (`smooth.py`). The harmonic coefficients of a side are finite sums of Fourier coefficients of
   e^(2is q(φ)), with weights that come from an exact integer recurrence. The Fourier coefficients are computed by
   the trapezoid rule on 32 768 nodes; its error is bounded through the analyticity of q (below 2^−142). The node
   values are enclosed with integer interval arithmetic; the rest is binary64 with an a-priori bound on every
   rounding error. Each of the 401 coefficients gets an interval of radius below 1.1e-13.
2. **Kernel** (`kernel.py`). The zero t* is enclosed by Sturm counting with exact integers; the multipliers come
   from exact recurrences in integer interval arithmetic, with built-in consistency checks.
3. **Bound** (`bound.py`). The final quotient is evaluated with exact fractions.

Every bound used in step 1 is derived in `PROOF.md`, section 5.4.

## Independent check

A second program, written by a different AI agent, enclosed the same 401 coefficients of the same file. Both
programs use the trapezoid rule in longitude. They differ in the rest: there, the Fourier coefficients along the
meridians come from a rotation of the pole and a fast transform; here, from exact integer recurrences and direct
sums; each has its own error analysis. Its author saw neither our program nor our numbers; ours was written after
reading a description of its method. All 401 pairs of intervals intersect, and ours lie inside the others. From
its intervals alone the bound is 1.4451525539695. Its intervals are in `results/second-enclosure.json`; its code
is not in this repository.

## Caveats

- The proof and the verifiers were written by AI agents (Claude, and another agent of the lab). No human
  mathematician has checked this yet. Treat it as a claim with a reproducible verifier, not as a refereed theorem.
- Part of the verification relies on IEEE-754 binary64 arithmetic in numpy/BLAS and bounds its error a priori; it
  does not use directed rounding. The node values, the recurrences, the kernel and the final quotient use integers
  and exact fractions.
- The two verifiers share no code, but both were written by agents of the same lab.
- We make no claim here about lower bounds, nor about K_G(d) for d > 3.

## Credits

The pure columns use Krivine's embedding and Grothendieck's identity. The smoothing kernel is Szegő's (`PROOF.md`,
section 6, says where we met it). The mixture, the window theorem and the verifier are ours.

## Licence

MIT (see `LICENSE`).
