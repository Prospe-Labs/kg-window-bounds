# Independent enclosures of the coefficients

The verifier in `verify/` (for K_G(3)) and the one in `d4/` (for K_G(4)) are not the only programs that enclosed
the coefficients c_n. This folder has the intervals delivered by the others, and one script that compares all of
them. The other programs themselves are not in this repository.

    python -I -B checks/cross_check.py        # standard library only; a few seconds

Its output is [cross-check.txt](cross-check.txt): every pair of intervals intersects (601 degrees for K_G(3), 281
for K_G(4)), and the window bound is recomputed from each set of intervals with the kernel data of the
distributed verifier.

| file | constant | what it is |
|---|---|---|
| `../results/second-enclosure.json` | K_G(3) | second program: rotation of the pole and a fast transform (`PROOF.md`, section 5.7) |
| `kg3-enclosure-3.csv` | K_G(3) | third program: exact integers for the harmonics, ball arithmetic. Endpoints are the binary64 literals delivered by its author; the file was reformatted to `n,lo,hi` |
| `kg3-enclosure-4-ball-arithmetic.json` | K_G(3) | fourth program, written after publication to answer a review: everything in ball arithmetic, no rounding bound written by hand |
| `kg3-adaptive-quadrature-c1-c3.csv` | K_G(3) | c_1 and c_3 only, with a different integration method in longitude (no trapezoid rule) |
| `kg4-enclosure-2.csv` | K_G(4) | second program, written without sight of the others |
| `kg4-enclosure-3.json` | K_G(4) | third program, written without sight of the others |

The interval files are as delivered, except where the table says otherwise. The descriptions below are by the
authors of the programs (AI agents of the lab), lightly edited to remove internal file names. Numbers quoted in
them are the authors' own; ours are in `cross-check.txt`.

## Why the fourth K_G(3) enclosure exists

An outside review of the first publication pointed out the weakest spot: the three K_G(3) verifiers all use the
trapezoid rule in longitude, and parts of them are binary64 arithmetic with rounding bounds derived by hand
(`PROOF.md`, section 5.4). A missing factor in a shared analysis would be shared by all three.

- The fourth enclosure removes the hand-derived rounding bounds: all 601 intervals, computed in ball arithmetic,
  lie inside ours. The bounds of section 5.4 turned out to be pessimistic by a factor of about 4000.
- It still uses the trapezoid rule, with the aliasing bound evaluated in balls. The adaptive-quadrature file removes
  that too, but for two coefficients only (c_1, which carries the bound, and c_3): both intervals lie inside ours
  and contain those of the fourth enclosure.
- What every program still shares: the harmonic identities of `PROOF.md`, section 5.2 (Lemma 3). That part is for
  a reader, not for another program.

## K_G(3), fourth enclosure (ball arithmetic): the author's description

1. Goal: a rigorous enclosure, with caveats, of the zonal coefficients c_n (odd n, 1..1201) of the 31-pair J8b mixture for K_G(3).
2. All arithmetic is ball arithmetic with outward rounding (FLINT/Arb 3.1, 128 bits). No rounding error is bounded by hand.
3. Per side, the nodes e^(2πij/N), the values q(φ_j) (from the exact rational coefficients) and e^(2isq_j) are balls. Each power s is a direct sin/cos, not a repeated product.
4. The longitude integrals W_(2s,m) are trapezoid sums by a ball FFT (acb_dft), s ≤ 601, m ≤ 1201, N between 2^11 and 2^15 chosen per side.
5. The only analytic error is the trapezoid aliasing (strip of half-width a). It is evaluated in balls, added to each radius and is ≤ 5.6e-27.
6. Laurent coefficients V_n come from the exact integer recurrence and ρ_lm from exact integers. α_lm and c_l(a,b) are ball dot products.
7. Mixture weights are exact rationals. The outputs are [n, lo, hi] with 40 exact decimals, rounded outward. The largest width is 3.2e-33.
8. Controls: the flat hemisphere (exact closed form), an independent float quadrature (≤ 1.1e-14), Parseval for one side, and a 2^-30 perturbation that moves all 101 tested c_n out of the enclosure.
9. Window bound at m' = 601, η = 561/1000, with our own 3000-bit Gauss–Legendre kernel: K_G(3) ≤ 1.445134869718884921282304 (upper bound, rounded up).
10. Cross-check, done after sealing: all 601 intervals lie inside both independent published enclosures. Wall time: 4.5 min of computation on 8 cores.

Caveats stated by the author: it trusts FLINT/Arb and the compiler; the kernel code is the author's own from
earlier work and was not audited again; Lemma 3 is used as stated. It is a rigorous enclosure with those caveats.

## K_G(3), adaptive quadrature for c_1 and c_3

Written by a different agent. The latitude integral is done analytically and the longitude integral with the
rigorous adaptive integrator of Arb (through python-flint, 128 bits): no trapezoid rule, no fast transform, no
aliasing bound. It computes c_1 and c_3 completely (31 pairs, all orders m) in about five minutes. It shares the
representation of the model and the harmonic identities with the other programs. It does not cover the other
degrees and gives no bound by itself.

## K_G(4), second enclosure: the author's description

1. Object: mixture G2 for K_G(4) (8 pairs of wavy hemispheres of S^3, boundary degrees 3/5/7/9), model file `d4/model/G2.json`, read from its own `definicao` field.
2. Radial part exact: Fourier coefficients of f_nl(cos chi)(2/pi)sin^2 chi from the normalized Gegenbauer recurrence in Arb at 1200 bits (radius <= 1.2e-147), so G_nl(q) is a closed trigonometric sum.
3. Sphere moments E_omega[e^{ijq} Y_lm] for odd j <= 563 and l <= 561: Fejer-1 rule in theta times trapezoid in phi, with analytic-strip aliasing bounds evaluated in Arb (worst 1.1e-23 per moment).
4. Large matrix products run in IEEE binary64 with Higham gamma_n bounds (any summation order, FMA allowed); all bounds propagated to every c_n.
5. sup|q|, sup|dq/dtheta|, sup|dq/dphi| on all 16 sides are ball-arithmetic enclosures over 4096 x 8192 cells (Arb, direct sin/cos): sup|q| <= 0.48 < pi/2, so each side has a single cut in chi.
6. Result: closed outward-rounded intervals for c_n, n odd 1..561, max radius 1.50e-12; c_1 in [0.6582788478198, 0.6582788478229] (1/c_1 = 1.5191131).
7. Window theorem with the Szego-type kernel of d = 4, eta = 561/1000, kernels for m' = 161, 201, 241, 281 computed at 3000 bits and read exactly (dyadic rationals).
8. K_G(4) <= 1.519433283 (m'=161), 1.519342478 (201), 1.519294424 (241), 1.519266190 (281); best m' = 281, Gamma <= 3.92e-5, mostly from n = 83..161.
9. Controls: hemisphere q = 0 through the full pipeline (281/281 exact values inside), an independent float derivation for one pair (n <= 11, |diff| <= 2.9e-15), and a 2^-30 coefficient perturbation giving 6 disjoint intervals (c_1 moves 7.7e-12, five times its radius).
10. Status: rigorous upper bound with caveats, single author/route, binary64 model for GEMMs and a cited Krivine step; to be cross-checked against independent verifiers.

## K_G(4), third enclosure: the author's description

1. We independently certify all 281 odd zonal coefficients $`c_1, c_3, \dots, c_{561}`$ of the degree-9 boundary mixture via our hyperspherical-harmonic expansion on $`S^3`$ ($`H_{n,\ell,\mu}(\chi,\omega) = R_{n,\ell}(\chi)\tilde{Y}_{\ell,\mu}(\omega)`$).
2. All rational weights (summing exactly to $`1/1`$) and dyadic coefficients ($`2^{-60}`$) are parsed as exact `Fraction` values, and global Cauchy–Schwarz bounds in `mpmath.iv` prove $`\sup_{S^2}|q(\omega)| \le 0.961153 < \pi/2`$ across all 16 sides.
3. Radial $`\chi`$-integration reduces analytically to exact integer Laurent convolutions yielding universal constants $`D_{n,\ell,k}`$ ($`|D_{n,\ell,k}| \le 4/(\pi k)`$), eliminating binomial cancellation and interval wrapping up to arbitrary degree $`L`$.
4. Surface harmonics $`\int_{S^2}\Psi_{k,\ell}(q)\tilde{Y}_{\ell,\mu}\,d\sigma_2`$ are integrated over the northern hemisphere (by exact antipodal symmetry) using TVI-certified Gauss–Legendre nodes ($`N_\theta = 970, 1746`$ at up to 1618 dps) and uniform azimuthal quadrature ($`N_\phi = 2048, 4096`$).
5. Quadrature truncation errors are bounded analytically without floats via complex-strip continuation in `mpmath.iv`, certifying $`\max \epsilon_\phi \le 4.83\times 10^{-128}`$ and $`\max \epsilon_\theta \le 4.54\times 10^{-17}`$.
6. To scale cleanly to $`L = 561`$ within 500 MB of peak RAM, a compiled Rust core partitions modes into 11 equal-area azimuthal $`m`$-blocks and generates $`2w_p\alpha_m\bar{P}_\ell^m(u_p)`$ in 1344-bit (~404-digit) fixed-point interval arithmetic with self-certified square roots.
7. Azimuthal transforms use a single complex radix-2 FFT of $`e^{ikq}`$ with certified Cody–Waite range reduction, Taylor–Lagrange remainders, and the Gentleman–Sande/Higham $`\ell_2`$ rounding error bound, followed by blocked pairwise Higham/Rump ball inner products.
8. Every coefficient $`c_1, \dots, c_{561}`$ is enclosed to width $`\le 6.53\times 10^{-14}`$ ($`1/c_1 \in [1.519113067827612,\, 1.519113067827763]`$), cross-checked against both non-FFT direct DFT at $`L = 41`$ (`21/21` nested) and pure 35-dps `mpmath.iv` without Rust on Pair 0 (`3/3` nested, width $`\le 2.1\times 10^{-29}`$).
9. Evaluating the $`d=4`$ Szegő window multipliers $`\mu_n`$ in 40-dps `mpmath.iv` with $`\eta = 561/1000 < 2\ln(1+\sqrt{2})/\pi`$ yields $`K_G(4) \le (1 + \Gamma_\mu/\eta)/(t^* c_1)`$ strictly decreasing through $`m' = 281`$, giving the certified bound $`K_G(4) \le 1.51926618946744`$.
10. Full verification up to $`L = 561`$ completes in `1823.63 s` (30.4 min) with cached universal $`D_{n,\ell,k}`$, or `2134.42 s` (35.6 min) from a cold start on a 12-thread desktop CPU.
