# The second enclosure of the G1 coefficients

The intervals are in `second-enclosure.json`. The description below is by the author of the program that
computed them; the program itself is not in this repository.

- These 161 intervals (odd n = 1..321; even-n coefficients vanish exactly because every strategy is odd) were computed by another program of Prospe Labs, written without seeing the other verifiers' code or numbers.
- The radial part is exact: for each (n, l) the function G_nl(q) = ∫ F f_nl (2/π) sin²χ dχ is a finite sum of e^(ijq), odd j ≤ n+2, whose coefficients come from the normalized Gegenbauer recurrence carried out on Fourier vectors in ball arithmetic (arb, 1200 bits); there is no interpolation.
- The remaining sphere moments E_ω[e^(ijq) Y_lm] use the trapezoid rule in longitude and Fejér's first rule (positive weights) in colatitude, with 1344 to 2624 nodes per direction depending on the side.
- Their quadrature error is bounded through the analyticity of q in a complex polystrip (|Im q| enclosed in arb); the worst bound over all moments is 2.6e-22.
- The associated Legendre functions at the nodes come from exact Fourier coefficients (arb, 900 bits) and binary64 matrix products; cos q and sin q from a Taylor polynomial using only + and ×.
- Everything in binary64 carries an a-priori bound under the IEEE model (γ_n bounds, valid for any summation order and with FMA); no directed rounding is used.
- The mixture is formed with exact fractions (weights summing exactly to 1); the largest radius is 9.3e-13; we also proved sup|q| ≤ 0.4917 < π/2, so each side has a single cut along every meridian of S^3.
- Checks: the hemisphere q = 0 run through the same program matches the exact coefficients of 1 − 2 arccos(t)/π; a different float method agrees to 3e-15 for n ≤ 11; and changing one coefficient by 2^-30 moves 10 intervals out of the originals.
- With the same window theorem, η = 561/1000, and Szegő-kernel multipliers enclosed in arb (Gauss–Chebyshev, exact for degree 2m′), these intervals give K_G(4) ≤ 1.519664141997630 at m′ = 161, the best m′ up to 161.
- This is a single program by a single author: rigorous under the stated assumptions, but not reviewed by a human; Krivine's step is cited, not machine-checked.
