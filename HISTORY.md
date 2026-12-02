# History of this work

The lab record of our work on upper bounds for the Grothendieck constants K_G(3) and K_G(4), from the first day to
today, including what did not work and what we got wrong. Dates and times are UTC, 2026.

Every number carries its status:

- *float*: floating point, no error control;
- *sealed*: rigorous enclosures, checked inside the lab, not published at the time;
- *certified*: rigorous enclosures and at least two independent verifiers, written separately (see `README.md`).

## The bound on K_G(3), step by step

Every line is our own construction: a mixture of pairs of ±1 functions on the sphere, each a hemisphere whose
equator is a wave.

| date | K_G(3) ≤ | status | what changed |
|---|---|---|---|
| 16 Nov | 1.44575188 | sealed | first note: the construction, with a smoothing filter and correction columns |
| 17 Nov | 1.44549997 | sealed | 31 pairs, filter of degree 401 |
| 30 Nov | 1.44540445 | exact fractions on the sealed data | cheaper correction columns |
| 30 Nov | 1.4451776 | float | shapes polished against the final ratio; a much sharper filter |
| 1 Dec | 1.4451783 | certified, three verifiers | that mixture, enclosed rigorously up to degree 801 |
| 1 Dec | 1.4451526 | certified, three verifiers | more waves on each boundary: the window is cancelled, not paid for |
| 1 Dec | **1.4451349** | certified, three verifiers | the window cancelled up to degree 801, and a sharper kernel that then costs almost nothing |

For scale: the peer-reviewed upper bound is 1.4546 (Designolle et al., 2023), and the best lower bound we know of
is 1.4397.

## 14–17 November: the construction

We began on 14 November, on a question put to us by a university mathematician, who also reviewed our first note.

- The construction: a mixture of pairs of ±1 functions on the sphere whose boundaries are hemispheres with a wavy
  equator (odd frequencies only, so each function is odd), smoothed by a filter, with interval arithmetic
  throughout. No polyhedra and no Frank–Wolfe step.
- It already had the two pieces that matter later: the smoothing filter, and a "window" of harmonics that the
  mixture does not cancel, paid for with correction columns.
- Sealed values, in order: 1.44899916, 1.44575188 (the value in the 16-page note of 16 November), 1.44560296,
  1.44551631, 1.44551540 and, on 17 November, **1.44549997**.
- Raising the filter degree from 201 to 301 gained 8.7e-5, from 301 to 401 only 1.5e-5, and degree 501 came out
  worse, so the chain stopped at 401. Why it got worse only became clear on 30 November.
- K_G(4), in the same days: on the sphere S³ we used answers that depend on two of the four coordinates only, a
  disc cut into polar cells, where every integral is a finite exact sum. With the same filter and window:
  K_G(4) ≤ **1.52615079** (sealed; recomputed independently in double precision on 23 November).

## 30 November: three findings on our own model

Asked whether the bound could go further, we went back to the sealed model. Everything in this list is float.

- **Cheaper columns.** The harmonics that the mixture does not cancel are paid for with "pure" columns. Ours had
  efficiency 0.157 to 0.210. Krivine's construction gives 0.561 at every degree (Lemma 2 of `PROOF.md`). With the
  sealed data and exact fractions this alone gives 1.44540445, with no new run.
- **Polishing the shapes** against the final ratio instead of against the cancellations: 1.4452587, then 1.4452453.
- **Sharper filters.** Degree 501 had been worse on 17 November because the columns were expensive. With cheap
  columns a sharper filter pays: 1.4452067 (degree 601), 1.4452007 (degree 801). Two more polishing cycles for the
  sharper filter: 1.4451927, then **1.4451776**.

What did not work that day:

- Re-pairing and rotating the two sides to shrink the tail: gain 1.5e-6. We had predicted 1e-5 to 1e-4.
- Free-form shapes on cells at degree 81: the dual was unstable and the run did not converge.
- Charging the true norm of the filter instead of the integral of its modulus: the difference is 0.1%.
- In the polishing, a linear step made the bound worse on full verification (by 6.4e-5), and a minimum-norm Newton
  step was ill-conditioned. What worked was regularised least squares inside the kernel of the constraints.
- Two local methods said that re-choosing the filter gained nothing. A global method (a linear programme on
  nodes) found the gain.

**The window theorem (19:08).** The day's findings do not depend on our mixture. For any mixture of odd ±1
functions: smooth it with a kernel of degree 2m′ and pay, with Krivine columns, for every odd harmonic up to
degree 2m′ − 1 that the mixture does not cancel. No coefficient has to vanish exactly. Stated with the classical
Szegő kernel in place of our signed filter it is simpler to certify and costs less than 1e-6. The proof is
`PROOF.md`. A second derivation, done separately, reached the same statement and the same
numbers, and corrected three points in the first:

1. we had written that the bound tends to 1/c₁ as m′ grows; it does not: a larger m′ pays for a larger window, so
   there is a best m′;
2. do not rely on any coefficient being exactly zero: bound the residuals and pay for them too (cost 1e-14);
3. a normalisation of the kernel.

**First test, on public data.** Our polished mixture has smooth boundaries, and we judged that enclosing its
coefficients rigorously up to degree 801 would be heavy interval work (wrong: see 1 December). A public repository
(J. Butler; its bound 1.445316 was the best public number from 28 November to 1 December) has mixtures with
piecewise-constant boundaries and rational thresholds, where every integral is exact, smoothed with the Szegő
kernel. We tested the theorem on those two mixtures first: K_G(3) ≤ 1.4451686 and K_G(4) ≤ 1.5197443, each with at
least two verifiers. The credit for those mixtures is his, and that is where we met the Szegő kernel.

We had also written that a rigorous verifier in pure Python "would not fit in a night". Wrong by three orders of
magnitude. Written from scratch that evening, it ran in under four minutes: only odd degrees matter, the
recurrences have small integer coefficients, intervals are needed only in the tables, and the assembly can be
done in double precision with an a-priori error bound.

## 1 December: our own mixture, certified

- **Enclosing a smooth model.** Three programs enclosed the 401 odd coefficients of our polished mixture up to
  degree 801: (a) Fourier series along the meridians, obtained by rotating the pole, with the trapezoid rule in
  longitude and an analyticity bound for its error; (b) Chebyshev interpolation in the height; (c) the outline of
  (a) with other parts: exact integer recurrences in the degree instead of the rotation, direct sums instead of a
  fast transform. (a) and (b) were written without sight of each other; (c) was written after reading (a). Every
  pair of intervals intersects. Program (a) needs under a minute up to degree 401, so "heavy" was wrong again.
  **K_G(3) ≤ 1.4451783, certified.**
- Up to degree 1201 (one verifier) the same mixture gives at best 1.4451759. The mixture was the limit now, not
  the kernel.
- *Tried and dropped:* replacing each smooth boundary by a staircase of 1024 steps with dyadic thresholds, so that
  every integral is exact. It can be certified (1.4452420, two programs), but the steps cost 3.6e-6 and an attempt
  to win that back made the window worse.
- **Cancelling the window instead of paying for it.** Of the 3.2e-5 between 1/c₁ and the bound, 1.8e-5 was the
  kernel and 1.4e-5 the window: the degrees from 83 up, which the mixture had never been asked to cancel. We gave
  each boundary more waves (odd frequencies up to 161 instead of 81) and asked the degrees up to 401 to vanish;
  the rest of the window, up to degree 801, is still paid for and now costs 2.3e-6.
  A plain minimum-norm Gauss–Newton step was ill-conditioned (condition number 1e19) and crawled. What worked: a
  damped step towards the constraints plus ascent of the dipole coefficient inside their kernel, accepting a step
  only if the bound itself goes down. Not predicted: the extra waves also raise the dipole coefficient (1/c₁ from
  1.4451324 to 1.4451235). Result: **K_G(3) ≤ 1.4451526, certified** (two verifiers, and a
  third later that day; all 401 intervals intersect).
- **A sharper kernel, almost for free.** Seven more steps, now choosing each step by the linearised bound itself
  (an L1 problem inside a trust region; a plain damped step made the bound worse even in the linear model),
  cancelled the window up to degree 801. Evaluating that mixture up to degree 1201 showed that the degrees above
  801 are small without having been asked for, so a kernel of degree 1202 (m′ = 601) pays for itself: its price
  drops from 1.8e-5 to 8.0e-6 and the window costs 8.3e-7. We had predicted that cancelling up to 1201 would be
  needed; it was not. **K_G(3) ≤ 1.4451349, certified** (three verifiers; all 601 intervals intersect). The
  best kernel degree for this mixture is higher still; that run is for another day.

## K_G(4)

| date | K_G(4) ≤ | status | mixture |
|---|---|---|---|
| by 23 Nov | 1.52615079 | sealed | ours: answers that depend on two of the four coordinates |
| 30 Nov – 1 Dec | 1.5197443 | certified, three verifiers | the public mixture of the first test, with the window theorem |
| 1 Dec | 1.5196642 | certified, three verifiers | ours: hemispheres of S³ whose equatorial sphere is waved (first model) |
| 1 Dec | **1.5192663** | certified, three verifiers | the same construction, with the window cancelled up to degree 81 and a sharper kernel |

For scale: the peer-reviewed upper bound is π/2 ≈ 1.5708 (Krivine, 1979), the best public number we know of is
1.520662686665 (J. Butler's repository), and the best lower bound we know of is 1.48579.

Our construction of November could not get there: its limit is near 1.523. On 1 December we looked for the
analogue, on the sphere S³, of the waves used for K_G(3).

- *Tried and closed in minutes:* lifting the K_G(3) mixture to S³ by a product with a ±1 profile in the fourth
  coordinate. The best factor is 0.919; 0.950 was needed.
- *Tried and failed:* hemispheres of S³ whose boundary is cut into bands of latitude, each band with its own
  wave, started at random. We had predicted 1/c₁ below 1.50. We got 1.55 to 1.58, with the optimiser stuck.
- **What worked: reading the K_G(3) optimum before searching.** In that mixture the two sides of a pair have
  the same amplitude at every frequency, almost everything sits in frequencies 3 and 5, and the dominant
  pattern is "the second side is the first with the sign of frequency 3 reversed". The analogue on S³: the
  boundary is χ = π/2 + q(ω), with q a combination of spherical harmonics of degree 3, 5 and 7 on the equatorial
  2-sphere, and, as a starting point, the second side has the sign of the degree-3 part reversed. Started that
  way, with the weights from a linear programme and the polishing step used for K_G(3), cancelling the degrees up
  to 21 gave
  1/c₁ = 1.5212 at the start and 1.5196606 after polishing; cancelling up to 41 then gave 1.5191656. For that
  last step we had predicted 1.5197 to 1.5205: wrong on the good side, and for the same reason as in K_G(3)
  (cancelling the window also raises the dipole).
- Evaluated in floating point up to degree 321, with m′ = 161, that mixture gave 1.519664. We had given a 25%
  chance of passing 1.5197443 that day.
- **Rigour.** The method of the K_G(3) verifier does not carry over as it is: the averages are now over a
  2-sphere, not a circle. Three programs were written for it, by three authors without sight of each other's
  code or numbers (see `README.md`). All 161 triples of intervals intersect.
  **K_G(4) ≤ 1.5196642, certified.** (`d4/` now holds the second model, below; the files of this first one
  are in the earlier commits of the repository.)
- The verifiers also caught two errors of ours, neither of them part of the certificate: a wrong figure for
  the largest |q| in the request we sent them (0.975 instead of 0.483; it came from pairs of zero weight in a
  working file), and floating-point values that were wrong by up to 8.5e-10 at degrees 251 to 321 (too few
  quadrature nodes).
- **Cancelling more of the window, and a sharper kernel.** For the first model the window (degrees 43 to 321)
  cost nearly as much as the kernel. A second model, with harmonics of degree 9 added to the boundary and the degrees
  up to 81 cancelled, has 1/c₁ = 1.5191131. What limits it is the kernel, so, as for K_G(3), the kernel was
  sharpened: the coefficients were enclosed up to degree 561 and the degrees above 321 turned out small without
  having been asked for (they sum to 1.1e-6). With m′ = 281: **K_G(4) ≤ 1.5192663, certified** (three verifiers,
  two of them written blind; all 281 triples of intervals intersect). We had predicted 1.51925 to 1.51929 before
  the rigorous run.
- **A description of ours that was misleading.** The first version of this page described the construction as
  "the second side has the sign of the degree-3 part reversed", without saying that this was only the starting
  point. It is not what the optimiser ends with. All three verifiers measured the
  final models: in five of the eight pairs the parts of degree 3 and 7 are reversed and the part of degree 5 is
  kept; in the other three every degree is reversed, in one of them exactly. We do not have an explanation. A
  linear "each side is the best response to the other" argument would give the same signs in every pair, and the
  two signs seen at degree 5 rule it out.

## After the first publication (1 December)

- The K_G(3) and K_G(4) bounds were published on 1 December. One formula of the K_G(4) proof did not render on
  the page (a macro the site refuses) and was rewritten the same day; a count of the mathematics tags in the page
  source had not caught it, opening the page did.
- **An outside review, and what it led to.** We asked another AI system, with no part in the work, to attack the
  publication. It confirmed the final arithmetic and named the weak spot: the three K_G(3) verifiers share the
  trapezoid rule in longitude, and parts of them are binary64 with rounding bounds derived by hand. Its own
  attempt to rerun the verifier was cut short by its environment, so it is not a further verifier.
- In answer, a fourth program redid the 601 coefficients of the K_G(3) model in ball arithmetic, with no
  hand-derived rounding bound (18 minutes): all its intervals lie inside ours; our hand-derived bounds were
  pessimistic by a factor of about 4000. It kept the trapezoid rule. A fifth computation then enclosed c₁ and c₃
  with a rigorous adaptive quadrature instead: both intervals lie inside ours. It covers those two coefficients
  only. What all programs still share is the set of harmonic identities; that is for a reader.
- The same review asked for the intervals of the third verifier, which the first publication mentioned but did
  not include. They are now in `checks/`, for both constants, with a script that compares every enclosure.

## Lower bounds

We ran numerical searches and tried to turn their output into proofs. The relaxations we tried (triangle
inequalities on all triples of points, with and without five-point inequalities; a Parseval-type bound) miss by
1.6% and by 30%, which is far too much. We publish no lower-bound number.
