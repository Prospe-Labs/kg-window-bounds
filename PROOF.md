# Window bounds for the Grothendieck constants K_G(3) and K_G(4): statement and proof

Notation is fixed in sections 1–2, the two lemmas are in section 3, the theorem in section 4; these hold for
d = 3 and d = 4. Section 5 defines the mixture we use for K_G(3) and proves, step by step, what the verifier in
`verify/` establishes about it. The mixture for K_G(4) and its verification are in `d4/PROOF-d4.md`, which uses
sections 1–4 of this file.

## 1. Setting

For d ≥ 2, K_G(d) is the least K such that for every real matrix M and all unit vectors x_i, y_j in R^d

    Σ_ij M_ij ⟨x_i, y_j⟩  ≤  K · max_{a_i, b_j ∈ {−1, 1}} Σ_ij M_ij a_i b_j .

A *local model* on the sphere S^(d−1) is a probability space (Λ, P) with measurable a, b : S^(d−1) × Λ → {−1, 1};
its correlation is E(x, y) = ∫ a(x, λ) b(y, λ) dP(λ). Mixtures of local models are local models, and if (a, b)
is a local model so is (x, y) ↦ (a(Rx, λ), b(Ry, λ)) with R a Haar-random rotation.

**Fact 0 (the easy direction).** If some local model has E(x, y) = v ⟨x, y⟩ for all x, y, with v > 0, then
K_G(d) ≤ 1/v.
*Proof.* v Σ M_ij ⟨x_i, y_j⟩ = ∫ Σ M_ij a(x_i, λ) b(y_j, λ) dP(λ) ≤ max_{a,b = ±1} Σ M_ij a_i b_j. ∎

## 2. Zonal coefficients

σ is the uniform probability measure on S^(d−1) and ν_d the law of one coordinate (dν_3 = dt/2,
dν_4 = (2/π) √(1−t²) dt on [−1, 1]). P_n^(d) is the zonal polynomial of degree n with P_n^(d)(1) = 1: the Legendre
polynomial P_n for d = 3, and U_n(t)/(n+1) (Chebyshev, second kind) for d = 4. Let (Y_nk)_k be an orthonormal
basis (for σ) of the spherical harmonics of degree n, and â_nk = ∫ a Y_nk dσ.

For bounded measurable a, b, the addition theorem gives

    ∫ a(Rx) b(Ry) dR  =  Σ_n c_n(a, b) P_n^(d)(⟨x, y⟩),      c_n(a, b) = Σ_k â_nk b̂_nk .

If a(−x) = −a(x), then â_nk = 0 for even n, so c_n(a, b) = 0 for even n.

## 3. Two ingredients

**Lemma 1 (non-negative smoothing; Szegő kernel).** Let N ≥ 1, let p_N be the orthogonal polynomial of degree N
for ν_d (Legendre P_N for d = 3, Chebyshev U_N for d = 4), t* its largest zero, q = p_N/(t − t*) and
k = q² / ∫ q² dν_d. Put μ_n = ∫ k P_n^(d) dν_d. Then:
(i) μ_0 = 1 and |μ_n| ≤ 1;  (ii) μ_n = 0 for n ≥ 2N − 1;  (iii) μ_1 = t*;
(iv) if a local model has correlation Σ_n c_n P_n^(d)(⟨x, y⟩), there is a local model with correlation
Σ_n μ_n c_n P_n^(d)(⟨x, y⟩).
*Proof.* k is a polynomial of degree 2N − 2, non-negative, with ∫ k dν_d = 1. (i) |P_n^(d)| ≤ 1 on [−1, 1].
(ii) Orthogonality. (iii) The Gauss rule with the N zeros of p_N is exact up to degree 2N − 1; t·q² has degree
2N − 1, q² has degree 2N − 2, and q vanishes at every node except t*. Hence ∫ t q² dν_d = λ* t* q(t*)² and
∫ q² dν_d = λ* q(t*)². (iv) Alice replaces her input x by a random point x′ with density k(⟨x, x′⟩) with respect
to σ (a probability density, since ∫ k(⟨x, x′⟩) dσ(x′) = ∫ k dν_d = 1), drawn with fresh independent randomness,
and then answers as before. The correlation becomes ∫ k(⟨x, x′⟩) g(⟨x′, y⟩) dσ(x′) with g = Σ c_n P_n^(d), which is
Σ μ_n c_n P_n^(d)(⟨x, y⟩) by the Funk–Hecke formula. ∎

**Lemma 2 (pure columns; Krivine's construction).** For every d ≥ 2, every n ≥ 1 and every real η with
|η| ≤ η_K := (2/π) ln(1 + √2) = 0.56109985…, there is a local model on S^(d−1) whose correlation is exactly
η P_n^(d)(⟨x, y⟩).
*Proof.* (i) By the addition theorem, Φ_n(x) = (Y_nk(x))_k / √(N_n), N_n the dimension of the space of harmonics of
degree n, is a unit vector and ⟨Φ_n(x), Φ_n(y)⟩ = P_n^(d)(⟨x, y⟩).
(ii) Let c = ln(1 + √2), so sinh c = 1, and a_j = c^(2j+1)/(2j+1)!. On the Hilbert direct sum of the odd tensor
powers of R^(N_n) put S(u) = ⊕_j √a_j · u^⊗(2j+1) and T(v) = ⊕_j (−1)^j √a_j · v^⊗(2j+1). For unit u, v:
‖S(u)‖² = ‖T(v)‖² = Σ a_j = sinh c = 1 and ⟨S(u), T(v)⟩ = Σ (−1)^j a_j ⟨u, v⟩^(2j+1) = sin(c ⟨u, v⟩).
(iii) Let G be the isonormal Gaussian process on that space. Alice answers sign G(S(Φ_n(x))), Bob answers
sign G(T(Φ_n(y))). By Grothendieck's identity the correlation is (2/π) arcsin(sin(c P_n^(d))) = (2c/π) P_n^(d),
because |c P_n^(d)| ≤ c < π/2.
(iv) For |η| < η_K dilute: with probability |η|/η_K use this model (Bob flips his sign if η < 0); otherwise Alice
answers with an independent fair coin. ∎

We use η = 561/1000. The inequality 561/1000 ≤ η_K is equivalent to sinh(0.561 · π/2) ≤ 1 and is checked with
exact fractions in `bound.py` (the left side is below 0.99977822).

## 4. The window theorem

**Theorem.** Let d ∈ {3, 4}. Let w_1, …, w_S > 0 with Σ w_s ≤ 1 and let a_s, b_s : S^(d−1) → {−1, 1} be measurable
and odd (a_s(−x) = −a_s(x), same for b_s). Put c_n = Σ_s w_s c_n(a_s, b_s) and assume c_1 > 0. Let N ≥ 2, and let
t* and μ_n be as in Lemma 1. Then, with η = 561/1000,

    K_G(d)  ≤  (1 + Γ) / (t* · c_1),        Γ = (1/η) Σ_{n odd, 3 ≤ n ≤ 2N−3} |μ_n| · |c_n| .

The same holds with every |μ_n| replaced by 1.

*Proof.*
Step 1 (mixture). Draw s with probability w_s and a Haar rotation R; Alice answers a_s(Rx), Bob answers b_s(Ry).
With the remaining probability 1 − Σ w_s both answer with independent fair coins (correlation 0). This is a local
model with correlation Σ_{n odd} c_n P_n^(d)(⟨x, y⟩).
Step 2 (smoothing). By Lemma 1 there is a local model with correlation
t* c_1 ⟨x, y⟩ + Σ_{n odd, 3 ≤ n ≤ 2N−3} μ_n c_n P_n^(d)(⟨x, y⟩)   (μ_1 = t*; μ_n = 0 for n ≥ 2N − 1; 2N − 2 is even).
Step 3 (cleaning the window). For each odd n with 3 ≤ n ≤ 2N − 3 let p_n = |μ_n c_n|/η, and Γ = Σ p_n. With
probability 1/(1 + Γ) use the model of Step 2; with probability p_n/(1 + Γ) use the column of Lemma 2 with
correlation −sign(μ_n c_n) · η · P_n^(d). The correlation of this mixture is exactly [t* c_1/(1 + Γ)] ⟨x, y⟩.
Step 4. Fact 0 with v = t* c_1/(1 + Γ).
For the last sentence: by Lemma 1 (i), replacing every |μ_n| by 1 can only increase Γ, hence the right-hand side. ∎

**Why "window".** A mixture is built so that c_n ≈ 0 for the odd n in some range 3 ≤ n ≤ 2m − 1. Taking N = m + 1
gives the bound 1/(t* c_1) with nothing to clean. The theorem lets N be larger: t* moves closer to 1, and the price
is Γ, which involves the coefficients c_n in the "window" 2m + 1 ≤ n ≤ 2N − 3 (plus the rounding-size residuals
below 2m − 1). No coefficient has to vanish exactly. For a given mixture there is a best N.

## 5. The mixture and what was verified

The theorem needs: (a) odd ±1-valued functions and admissible weights; (b) a lower bound for c_1; (c) upper bounds
for |c_n|, n odd, 3 ≤ n ≤ 2N − 3; (d) a lower bound for t*; (e) upper bounds for |μ_n| (or nothing, with |μ_n| ≤ 1);
(f) 561/1000 ≤ η_K. Here d = 3 and N = m′ + 1.

### 5.1 The model (`model/J8b.json`)

θ is the polar angle and φ the longitude on S². A *side* is given by rational numbers A_k, B_k, for k in a finite
set of odd positive integers:

    q(φ) = Σ_k A_k cos kφ + B_k sin kφ,        a(θ, φ) = +1 if θ < π/2 + q(φ),   −1 otherwise.

It is a hemisphere whose equator is a wave. Because every k is odd, q(φ + π) = −q(φ), hence a(−x) = −a(x) outside
the boundary curve, which is a null set. The verifier checks Σ_k (|A_k| + |B_k|) < 1 for every side, so
0 < π/2 + q < π. A *pair* is an Alice side, a Bob side and a weight.

The file has 31 pairs. The frequencies are k = 3, 5, …, 161 (80 per side); the coefficients are multiples of 2^−60;
the weights are positive rationals and their exact sum is 1. In the file, `ms` is the list of frequencies and each
entry of `pares` has `alice_a`, `alice_b`, `bob_a`, `bob_b` (the A_k and B_k of the two sides, as fractions) and
`peso` (the weight). This settles (a).

### 5.2 Harmonic coefficients of a side: exact formulas

Fix m ≥ 0, write w = e^(it), and define Laurent polynomials in w with integer coefficients by

    V_m = (w − 1/w)^m,   V_(m−1) = 0,   V_(n+1) = (2n+1)(w + 1/w) V_n − 4(n+m)(n−m) V_(n−1)   (n ≥ m),

and ρ_nm = (2n+1) ((2m−1)!!)² / (4^n (n+m)! (n−m)!). Write V_n = Σ_k V_n[k] w^k; k has the parity of n, |k| ≤ n,
and V_n[−k] = (−1)^m V_n[k] (true for V_m, preserved by the recurrence).

**Lemma 3.** (i) For 0 ≤ m ≤ n, Y_nm(θ, φ) = √ρ_nm · V_n(e^(iθ)) · e^(imφ) is a spherical harmonic of degree n with
∫ |Y_nm|² dσ = 1. The functions Y_n0, and Y_nm and their complex conjugates for 1 ≤ m ≤ n, form an orthonormal
basis of the harmonics of degree n.
(ii) Let a be a side, l odd, 0 ≤ m ≤ l, V = V_l, and α_lm = ∫ a(θ, φ) √ρ_lm V(e^(iθ)) e^(−imφ) dσ. Then

    α_lm = Σ_(s=1)^((l+1)/2) κ_s W_(2s,m)  −  [m = 0] Σ_s (−1)^s κ_s  +  [m odd] i d_1 q̂_m ,

    κ_s = (−1)^s √ρ_lm (V[2s+1] − V[2s−1]) / (2s),      d_1 = √ρ_lm V[1],
    W_(2s,m) = (1/2π) ∫_0^(2π) e^(2is q(φ)) e^(−imφ) dφ,      q̂_m = (A_m − i B_m)/2   (0 if m is not a frequency of q).

(iii) For a pair (a, b) with coefficients α_lm, β_lm:  c_l(a, b) = α_l0 conj(β_l0) + 2 Σ_(m=1)^l Re(α_lm conj(β_lm)).

*Proof.* (i) With x = cos θ = (w + 1/w)/2, the associated Legendre functions satisfy
(n−m+1) P^m_(n+1) = (2n+1) x P^m_n − (n+m) P^m_(n−1) and P^m_m = (−1)^m (2m−1)!! sin^m θ, while V_m = (2i sin θ)^m.
Hence V_n = λ_n P^m_n(cos θ) with λ_n = (−2i)^m 2^(n−m) (n−m)! / (2m−1)!!: indeed λ_(n+1)/λ_n = 2(n−m+1) and
λ_(n+1)/λ_(n−1) = 4(n−m+1)(n−m) turn the Legendre recurrence into the one for V. Since
∫ |P^m_n(cos θ)|² dσ = (n+m)! / ((2n+1)(n−m)!), we get ∫ |V_n e^(imφ)|² dσ = |λ_n|² (n+m)!/((2n+1)(n−m)!) = 1/ρ_nm.
The basis statement is the usual one for P^m_n(cos θ) e^(±imφ).
(ii) For fixed φ put t_0 = π/2 + q(φ) and G(t) = ∫_0^t V(e^(iτ)) sin τ dτ. Then
∫_0^π a V sin θ dθ = 2G(t_0) − G(π). With sin τ = (w − 1/w)/(2i), V sin τ = (1/2i) Σ_r (V[r−1] − V[r+1]) w^r,
where r is even because l is odd. Integrating term by term,

    G(t) = Σ_(r≠0) g_r (e^(irt) − 1) + g_0 t,     g_r = (V[r+1] − V[r−1])/(2r),     g_0 = (V[−1] − V[1])/(2i).

From V[−k] = (−1)^m V[k]: g_(−r) = (−1)^m g_r; g_0 = 0 for even m and g_0 = i V[1] for odd m. Also G(π) = g_0 π.
Averaging over φ: α_lm = √ρ_lm ( mean_φ[G(t_0(φ)) e^(−imφ)] − [m = 0] g_0 π/2 ), and the last term vanishes because
g_0 = 0 when m = 0. Now e^(2is t_0) = (−1)^s e^(2is q), so

    mean_φ[G(t_0) e^(−imφ)] = Σ_(s≠0) g_(2s) ( (−1)^s W_(2s,m) − [m = 0] ) + g_0 ( [m = 0] π/2 + q̂_m ).

The substitution φ → φ + π and q(φ + π) = −q(φ) give W_(−2s,m) = (−1)^m W_(2s,m). Together with
g_(−2s) = (−1)^m g_(2s), the terms s and −s are equal, so the sum over s ≠ 0 is twice the sum over s ≥ 1. This is
the formula, with κ_s = 2 (−1)^s √ρ_lm g_(2s) and i d_1 = √ρ_lm g_0 for odd m. The sum stops at s = (l+1)/2 because
V[k] = 0 for |k| > l.
(iii) Since conj(V(w)) = V(1/w) = (−1)^m V(w) on |w| = 1, ∫ a conj(Y_lm) dσ = (−1)^m α_lm, and
∫ a conj(conj(Y_lm)) dσ is its complex conjugate because a is real. Summing â · conj(b̂) over the basis of (i), the
signs (−1)^m cancel. ∎

### 5.3 The integrals W: trapezoid rule with a proved error

**Lemma 4.** Let a > 0 and Q ≥ sup { |Im q(φ)| : |Im φ| ≤ a }. For s ≥ 1, 0 ≤ m < N and φ_j = 2πj/N,

    | (1/N) Σ_(j<N) e^(2is q(φ_j)) e^(−imφ_j) − W_(2s,m) |  ≤  2 e^(2sQ) e^(−(N−m)a) / (1 − e^(−Na)).

*Proof.* g(φ) = e^(2is q(φ)) is entire and 2π-periodic, and |g| ≤ e^(2s|Im q|) ≤ e^(2sQ) on the strip. Shifting the
contour by ∓ia gives |ĝ_k| ≤ e^(2sQ) e^(−|k|a) for its Fourier coefficients. The trapezoid sum equals
Σ_(p∈Z) ĝ_(m+pN), and Σ_(p≥1) (e^(−(pN+m)a) + e^(−(pN−m)a)) ≤ 2 e^(−(N−m)a) / (1 − e^(−Na)). ∎

Since |Im cos(k(φ + iy))| = |sin kφ · sinh ky| ≤ sinh(k|y|), and likewise for the sine, Q = max over the sides of
Σ_k (|A_k| + |B_k|) sinh(ka) is admissible. The verifier takes a = 1/50, bounds Q from above with exact fractions
(0.3387 for this model) and checks 2SQ + L/50 − N/50 ≤ −100 with S = (L+1)/2. So for all s ≤ S and m ≤ L the
aliasing error is at most 2.0002 · e^(−100) < 2.0002 · 2^(−144) (N ≥ 16384 gives 1/(1 − e^(−N/50)) < 1.0001).

Half of the nodes are enough: with E_j = e^(2i q(φ_j)), E_(j+N/2) = conj(E_j) and e^(−imφ_(j+N/2)) = (−1)^m e^(−imφ_j),
so the sum is (2/N) Σ_(j<N/2) Re(E_j^s) e^(−imφ_j) for even m and (2/N) Σ_(j<N/2) i Im(E_j^s) e^(−imφ_j) for odd m.

### 5.4 Arithmetic: what `smooth.py` computes and why each error bound holds

u = 2^(−53) and γ_n = nu/(1 − nu). We use the standard model of binary64 arithmetic: fl(x ∘ y) = (x ∘ y)(1 + δ) with
|δ| ≤ u; a product of two complex numbers has relative error at most √2 γ_2 < 3u; a dot product of length n
satisfies |fl(Σ x_i y_i) − Σ x_i y_i| ≤ γ_n Σ |x_i| |y_i| in any order of evaluation, with or without fused
multiply-add (Higham, *Accuracy and Stability of Numerical Algorithms*, ch. 3). Below, a tilde marks a computed
binary64 value, and L = 1201, S = 601, N = 32768.

1. **Roots of unity.** cos(2πk/N) and sin(2πk/N), for all k, as intervals with integer endpoints (fixed point,
   200 bits): from the angle π/2 by the half-angle formulas, with integer square roots rounded outwards, then by
   the addition formulas with outward rounding. The widths are asserted below 2^(−150). The binary64 tables are the
   correctly rounded midpoints: error at most u·|value| + 2^(−150) per entry.
2. **Nodes.** q(φ_j) is a sum of exact fractions times those intervals, rounded outwards. cos 2q and sin 2q come
   from the Taylor polynomial of degree 63 at the midpoint of the interval for 2q, with integer truncations (at
   most 4 units of 2^(−200) per term), plus the width of the interval (cos and sin are 1-Lipschitz), plus the
   remainder 1.2^64/64! < 2^(−200) (asserted, together with |2q| < 1.2). The widths are asserted below 2^(−100).
   "Asserted" means checked by the program, on its interval for 2q, at each of the nodes it uses. It is not
   derived from a bound on q over the whole circle (the coefficients of the model only give |2q| ≤ 1.86). The
   nodes are the only points where the computation evaluates q, so the check at the nodes is what the argument
   needs.
   Ẽ_j is the correctly rounded midpoint, so |Ẽ_j − E_j| ≤ u + √2 · 2^(−100) < 1.5u =: e_E.
3. **Powers.** p_s = fl(p_(s−1) · Ẽ_j). Since |E_j| = 1, by induction
   |p_s − E_j^s| ≤ s (e_E + 3u)(1 + e_E)^s (1 + 3u)^s ≤ 1.001 · s · (e_E + 3u) =: e_s for s ≤ S.
4. **Sums.** The two real sums X = Σ_j r̃_j c̃_j and Y = Σ_j r̃_j s̃_j (r̃_j the real or imaginary part of p_s; c̃_j, s̃_j
   the tables) are computed in 64 blocks of b = N/128 nodes, and the 64 block values are added one by one;
   W̃ = (2/N)(X − iY) for even m, and similarly for odd m (the factor 2/N is a power of two). Three errors:
   (2/N)|Σ_j (r̃_j − r_j) e^(−imφ_j)| ≤ e_s; the tables, at most (u + √2 · 2^(−150))(1 + e_s); the rounding,
   at most (γ_b + γ_64 + γ_b γ_64)(1 + e_s)(1 + 2u), because √(δX² + δY²) ≤ γ′ Σ_j |r̃_j| √(c̃_j² + s̃_j²). With Lemma 4:
   |W̃_(2s,m) − W_(2s,m)| ≤ EW_s := 1.000001 · (1.0001 e_s + 3u + 1.01 (γ_(b+2) + γ_66) + 2.0002 · 2^(−144)).
5. **κ_s, d_1 and Σ_s (−1)^s κ_s.** The integers V[k] come from the exact recurrence and ρ_lm is an exact
   fraction. √ρ_lm is replaced by r/2^B with r = ⌊√ρ_lm · 2^B⌋ ≥ 2^189 (asserted; B is adapted to the size of
   ρ_lm), a relative error below 2^(−189). Each of the three quantities is then one exact integer or fraction
   divided once and correctly rounded: relative error at most u + 2^(−188).
6. **Contraction.** α̃ = fl(Σ_s W̃_s κ̃_s), a complex vector against a real one, length S_l = (l+1)/2. Rounding:
   at most γ_(S_l) Σ |W̃_s| |κ̃_s|; data: at most Σ |κ̃_s| EW_s + (u + 2^(−188)) Σ |W_s| |κ_s|. The code uses
   E_α = 1.000001 · (1.5 (γ_(S_l+3) + 2u) · fl(Σ |W̃_s| |κ̃_s|) + 1.01 Σ |κ̃_s| EW_s), which is larger.
7. **The two extra terms.** For m = 0 the constant is subtracted: 4u (|constant| + |result|) covers its own error
   and the subtraction. For odd m the term i d̃_1 q̃_m is added (two correctly rounded factors, one product, one
   addition): 6u (|term| + |result|).
8. **Pair.** T = Re(α conj β) = α_re β_re + α_im β_im. Then
   |T̃ − T| ≤ 1.5 · 1.000001 · ( |α̃| E_β + |β̃| E_α + E_α E_β + 3u (|α̃_re β̃_re| + |α̃_im β̃_im|) ).
9. **Mixture.** The 31 weights are rounded to binary64 (relative error u) and the sum over pairs is a dot product:
   at most (γ_33 + u) Σ |T̃_p| w̃_p + (1 + u) Σ E_(T,p) w̃_p.
10. **Sum over m.** c̃_l accumulates the terms for m = 0 (once) and m = 1, …, l (twice; the doubling is exact),
    one after another: rounding at most γ_(L+1) Σ |terms|; the code uses (γ_(L+3) + 4u) Σ |terms|.

Every bound above is itself evaluated in binary64. The factors 1.000001, 1.0001, 1.001, 1.01 and 1.5 absorb the
rounding of those evaluations (each is a sum of fewer than 10^4 non-negative terms, relative error below 10^(−11))
and the second-order terms that were dropped. The result is, for each odd l ≤ 1201, a centre c̃_l and a bound
E_l with |c_l − c̃_l| ≤ E_l; the largest E_l is 1.4e-13. This gives (b) and (c).

Control, not part of the proof: the plain hemisphere (q = 0), whose coefficients are known in closed form, is run
through the same code as an extra side; the largest deviation is 4.9e-17.

### 5.5 The kernel (`kernel.py`) and the final quotient (`bound.py`)

- (d) t*, the largest zero of the Legendre polynomial P_(m′+1), is enclosed by Sturm counting with exact integers:
  exactly one zero above a, none above b, b − a = 2^(−1798).
- (e) The multipliers μ_n are obtained without quadrature from two three-term recurrences derived from
  (t − t*) q = P_N, in fixed-point interval arithmetic on integers, with the built-in checks μ_0 = 1, μ_1 = t* and
  μ_n = 0 for n ≥ 2N − 1.
- (f) and the quotient (1 + Γ)/(t* c_1) are evaluated with exact fractions from the enclosures above; decimals are
  rounded upwards.

### 5.6 Result

| m′ | c_1 ≥ | t* ≥ | Γ ≤ | bound |
|---|---|---|---|---|
| 501 | 0.69198302540793 | 0.99998854845569 | 3.2885e-7 | K_G(3) ≤ 1.4451391779942581 |
| 551 | 0.69198302540793 | 0.99999052734341 | 5.5457e-7 | K_G(3) ≤ 1.4451366444018709 |
| 601 | 0.69198302540793 | 0.99999203432866 | 8.3354e-7 | **K_G(3) ≤ 1.4451348697207545** |

With |μ_n| ≤ 1 instead of the multipliers (item (e) not needed): K_G(3) ≤ 1.4451458146068430 for m′ = 601.
All rows come from one run of `smooth.py` up to degree 1201; the outputs are in `results/`.

### 5.7 A second and a third enclosure

A second program, written by a different agent who saw neither this one nor its numbers, enclosed the same 601
coefficients of the same file. It also uses the trapezoid rule in longitude; the Fourier coefficients along the
meridians come from a rotation of the pole and a fast transform, and it has its own error analysis. (`smooth.py`
was written after reading a description of that method.) Its intervals are in `results/second-enclosure.json`. All 601 pairs of
intervals intersect; ours (radius at most 1.4e-13) lie inside the others (radius at most 9.9e-12); none of our 600
intervals for n ≥ 3 contains zero. With those intervals in place of ours the bound for m′ = 601 is 1.4451348750108.
`results/cross-check.txt` is the output of `verify/cross_check.py`.

A third program, by a third agent who saw neither of the other two nor their numbers, enclosed the same 601
coefficients with exact integers for the harmonics and ball arithmetic (radius at most 2.0e-13). All 601 of its
intervals intersect ours and those of the second program; ours lie inside them, and they lie inside those of the
second program. With them the bound for m′ = 601 is 1.4451348697459. Its intervals are `checks/kg3-enclosure-3.csv`.

A fourth program, written after the first publication, recomputed the 601 coefficients with every numerical step
in ball arithmetic (128 bits, outward rounding): nothing in it uses the rounding analysis of section 5.4. It keeps
the trapezoid rule, with the bound of Lemma 4 evaluated in balls. Its intervals (width below 3.3e-33) lie inside
ours and give 1.4451348697189. A fifth computation enclosed c_1 and c_3 with a rigorous adaptive quadrature in
longitude in place of the trapezoid rule; both intervals lie inside ours. The files, the authors' descriptions and
the comparison of all of them are in `checks/`. All these programs use Lemma 3.

## 6. What is whose

- The mixture (the construction, its 31 pairs, the way it was polished), the window theorem of section 4 and the
  verifier are ours.
- The Szegő kernel and its extremal property are classical. Our own bounds of November used a different, signed
  filter; we adopted the Szegő kernel on 30 November, after meeting it in the public repository of J. Butler, where
  it is used to smooth a mixture (see `HISTORY.md`). It is simpler to certify.
- The embedding in Lemma 2 is Krivine's; the identity used there is Grothendieck's.
