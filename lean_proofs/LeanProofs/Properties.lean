module

public import Mathlib
public import LeanProofs.Separation

/-!
# Properties of the CCCD basis model (Section 4)

Formal checks of:
* `prop:locality`      — odds factors of RBF and inner-hinge terms;
* `prop:extrapolation` — bound on `η - β₀` and the limit `p̂(x) → σ(β₀)` as `‖x‖ → ∞`;
  exact equality outside the union of balls for an inner-hinge model;
* `lem:pure` + `prop:separation` — a P-CCCD minority ball gives an inner-hinge column
  for which the unpenalised MLE does not exist;
* `prop:radius` (analytic core) — `(1 - q)^n ≤ exp(-a n)` and the quantile inversion;
* `prop:invariance` (geometric core) — standardised distances are unchanged by
  coordinate-wise affine maps `x_j ↦ a_j x_j + b_j`, `a_j ≠ 0`.

Distances `ρ = ‖x - c‖ / r` are taken in an arbitrary normed space; in the paper this is the
standardised Euclidean space.
-/

@[expose] public section

open Real Finset Filter Topology

namespace CCCD

/-! ## Basis functions -/

/-- CCCD-RBF basis as a function of the scaled distance `ρ`. -/
noncomputable def rbf (ρ : ℝ) : ℝ := Real.exp (-(ρ ^ 2 / 2))

/-- Inner ball-hinge basis as a function of the scaled distance `ρ`. -/
noncomputable def hinIn (ρ : ℝ) : ℝ := max 0 (1 - ρ)

/-- Logistic function. -/
noncomputable def sigmoid (u : ℝ) : ℝ := 1 / (1 + Real.exp (-u))

lemma rbf_pos (ρ : ℝ) : 0 < rbf ρ := Real.exp_pos _

lemma hinIn_nonneg (ρ : ℝ) : 0 ≤ hinIn ρ := le_max_left _ _

lemma hinIn_eq_zero {ρ : ℝ} (hρ : 1 ≤ ρ) : hinIn ρ = 0 := by
  unfold hinIn
  exact max_eq_left (by linarith)

/-! ## Locality (`prop:locality`) -/

lemma rbf_centre : rbf 0 = 1 := by simp [rbf]

lemma rbf_boundary : rbf 1 = Real.exp (-(1 / 2)) := by norm_num [rbf]

lemma hinIn_centre : hinIn 0 = 1 := by norm_num [hinIn]

/-- Odds factor of an RBF term at the centre is `e^β`, on the boundary `e^{β e^{-1/2}}`. -/
lemma odds_factor_rbf_centre (β : ℝ) : Real.exp (β * rbf 0) = Real.exp β := by
  rw [rbf_centre, mul_one]

lemma odds_factor_rbf_boundary (β : ℝ) :
    Real.exp (β * rbf 1) = Real.exp (β * Real.exp (-(1 / 2))) := by
  rw [rbf_boundary]

lemma tendsto_rbf_atTop : Tendsto rbf atTop (𝓝 0) := by
  have h1 : Tendsto (fun ρ : ℝ => ρ ^ 2 / 2) atTop atTop :=
    (tendsto_pow_atTop two_ne_zero).atTop_div_const (by norm_num)
  exact Real.tendsto_exp_atBot.comp (tendsto_neg_atTop_atBot.comp h1)

/-- The odds factor of an RBF term tends to 1 far from the ball. -/
lemma odds_factor_rbf_tendsto (β : ℝ) :
    Tendsto (fun ρ => Real.exp (β * rbf ρ)) atTop (𝓝 1) := by
  have h := tendsto_rbf_atTop.const_mul β
  rw [mul_zero] at h
  have h2 := (Real.continuous_exp.tendsto 0).comp h
  rw [Real.exp_zero] at h2
  exact h2

/-- The odds factor of an inner hinge is exactly 1 on and outside the boundary. -/
lemma odds_factor_hinIn_outside (β : ℝ) {ρ : ℝ} (hρ : 1 ≤ ρ) :
    Real.exp (β * hinIn ρ) = 1 := by
  rw [hinIn_eq_zero hρ, mul_zero, Real.exp_zero]

/-! ## Conservative extrapolation (`prop:extrapolation`) -/

/-- `|η - β₀| ≤ Σ |β_k| G_k` whenever every basis value satisfies `|ψ_k| ≤ G_k`. -/
lemma extrap_bound {m : ℕ} (β0 : ℝ) (β ψ G : Fin m → ℝ) (hψ : ∀ k, |ψ k| ≤ G k) :
    |(β0 + ∑ k, β k * ψ k) - β0| ≤ ∑ k, |β k| * G k := by
  rw [add_sub_cancel_left]
  calc |∑ k, β k * ψ k| ≤ ∑ k, |β k * ψ k| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ k, |β k| * G k := by
      apply Finset.sum_le_sum
      intro k _
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (hψ k) (abs_nonneg _)

lemma abs_rbf (ρ : ℝ) : |rbf ρ| = rbf ρ := abs_of_pos (rbf_pos ρ)

lemma abs_hinIn (ρ : ℝ) : |hinIn ρ| = hinIn ρ := abs_of_nonneg (hinIn_nonneg ρ)

lemma continuous_sigmoid : Continuous sigmoid := by
  have hne : ∀ u : ℝ, 1 + Real.exp (-u) ≠ 0 := fun u => by positivity
  unfold sigmoid
  have hden : Continuous (fun u : ℝ => 1 + Real.exp (-u)) :=
    continuous_const.add (Real.continuous_exp.comp continuous_neg)
  exact Continuous.div continuous_const hden hne

section Space

variable {E : Type*} [NormedAddCommGroup E]

/-- Scaled distance to a fixed centre tends to infinity as `‖x‖ → ∞`. -/
lemma tendsto_scaled_dist [ProperSpace E] (c : E) {r : ℝ} (hr : 0 < r) :
    Tendsto (fun x : E => ‖x - c‖ / r) (cocompact E) atTop := by
  have h1 : Tendsto (fun x : E => ‖x‖ + -‖c‖) (cocompact E) atTop :=
    tendsto_atTop_add_const_right _ _ tendsto_norm_cocompact_atTop
  have h2 : Tendsto (fun x : E => ‖x - c‖) (cocompact E) atTop :=
    tendsto_atTop_mono (fun x => by have := norm_sub_norm_le x c; linarith) h1
  exact h2.atTop_div_const hr

/-- An RBF model tends to its intercept as `‖x‖ → ∞`. -/
theorem rbf_model_tendsto [ProperSpace E] {m : ℕ} (β0 : ℝ) (β : Fin m → ℝ) (c : Fin m → E)
    (r : Fin m → ℝ) (hr : ∀ k, 0 < r k) :
    Tendsto (fun x : E => β0 + ∑ k, β k * rbf (‖x - c k‖ / r k)) (cocompact E) (𝓝 β0) := by
  -- the vector of term values tends to 0 coordinatewise ...
  have hF : Tendsto (fun x : E => fun k : Fin m => β k * rbf (‖x - c k‖ / r k)) (cocompact E)
      (𝓝 (fun _ : Fin m => (0 : ℝ))) := by
    rw [tendsto_pi_nhds]
    intro k
    have hk := (tendsto_rbf_atTop.comp (tendsto_scaled_dist (c k) (hr k))).const_mul (β k)
    rw [mul_zero] at hk
    exact hk
  -- ... and a finite sum is a continuous function of that vector
  have hS : Continuous (fun v : Fin m → ℝ => ∑ k, v k) := by fun_prop
  have h : Tendsto (fun x : E => ∑ k, β k * rbf (‖x - c k‖ / r k)) (cocompact E) (𝓝 0) := by
    simpa [Function.comp_def] using (hS.tendsto _).comp hF
  simpa using h.const_add β0

/-- Consequently the fitted probability tends to `σ(β₀)` as `‖x‖ → ∞`. -/
theorem rbf_prob_tendsto [ProperSpace E] {m : ℕ} (β0 : ℝ) (β : Fin m → ℝ) (c : Fin m → E)
    (r : Fin m → ℝ) (hr : ∀ k, 0 < r k) :
    Tendsto (fun x : E => sigmoid (β0 + ∑ k, β k * rbf (‖x - c k‖ / r k)))
      (cocompact E) (𝓝 (sigmoid β0)) :=
  (continuous_sigmoid.tendsto β0).comp (rbf_model_tendsto β0 β c r hr)

/-- An inner-hinge model equals its intercept exactly outside the union of the balls. -/
theorem hinge_model_outside {m : ℕ} (β0 : ℝ) (β : Fin m → ℝ) (c : Fin m → E)
    (r : Fin m → ℝ) (hr : ∀ k, 0 < r k) (x : E) (hx : ∀ k, r k ≤ ‖x - c k‖) :
    β0 + ∑ k, β k * hinIn (‖x - c k‖ / r k) = β0 := by
  have h0 : ∀ k, hinIn (‖x - c k‖ / r k) = 0 :=
    fun k => hinIn_eq_zero ((one_le_div (hr k)).mpr (hx k))
  simp [h0]

/-! ## Pure P-CCCD balls and separation (`lem:pure`, `prop:separation`) -/

/-- `lem:pure`: if the radius is at most the distance from the centre to every point of
the other class, then every such point has scaled distance at least 1. -/
lemma pure_ball {n : ℕ} (x : Fin n → E) (y : Fin n → ℝ) (j : Fin n) {r : ℝ} (hr : 0 < r)
    (ℓ : ℝ) (hrad : ∀ i, y i ≠ ℓ → r ≤ ‖x i - x j‖) (i : Fin n) (hi : y i ≠ ℓ) :
    1 ≤ ‖x i - x j‖ / r :=
  (one_le_div hr).mpr (hrad i hi)

/-- `prop:separation` for a P-CCCD minority ball: with the inner hinge of a ball centred at a
minority point whose radius does not exceed the distance to any majority point, the
log-likelihood along the hinge coefficient has no maximiser. -/
theorem pcccd_hinge_no_mle {n : ℕ} (x : Fin n → E) (y η : Fin n → ℝ)
    (hy : ∀ i, y i = 0 ∨ y i = 1) (j : Fin n) (hj : y j = 1) {r : ℝ} (hr : 0 < r)
    (hrad : ∀ i, y i = 0 → r ≤ ‖x i - x j‖) :
    ¬ ∃ t : ℝ, ∀ s : ℝ,
      ∑ i, llTerm (y i) (η i + s * hinIn (‖x i - x j‖ / r)) ≤
      ∑ i, llTerm (y i) (η i + t * hinIn (‖x i - x j‖ / r)) := by
  apply separation_no_maximiser y η (fun i => hinIn (‖x i - x j‖ / r)) hy
  · intro i
    exact hinIn_nonneg _
  · intro i hi0
    exact hinIn_eq_zero ((one_le_div hr).mpr (hrad i hi0))
  · refine ⟨j, hj, ?_⟩
    norm_num [hinIn]

end Space

/-! ## Radius of pure balls (`prop:radius`, analytic core)

With `n₀` independent non-target points and `q = P(one point falls in the ball of radius t)`,
`P(r(x) > t) = (1 - q)^{n₀}`. The probabilistic step is the product formula for independent
events; the inequalities below are the remaining steps of the proof. -/

lemma one_sub_pow_le_exp {q : ℝ} (h1 : q ≤ 1) (n : ℕ) :
    (1 - q) ^ n ≤ Real.exp (-(q * n)) := by
  have hb : 1 - q ≤ Real.exp (-q) := by
    have := Real.add_one_le_exp (-q)
    linarith
  calc (1 - q) ^ n ≤ Real.exp (-q) ^ n := pow_le_pow_left₀ (by linarith) hb n
    _ = Real.exp (-(q * n)) := by
      rw [← Real.exp_natCast_mul]
      congr 1
      ring

/-- Part 1: if `q ≥ a` (with `a = c V_p t^p`), then `P(r(x) > t) ≤ exp(-a n₀)`. -/
theorem radius_tail {q a : ℝ} (n : ℕ) (hq1 : q ≤ 1) (ha : a ≤ q) :
    (1 - q) ^ n ≤ Real.exp (-(a * n)) := by
  refine (one_sub_pow_le_exp hq1 n).trans ?_
  apply Real.exp_le_exp.mpr
  have : a * n ≤ q * n := mul_le_mul_of_nonneg_right ha (Nat.cast_nonneg n)
  linarith

/-- Quantile inversion: with `K = c V_p n₀` and `t = (log(1/δ)/K)^{1/p}`, the tail bound
`exp(-K t^p)` equals `δ`. -/
theorem radius_quantile {K δ : ℝ} {p : ℕ} (hK : 0 < K) (hp : p ≠ 0) (hδ0 : 0 < δ)
    (hδ1 : δ < 1) :
    Real.exp (-(K * ((Real.log δ⁻¹ / K) ^ ((p : ℝ)⁻¹)) ^ p)) = δ := by
  have hlog : 0 ≤ Real.log δ⁻¹ := by
    rw [Real.log_inv]
    linarith [Real.log_neg hδ0 hδ1]
  have ht : ((Real.log δ⁻¹ / K) ^ ((p : ℝ)⁻¹)) ^ p = Real.log δ⁻¹ / K :=
    Real.rpow_inv_natCast_pow (div_nonneg hlog hK.le) hp
  have hK' : K ≠ 0 := hK.ne'
  rw [ht, show K * (Real.log δ⁻¹ / K) = Real.log δ⁻¹ by field_simp, Real.log_inv, neg_neg,
    Real.exp_log hδ0]

/-! ## Invariance (`prop:invariance`, geometric core) -/

/-- Sample mean of a column. -/
noncomputable def mean {n : ℕ} (v : Fin n → ℝ) : ℝ := (∑ i, v i) / n

/-- Sample standard deviation of a column. -/
noncomputable def sd {n : ℕ} (v : Fin n → ℝ) : ℝ :=
  Real.sqrt ((∑ i, (v i - mean v) ^ 2) / (n - 1))

lemma mean_affine {n : ℕ} (hn : n ≠ 0) (v : Fin n → ℝ) (a b : ℝ) :
    mean (fun i => a * v i + b) = a * mean v + b := by
  have hn' : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hn
  unfold mean
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  field_simp

lemma sd_affine {n : ℕ} (hn : n ≠ 0) (v : Fin n → ℝ) (a b : ℝ) :
    sd (fun i => a * v i + b) = |a| * sd v := by
  unfold sd
  rw [mean_affine hn]
  have hsum : (∑ i, (a * v i + b - (a * mean v + b)) ^ 2) = a ^ 2 * ∑ i, (v i - mean v) ^ 2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hsum, mul_div_assoc, Real.sqrt_mul (sq_nonneg a), Real.sqrt_sq_eq_abs]

/-- One coordinate of the standardised difference is unchanged up to sign, so its square is
unchanged. -/
lemma std_coord_sq (a s u w b : ℝ) (ha : a ≠ 0) (hs : s ≠ 0) :
    (((a * u + b) - (a * w + b)) / (|a| * s)) ^ 2 = ((u - w) / s) ^ 2 := by
  have h1 : (a * u + b) - (a * w + b) = a * (u - w) := by ring
  have habs : |a| ≠ 0 := abs_ne_zero.mpr ha
  rw [h1, div_pow, div_pow, mul_pow, mul_pow, sq_abs]
  field_simp

/-- Standardised squared distance between two points, with column scales `s`. -/
noncomputable def stdDist2 {p : ℕ} (s u w : Fin p → ℝ) : ℝ := ∑ j, ((u j - w j) / s j) ^ 2

/-- `prop:invariance` (core): after `x_j ↦ a_j x_j + b_j` with `a_j ≠ 0`, standardising with the
transformed sample scales `|a_j| s_j` gives the same squared distance between any two points.
Since the ball radii, the cover, the basis values and hence the fitted model depend on the data
only through such distances and the labels, the predictions are unchanged. -/
theorem stdDist2_invariant {p : ℕ} (s a b u w : Fin p → ℝ) (ha : ∀ j, a j ≠ 0)
    (hs : ∀ j, s j ≠ 0) :
    stdDist2 (fun j => |a j| * s j) (fun j => a j * u j + b j) (fun j => a j * w j + b j) =
      stdDist2 s u w := by
  unfold stdDist2
  apply Finset.sum_congr rfl
  intro j _
  exact std_coord_sq (a j) (s j) (u j) (w j) (b j) (ha j) (hs j)

/-- The transformed sample scales are indeed `|a_j| s_j` (combine with `stdDist2_invariant`). -/
theorem sample_scales_affine {n p : ℕ} (hn : n ≠ 0) (X : Fin n → Fin p → ℝ)
    (a b : Fin p → ℝ) (j : Fin p) :
    sd (fun i => a j * X i j + b j) = |a j| * sd (fun i => X i j) :=
  sd_affine hn (fun i => X i j) (a j) (b j)

end CCCD

#print axioms CCCD.rbf_prob_tendsto
#print axioms CCCD.hinge_model_outside
#print axioms CCCD.pcccd_hinge_no_mle
#print axioms CCCD.radius_tail
#print axioms CCCD.radius_quantile
#print axioms CCCD.stdDist2_invariant
#print axioms CCCD.sample_scales_affine
