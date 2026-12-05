module

public import Mathlib

/-!
# Rao score and residual sum of squares (`prop:mars`)

Gaussian linear model with `W = I`. Let `K` be the column space of the current design `X` and
`P` the orthogonal projection onto `K` (the hat matrix `H`), so that `r = y - P y` is the
least-squares residual and `q = b - P b = (I - H) b`. The Rao score statistic for adding the
column `b` is
`S(b) = (bᵀ r)² / (bᵀ (I - H) b) = ⟪b, r⟫² / ⟪b, q⟫`.

We prove that `‖r‖²` is the least residual sum of squares over `K`, and that
`‖r‖² - S(b)` is the least residual sum of squares over `K + span{b}`. Hence
`S(b) = RSS(X) - RSS([X, b])`.

`P` is described only by the two properties of an orthogonal projection onto `K`:
`P w ∈ K` and `w - P w ⟂ K` for every `w`.
-/

@[expose] public section

open Real

namespace CCCD

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Pythagoras for orthogonal vectors. -/
lemma norm_add_sq_of_inner_eq_zero {a u : E} (h : inner ℝ a u = 0) :
    ‖a + u‖ ^ 2 = ‖a‖ ^ 2 + ‖u‖ ^ 2 := by
  rw [norm_add_sq_real, h]
  ring

lemma norm_sub_smul_sq (r q : E) (t : ℝ) :
    ‖r - t • q‖ ^ 2 = ‖r‖ ^ 2 - 2 * (t * inner ℝ q r) + t ^ 2 * ‖q‖ ^ 2 := by
  rw [norm_sub_sq_real, real_inner_smul_right, real_inner_comm, norm_smul, Real.norm_eq_abs,
    mul_pow, sq_abs]

/-- Completing the square: `min_t ‖r - t q‖² ≥ ‖r‖² - ⟪q, r⟫² / ‖q‖²`. -/
lemma quad_bound (r q : E) (hq : q ≠ 0) (t : ℝ) :
    ‖r‖ ^ 2 - (inner ℝ q r) ^ 2 / ‖q‖ ^ 2 ≤ ‖r - t • q‖ ^ 2 := by
  have hn : 0 < ‖q‖ ^ 2 := pow_pos (norm_pos_iff.mpr hq) 2
  have hn' : ‖q‖ ^ 2 ≠ 0 := hn.ne'
  have key : ‖r‖ ^ 2 - 2 * (t * inner ℝ q r) + t ^ 2 * ‖q‖ ^ 2
      - (‖r‖ ^ 2 - (inner ℝ q r) ^ 2 / ‖q‖ ^ 2)
      = (t * ‖q‖ ^ 2 - inner ℝ q r) ^ 2 / ‖q‖ ^ 2 := by
    field_simp
    ring
  have hnn : 0 ≤ (t * ‖q‖ ^ 2 - inner ℝ q r) ^ 2 / ‖q‖ ^ 2 := div_nonneg (sq_nonneg _) hn.le
  rw [norm_sub_smul_sq]
  linarith

/-- ... and the bound is attained at `t = ⟪q, r⟫ / ‖q‖²`. -/
lemma quad_attain (r q : E) (hq : q ≠ 0) :
    ‖r - (inner ℝ q r / ‖q‖ ^ 2) • q‖ ^ 2 = ‖r‖ ^ 2 - (inner ℝ q r) ^ 2 / ‖q‖ ^ 2 := by
  have hn' : ‖q‖ ^ 2 ≠ 0 := (pow_pos (norm_pos_iff.mpr hq) 2).ne'
  rw [norm_sub_smul_sq]
  field_simp
  ring

lemma resid_smul (P : E →ₗ[ℝ] E) (y b : E) (t : ℝ) :
    (y - t • b) - P (y - t • b) = (y - P y) - t • (b - P b) := by
  simp only [map_sub, map_smul, smul_sub]
  abel

lemma shift_eq (y Py Pb b : E) (t : ℝ) :
    y - (Py - t • Pb) - t • b = (y - Py) - t • (b - Pb) := by
  rw [smul_sub]
  abel

/-- `prop:mars`. With `P` an orthogonal projection onto `K` and `b - P b ≠ 0` (`b` not in the
column space), `‖y - P y‖²` is the least RSS over `K` and
`‖y - P y‖² - ⟪b, y - P y⟫² / ⟪b, b - P b⟫` is the least RSS over `K + span{b}`;
their difference is the Rao score statistic `S(b)`. -/
theorem rss_drop_eq_rao (K : Submodule ℝ E) (P : E →ₗ[ℝ] E) (hmem : ∀ w, P w ∈ K)
    (horth : ∀ w, ∀ v ∈ K, inner ℝ (w - P w) v = 0) (y b : E) (hq : b - P b ≠ 0) :
    IsLeast {s | ∃ v ∈ K, s = ‖y - v‖ ^ 2} (‖y - P y‖ ^ 2) ∧
    IsLeast {s | ∃ v ∈ K, ∃ t : ℝ, s = ‖y - v - t • b‖ ^ 2}
      (‖y - P y‖ ^ 2 - (inner ℝ b (y - P y)) ^ 2 / inner ℝ b (b - P b)) := by
  -- the Rao numerator: ⟪q, r⟫ = ⟪b, r⟫ because P b ∈ K and r ⟂ K
  have hcross : inner ℝ (b - P b) (y - P y) = inner ℝ b (y - P y) := by
    rw [inner_sub_left, real_inner_comm (y - P y) (P b), horth y (P b) (hmem b), sub_zero]
  -- the Rao denominator: bᵀ(I - H)b = ‖(I - H) b‖²
  have hden : inner ℝ b (b - P b) = ‖b - P b‖ ^ 2 := by
    have h0 : inner ℝ (P b) (b - P b) = 0 := by
      rw [real_inner_comm]
      exact horth b (P b) (hmem b)
    calc inner ℝ b (b - P b) = inner ℝ ((b - P b) + P b) (b - P b) := by rw [sub_add_cancel]
      _ = ‖b - P b‖ ^ 2 := by
        rw [inner_add_left, h0, add_zero, real_inner_self_eq_norm_sq]
  rw [hden, ← hcross]
  refine ⟨⟨⟨P y, hmem y, rfl⟩, ?_⟩, ⟨?_, ?_⟩⟩
  · -- RSS over K
    rintro s ⟨v, hv, rfl⟩
    have hu : P y - v ∈ K := K.sub_mem (hmem y) hv
    have hsplit : y - v = (y - P y) + (P y - v) := by abel
    rw [hsplit, norm_add_sq_of_inner_eq_zero (horth y _ hu)]
    have := sq_nonneg ‖P y - v‖
    linarith
  · -- attained over K + span{b}
    refine ⟨P y - (inner ℝ (b - P b) (y - P y) / ‖b - P b‖ ^ 2) • P b,
      K.sub_mem (hmem y) (K.smul_mem _ (hmem b)),
      inner ℝ (b - P b) (y - P y) / ‖b - P b‖ ^ 2, ?_⟩
    rw [shift_eq, quad_attain _ _ hq]
  · -- lower bound over K + span{b}
    rintro s ⟨v, hv, t, rfl⟩
    have hu : P (y - t • b) - v ∈ K := K.sub_mem (hmem _) hv
    have hsplit : y - v - t • b = ((y - t • b) - P (y - t • b)) + (P (y - t • b) - v) := by
      abel
    have hstep : ‖(y - t • b) - P (y - t • b)‖ ^ 2 ≤ ‖y - v - t • b‖ ^ 2 := by
      rw [hsplit, norm_add_sq_of_inner_eq_zero (horth _ _ hu)]
      have := sq_nonneg ‖P (y - t • b) - v‖
      linarith
    rw [resid_smul] at hstep
    exact (quad_bound _ _ hq t).trans hstep

end CCCD

#print axioms CCCD.rss_drop_eq_rao
