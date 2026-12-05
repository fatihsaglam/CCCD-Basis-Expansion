module

public import Mathlib

/-!
# Separation proposition

Formal check of the separation proposition (Section 4, prop:separation).

Setting: binary logistic regression with responses `y i ∈ {0,1}`, an arbitrary
current linear predictor `η i`, and one extra basis column `h i ≥ 0` (a CCCD
ball basis). The ball is *pure*: it is zero on every majority (y = 0) point and
strictly positive on at least one minority (y = 1) point (its centre).

Claim: the log-likelihood along the coefficient `t` of that basis is strictly
increasing in `t`, hence it has no maximiser (the unpenalised MLE does not exist).
-/

@[expose] public section


open Real Finset

namespace CCCD

/-- Log-likelihood contribution of one observation with response `y`
and linear predictor `u`. -/
noncomputable def llTerm (y u : ℝ) : ℝ := y * u - Real.log (1 + Real.exp u)

/-- Contribution of a minority (`y = 1`) observation. -/
noncomputable def g (u : ℝ) : ℝ := u - Real.log (1 + Real.exp u)

lemma llTerm_one (u : ℝ) : llTerm 1 u = g u := by
  unfold llTerm g
  ring

/-- `u - log(1 + e^u) = -log(1 + e^{-u})`. -/
lemma g_eq (w : ℝ) : g w = - Real.log (1 + Real.exp (-w)) := by
  have e : Real.exp w * Real.exp (-w) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have h1 : 1 + Real.exp w = Real.exp w * (1 + Real.exp (-w)) := by
    calc 1 + Real.exp w = Real.exp w * Real.exp (-w) + Real.exp w := by rw [e]
      _ = Real.exp w * (1 + Real.exp (-w)) := by ring
  unfold g
  rw [h1, Real.log_mul (Real.exp_pos w).ne' (by positivity), Real.log_exp]
  ring

/-- The minority contribution is strictly increasing in the linear predictor. -/
lemma g_strictMono : StrictMono g := by
  intro u v huv
  rw [g_eq u, g_eq v]
  have hexp : Real.exp (-v) < Real.exp (-u) := Real.exp_lt_exp.mpr (by linarith)
  have hpos : 0 < 1 + Real.exp (-v) := by positivity
  have hlog : Real.log (1 + Real.exp (-v)) < Real.log (1 + Real.exp (-u)) :=
    Real.log_lt_log hpos (by linarith)
  linarith

/-- Separation proposition: along the coefficient of a pure minority ball basis,
the logistic log-likelihood is strictly increasing. -/
theorem separation_strictMono {n : ℕ} (y η h : Fin n → ℝ)
    (hy : ∀ i, y i = 0 ∨ y i = 1)
    (hh_nonneg : ∀ i, 0 ≤ h i)
    (hpure : ∀ i, y i = 0 → h i = 0)
    (hcentre : ∃ i, y i = 1 ∧ 0 < h i) :
    StrictMono (fun t : ℝ => ∑ i, llTerm (y i) (η i + t * h i)) := by
  intro s t hst
  change ∑ i, llTerm (y i) (η i + s * h i) < ∑ i, llTerm (y i) (η i + t * h i)
  apply Finset.sum_lt_sum
  · intro i _
    rcases hy i with hy0 | hy1
    · have hz : h i = 0 := hpure i hy0
      rw [hy0, hz]
      simp
    · rw [hy1, llTerm_one, llTerm_one]
      apply g_strictMono.monotone
      have := mul_le_mul_of_nonneg_right hst.le (hh_nonneg i)
      linarith
  · obtain ⟨i, hi1, hipos⟩ := hcentre
    refine ⟨i, Finset.mem_univ i, ?_⟩
    rw [hi1, llTerm_one, llTerm_one]
    apply g_strictMono
    have := mul_lt_mul_of_pos_right hst hipos
    linarith

/-- Corollary: the log-likelihood along that coefficient has no maximiser,
so the unpenalised maximum-likelihood estimate does not exist. -/
theorem separation_no_maximiser {n : ℕ} (y η h : Fin n → ℝ)
    (hy : ∀ i, y i = 0 ∨ y i = 1)
    (hh_nonneg : ∀ i, 0 ≤ h i)
    (hpure : ∀ i, y i = 0 → h i = 0)
    (hcentre : ∃ i, y i = 1 ∧ 0 < h i) :
    ¬ ∃ t : ℝ, ∀ s : ℝ,
      ∑ i, llTerm (y i) (η i + s * h i) ≤ ∑ i, llTerm (y i) (η i + t * h i) := by
  rintro ⟨t, ht⟩
  have hmono := separation_strictMono y η h hy hh_nonneg hpure hcentre
  exact absurd (ht (t + 1)) (not_le.mpr (hmono (lt_add_one t)))

end CCCD

-- Must list only standard axioms (propext, Classical.choice, Quot.sound), no `sorryAx`.
#print axioms CCCD.separation_no_maximiser
