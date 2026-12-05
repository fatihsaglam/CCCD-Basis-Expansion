module

public import Mathlib
public import LeanProofs.Properties

/-!
# Radius of pure balls: the probabilistic step (`prop:radius`, part 1)

`n ≥ 1` independent non-target points `X i` with common law `ν.withDensity g` (in the paper `ν`
is Lebesgue measure and `g` the non-target density). The P-CCCD radius at a target point `x` is
the distance to the nearest non-target point, `r(x) = min_i ‖X i - x‖`.

If `g ≥ c` on the closed ball `B(x, t)`, then
`P(r(x) > t) ≤ exp(-c ν(B(x, t)) n)`;
with `ν` Lebesgue measure, `ν(B(x, t)) = V_p t^p`, which is the bound in the paper.
This closes the gap left in `Properties.lean`, where `P(r(x) > t) = (1 - q)^n` was assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory

namespace CCCD

variable {Ω E : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
  [NormedAddCommGroup E] [MeasurableSpace E] [OpensMeasurableSpace E]

/-- Distance from `x` to the nearest of the points `X 0, …, X (n-1)` (`n ≥ 1`). -/
noncomputable def nnDist {n : ℕ} (hn : 0 < n) (X : Fin n → Ω → E) (x : E) (ω : Ω) : ℝ :=
  Finset.univ.inf' ⟨⟨0, hn⟩, Finset.mem_univ _⟩ (fun i => ‖X i ω - x‖)

omit [MeasurableSpace Ω] [MeasurableSpace E] [OpensMeasurableSpace E] in
/-- `r(x) > t` exactly when no point falls in the closed ball `B(x, t)`. -/
lemma nnDist_event {n : ℕ} (hn : 0 < n) (X : Fin n → Ω → E) (x : E) (t : ℝ) :
    {ω | t < nnDist hn X x ω} = ⋂ i, X i ⁻¹' (Metric.closedBall x t)ᶜ := by
  ext ω
  simp only [nnDist, Set.mem_ofPred_eq, Set.mem_iInter, Set.mem_preimage, Set.mem_compl_iff,
    Metric.mem_closedBall, dist_eq_norm, not_le]
  constructor
  · intro h i
    exact lt_of_lt_of_le h (Finset.inf'_le _ (Finset.mem_univ i))
  · intro h
    obtain ⟨i, _, hi⟩ := Finset.exists_mem_eq_inf'
      (⟨⟨0, hn⟩, Finset.mem_univ _⟩ : (Finset.univ : Finset (Fin n)).Nonempty)
      (fun i => ‖X i ω - x‖)
    rw [hi]
    exact h i

omit [NormedAddCommGroup E] [OpensMeasurableSpace E] in
/-- Product formula for independent points with a common ball probability `q`. -/
lemma prob_no_point [IsProbabilityMeasure μ] {n : ℕ} (X : Fin n → Ω → E)
    (hX : ∀ i, Measurable (X i)) (hind : iIndepFun X μ) (B : Set E) (hB : MeasurableSet B)
    (q : ENNReal) (hq : ∀ i, μ (X i ⁻¹' B) = q) :
    μ (⋂ i, X i ⁻¹' Bᶜ) = (1 - q) ^ n := by
  have h := ProbabilityTheory.iIndepFun.measure_inter_preimage_eq_mul hind Finset.univ
    (sets := fun _ => Bᶜ) (fun _ _ => hB.compl)
  simp only [Finset.mem_univ, Set.iInter_true] at h
  rw [h]
  have hc : ∀ i, μ (X i ⁻¹' Bᶜ) = 1 - q := by
    intro i
    rw [Set.preimage_compl, prob_compl_eq_one_sub (hX i hB), hq i]
  rw [Finset.prod_congr rfl (fun i _ => hc i), Finset.prod_const, Finset.card_univ,
    Fintype.card_fin]

/-- `prop:radius`, part 1, with the probabilistic step included. -/
theorem radius_tail_prob [IsProbabilityMeasure μ] {n : ℕ} (hn : 0 < n) (X : Fin n → Ω → E)
    (hX : ∀ i, Measurable (X i)) (hind : iIndepFun X μ) (ν : Measure E) (g : E → ENNReal)
    (hlaw : ∀ i, μ.map (X i) = ν.withDensity g) (x : E) (t c : ℝ) (hc : 0 ≤ c)
    (hg : ∀ u ∈ Metric.closedBall x t, ENNReal.ofReal c ≤ g u) :
    (μ {ω | t < nnDist hn X x ω}).toReal
      ≤ Real.exp (-(c * (ν (Metric.closedBall x t)).toReal * n)) := by
  have hB : MeasurableSet (Metric.closedBall x t) := measurableSet_closedBall
  obtain ⟨q, hqdef⟩ : ∃ q, q = μ (X ⟨0, hn⟩ ⁻¹' Metric.closedBall x t) := ⟨_, rfl⟩
  -- every point has the same ball probability q
  have hqi : ∀ i, μ (X i ⁻¹' Metric.closedBall x t) = q := by
    intro i
    rw [hqdef, ← Measure.map_apply (hX i) hB, ← Measure.map_apply (hX ⟨0, hn⟩) hB, hlaw, hlaw]
  have hq1 : q ≤ 1 := by
    rw [hqdef]
    exact prob_le_one
  have hqtop : q ≠ ⊤ := ne_top_of_le_ne_top ENNReal.one_ne_top hq1
  -- q ≥ c ν(B): the density is at least c on the ball
  have hlow : ENNReal.ofReal c * ν (Metric.closedBall x t) ≤ q := by
    rw [hqdef, ← Measure.map_apply (hX ⟨0, hn⟩) hB, hlaw, withDensity_apply _ hB]
    calc ENNReal.ofReal c * ν (Metric.closedBall x t)
        = ∫⁻ _ in Metric.closedBall x t, ENNReal.ofReal c ∂ν := (setLIntegral_const _ _).symm
      _ ≤ ∫⁻ u in Metric.closedBall x t, g u ∂ν := setLIntegral_mono' hB hg
  have hlowR : c * (ν (Metric.closedBall x t)).toReal ≤ q.toReal := by
    have := ENNReal.toReal_mono hqtop hlow
    rwa [ENNReal.toReal_mul, ENNReal.toReal_ofReal hc] at this
  have hq1R : q.toReal ≤ 1 := by
    have := ENNReal.toReal_mono ENNReal.one_ne_top hq1
    simpa using this
  rw [nnDist_event, prob_no_point X hX hind _ hB q hqi, ENNReal.toReal_pow,
    ENNReal.toReal_sub_of_le hq1 ENNReal.one_ne_top, ENNReal.toReal_one]
  exact radius_tail n hq1R hlowR

end CCCD

#print axioms CCCD.radius_tail_prob
