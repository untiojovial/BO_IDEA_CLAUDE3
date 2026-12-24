import Mathlib

/-! # Theorem 4C-4D: total-variance law with an unknown baseline, and the price of safety -/
namespace TippingOED
open MeasureTheory ProbabilityTheory

section TotalVariance
variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ]

/-- Per-time cost of explaining a rate change `δ` by a baseline shift `c`. -/
theorem baseline_cost {X : Ω → ℝ} (hX : MemLp X 2 μ) (δ c : ℝ) :
    ∫ ω, (c - δ * X ω) ^ 2 ∂μ = δ ^ 2 * variance X μ + (c - δ * ∫ ω, X ω ∂μ) ^ 2 := by
  have i1 : Integrable X μ := hX.integrable one_le_two
  have i2 : Integrable (fun ω => X ω ^ 2) μ := hX.integrable_sq
  have hv : variance X μ = (∫ ω, X ω ^ 2 ∂μ) - (∫ ω, X ω ∂μ) ^ 2 := by
    simpa using variance_def' hX
  have e : (fun ω => (c - δ * X ω) ^ 2) = fun ω => c ^ 2 - (2 * c * δ) * X ω + δ ^ 2 * X ω ^ 2 := by ext; ring
  have j1 : Integrable (fun ω => c ^ 2 - 2 * c * δ * X ω) μ := (integrable_const _).sub (i1.const_mul _)
  rw [e, integral_add j1 (i2.const_mul _), integral_sub (integrable_const _) (i1.const_mul _),
    integral_const_mul, integral_const_mul, hv]
  simp
  ring

/-- **Total-variance law**: the best baseline leaves exactly `δ² Var X`. -/
theorem total_variance_law {X : Ω → ℝ} (hX : MemLp X 2 μ) (δ : ℝ) :
    IsLeast (Set.range fun c => ∫ ω, (c - δ * X ω) ^ 2 ∂μ) (δ ^ 2 * variance X μ) := by
  refine ⟨⟨δ * ∫ ω, X ω ∂μ, by simp [baseline_cost hX]⟩, ?_⟩
  rintro _ ⟨c, rfl⟩
  simp only [baseline_cost hX]
  linarith [sq_nonneg (c - δ * ∫ ω, X ω ∂μ)]

/-- Linear state with baseline `h` and probe `u`, both deterministic. -/
def lin (a h u : ℕ → ℝ) (x₀ : Ω → ℝ) (w : ℕ → Ω → ℝ) : ℕ → Ω → ℝ
  | 0, ω => x₀ ω
  | n + 1, ω => a n * lin a h u x₀ w n ω + h n + u n + w n ω

omit [MeasurableSpace Ω] in
lemma lin_shift (a h u h' u' : ℕ → ℝ) (x₀ : Ω → ℝ) (w : ℕ → Ω → ℝ) (n : ℕ) :
    ∃ m : ℝ, ∀ ω, lin a h u x₀ w n ω = lin a h' u' x₀ w n ω + m := by
  induction n with
  | zero => exact ⟨0, fun ω => by simp [lin]⟩
  | succ n ih =>
    obtain ⟨m, hm⟩ := ih
    exact ⟨a n * m + h n + u n - h' n - u' n, fun ω => by simp only [lin, hm ω]; ring⟩

/-- **A deterministic probe does not change the variance**, hence is absorbed by an unknown baseline. -/
theorem deterministic_probe_absorbed (a h u h' u' : ℕ → ℝ) {x₀ : Ω → ℝ} {w : ℕ → Ω → ℝ}
    (hL : ∀ n, MemLp (lin a h' u' x₀ w n) 2 μ) (n : ℕ) :
    variance (lin a h u x₀ w n) μ = variance (lin a h' u' x₀ w n) μ := by
  obtain ⟨m, hm⟩ := lin_shift a h u h' u' x₀ w n
  have e : lin a h u x₀ w n = fun ω => lin a h' u' x₀ w n ω + m := funext hm
  have i1 := (hL n).integrable one_le_two
  have hL' : MemLp (fun ω => lin a h' u' x₀ w n ω + m) 2 μ := (hL n).add (memLp_const m)
  have k1 := baseline_cost (hL n) 1 ((∫ ω, lin a h' u' x₀ w n ω ∂μ))
  have k2 := baseline_cost hL' 1 ((∫ ω, lin a h' u' x₀ w n ω ∂μ) + m)
  have im : ∫ ω, (lin a h' u' x₀ w n ω + m) ∂μ = (∫ ω, lin a h' u' x₀ w n ω ∂μ) + m := by
    rw [integral_add i1 (integrable_const _)]; simp
  rw [im] at k2
  rw [e]
  have eq : ∀ ω, ((∫ ω, lin a h' u' x₀ w n ω ∂μ) + m - 1 * (lin a h' u' x₀ w n ω + m)) ^ 2
      = ((∫ ω, lin a h' u' x₀ w n ω ∂μ) - 1 * lin a h' u' x₀ w n ω) ^ 2 := fun ω => by ring
  simp only [eq] at k2
  rw [k1] at k2
  simpa using k2.symm

/-- **A randomised probe is not absorbed**: an independent random response adds its variance. -/
theorem randomised_probe_gain {X M : Ω → ℝ} (hX : MemLp X 2 μ) (hM : MemLp M 2 μ) (h : IndepFun X M μ) :
    variance (X + M) μ = variance X μ + variance M μ := h.variance_add hX hM

/-- Twin control: two runs sharing the baseline retain half of the squared response difference. -/
theorem twin_control (δ m : ℝ) : IsLeast (Set.range fun c : ℝ => (c - δ * m) ^ 2 + c ^ 2) (δ ^ 2 * m ^ 2 / 2) := by
  refine ⟨⟨δ * m / 2, by ring⟩, ?_⟩
  rintro _ ⟨c, rfl⟩
  simp only
  nlinarith [sq_nonneg (2 * c - δ * m)]
end TotalVariance

section Price
variable {ι H : Type*} [Fintype ι] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

lemma norm_sub_sq_le (a b : H) : ‖a - b‖ ^ 2 ≤ 2 * ‖a‖ ^ 2 + 2 * ‖b‖ ^ 2 := by
  have := parallelogram_law_with_norm ℝ a b
  nlinarith [sq_nonneg ‖a + b‖]

/-- **Price of safety, energy budget: at most two.**  `B u` is the projected response, `‖B u‖²` the information. -/
theorem price_energy (B : (ι → ℝ) →ₗ[ℝ] H) {c : ℝ}
    (hsafe : ∀ w : ι → ℝ, (∀ i, 0 ≤ w i) → ‖B w‖ ^ 2 ≤ c * ∑ i, w i ^ 2) (u : ι → ℝ) :
    ‖B u‖ ^ 2 ≤ 2 * c * ∑ i, u i ^ 2 := by
  have hu : u = (fun i => max (u i) 0) - fun i => max (-u i) 0 := by
    ext i; simp only [Pi.sub_apply]
    rcases le_total (u i) 0 with h | h
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
  have hs : ∑ i, u i ^ 2 = ∑ i, max (u i) 0 ^ 2 + ∑ i, max (-u i) 0 ^ 2 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rcases le_total (u i) 0 with h | h
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
  have h1 := hsafe (fun i => max (u i) 0) fun i => le_max_right _ _
  have h2 := hsafe (fun i => max (-u i) 0) fun i => le_max_right _ _
  have h3 := norm_sub_sq_le (B fun i => max (u i) 0) (B fun i => max (-u i) 0)
  rw [← map_sub, ← hu] at h3
  rw [hs]
  linarith

omit [Fintype ι] in
/-- **Price of safety, amplitude budget: at most four.** -/
theorem price_amplitude (B : (ι → ℝ) →ₗ[ℝ] H) {c U : ℝ}
    (hsafe : ∀ w : ι → ℝ, (∀ i, 0 ≤ w i ∧ w i ≤ U) → ‖B w‖ ^ 2 ≤ c) (u : ι → ℝ) (hu : ∀ i, |u i| ≤ U) :
    ‖B u‖ ^ 2 ≤ 4 * c := by
  have e : u = (fun i => (U + u i) / 2) - fun i => (U - u i) / 2 := by ext i; simp only [Pi.sub_apply]; ring
  have b := fun i => abs_le.1 (hu i)
  have h1 := hsafe (fun i => (U + u i) / 2) fun i => ⟨by linarith [(b i).1], by linarith [(b i).2]⟩
  have h2 := hsafe (fun i => (U - u i) / 2) fun i => ⟨by linarith [(b i).2], by linarith [(b i).1]⟩
  have h3 := norm_sub_sq_le (B fun i => (U + u i) / 2) (B fun i => (U - u i) / 2)
  rw [← map_sub, ← e] at h3
  linarith

/-- Both constants are attained by the contrast `u ↦ u 0 - u 1` (a baseline that absorbs constants). -/
theorem price_sharp :
    (∀ x y : ℝ, 0 ≤ x → 0 ≤ y → (x - y) ^ 2 ≤ 1 * (x ^ 2 + y ^ 2)) ∧ ((1 : ℝ) - (-1)) ^ 2 = 2 * 1 * (1 ^ 2 + (-1) ^ 2) ∧
    (∀ x y : ℝ, 0 ≤ x → x ≤ 1 → 0 ≤ y → y ≤ 1 → (x - y) ^ 2 ≤ 1) ∧ ((1 : ℝ) - (-1)) ^ 2 = 4 * 1 := by
  refine ⟨fun x y hx hy => by nlinarith [mul_nonneg hx hy], by norm_num, fun x y a b c d => ?_, by norm_num⟩
  rw [sq_le_one_iff_abs_le_one, abs_le]; constructor <;> linarith
end Price

end TippingOED
