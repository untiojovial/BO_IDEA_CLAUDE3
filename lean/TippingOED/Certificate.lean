import Mathlib

/-! # Theorem 5 (discrete time, finite mixtures): anytime-valid likelihood-ratio certificate for adaptive probing -/
namespace TippingOED
open MeasureTheory ProbabilityTheory Set
open scoped ENNReal NNReal

variable {Ω : Type*} [m0 : MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {𝒢 : Filtration ℕ m0}

/-- **Ville's inequality** for nonnegative martingales. -/
theorem ville {f : ℕ → Ω → ℝ} (hf : Martingale f 𝒢 μ) (h0 : 0 ≤ f) (h1 : ∫ ω, f 0 ω ∂μ = 1) {c : ℝ} (hc : 0 < c) :
    μ {ω | ∃ n, c ≤ f n ω} ≤ ENNReal.ofReal (1 / c) := by
  let ε : ℝ≥0 := ⟨c, hc.le⟩
  let S : ℕ → Set Ω := fun n => {ω | (ε : ℝ) ≤ (Finset.range (n + 1)).sup' Finset.nonempty_range_succ fun k => f k ω}
  have hS : {ω | ∃ n, c ≤ f n ω} = ⋃ n, S n := by
    ext ω
    simp only [S, mem_setOf_eq, mem_iUnion, Finset.le_sup'_iff, Finset.mem_range]
    exact ⟨fun ⟨n, h⟩ => ⟨n, n, Nat.lt_succ_self n, h⟩, fun ⟨_, k, _, h⟩ => ⟨k, h⟩⟩
  have mono : Monotone S := by
    intro a b hab ω h
    simp only [S, mem_setOf_eq, Finset.le_sup'_iff, Finset.mem_range] at h ⊢
    obtain ⟨k, hk, h⟩ := h
    exact ⟨k, by omega, h⟩
  have bound : ∀ n, μ (S n) ≤ ENNReal.ofReal (1 / c) := by
    intro n
    have key := maximal_ineq hf.submartingale h0 (ε := ε) n
    have int : ∫ ω, f n ω ∂μ = 1 := by
      have := hf.setIntegral_eq (Nat.zero_le n) (MeasurableSet.univ)
      simpa [h1] using this.symm
    have le1 : ENNReal.ofReal (∫ ω in S n, f n ω ∂μ) ≤ 1 := by
      rw [← ENNReal.ofReal_one, ← int]
      exact ENNReal.ofReal_le_ofReal (setIntegral_le_integral (hf.integrable n) (Filter.Eventually.of_forall (h0 n)))
    have k2 : (ε : ℝ≥0∞) * μ (S n) ≤ 1 := key.trans le1
    have hε : (ε : ℝ≥0∞) = ENNReal.ofReal c := by rw [ENNReal.ofReal, Real.toNNReal_of_nonneg hc.le]
    rw [one_div, ENNReal.ofReal_inv_of_pos hc, ← hε, ENNReal.le_inv_iff_mul_le, mul_comm]
    exact k2
  rw [hS, mono.measure_iUnion]
  exact iSup_le bound

/-- The Gaussian exponential tilt integrates to one. -/
lemma lintegral_tilt (c : ℝ) : ∫⁻ x, ENNReal.ofReal (Real.exp (c * x - c ^ 2 / 2)) ∂(gaussianReal 0 1) = 1 := by
  rw [gaussianReal_of_var_ne_zero 0 one_ne_zero,
    lintegral_withDensity_eq_lintegral_mul _ (measurable_gaussianPDF 0 1) (by fun_prop)]
  rw [← lintegral_gaussianPDF_eq_one c (v := 1) one_ne_zero]
  refine lintegral_congr fun x => ?_
  simp only [Pi.mul_apply, gaussianPDF, gaussianPDFReal]
  rw [← ENNReal.ofReal_mul (by positivity), mul_assoc, ← Real.exp_add]
  congr 3
  simp only [NNReal.coe_one, mul_one, sub_zero]
  ring

/-- Likelihood ratio driven by an adapted tilt `c` (for the fold, `c = (θ-θ*)·f √Δ / σ`, probe included in the past). -/
noncomputable def lr (c ξ : ℕ → Ω → ℝ) (n : ℕ) (ω : Ω) : ℝ :=
  ∏ k ∈ Finset.range n, Real.exp (c k ω * ξ k ω - c k ω ^ 2 / 2)

omit m0 in
lemma lr_nonneg (c ξ : ℕ → Ω → ℝ) : 0 ≤ lr c ξ := fun _ _ => Finset.prod_nonneg fun _ _ => (Real.exp_pos _).le

/-- Gaussian innovations relative to the filtration of the observer. -/
structure Innovations (ξ : ℕ → Ω → ℝ) (𝒢 : Filtration ℕ m0) (μ : Measure Ω) : Prop where
  adapted : ∀ n, Measurable[𝒢 (n + 1)] (ξ n)
  gaussian : ∀ n, μ.map (ξ n) = gaussianReal 0 1
  indep : ∀ n, Indep (𝒢 n) (MeasurableSpace.comap (ξ n) inferInstance) μ

lemma step_lintegral {ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) {n : ℕ} {g : Ω → ℝ≥0∞} {c : Ω → ℝ}
    (hg : Measurable[𝒢 n] g) (hc : Measurable[𝒢 n] c) :
    ∫⁻ ω, g ω * ENNReal.ofReal (Real.exp (c ω * ξ n ω - c ω ^ 2 / 2)) ∂μ = ∫⁻ ω, g ω ∂μ := by
  have mξ : Measurable (ξ n) := (hξ.adapted n).mono (𝒢.le _) le_rfl
  have mY' : Measurable[𝒢 n] fun ω => (g ω, c ω) := hg.prodMk hc
  have mY : Measurable fun ω => (g ω, c ω) := mY'.mono (𝒢.le _) le_rfl
  have ind : IndepFun (fun ω => (g ω, c ω)) (ξ n) μ := by
    rw [IndepFun_iff_Indep]
    exact indep_of_indep_of_le_left (hξ.indep n) mY'.comap_le
  have law := (indepFun_iff_map_prod_eq_prod_map_map mY.aemeasurable mξ.aemeasurable).1 ind
  let φ : (ℝ≥0∞ × ℝ) × ℝ → ℝ≥0∞ := fun p => p.1.1 * ENNReal.ofReal (Real.exp (p.1.2 * p.2 - p.1.2 ^ 2 / 2))
  have mφ : Measurable φ := by fun_prop
  calc ∫⁻ ω, g ω * ENNReal.ofReal (Real.exp (c ω * ξ n ω - c ω ^ 2 / 2)) ∂μ
      = ∫⁻ p, φ p ∂(μ.map fun ω => ((g ω, c ω), ξ n ω)) := (lintegral_map mφ (mY.prodMk mξ)).symm
    _ = ∫⁻ y, ∫⁻ x, φ (y, x) ∂(gaussianReal 0 1) ∂(μ.map fun ω => (g ω, c ω)) := by
        rw [law, hξ.gaussian n, lintegral_prod _ mφ.aemeasurable]
    _ = ∫⁻ y, y.1 ∂(μ.map fun ω => (g ω, c ω)) := by
        refine lintegral_congr fun y => ?_
        simp only [φ]
        rw [lintegral_const_mul _ (by fun_prop), lintegral_tilt, mul_one]
    _ = ∫⁻ ω, g ω ∂μ := lintegral_map measurable_fst mY

omit [IsProbabilityMeasure μ] in
lemma lr_measurable {c ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) (hc : ∀ n, Measurable[𝒢 n] (c n)) (n : ℕ) :
    Measurable[𝒢 n] (lr c ξ n) := by
  unfold lr
  refine Finset.measurable_prod _ fun k hk => ?_
  have hk' := Finset.mem_range.1 hk
  have a : Measurable[𝒢 n] (c k) := (hc k).mono (𝒢.mono hk'.le) le_rfl
  have b : Measurable[𝒢 n] (ξ k) := (hξ.adapted k).mono (𝒢.mono hk') le_rfl
  exact Real.measurable_exp.comp ((a.mul b).sub ((a.pow_const 2).div_const 2))

omit m0 in
lemma lr_succ (c ξ : ℕ → Ω → ℝ) (n : ℕ) (ω : Ω) :
    lr c ξ (n + 1) ω = lr c ξ n ω * Real.exp (c n ω * ξ n ω - c n ω ^ 2 / 2) := by
  simp [lr, Finset.prod_range_succ]

lemma lr_set_lintegral {c ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) (hc : ∀ n, Measurable[𝒢 n] (c n)) (n : ℕ)
    {A : Set Ω} (hA : MeasurableSet[𝒢 n] A) :
    ∫⁻ ω in A, ENNReal.ofReal (lr c ξ (n + 1) ω) ∂μ = ∫⁻ ω in A, ENNReal.ofReal (lr c ξ n ω) ∂μ := by
  have hA' := 𝒢.le n _ hA
  rw [← lintegral_indicator hA', ← lintegral_indicator hA']
  have mg : Measurable[𝒢 n] (A.indicator fun ω => ENNReal.ofReal (lr c ξ n ω)) :=
    (ENNReal.measurable_ofReal.comp (lr_measurable hξ hc n)).indicator hA
  rw [← step_lintegral hξ mg (hc n)]
  refine lintegral_congr fun ω => ?_
  by_cases h : ω ∈ A
  · simp only [indicator_of_mem h, lr_succ]
    rw [ENNReal.ofReal_mul (lr_nonneg c ξ n ω)]
  · simp only [indicator_of_notMem h, zero_mul]

lemma lr_lintegral {c ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) (hc : ∀ n, Measurable[𝒢 n] (c n)) (n : ℕ) :
    ∫⁻ ω, ENNReal.ofReal (lr c ξ n ω) ∂μ = 1 := by
  induction n with
  | zero => simp [lr]
  | succ n ih => simpa [ih] using lr_set_lintegral hξ hc n (A := univ) MeasurableSet.univ

/-- **The likelihood ratio is a martingale** for every adapted tilt, hence for every adaptive probing policy. -/
theorem lr_martingale {c ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) (hc : ∀ n, Measurable[𝒢 n] (c n)) :
    Martingale (lr c ξ) 𝒢 μ := by
  have meas : ∀ n, Measurable (lr c ξ n) := fun n => (lr_measurable hξ hc n).mono (𝒢.le _) le_rfl
  have int : ∀ n, Integrable (lr c ξ n) μ := fun n => by
    refine ⟨(meas n).aestronglyMeasurable, ?_⟩
    rw [hasFiniteIntegral_iff_ofReal (Filter.Eventually.of_forall (lr_nonneg c ξ n)), lr_lintegral hξ hc n]
    exact ENNReal.one_lt_top
  refine martingale_of_setIntegral_eq_succ (fun n => (lr_measurable hξ hc n).stronglyMeasurable) int fun n A hA => ?_
  rw [integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall (lr_nonneg c ξ n)) (meas n).aestronglyMeasurable,
    integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall (lr_nonneg c ξ (n + 1))) (meas (n + 1)).aestronglyMeasurable,
    lr_set_lintegral hξ hc n hA]

/-- **Anytime-valid certificate.**  A prior mixture of likelihood ratios against the truth ever exceeds `1/α` with probability at
most `α`, whatever the adaptive probe, the stopping rule and the horizon. -/
theorem anytime_certificate {κ : Type*} [Fintype κ] (p : κ → ℝ) (hp : ∀ i, 0 ≤ p i) (hsum : ∑ i, p i = 1)
    {c : κ → ℕ → Ω → ℝ} {ξ : ℕ → Ω → ℝ} (hξ : Innovations ξ 𝒢 μ) (hc : ∀ i n, Measurable[𝒢 n] (c i n))
    {α : ℝ} (hα : 0 < α) :
    μ {ω | ∃ n, 1 / α ≤ ∑ i, p i * lr (c i) ξ n ω} ≤ ENNReal.ofReal α := by
  have mart : ∀ s : Finset κ, Martingale (fun n ω => ∑ i ∈ s, p i * lr (c i) ξ n ω) 𝒢 μ := by
    classical
    intro s
    induction s using Finset.induction_on with
    | empty => simpa using martingale_zero ℝ 𝒢 μ
    | insert i s hi ih =>
      have e : (fun n ω => ∑ j ∈ insert i s, p j * lr (c j) ξ n ω) =
          (p i • lr (c i) ξ) + fun n ω => ∑ j ∈ s, p j * lr (c j) ξ n ω := by
        ext n ω; simp [Finset.sum_insert hi]
      rw [e]
      exact ((lr_martingale hξ (hc i)).smul (p i)).add ih
  have h := ville (mart Finset.univ) (fun n ω => Finset.sum_nonneg fun i _ => mul_nonneg (hp i) (lr_nonneg _ _ n ω))
    (by simp [lr, hsum]) (c := 1 / α) (by positivity)
  simpa using h

/-- Exact linearity of the forced fold with constant sensor bias `b` (Lemma 5.0) and the resilience identity. -/
theorem fold_linear_in_parameters (ν tc a b t z : ℝ) :
    ν * (tc - t) - a * (z - b) ^ 2 = (ν * tc - a * b ^ 2) * 1 + (-ν) * t + (2 * a * b) * z + a * (-z ^ 2) ∧
    4 * a * ((ν * tc - a * b ^ 2) + (-ν) * t) + (2 * a * b) ^ 2 = 4 * a * (ν * (tc - t)) := by
  constructor <;> ring

end TippingOED
