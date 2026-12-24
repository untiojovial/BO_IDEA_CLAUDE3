import Mathlib

/-! # Theorem 1A: the fifty-percent rule.  Time is measured from the present (`s ≤ 0` is the past). -/
namespace TippingOED
open MeasureTheory Set

/-- Admissible squared-resilience curves: differentiable with an `M`-Lipschitz slope. -/
structure Admissible (M : ℝ) (q q' : ℝ → ℝ) : Prop where
  deriv : ∀ s, HasDerivAt q (q' s) s
  lip : ∀ s t, |q' s - q' t| ≤ M * |s - t|

lemma hasDerivAt_posPart_sq (x : ℝ) : HasDerivAt (fun y : ℝ => (max y 0) ^ 2) (2 * max x 0) x := by
  rcases lt_trichotomy x 0 with h | h | h
  · have : (fun y : ℝ => (max y 0) ^ 2) =ᶠ[nhds x] fun _ => 0 := by
      filter_upwards [Iio_mem_nhds h] with y hy
      have hy' : y ≤ 0 := le_of_lt (mem_Iio.1 hy)
      simp [max_eq_right hy']
    rw [max_eq_right h.le, mul_zero]
    exact (hasDerivAt_const x (0 : ℝ)).congr_of_eventuallyEq this
  · subst h
    rw [max_self, mul_zero, hasDerivAt_iff_isLittleO_nhds_zero]
    simp only [zero_add, max_self, smul_zero, sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow]
    refine (Asymptotics.IsBigO.of_bound 1 (Filter.Eventually.of_forall fun y => ?_)).trans_isLittleO
      (Asymptotics.isLittleO_pow_id (𝕜 := ℝ) one_lt_two)
    rw [one_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_pow, abs_pow]
    refine pow_le_pow_left₀ (abs_nonneg _) ?_ 2
    rcases le_total y 0 with hy | hy
    · simp only [max_eq_right hy, abs_zero]; exact abs_nonneg y
    · simp only [max_eq_left hy]; exact le_rfl
  · have : (fun y : ℝ => (max y 0) ^ 2) =ᶠ[nhds x] fun y => y ^ 2 := by
      filter_upwards [Ioi_mem_nhds h] with y hy
      have hy' : 0 ≤ y := le_of_lt (mem_Ioi.1 hy)
      simp only [max_eq_left hy']
    rw [max_eq_left h.le]
    simpa using (hasDerivAt_pow 2 x).congr_of_eventuallyEq this

/-- Taylor upper bound on every admissible continuation. -/
lemma Admissible.le_parabola {M : ℝ} {q q' : ℝ → ℝ} (h : Admissible M q q') {s : ℝ} (hs : 0 ≤ s) :
    q s ≤ q 0 + q' 0 * s + M * s ^ 2 / 2 := by
  let φ : ℝ → ℝ := fun t => q 0 + q' 0 * t + M * t ^ 2 / 2 - q t
  have hφ : ∀ t, HasDerivAt φ (q' 0 + M * t - q' t) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => q 0 + q' 0 * t + M * t ^ 2 / 2) (q' 0 + M * t) t := by
      have := (((hasDerivAt_id t).const_mul (q' 0)).const_add (q 0)).add (((hasDerivAt_pow 2 t).const_mul M).div_const 2)
      convert this using 1
      simp; ring
    exact h1.sub (h.deriv t)
  have mono : MonotoneOn φ (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) (fun t _ => (hφ t).continuousAt.continuousWithinAt)
      (fun t _ => (hφ t).differentiableAt.differentiableWithinAt) fun t ht => ?_
    rw [interior_Ici, mem_Ioi] at ht
    rw [(hφ t).deriv]
    have := h.lip t 0
    rw [sub_zero, abs_of_pos ht] at this
    linarith [le_abs_self (q' t - q' 0)]
  have := mono (mem_Ici.2 le_rfl) (mem_Ici.2 hs) hs
  simp only [φ] at this
  nlinarith [this]

/-- Necessity: a continuation that never goes below `qmin` forces `r² ≤ 2 M (q_T - qmin)`. -/
theorem slope_sq_le_of_plateau {M r qT qmin : ℝ} (hM : 0 < M) (hr : 0 < r) {q q' : ℝ → ℝ}
    (h : Admissible M q q') (h0 : q 0 = qT) (h1 : q' 0 = -r) (hpl : ∀ s, 0 ≤ s → qmin ≤ q s) :
    r ^ 2 ≤ 2 * M * (qT - qmin) := by
  have hs : 0 ≤ r / M := by positivity
  have a := h.le_parabola hs
  have b := hpl _ hs
  rw [h0, h1] at a
  have e : qT + -r * (r / M) + M * (r / M) ^ 2 / 2 = qT - r ^ 2 / (2 * M) := by field_simp; ring
  rw [e] at a
  have : r ^ 2 / (2 * M) ≤ qT - qmin := by linarith
  rw [div_le_iff₀ (by positivity)] at this
  linarith

/-- The ramp that keeps going and the ramp that stops as fast as the class allows. -/
def tip (qT r : ℝ) (s : ℝ) : ℝ := qT - r * s
noncomputable def plateau (M qT r : ℝ) (s : ℝ) : ℝ :=
  qT - r * s + M / 2 * (max s 0) ^ 2 - M / 2 * (max (s - r / M) 0) ^ 2
noncomputable def plateau' (M r : ℝ) (s : ℝ) : ℝ := -r + M * max s 0 - M * max (s - r / M) 0

lemma tip_admissible {M : ℝ} (hM : 0 < M) (qT r : ℝ) : Admissible M (tip qT r) (fun _ => -r) where
  deriv s := by
    have := ((hasDerivAt_id s).const_mul r).const_sub qT
    simpa [tip] using this
  lip s t := by simp; positivity

lemma clamp_lip {c : ℝ} (hc : 0 ≤ c) (s t : ℝ) :
    |(max s 0 - max (s - c) 0) - (max t 0 - max (t - c) 0)| ≤ |s - t| := by
  rcases le_total s 0 with a | a <;> rcases le_total t 0 with b | b <;>
  rcases le_total (s - c) 0 with d | d <;> rcases le_total (t - c) 0 with e | e <;>
  simp only [max_eq_left, max_eq_right, a, b, d, e] <;>
  rw [abs_le] <;> constructor <;> cases abs_cases (s - t) <;> linarith

lemma plateau_admissible {M r : ℝ} (hM : 0 < M) (hr : 0 < r) (qT : ℝ) :
    Admissible M (plateau M qT r) (plateau' M r) where
  deriv s := by
    have h1 := ((hasDerivAt_id s).const_mul r).const_sub qT
    have h2 := (hasDerivAt_posPart_sq s).const_mul (M / 2)
    have h3 : HasDerivAt (fun y : ℝ => (max (y - r / M) 0) ^ 2) (2 * max (s - r / M) 0) s := by
      simpa using (hasDerivAt_posPart_sq (s - r / M)).comp s ((hasDerivAt_id s).sub_const (r / M))
    have := (h1.add h2).sub (h3.const_mul (M / 2))
    convert this using 1
    simp [plateau']; ring
  lip s t := by
    have := clamp_lip (c := r / M) (by positivity) s t
    have e : plateau' M r s - plateau' M r t =
        M * ((max s 0 - max (s - r / M) 0) - (max t 0 - max (t - r / M) 0)) := by simp only [plateau']; ring
    rw [e, abs_mul, abs_of_pos hM]
    gcongr

lemma plateau_past {M r qT s : ℝ} (hM : 0 < M) (hr : 0 < r) (hs : s ≤ 0) : plateau M qT r s = tip qT r s := by
  have : s - r / M ≤ 0 := by have : 0 < r / M := by positivity
                             linarith
  simp [plateau, tip, max_eq_right hs, max_eq_right this]

/-- Sufficiency: the stopping ramp stays above `q_T - r²/(2M)` forever. -/
lemma plateau_ge {M r qT s : ℝ} (hM : 0 < M) (hs : 0 ≤ s) :
    qT - r ^ 2 / (2 * M) ≤ plateau M qT r s := by
  rcases le_total s (r / M) with h | h
  · have e : plateau M qT r s - (qT - r ^ 2 / (2 * M)) = M / 2 * (s - r / M) ^ 2 := by
      rw [plateau, max_eq_left hs, max_eq_right (by linarith)]; field_simp; ring
    have : 0 ≤ M / 2 * (s - r / M) ^ 2 := by positivity
    linarith
  · have e : plateau M qT r s = qT - r ^ 2 / (2 * M) := by
      rw [plateau, max_eq_left hs, max_eq_left (by linarith)]; field_simp; ring
    exact e.ge

/-- An experiment observed up to the present: the law depends on the curve only through its past.
The noise level, the record length and any non-anticipative probe are part of `law`. -/
structure Experiment (Ω : Type*) [MeasurableSpace Ω] where
  law : (ℝ → ℝ) → Measure Ω
  prob : ∀ q, IsProbabilityMeasure (law q)
  nonanticipative : ∀ q₁ q₂ : ℝ → ℝ, (∀ s ≤ 0, q₁ s = q₂ s) → law q₁ = law q₂

/-- **Fifty-percent rule, impossibility.**  If `m = M q_T / r² ≥ 1/2` there are a collapsing future and an eternal plateau in
the class with the same law of the data: every decision rule has total error at least one. -/
theorem fifty_percent_rule {M r qT : ℝ} (hM : 0 < M) (hr : 0 < r) (hm : 1 / 2 ≤ M * qT / r ^ 2) :
    ∃ q₁ q₁' q₂ q₂' : ℝ → ℝ, Admissible M q₁ q₁' ∧ Admissible M q₂ q₂' ∧
      (q₁ 0 = qT ∧ q₁' 0 = -r ∧ q₂ 0 = qT ∧ q₂' 0 = -r) ∧
      (∃ s, 0 < s ∧ q₁ s < 0) ∧ (∀ s, 0 ≤ s → 0 ≤ q₂ s) ∧
      ∀ (Ω : Type) [MeasurableSpace Ω] (E : Experiment Ω) (A : Set Ω), MeasurableSet A →
        E.law q₁ A + E.law q₂ Aᶜ = 1 := by
  have hc : 0 < r / M := by positivity
  have hq : r ^ 2 / (2 * M) ≤ qT := by
    rw [div_le_iff₀ (by positivity)]
    rw [le_div_iff₀ (by positivity)] at hm
    linarith
  have hqT : 0 < qT := lt_of_lt_of_le (by positivity) hq
  refine ⟨tip qT r, fun _ => -r, plateau M qT r, plateau' M r, tip_admissible hM _ _, plateau_admissible hM hr _,
    ⟨by simp [tip], rfl, ?_, ?_⟩, ⟨2 * qT / r, by positivity, ?_⟩, fun s hs => ?_, ?_⟩
  · rw [plateau_past hM hr le_rfl]; simp [tip]
  · simp [plateau', hc.le]
  · have : tip qT r (2 * qT / r) = -qT := by simp only [tip]; field_simp; ring
    linarith
  · linarith [plateau_ge (r := r) (qT := qT) hM hs]
  · intro Ω _ E A hA
    have : E.law (plateau M qT r) = E.law (tip qT r) := E.nonanticipative _ _ fun s hs => plateau_past hM hr hs
    rw [this]
    haveI := E.prob (tip qT r)
    exact prob_add_prob_compl hA

/-- **Fifty-percent rule, sharpness.**  If `m < 1/2` every admissible continuation collapses. -/
theorem collapse_of_lt_half {M r qT : ℝ} (hM : 0 < M) (hr : 0 < r) (hm : M * qT / r ^ 2 < 1 / 2) {q q' : ℝ → ℝ}
    (h : Admissible M q q') (h0 : q 0 = qT) (h1 : q' 0 = -r) : ∃ s, 0 ≤ s ∧ q s < 0 := by
  by_contra hcon
  push_neg at hcon
  have := slope_sq_le_of_plateau hM hr h h0 h1 hcon
  rw [div_lt_iff₀ (by positivity)] at hm
  linarith

end TippingOED
