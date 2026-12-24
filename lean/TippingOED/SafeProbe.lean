import Mathlib

/-! # Theorem 4A-4B: a one-sided probe never accelerates escape, and safety is free with a known baseline -/
namespace TippingOED
open MeasureTheory Set

/-- Discrete-time state driven by monotone maps `F n`, a probe `u` and noise `w`; everything may depend on the outcome. -/
def state {Ω : Type*} (F : ℕ → ℝ → ℝ) (x₀ : Ω → ℝ) (u w : ℕ → Ω → ℝ) : ℕ → Ω → ℝ
  | 0, ω => x₀ ω
  | n + 1, ω => F n (state F x₀ u w n ω) + u n ω + w n ω

/-- **Pathwise comparison** for monotone one-step maps (the exact Riccati flow is one), including adaptive probes. -/
theorem state_mono {Ω : Type*} {F : ℕ → ℝ → ℝ} (hF : ∀ n, Monotone (F n)) (x₀ : Ω → ℝ) {u v : ℕ → Ω → ℝ} (w : ℕ → Ω → ℝ)
    (huv : ∀ n ω, u n ω ≤ v n ω) (n : ℕ) (ω : Ω) : state F x₀ u w n ω ≤ state F x₀ v w n ω := by
  induction n with
  | zero => exact le_rfl
  | succ n ih => simp only [state]; gcongr; exacts [hF n ih, huv n ω]

/-- **A nonnegative probe never increases the escape probability**, for every horizon and level, whatever the noise law. -/
theorem escape_probability_le {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) {F : ℕ → ℝ → ℝ} (hF : ∀ n, Monotone (F n))
    (x₀ : Ω → ℝ) {u : ℕ → Ω → ℝ} (w : ℕ → Ω → ℝ) (hu : ∀ n ω, 0 ≤ u n ω) (N : ℕ) (L : ℝ) :
    μ {ω | ∃ n ≤ N, state F x₀ u w n ω ≤ L} ≤ μ {ω | ∃ n ≤ N, state F x₀ (fun _ _ => 0) w n ω ≤ L} :=
  measure_mono fun ω ⟨n, hn, h⟩ => ⟨n, hn, (state_mono hF x₀ w hu n ω).trans h⟩

/-- The explicit Euler map of the fold is monotone only below `1/(2 a Δ)` ... -/
theorem euler_monotoneOn {a Δ m : ℝ} (ha : 0 < a) (hΔ : 0 < Δ) :
    MonotoneOn (fun x => x + Δ * (m - a * x ^ 2)) (Iic (1 / (2 * a * Δ))) := by
  intro x hx y hy hxy
  rw [mem_Iic, le_div_iff₀ (by positivity)] at hx hy
  have h : 0 ≤ (y - x) * (1 - a * Δ * (x + y)) := mul_nonneg (by linarith) (by linarith)
  simp only
  nlinarith

/-- ... and order is really lost beyond it. -/
theorem euler_not_monotone : ¬ Monotone (fun x : ℝ => x + 1 * (0 - 1 * x ^ 2)) := by
  intro h
  have := h (show (1 : ℝ) ≤ 2 by norm_num)
  norm_num at this

/-- Continuous-time comparison through the integrating factor: `D' = ℓ D + u`, `u ≥ 0`, `D 0 ≥ 0` gives `D ≥ 0`. -/
theorem linear_comparison {D ℓ u : ℝ → ℝ} (hℓ : Continuous ℓ) (hD : ∀ t, 0 ≤ t → HasDerivAt D (ℓ t * D t + u t) t)
    (hu : ∀ t, 0 ≤ t → 0 ≤ u t) (h0 : 0 ≤ D 0) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ D t := by
  let Λ : ℝ → ℝ := fun t => ∫ s in (0 : ℝ)..t, ℓ s
  have hΛ : ∀ t, HasDerivAt Λ (ℓ t) t := fun t =>
    intervalIntegral.integral_hasDerivAt_right (hℓ.intervalIntegrable _ _) (hℓ.stronglyMeasurableAtFilter _ _) hℓ.continuousAt
  let G : ℝ → ℝ := fun t => D t * Real.exp (-Λ t)
  have hG : ∀ t, 0 ≤ t → HasDerivAt G (u t * Real.exp (-Λ t)) t := by
    intro t ht
    convert (hD t ht).mul (hΛ t).neg.exp using 1
    ring
  have mono : MonotoneOn G (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) (fun t ht => (hG t ht).continuousAt.continuousWithinAt)
      (fun t ht => ?_) fun t ht => ?_
    · rw [interior_Ici, mem_Ioi] at ht; exact (hG t ht.le).differentiableAt.differentiableWithinAt
    · rw [interior_Ici, mem_Ioi] at ht; rw [(hG t ht.le).deriv]; exact mul_nonneg (hu t ht.le) (Real.exp_pos _).le
  have h1 := mono (mem_Ici.2 le_rfl) (mem_Ici.2 ht) ht
  have h2 : 0 ≤ G 0 := mul_nonneg h0 (Real.exp_pos _).le
  exact nonneg_of_mul_nonneg_left (h2.trans h1) (Real.exp_pos _)

/-- **Fold comparison in continuous time.**  `X, Y` share noise and start; their difference solves the stated equation. -/
theorem fold_comparison {a : ℝ} {X Y u : ℝ → ℝ} (hX : Continuous X) (hY : Continuous Y)
    (hD : ∀ t, 0 ≤ t → HasDerivAt (fun s => Y s - X s) (-a * (Y t ^ 2 - X t ^ 2) + u t) t)
    (hu : ∀ t, 0 ≤ t → 0 ≤ u t) (h0 : Y 0 = X 0) {t : ℝ} (ht : 0 ≤ t) : X t ≤ Y t := by
  have := linear_comparison (D := fun s => Y s - X s) (ℓ := fun s => -a * (X s + Y s)) (u := u)
    (by fun_prop) (fun t ht => by convert hD t ht using 1; ring) hu (by simp [h0]) ht
  simp only at this
  linarith

/-- The Kramers barrier `(4/(3√a)) μ^{3/2}` increases with the forcing. -/
theorem barrier_mono {a μ u : ℝ} (hμ : 0 ≤ μ) (hu : 0 ≤ u) :
    4 / (3 * √a) * μ ^ (3 / 2 : ℝ) ≤ 4 / (3 * √a) * (μ + u) ^ (3 / 2 : ℝ) := by
  gcongr; linarith

section Information
variable {ι τ p : Type*} [Fintype ι] [Fintype τ] [Fintype p]

/-- Mean response through a nonnegative Green matrix. -/
def response (K : Matrix τ ι ℝ) (u : ι → ℝ) (t : τ) : ℝ := ∑ s, K t s * u s

omit [Fintype τ] in
lemma abs_response_le {K : Matrix τ ι ℝ} (hK : ∀ t s, 0 ≤ K t s) (u : ι → ℝ) (t : τ) :
    |response K u t| ≤ response K (fun s => |u s|) t := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun s _ => ?_)
  rw [abs_mul, abs_of_nonneg (hK t s)]

/-- Probe part of the Fisher information matrix, sensitivities `g t`. -/
def probeInfo (K : Matrix τ ι ℝ) (g : τ → p → ℝ) (u : ι → ℝ) : Matrix p p ℝ :=
  Matrix.of fun i j => ∑ t, response K u t ^ 2 * (g t i * g t j)

/-- **Safety is free with a known baseline**: replacing `u` by `|u|` increases the information in the Loewner order. -/
theorem probeInfo_abs_loewner {K : Matrix τ ι ℝ} (hK : ∀ t s, 0 ≤ K t s) (g : τ → p → ℝ) (u : ι → ℝ) :
    (probeInfo K g (fun s => |u s|) - probeInfo K g u).PosSemidef := by
  refine ⟨?_, fun x => ?_⟩
  · ext i j
    simp only [probeInfo, Matrix.conjTranspose_apply, Matrix.sub_apply, Matrix.of_apply, star_trivial]
    congr 1 <;> exact Finset.sum_congr rfl fun t _ => by ring
  · have e : dotProduct (star x) (Matrix.mulVec (probeInfo K g (fun s => |u s|) - probeInfo K g u) x) =
        ∑ t, (response K (fun s => |u s|) t ^ 2 - response K u t ^ 2) * (∑ i, g t i * x i) ^ 2 := by
      have l : ∀ i, ∑ j, (∑ t, response K (fun s => |u s|) t ^ 2 * (g t i * g t j) - ∑ t, response K u t ^ 2 * (g t i * g t j)) * x j
          = ∑ t, (response K (fun s => |u s|) t ^ 2 - response K u t ^ 2) * (g t i * ∑ j, g t j * x j) := by
        intro i
        simp only [← Finset.sum_sub_distrib, Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun t _ => Finset.sum_congr rfl fun j _ => by ring
      simp only [dotProduct, Matrix.mulVec, probeInfo, Matrix.sub_apply, Matrix.of_apply, Pi.star_apply, star_trivial, l]
      rw [Finset.sum_congr rfl fun i _ => Finset.mul_sum _ _ (x i), Finset.sum_comm]
      refine Finset.sum_congr rfl fun t _ => ?_
      rw [sq (∑ i, g t i * x i), Finset.sum_mul, Finset.mul_sum]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [e]
    refine Finset.sum_nonneg fun t _ => mul_nonneg ?_ (sq_nonneg _)
    have := sq_le_sq' (by linarith [abs_response_le hK u t, neg_abs_le (response K u t)])
      ((le_abs_self _).trans (abs_response_le hK u t))
    linarith
end Information

end TippingOED
