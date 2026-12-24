import Mathlib

/-! # Theorem 2 (algebraic parts): sigma cancellation, surrogate ceiling, quasi-static information -/
namespace TippingOED
open MeasureTheory Set Real

/-- One discrete path of the linear model. -/
def path (a : ℕ → ℝ) (σ : ℝ) (x₀ : ℝ) (ξ : ℕ → ℝ) : ℕ → ℝ
  | 0 => σ * x₀
  | n + 1 => a n * path a σ x₀ ξ n + σ * ξ n

/-- Gaussian log-likelihood ratio of multipliers `a` against `b` along a path. -/
noncomputable def llr (a b : ℕ → ℝ) (σ : ℝ) (y : ℕ → ℝ) (N : ℕ) : ℝ :=
  ∑ n ∈ Finset.range N, ((y (n + 1) - b n * y n) ^ 2 - (y (n + 1) - a n * y n) ^ 2) / (2 * σ ^ 2)

lemma path_scale (a : ℕ → ℝ) (σ x₀ : ℝ) (ξ : ℕ → ℝ) (n : ℕ) : path a σ x₀ ξ n = σ * path a 1 x₀ ξ n := by
  induction n with
  | zero => simp [path]
  | succ n ih => simp only [path, ih]; ring

/-- **The noise level cancels pathwise**, hence in every divergence between the two laws. -/
theorem llr_sigma_invariant (a b : ℕ → ℝ) {σ : ℝ} (hσ : σ ≠ 0) (x₀ : ℝ) (ξ : ℕ → ℝ) (N : ℕ) :
    llr a b σ (path a σ x₀ ξ) N = llr a b 1 (path a 1 x₀ ξ) N := by
  unfold llr
  refine Finset.sum_congr rfl fun n _ => ?_
  rw [path_scale a σ x₀ ξ (n + 1), path_scale a σ x₀ ξ n]
  field_simp
  ring

/-- **Surrogate variance ceiling** `∫₀^∞ exp(-(4c/3) x^{3/2}) dx = (3/(4c))^{2/3} Γ(5/3)`. -/
theorem surrogate_ceiling {c : ℝ} (hc : 0 < c) :
    ∫ x in Ioi (0 : ℝ), exp (-(4 * c / 3) * x ^ (3 / 2 : ℝ)) = (3 / (4 * c)) ^ (2 / 3 : ℝ) * Gamma (5 / 3) := by
  rw [integral_exp_neg_mul_rpow (by norm_num) (by positivity)]
  have e1 : (1 : ℝ) / (3 / 2) + 1 = 5 / 3 := by norm_num
  have e2 : (-1 : ℝ) / (3 / 2) = -(2 / 3) := by norm_num
  rw [e1, e2, rpow_neg (by positivity), ← inv_rpow (by positivity)]
  congr 2
  field_simp

/-- Quasi-static Fisher information on the tipping time with known rate constant. -/
theorem qs_information (c : ℝ) {H t : ℝ} (hH : 0 < H) (ht : H ≤ t) :
    ∫ s in H..t, c / 8 * s ^ (-(3 / 2) : ℝ) = c * √H / (4 * H) * (1 - √(H / t)) := by
  have ht0 : 0 < t := hH.trans_le ht
  have h0 : (0 : ℝ) ∉ uIcc H t := by rw [uIcc_of_le ht]; simp [hH]
  rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inr ⟨by norm_num, h0⟩)]
  have e : (-(3 / 2) : ℝ) + 1 = -(1 / 2) := by norm_num
  rw [e, rpow_neg hH.le, rpow_neg ht0.le, ← sqrt_eq_rpow, ← sqrt_eq_rpow, sqrt_div hH.le]
  have a : 0 < √H := sqrt_pos.2 hH
  have b : 0 < √t := sqrt_pos.2 ht0
  have a2 : H = √H * √H := (mul_self_sqrt hH.le).symm
  generalize √H = x at *
  generalize √t = y at *
  subst a2
  field_simp
  ring

/-- **Schur complement** when the rate constant is unknown (`A = √t_c`, `B = √H`). -/
theorem schur_closed_form (c : ℝ) {A B : ℝ} (hB : 0 < B) (hAB : B < A) :
    c / 4 * (1 / B - 1 / A) - ((A - B) / 2) ^ 2 / ((A ^ 3 - B ^ 3) / (3 * c)) =
      c * B / (4 * B ^ 2) * ((1 - B / A) ^ 3 / (1 + B / A + (B / A) ^ 2)) := by
  have hA : 0 < A := hB.trans hAB
  have h1 : A ^ 3 - B ^ 3 = (A - B) * (A ^ 2 + A * B + B ^ 2) := by ring
  have h2 : A - B ≠ 0 := (sub_pos.2 hAB).ne'
  have h3 : A ^ 2 + A * B + B ^ 2 ≠ 0 := by positivity
  have h4 : 1 + B / A + (B / A) ^ 2 = (A ^ 2 + A * B + B ^ 2) / A ^ 2 := by field_simp; ring
  rw [h1, h4]
  field_simp
  ring

/-- Elementary bound used in Theorem 1B(a). -/
theorem sq_sqrt_sub_le {x d : ℝ} (hx : 0 < x) (hd : 0 ≤ x + d) : (√(x + d) - √x) ^ 2 ≤ d ^ 2 / x := by
  have a := sq_sqrt hx.le
  have b := sq_sqrt hd
  have p := sqrt_nonneg (x + d)
  have q := sqrt_pos.2 hx
  have e : d = (√(x + d) - √x) * (√(x + d) + √x) := by nlinarith
  rw [le_div_iff₀ hx]
  calc (√(x + d) - √x) ^ 2 * x = (√(x + d) - √x) ^ 2 * √x ^ 2 := by rw [a]
    _ ≤ (√(x + d) - √x) ^ 2 * (√(x + d) + √x) ^ 2 := by gcongr; linarith
    _ = d ^ 2 := by rw [← mul_pow, ← e]

end TippingOED
