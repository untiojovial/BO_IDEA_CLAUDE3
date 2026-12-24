import Mathlib

/-! # Theorem 3: non-normal masks (algebra of the KL rate, quartic law, autocorrelation obstruction) -/
namespace TippingOED
open Real Set

/-- KL rate of OU(κ) against the mask with poles `l₁, l₂` and spectral zero `η`. -/
noncomputable def maskRate (κ l₁ l₂ η : ℝ) : ℝ :=
  ((l₁ + l₂ - η - κ) ^ 2 * η * κ + (l₁ * l₂ - η * κ) ^ 2) / (4 * η * κ * (η + κ))

/-- The rate equals `E(A Z + R Y)²/(2σ²)` with the stationary OU moments `E Z²`, `E Z Y`, `E Y²` (`σ = 1`). -/
theorem maskRate_eq_moments {κ l₁ l₂ η : ℝ} (hκ : 0 < κ) (hη : 0 < η) :
    maskRate κ l₁ l₂ η =
      ((l₁ + l₂ - η - κ) ^ 2 * (1 / (2 * κ)) + 2 * (l₁ + l₂ - η - κ) * ((l₁ - η) * (l₂ - η)) * (1 / (2 * κ * (κ + η)))
        + ((l₁ - η) * (l₂ - η)) ^ 2 * (1 / (2 * κ * (κ + η) * η))) / 2 := by
  have : κ + η ≠ 0 := by positivity
  have : η + κ ≠ 0 := by positivity
  unfold maskRate
  field_simp
  ring

/-- **Universal lower bound** on the mask rate. -/
theorem maskRate_lower {κ l₁ l₂ η : ℝ} (hκ : 0 < κ) (hη : 0 < η) :
    (l₁ - κ) ^ 2 * (l₂ - κ) ^ 2 / (4 * κ * (η + κ) ^ 2) ≤ maskRate κ l₁ l₂ η := by
  unfold maskRate
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have key : 0 ≤ (η * (l₁ + l₂ - η - κ) + (l₁ * l₂ - η * κ)) ^ 2 := sq_nonneg _
  have e : ((l₁ + l₂ - η - κ) ^ 2 * η * κ + (l₁ * l₂ - η * κ) ^ 2) * (4 * κ * (η + κ) ^ 2)
      - (l₁ - κ) ^ 2 * (l₂ - κ) ^ 2 * (4 * η * κ * (η + κ))
      = 4 * κ ^ 2 * (η + κ) * (η * (l₁ + l₂ - η - κ) + (l₁ * l₂ - η * κ)) ^ 2 := by ring
  have : 0 ≤ 4 * κ ^ 2 * (η + κ) * (η * (l₁ + l₂ - η - κ) + (l₁ * l₂ - η * κ)) ^ 2 := by positivity
  linarith

/-- **Quartic law**: the explicit zero `η = (l-κ) + √((l-κ)²+l²)` attains the lower bound. -/
theorem maskRate_quartic {κ l : ℝ} (hκ : 0 < κ) (hl : κ < l) :
    maskRate κ l l ((l - κ) + √((l - κ) ^ 2 + l ^ 2)) = (l - κ) ^ 4 / (4 * κ * (l + √((l - κ) ^ 2 + l ^ 2)) ^ 2) := by
  have hl0 : 0 < l := hκ.trans hl
  have hp : 0 < (l - κ) ^ 2 + l ^ 2 := by positivity
  have s2 := sq_sqrt hp.le
  have sp := sqrt_pos.2 hp
  set ϱ := √((l - κ) ^ 2 + l ^ 2) with hϱ
  have hη : 0 < l - κ + ϱ := by linarith
  have opt : (l - κ + ϱ) * (l + l - (l - κ + ϱ) - κ) + (l * l - (l - κ + ϱ) * κ) = 0 := by nlinarith
  unfold maskRate
  rw [div_eq_div_iff (by positivity) (by positivity)]
  have e : ((l + l - (l - κ + ϱ) - κ) ^ 2 * (l - κ + ϱ) * κ + (l * l - (l - κ + ϱ) * κ) ^ 2) * (4 * κ * (l + ϱ) ^ 2)
      - (l - κ) ^ 4 * (4 * (l - κ + ϱ) * κ * (l - κ + ϱ + κ))
      = 4 * κ ^ 2 * (l + ϱ) * ((l - κ + ϱ) * (l + l - (l - κ + ϱ) - κ) + (l * l - (l - κ + ϱ) * κ)) ^ 2 := by ring
  rw [opt] at e
  linarith

/-- Exact variance matching (3A): with `γ p = (l-κ) v` the masked variance obeys the critical-slowing-down equation. -/
theorem mask_variance_identity {κ l v p σ : ℝ} (hp : p ≠ 0) :
    -2 * l * v + 2 * ((l - κ) * v / p) * p + σ ^ 2 = σ ^ 2 - 2 * κ * v := by
  field_simp; ring

/-- **Autocorrelation obstruction (3B)**: equal variance and equal noise force the mask autocovariance strictly below. -/
theorem mask_autocovariance_lt {κ l₁ l₂ A₁ A₂ v Δ : ℝ} (h1 : κ < l₁) (h2 : l₁ < l₂) (hv : 0 < v) (hΔ : 0 < Δ)
    (hvar : A₁ + A₂ = v) (hslope : l₁ * A₁ + l₂ * A₂ = κ * v) :
    A₁ * exp (-l₁ * Δ) + A₂ * exp (-l₂ * Δ) < v * exp (-κ * Δ) := by
  set α := l₁ - κ with hα
  set β := l₂ - κ with hβ
  have ha : 0 < α := by linarith
  have hab : α < β := by linarith
  have hb : 0 < β := ha.trans hab
  let g : ℝ → ℝ := fun t => β * exp (-α * t) - α * exp (-β * t)
  have hg : ∀ t, HasDerivAt g (α * β * (exp (-β * t) - exp (-α * t))) t := by
    intro t
    have e1 : HasDerivAt (fun t : ℝ => exp (-α * t)) (exp (-α * t) * (-α)) t := by
      simpa using ((hasDerivAt_id t).const_mul (-α)).exp
    have e2 : HasDerivAt (fun t : ℝ => exp (-β * t)) (exp (-β * t) * (-β)) t := by
      simpa using ((hasDerivAt_id t).const_mul (-β)).exp
    convert (e1.const_mul β).sub (e2.const_mul α) using 1
    ring
  have anti : StrictAntiOn g (Ici 0) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici 0) (fun t _ => (hg t).continuousAt.continuousWithinAt) fun t ht => ?_
    rw [interior_Ici, mem_Ioi] at ht
    rw [(hg t).deriv]
    have : exp (-β * t) < exp (-α * t) := exp_lt_exp.2 (by nlinarith)
    have : 0 < α * β := by positivity
    nlinarith
  have hlt : g Δ < β - α := by simpa [g] using anti (mem_Ici.2 le_rfl) (mem_Ici.2 hΔ.le) hΔ
  have r1 : α * A₁ + β * A₂ = 0 := by rw [hα, hβ]; linear_combination hslope - κ * hvar
  have r2 : β * v = A₁ * (β - α) := by linear_combination (-β) * hvar + r1
  have hA : 0 < A₁ := by
    have : 0 < A₁ * (β - α) := by rw [← r2]; positivity
    exact (pos_iff_pos_of_mul_pos this).2 (by linarith)
  have x1 : exp (-l₁ * Δ) = exp (-κ * Δ) * exp (-α * Δ) := by rw [← exp_add]; congr 1; rw [hα]; ring
  have x2 : exp (-l₂ * Δ) = exp (-κ * Δ) * exp (-β * Δ) := by rw [← exp_add]; congr 1; rw [hβ]; ring
  rw [x1, x2]
  have main : A₁ * exp (-α * Δ) + A₂ * exp (-β * Δ) < v := by
    have m : β * (A₁ * exp (-α * Δ) + A₂ * exp (-β * Δ)) = A₁ * g Δ := by
      simp only [g]; linear_combination exp (-β * Δ) * r1
    have : β * (A₁ * exp (-α * Δ) + A₂ * exp (-β * Δ)) < β * v := by
      rw [m, r2]; exact mul_lt_mul_of_pos_left hlt hA
    exact lt_of_mul_lt_mul_left this hb.le
  have := mul_lt_mul_of_pos_left main (exp_pos (-κ * Δ))
  calc _ = exp (-κ * Δ) * (A₁ * exp (-α * Δ) + A₂ * exp (-β * Δ)) := by ring
    _ < _ := by linarith

/-- Lag-one matching with free noise (3B(ii)): the double-pole family reaches every value in the stated range. -/
theorem lag_match_exists {κ l Δ : ℝ} (hl : 0 < l) (hκ : κ < l) (hΔ : 0 < Δ)
    (h : exp (-κ * Δ) < exp (-l * Δ) * (1 + l * Δ)) :
    ∃ η, l ≤ η ∧ exp (-l * Δ) * (1 + l * Δ * ((η ^ 2 - l ^ 2) / (η ^ 2 + l ^ 2))) = exp (-κ * Δ) := by
  set x := (exp (-κ * Δ) / exp (-l * Δ) - 1) / (l * Δ) with hx
  have hE := exp_pos (-l * Δ)
  have hlΔ : 0 < l * Δ := by positivity
  have x0 : 0 ≤ x := by
    have : exp (-l * Δ) ≤ exp (-κ * Δ) := exp_le_exp.2 (by nlinarith)
    have : 1 ≤ exp (-κ * Δ) / exp (-l * Δ) := by rwa [le_div_iff₀ hE, one_mul]
    exact div_nonneg (by linarith) hlΔ.le
  have x1 : x < 1 := by
    rw [hx, div_lt_one hlΔ]
    have : exp (-κ * Δ) / exp (-l * Δ) < 1 + l * Δ := by rw [div_lt_iff₀ hE]; linarith
    linarith
  have hr : 1 ≤ (1 + x) / (1 - x) := by rw [le_div_iff₀ (by linarith)]; linarith
  refine ⟨l * √((1 + x) / (1 - x)), ?_, ?_⟩
  · have : 1 ≤ √((1 + x) / (1 - x)) := one_le_sqrt.2 hr
    nlinarith
  · have hs : (l * √((1 + x) / (1 - x))) ^ 2 = l ^ 2 * ((1 + x) / (1 - x)) := by
      rw [mul_pow, sq_sqrt (by linarith)]
    have : (l ^ 2 * ((1 + x) / (1 - x)) - l ^ 2) / (l ^ 2 * ((1 + x) / (1 - x)) + l ^ 2) = x := by
      have h1 : 1 - x ≠ 0 := by linarith
      have : l ^ 2 * ((1 + x) / (1 - x)) + l ^ 2 ≠ 0 := by positivity
      rw [div_eq_iff this]; field_simp; ring
    rw [hs, this, hx, mul_div_cancel₀ _ hlΔ.ne']
    field_simp

end TippingOED
