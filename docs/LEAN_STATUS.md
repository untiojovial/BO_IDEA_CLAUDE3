# Estado de la formalización en Lean

Lean 4.20.0, Mathlib v4.20.0. `cd lean && lake exe cache get && lake build`: **compila, 34 teoremas, 0 `sorry`, 0 axiomas propios**.
Tabla generada por `experiments/phase3/lean_status.py` a partir de la salida real de `#print axioms`.

| Teorema Lean | Archivo | Qué cubre de `THEORY.md` | Axiomas |
|---|---|---|---|
| `slope_sq_le_of_plateau` | FiftyPercent | 1A(i), necesidad | Classical.choice, Quot.sound, propext |
| `fifty_percent_rule` | FiftyPercent | **1A(i)+(iii)**: dos futuros, misma ley, suma de errores = 1 | Classical.choice, Quot.sound, propext |
| `collapse_of_lt_half` | FiftyPercent | 1A(i): con m < ½ toda prolongación colapsa | Classical.choice, Quot.sound, propext |
| `llr_sigma_invariant` | Surrogate | 0.1: σ se cancela trayectoria a trayectoria (tiempo discreto) | Classical.choice, Quot.sound, propext |
| `surrogate_ceiling` | Surrogate | 2C: (3/4c)^{2/3}Γ(5/3) como integral | Classical.choice, Quot.sound, propext |
| `qs_information` | Surrogate | 2E: I_tt como integral | Classical.choice, Quot.sound, propext |
| `schur_closed_form` | Surrogate | 2E: álgebra del Schur (I_tc, I_cc introducidas en forma cerrada) | Classical.choice, Quot.sound, propext |
| `sq_sqrt_sub_le` | Surrogate | 1B(a): desigualdad elemental | Classical.choice, Quot.sound, propext |
| `maskRate_eq_moments` | Mask | 3C: tasa a partir de los momentos estacionarios | Classical.choice, Quot.sound, propext |
| `maskRate_lower` | Mask | 3C(i) | Classical.choice, Quot.sound, propext |
| `maskRate_quartic` | Mask | **3C(ii)**: ley cuártica | Classical.choice, Quot.sound, propext |
| `mask_variance_identity` | Mask | 3A: identidad de varianza | Classical.choice, Quot.sound, propext |
| `mask_autocovariance_lt` | Mask | **3B(i)**, polos distintos | Classical.choice, Quot.sound, propext |
| `lag_match_exists` | Mask | 3B(ii), suficiencia | Classical.choice, Quot.sound, propext |
| `state_mono` | SafeProbe | 4A discreto, sondeo adaptativo | Classical.choice, Quot.sound, propext |
| `escape_probability_le` | SafeProbe | **4A**: probabilidad de escape | Classical.choice, Quot.sound, propext |
| `euler_monotoneOn` | SafeProbe | Euler es monótono hasta 1/(2aΔ) | Classical.choice, Quot.sound, propext |
| `euler_not_monotone` | SafeProbe | y deja de serlo después (K11) | Classical.choice, Quot.sound, propext |
| `linear_comparison` | SafeProbe | 4A continuo, factor integrante | Classical.choice, Quot.sound, propext |
| `fold_comparison` | SafeProbe | **4A** continuo para el pliegue | Classical.choice, Quot.sound, propext |
| `barrier_mono` | SafeProbe | la barrera crece con u ≥ 0 | Classical.choice, Quot.sound, propext |
| `probeInfo_abs_loewner` | SafeProbe | **4B** en dimensión finita: M(|u|) ⪰ M(u) | Classical.choice, Quot.sound, propext |
| `baseline_cost` | Baseline | 4C(i), identidad | Classical.choice, Quot.sound, propext |
| `total_variance_law` | Baseline | **4C(i)**: mínimo exacto δ²Var X | Classical.choice, Quot.sound, propext |
| `deterministic_probe_absorbed` | Baseline | **4C(ii)** en tiempo discreto | Classical.choice, Quot.sound, propext |
| `randomised_probe_gain` | Baseline | **4C(iii)** | Classical.choice, Quot.sound, propext |
| `twin_control` | Baseline | gemelo de control | Classical.choice, Quot.sound, propext |
| `price_energy` | Baseline | **4D(i)**: factor 2 | Classical.choice, Quot.sound, propext |
| `price_amplitude` | Baseline | **4D(ii)**: factor 4 | Classical.choice, Quot.sound, propext |
| `price_sharp` | Baseline | 4D: ambos se alcanzan | Classical.choice, Quot.sound, propext |
| `ville` | Certificate | desigualdad de Ville (no estaba en Mathlib v4.20.0 en esta forma) | Classical.choice, Quot.sound, propext |
| `lr_martingale` | Certificate | razón de verosimilitud con política adaptativa | Classical.choice, Quot.sound, propext |
| `anytime_certificate` | Certificate | **5** en tiempo discreto y con mezcla finita | Classical.choice, Quot.sound, propext |
| `fold_linear_in_parameters` | Certificate | 5.0 | Classical.choice, Quot.sound, propext |

## Qué NO está en Lean

- Proposición 0 (Girsanov con explosión) y todo el cálculo estocástico en tiempo continuo: Mathlib v4.20.0 no tiene integral de Itô.
- 1A(ii) y (iv), 1B completo salvo la desigualdad elemental.
- 2A, 2B y 2.1 (Airy, ln 3, J_A): demostrados en papel; las constantes, certificadas con Arb (`results/arb_certificates.json`).
- 2C salvo el techo. 3A como solución de una EDO (solo la identidad). 3C(iii) y la derivación de la tasa por innovaciones.
- 4B en dimensión infinita y Jentzsch; 4C(iv).
- 5 con mezcla gaussiana continua (la forma cerrada con determinantes) y en tiempo continuo.

En el manuscrito solo llevan la marca «Lean» los enunciados de la tabla, con el alcance que indica la tercera columna.
