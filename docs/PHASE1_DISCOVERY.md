# Fase 1 — Laboratorio de descubrimiento y falsación

Reproducir: `for x in a b c d e; do uv run python experiments/phase1/exp1$x.py; done` (≈1 min en total con
`OMP_NUM_THREADS=1`) y `uv run pytest`. Todos los números proceden de `results/phase1/*.json`. Nada de esta fase es una prueba.

## Notación

Pliegue: dX = (ν(t_c−t) − aX² + u)dt + σdW. Unidades canónicas: k = (aν)^{1/3}, tiempo 1/k, z = k(t_c−t),
ruido adimensional **ε = σ√(a/ν)**. *Sustituto lineal*: OU con κ = c√(t_c−t), c = 2√(aν), el que usan
Boettiger–Hastings (2012) y Ditlevsen–Ditlevsen (2023).

## Resultado de las trece pruebas prefijadas en Fase 0

| # | Veredicto | Evidencia `[NUM]` |
|---|---|---|
| F1 σ cancela | **Vive** | KL 0.1427 por cuadratura; MC 0.1415 ± 0.0024, idéntico trayectoria a trayectoria para σ = 0.1 y σ = 7 |
| F2 I^{qs}, Schur cerrado | **Vive** | coincide a < 1e-25. Schur = κ(T)/(4H)·(1−h)³/(1+h+h²), h = √(H/t_c) |
| F3 «el Schur queda acotado» | **Muere** | en el sustituto la pendiente en log(1/H) es 0.186300, igual a w₀/4 |
| F4 Γ(5/3) es el techo del pliegue | **Muere** | valor real ln3/(24π²Ai(0)⁴) = 0.29193 (unidades 1/k); el sustituto da 0.46944, un 60.8 % más. Fokker–Planck: 0.2929 (ε=0.1) |
| F5 la información diverge como log(1/H) | **Muere en el pliegue** | J_A(0) = 0.603355: información **finita** en t_c |
| F6 horizonte H*(T,M) | **Reformulado** | hay pares con KL = 0; el umbral no depende de T, σ ni del sondeo: la «regla del 50 %» |
| F7 máscara con varianza y lag-1 | **Partida en dos** | imposible con la misma σ (exceso máximo < 0 en toda la rejilla, véase nota); posible con σ libre si y solo si κΔ ≥ λΔ − ln(1+λΔ) |
| F8 KL de innovaciones | **Vive** | fórmula cerrada = integral espectral (1e-5); KL de Kalman–Bucy 0.482 frente a 0.504 cuasi-estacionaria |
| F9 autofunción ≥ 0 | **Vive**, y con argumento más simple y general | 0 violaciones en 200 tasas aleatorias; orden de Loewner M(\|u\|) ⪰ M(u) |
| F10 ganancia E/σ² | **Muere sin línea base conocida** | KL 0.179, 0.174, 0.177 (e.e. 0.003) con amplitud 0, 1, 10; con gemelo de control 0.356, 35.0, 3459 |
| F11 seguridad | **Vive** | FP (ε=0.8): 5.8e-8 → 4.0e-9 → 1.7e-11; MC acoplado: 0 violaciones de orden |
| F12 alcance | **Delimitado** | tridente: escape 0.790 → 0.933; Hopf: 0.715 → 0.767. La seguridad es **exclusiva del pliegue** |
| F13 cobertura | **Vive** (conservador) | 3 violaciones en 3600 trayectorias con parada adversaria, α = 0.05 |

Nota F7: la rejilla es de 25 tasas × 9 × 9 pares de polos × 200 retardos; la demostración general está en `THEORY.md`.

## Los cinco resultados que quedan

**T1 — Pliegue frente a meseta («regla del 50 %»).** Con q = κ² (= 4aμ), |q̈| ≤ M y rampa que extrapola a colapso
en H: si la clase permite que el ritmo de la rampa cambie en una fracción m = MH/r ≥ 1/2 durante H, existe una meseta
eterna con **KL = 0**, para cualquier T, σ y sondeo. Si m < 1/2, KL mínima = N_rem·Φ(m), con N_rem = κ(T)H.

| m | 0.05 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|
| N_rem necesario (error total 10 %) | 20 | 179 | 4 169 | 90 069 |

**T2 — Techo de información en el pliegue.** Tres regímenes: H^{-1/2} (cuasi-estacionario), logaritmo (solo en el
sustituto) y **saturación finita** k²·0.6034 en el pliegue. Horizonte universal a error relativo 1: H* = 1.714 (aν)^{-1/3}.
Constantes cerradas: varianza ln3/(24π²Ai(0)⁴) y término constante (2/3)(π/√3 − γ − ln(4/3)) del sustituto.

**T3 — Enmascaramiento cuártico.** Máscara exacta de varianza siempre que κ ≤ λ₀. Tasa de KL mínima
≈ (λ₀−κ)⁴/(16λ₀³), frente a (λ₀−κ)²/(4κ) de un cambio de tasa ordinario. Con κ/λ₀ = 0.9 harían falta ≈ 2.3·10⁵ tiempos de relajación.

**T4 — Sondeo seguro.** (i) Con línea base conocida la seguridad es gratis para **todo** criterio monótono. (ii) Con línea
base arbitraria y una sola trayectoria, ningún sondeo **determinista** aporta nada (corregido en Fase 2: uno aleatorizado sí, ver K15). (iii) Entre medias, la seguridad cuesta como mucho un
factor 2 en energía (observado hasta 1.83) y 4 en amplitud (observado hasta 3.99).

**T5 — Certificado.** En el pliegue con forzamiento, sesgo de sensor y curvatura desconocidos la deriva es **exactamente
lineal** en 4 parámetros, y q(t) es un polinomio en ellos: certificado sin linealizar.

## SAFE-PROBE-OED (1E), con los fallos incluidos

Error relativo de κ(T) (misma energía, 240 trayectorias por celda):

| σ | pasivo | constante | periódico seguro | simétrico (con riesgo) | SAFE-PROBE-OED |
|---|---|---|---|---|---|
| 0.05 | 0.249 | 0.236 | 0.095 | 0.070 | **0.066** |
| 0.10 | 0.271 | 0.251 | 0.184 | 0.123 | **0.120** |
| 0.20 | 0.287 | 0.282 | 0.224 | **0.174** | 0.195 |

Las dos primeras versiones **no** mejoraban a los pulsos periódicos (véase K12). Esta tabla es de descubrimiento: el algoritmo
se ajustó mirando estos casos. La evidencia confirmatoria es la de la Fase 4. Los intervalos certificados son anchos.

## Escala AMOC (parámetros del preprint arXiv:2304.09160, anteriores a la corrección de 2025)

κ(T) = 1.61 a⁻¹, H = 37 a, N_rem = 60. Cota de Cramér–Rao cuasi-estacionaria **usando solo fluctuaciones**: ≥ 13.9 a si c es
conocida, ≥ 39.6 a si no lo es, ≥ 32.7 a añadiendo 54 años de línea base. Es una cota dentro del modelo, no una afirmación sobre la AMOC.

## Decisión: **GO** a Fase 2

con T1–T5 como teoremas principales, el título revisado (sin «Exact … Kibble–Zurek» como reclamo) y T4(ii) como resultado central
junto a T1: ambos dicen qué **no** se puede saber.
