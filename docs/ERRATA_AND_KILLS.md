# Errata y afirmaciones eliminadas

Afirmaciones del prompt (o nuestras) que no sobrevivieron, con el motivo y lo que las sustituye.

| # | Afirmación original | Motivo | Sustituto |
|---|---|---|---|
| K1 | Con c desconocida la información del sustituto puede quedar acotada cuando H→0 | I_cc e I_{ct} son finitas y I_tt ~ (w₀/4)c^{4/3}log(1/H): el Schur diverge igual | Diverge en el sustituto; se acota en el pliegue por otra razón (K3) |
| K2 | (3/4c)^{2/3}Γ(5/3) es el techo de varianza del pliegue | κ = c√(t_c−t) no es la linealización sobre la solución lenta: esta es 2a·x̄(t) = −2k·Ai'/Ai y no se anula en t_c | (aν)^{-1/3} ln3/(24π²Ai(0)⁴). La integral es de Peters–Le Berre–Pomeau (2012) |
| K3 | La información de Fisher sobre t_c crece como log(τ_KZ/H) | ∂κ/∂t_c = c/(2√(t_c−t)) es singular solo en el sustituto | k²J_A(z), con J_A(0) = 0.60335 finito |
| K4 | Horizonte minimax H*(T,M) que mejora con T | Dos futuros con pasado idéntico: KL = 0 | Regla del 50 %, independiente de T, σ y sondeo |
| K5 | Máscara 2D con la misma varianza **y** la misma lag-1 (misma σ) | ρ_máscara(Δ) < e^{−κΔ} para todo Δ > 0 (sistema de Chebyshev) | Con σ libre y datos muestreados sí es posible, si e^{−κΔ} < e^{−λΔ}(1+λΔ) |
| K6 | Autofunción óptima vía Krein–Rutman como hallazgo | Que la entrada óptima es autofunción es de Mehra (1974) | \|Ku\| ≤ K\|u\| da M(\|u\|) ⪰ M(u) para todo criterio monótono |
| K7 | El sondeo «rompe la barrera pasiva» en un factor E/σ² | La barrera O(1) exige línea base desconocida; esa misma línea base absorbe la respuesta media al sondeo | T4: ganancia (1/σ²)‖P⊥(κ̇ m_u)‖². Hace falta gemelo, réplica o separación de escalas |
| K8 | La información pasiva es O(1) | Solo si la media no es informativa. En el pliegue calibrado con a, ν conocidas es ν²E[τ∧T]/σ² | Identidad con parada (Teorema 2). Ahí el sondeo solo informa sobre t_c **alargando la vida** |
| K9 | H_Kr ≍ (σ² log(1/σ))^{2/3} siempre | Válido solo en ruido fuerte. En unidades canónicas hace falta ε > √(4π ln2) ≈ 2.95 | z_Kr = [(3ε²/8) ln(ε²/(4π ln 2))]^{2/3}; FP: 19.5 frente a 20.3 (ε=10) |
| K10 | Intervalo [2025, 2095] de Ditlevsen–Ditlevsen | Hay una Author Correction (2025) que cambia la estimación en 8 años | No se usa; se emplean parámetros del preprint, identificados como tales |
| K11 | «Esquema discreto exacto» = Euler explícito preserva el orden | El mapa x ↦ x + Δ(μ−ax²) deja de ser monótono para x > 1/(2aΔ) | Flujo de Riccati exacto + ruido, o hipótesis explícita de región |
| K12 | Primeras versiones de SAFE-PROBE-OED | v1 repartía energía por bloques con pulsos fijos; v2 tomaba el presupuesto restante como el máximo entre réplicas (gastaba 1.7 de 10); la alternancia quedaba en óptimos locales | Horizonte móvil con ascenso amortiguado |
| K13 | Seguridad del sondeo unilateral en general | En tridente simétrico y Hopf subcríticos **aumenta** el escape | Teorema restringido a pliegues de orientación conocida |
| K14 | El interés del sondeo es fechar t_c | Con X calibrada, μ entra en la deriva sin acoplarse a u | El sondeo identifica la **resiliencia** κ(T), no la fecha |
| K15 | (Nuestra, Fase 1) «Con línea base arbitraria ningún sondeo aporta nada» | Falsa para sondeos aleatorizados o con realimentación: la línea base se fija antes del sorteo y solo absorbe E[X_t] | Ley de la varianza total (4C): KL mínima = (1/2σ²)∫(δκ)²Var(X_t)dt. MC: 0.39 (determinista, cualquier amplitud) frente a 2.88 (encendido/apagado seguro) y 10.3 (signo aleatorio) |

## Incidencias numéricas

- `exp1a` se cayó tras 22 min por sobresuscripción de hilos BLAS y cuadratura anidada; ahora usa formas cerradas (≈10 s).
- Una probabilidad de escape de −0.0024 en Fokker–Planck era oscilación de Crank–Nicolson tras saltos del sondeo; se añadió amortiguación de Rannacher.
- Φ(m) para m ≤ 1e-4 era inexacta en la primera formulación; se reescaló.
- **K16** (nuestra, detectada en el ensayo de la Fase 4). El intervalo certificado de q(t) se obtenía con una iteración de punto fijo que da una aproximación
  *interior* al rango sobre el elipsoide: fallaba hasta en el 14 % de las trayectorias con α = 0.05. La región de confianza era correcta; su proyección, no.
  Ahora se usa la cota dual (S-lema), exterior para todo multiplicador, con prueba de regresión. Las anchuras de `exp1e` anteriores eran optimistas.
- **K17**. El factor 2 del precio de la seguridad (4D) es un resultado **lineal**. En el pliegue no lineal y con pulsos grandes, el sondeo seguro empuja hacia una
  zona más rígida y satura, mientras que el que empuja hacia el pliegue gana información: el cociente supera 2. Se preregistra como N4.
- **K18** (nuestra, detectada al cerrar la Fase 5). El borrador llamaba «mejor máscara» a la de η = (λ−κ)+ϱ. Solo minimiza la tasa asintóticamente (κ → λ): en κ = 0.3λ
  la tasa es 0.0406 y el mínimo numérico 0.0386. El teorema era correcto; se corrigieron la figura y el texto.
- **Datos reales.** El primer pase con ERSSTv5 decía lo contrario que HadISST1 (κ creciente). Era un fallo mío: tres descargas mensuales (05, 10 y 11 de 1946) quedaron
  truncadas al vencer el tiempo y una daba una media global de 2.4 °C. Se contrastó el tamaño de los 1883 archivos con el servidor, se descartó ese pase y se
  repitió; ahora el código aborta si la media global da un salto imposible. En junio de 1871 el archivo original trae 21 celdas a más de 33 °C (hasta 42 °C) entre 12–30° N y 36–60° E, los mares que rodean Arabia: no se tocó.
- **Precisión de la serie publicada.** El análisis lee `data/sst_monthly_means.csv` (10 cifras). Frente al cálculo con doble precisión solo cambian valores pegados a cero (κ_T ≈ 0 y los
  límites inferiores de H), donde la verosimilitud es plana; ninguna cifra del manuscrito ni de `REAL_DATA_RESULTS.md` cambia.
