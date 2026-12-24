# TIPPING-OED — Teoría

Etiquetas: `[DEM]` demostrado aquí; `[LEAN]` además verificado en Lean (ver `LEAN_STATUS.md`); `[ARB]` número certificado con
bolas; `[NUM]` numérico; `[CONOCIDO]` resultado ajeno, atribuido. Cada forma cerrada se contrastó **antes** de demostrarla
(`experiments/phase2/check_theory.py`, `check_randomised.py`).

## 0. Marco

### 0.1 Modelos

- **Pliegue**: dX = (μ(t) − aX² + u)dt + σdW, a > 0, σ > 0. Rampa lineal: μ(t) = ν(t_c − t), ν > 0. Puede explotar a −∞ en un
  tiempo ζ; nunca a +∞. Unidades canónicas k = (aν)^{1/3}, z = k(t_c − t), ε = σ√(a/ν).
- **Modelo lineal sin tendencia**: dY = −κ(t)Y dt + σdW, con q = κ². En el pliegue cuasi-estático q = 4aμ.
- Un **sondeo** u es un proceso no anticipativo; puede depender del pasado observado y de una aleatorización independiente de W,
  conocida por el observador.

### 0.2 Proposición 0 (Girsanov con explosión) `[DEM]`

Sean P₁, P₂ las leyes de dX = (b_i(t,X) + u)dt + σdW, con b_i localmente Lipschitz en x y localmente acotadas, el mismo σ, el
mismo sondeo y la misma ley inicial. Sean τ_R = inf{t : |X_t| ≥ R}, ζ = lim τ_R y 𝓖 = σ(⋃_R 𝓕_{T∧τ_R}). Entonces

  KL(P₁‖P₂ ; 𝓖) = (1/2σ²) E₁ ∫₀^{T∧ζ} (b₁−b₂)²(t,X_t) dt ∈ [0,∞].

*Demostración.* Sea b_i^R(t,x) = b_i(t, (x∧R)∨(−R)), acotada en [0,T]. Para esas derivas la diferencia es acotada, Novikov se cumple
y log dP₁^R/dP₂^R = σ^{-1}∫(b₁^R−b₂^R)dW¹ + (1/2σ²)∫(b₁^R−b₂^R)²dt; el término u se cancela. Por unicidad en ley hasta τ_R,
P_i = P_i^R sobre 𝓕_{T∧τ_R}. La integral estocástica parada en T∧τ_R tiene integrando acotado, luego esperanza nula, y
KL(P₁‖P₂;𝓕_{T∧τ_R}) = (1/2σ²)E₁∫₀^{T∧τ_R}(b₁−b₂)²dt. Al crecer R, el lado derecho converge por convergencia monótona; el
izquierdo converge a la KL sobre 𝓖 porque la divergencia es continua a lo largo de σ-álgebras crecientes. ∎

*Novikov global no se usa en ningún momento.* Si las leyes iniciales difieren se suma KL(π₁‖π₂) (regla de la cadena).

**Corolario 0.1.** En el modelo lineal, KL(P₁‖P₂) = KL₀ + ½∫₀^T(κ₁−κ₂)²ṽ₁dt con ṽ₁ = E₁Y²/σ², que satisface ṽ₁' = 1 − 2κ₁ṽ₁:
**σ se cancela**. La misma cancelación vale para el esquema discreto Y_{n+1} = Y_n − κ_nΔY_n + σ√Δ ξ_n. `[DEM][LEAN: parte algebraica]`
En el fondo es la invariancia de escala de la familia gaussiana `[CONOCIDO]`; no se reclama.

**Lema 0.2.** Si κ > 0 es no creciente, absolutamente continua, y ṽ(0) ≤ 1/(2κ(0)), entonces ṽ(t) ≤ 1/(2κ(t)).
*Dem.* w = 1/(2κ) cumple w' ≥ 0 = 1 − 2κw. Luego (w−ṽ)' ≥ −2κ(w−ṽ) y (w−ṽ)(0) ≥ 0. ∎

---

## 1. Teorema 1 — Pliegue frente a meseta

Sea 𝓠(M) el conjunto de q ∈ W^{2,∞}_{loc}[0,∞) con |q''| ≤ M. En el presente T: q_T = q(T) > 0, q'(T) = −r < 0. Definimos

  H = q_T/r (horizonte por extrapolación lineal),  **m = MH/r = Mq_T/r²**.

M·H es cuánto puede variar el ritmo r de la rampa durante H; m es ese cambio como fracción de r.

### 1A. Regla del 50 % `[DEM][LEAN: núcleo algebraico]`

(i) Existe una prolongación en 𝓠(M) con q ≥ 0 en [T,∞) ⟺ **m ≥ ½**; con q ≥ q_min ⟺ r² ≤ 2M(q_T − q_min).
(ii) El conjunto de tiempos T+h de primer cero de las prolongaciones es h ∈ [H₋, H₊] (con extremo derecho +∞ abierto si m > ½),

  H₋ = H(√(1+2m) − 1)/m,  H₊ = H(1 − √(1−2m))/m si m ≤ ½.

(iii) Sea el modelo cualquiera en el que q(·) entra de forma no anticipativa (lineal o pliegue no lineal), con cualquier σ, cualquier
T y **cualquier sondeo en [0,T]**. Si m ≥ ½, hay un futuro con colapso y otro sin él cuyas leyes sobre 𝓕_T son idénticas (KL = 0): todo
criterio basado en 𝓕_T tiene suma de errores ≥ 1.
(iv) Todo conjunto de confianza Ĉ(𝓕_T) para el tiempo de colapso (con valor ∞ si no lo hay), de cobertura ≥ 1−α sobre la clase,
cumple E|Ĉ ∩ [T+H₋, T+H₊]| ≥ (1−α)(H₊ − H₋), y si m ≥ ½, P(∞ ∈ Ĉ) ≥ 1−α.

*Demostración.* Taylor: q_T − rs − Ms²/2 ≤ q(T+s) ≤ q_T − rs + Ms²/2. (i) La cota superior tiene mínimo q_T − r²/(2M) en s = r/M: si es
< q_min no hay prolongación. Si no, sirve q'' = M hasta s = r/M y constante después. (ii) H₋ es la raíz positiva de la cota inferior y
H₊ la menor de la superior, si existe (r² ≥ 2Mq_T). Con q'' ≡ c, c ∈ [−M,M], el primer cero es continuo en c y recorre todo el intervalo
(para c > r²/(2q_T) no hay cero; al acercarse por debajo el primer cero tiende a 2H, y los tiempos mayores cuando m > ½ se obtienen con
q'' = c₁ ∈ (r²/2q_T, M] hasta un nivel positivo con pendiente nula, constante durante el tiempo deseado y luego descenso). (iii) Las dos
curvas coinciden en [0,T] y el sondeo en [0,T] no ve el futuro: las leyes en 𝓕_T son la misma, y para todo suceso A, P(A) + P(Aᶜ) = 1.
(iv) Bajo la ley común P, P(T+h ∈ Ĉ) ≥ 1−α para cada h alcanzable; integrar en h y usar Fubini. ∎

*Lectura.* Un colapso no es certificable si la clase admite que el ritmo de la rampa cambie un 50 % o más antes de la fecha extrapolada.
No es una afirmación sobre estimadores concretos: es ausencia de información.

### 1B. Régimen m < ½: potencia exacta `[DEM]`

Ahora la meseta debe apartarse en el pasado. Nula: q₀(t) = r(t_c−t) en [0,T], modelo lineal, ley inicial común con varianza
≤ σ²/(2κ₀(0)). Sea N = κ₀(T)H (memorias restantes). Escribimos τ = (T−t)/H y q₁ = q_T(1+τ+d(τ)).

**Lema 1.1.** q₁ ∈ 𝓠(M), q₁ ≥ 0 y prolongable sin cruzar 0 ⟺ |d''| ≤ m, 1+τ+d ≥ 0, (1+d'(0))₊² ≤ 2m(1+d(0)).
*Dem.* Cambio de variable y 1A(i) con r₁ = r(1+d'(0)). ∎

**Teorema 1B.** (a) *(cota superior)* Para 0 < m < ½ existe una meseta admisible con

  KL(P₀‖P₁) ≤ N · (C₁/4) · (1−√(2m))^{7/2} m^{−3/2},  C₁ = ∫₀^{1+√2} g²y^{−3/2}dy = 0.43181 `[ARB]`.

En consecuencia, para decidir con error total ≤ 10 % hace falta KL ≥ ln 5 y por tanto N ≥ 4 ln5 · m^{3/2}/(C₁(1−√(2m))^{7/2}).
(b) *(el exponente es óptimo)* Si m ≤ 1/32, N ≥ 1 y T ≥ H/(4m) con inicio estacionario, **toda** meseta admisible cumple
KL(P₀‖P₁) ≥ c·N·m^{−3/2} con c > 0 universal.
(c) *(caminos mejores, certificados)* Con el camino de tres tramos de `explicit.bang_path`, KL ≤ N·Φ̂(m), con Φ̂ en
`results/arb_certificates.json`.

*Demostración de (a).* Por 0.1 y 0.2, KL ≤ ∫(√q₁−√q₀)²/(4√q₀)dt = N∫(√(x+d)−√x)²/(4√x)dτ con x = 1+τ. Como
√(x+d)+√x ≥ √x, (√(x+d)−√x)² ≤ d²/x y KL ≤ (N/4)∫d²x^{−3/2}dτ. Sea p = 1−√(2m) ∈ (0,1) y d(τ) = (p²/m)g(mτ/p),
g(y) = −y+y²/2 en [0,1+1/√2], g(y) = −(1+√2−y)²/2 en [1+1/√2, 1+√2], g = 0 después. En y₁ = 1+1/√2 ambos tramos dan g = −1/4 y
g' = 1/√2: g ∈ C^{1,1}, |g''| ≤ 1, |d''| ≤ m. En 0: d(0) = 0, 1+d'(0) = 1−p = √(2m): se cumple el Lema 1.1 con igualdad. Positividad: en el
primer tramo 1+τ+d = 1+(1−p)τ+mτ²/2 > 0; en el segundo |d| ≤ p²/(4m) < τ. Finalmente x^{−3/2} ≤ τ^{−3/2} y el cambio y = mτ/p dan
∫d²x^{−3/2} ≤ p^{7/2}m^{−3/2}C₁. La cota de errores es Bretagnolle–Huber `[CONOCIDO]`: p₁+p₂ ≥ ½e^{−KL}. ∎

*Demostración de (b).* **Varianza por abajo.** Prolongando κ₀ constante a t < 0, para s = (1+τ)H se tiene κ₀ ≤ √2κ₀(t) en [t−s,t], luego
ṽ₀(t) ≥ ∫₀^s e^{−2√2κ₀(t)y}dy ≥ (1−e^{−2√2})/(2√2κ₀(t)), pues κ₀(t)s = N(1+τ)^{3/2} ≥ 1. Así
KL ≥ (c₁/4)N∫(√(x+d)−√x)²x^{−1/2}dτ, c₁ = (1−e^{−2√2})/√2. **Integrando.** Si d ≤ 3x, (√(x+d)−√x)² ≥ d²/(9x); si d > 3x,
√(x+d) ≥ 2√x y (√(x+d)−√x)² ≥ (x+d)/4 ≥ x. Con s = mτ y D(s) = m·d(s/m), |D''| ≤ 1 y, para s ≤ ¼, m+s < 0.29 < 1:

  KL ≥ (c₁/4) N m^{−3/2} ∫₀^{1/4} f(s)ds,  f(s) = min(D²/9, √s).

**Dicotomía.** Si 1+d(0) ≥ 1/(8m), entonces D(0) ≥ 1/8−m ≥ 3/32. Si no, 2m(1+d(0)) < ¼, luego 1+d'(0) < ½ y D'(0) < −½.
*Caso 1.* |D(0)−2D(h)+D(2h)| ≤ h² ≤ 1/64 para h ≤ 1/8, luego 2|D(h)|+|D(2h)| ≥ 5/64 y max(|D(h)|,|D(2h)|) ≥ 5/192.
*Caso 2.* |D(2h)−D(h)−hD'(0)| ≤ 3h²/2, luego |D(h)|+|D(2h)| ≥ h/2−3h²/2 ≥ h/4 para h ≤ 1/6 y el máximo es ≥ h/8.
En ambos casos, para h ≤ 1/8, f(h)+f(2h) ≥ min(c₂h², √h) con c₂ > 0 universal. Como
∫₀^{1/8}(f(h)+f(2h))dh ≤ (3/2)∫₀^{1/4}f, la integral está acotada por debajo por una constante universal positiva. ∎

*Alcance.* 1B es sobre el modelo lineal sin tendencia, es decir, sobre la información de las **fluctuaciones**. El Teorema 4C explica por qué
es la cantidad pertinente cuando la línea base se desconoce. (b) acota la KL, no construye un test.

---

## 2. Teorema 2 — Techo de información

### 2A. Solución lenta y varianza `[CONOCIDO, con demostración]`

En unidades canónicas (z decrece a velocidad 1) la solución lenta es la única de −ξ' = z − ξ² positiva para z grande:
**ξ̄(z) = −Ai'(z)/Ai(z)**; ξ̄' = ξ̄² − z. La tasa de recuperación es κ = 2kξ̄(z) y la varianza linealizada, en unidades ε²,
V(z) = ∫_z^∞ Ai(x)⁴dx / Ai(z)⁴ (Peters, Le Berre y Pomeau 2012). *Dem.* V' = 4ξ̄V − 1 y ∫_z^x ξ̄ = −ln(Ai(x)/Ai(z)). ∎
En unidades físicas, Var X = σ²(aν)^{−1/3}V(z).

**Proposición 2.1.** ∫₀^∞Ai⁴ = ln3/(24π²), luego **V(0) = ln3/(24π²Ai(0)⁴) = 0.2919327…** `[DEM][ARB]`
(El valor de la integral se atribuye a la literatura de momentos de Airy, p. ej. Laurenzi 1993, *pendiente de cotejo en original*.
Damos demostración propia.)

*Demostración.* Ai(x) = (2πi)^{−1}∫_{Re s=c}e^{s³/3−xs}ds, c > 0, absolutamente convergente (|e^{s³/3}| = e^{c³/3−c(Im s)²}). Por Fubini,
con S = Σs_i, ∫₀^∞Ai⁴ = (2πi)^{−4}∫e^{Σs_i³/3}S^{−1}d⁴s. Sean p = s₁+s₂−S/2, q = s₁+s₃−S/2, w = s₁+s₄−S/2 (imaginarios puros). Se tiene
Σs_i³ = S³/16 + (3S/4)(p²+q²+w²) + 3pqw y |∂(S,p,q,w)/∂s| = 2. Con p = ix, q = iy, w = iv:

  ∫₀^∞Ai⁴ = (1/(2(2π)⁴i)) ∫_{Re S=4c} e^{S³/48} S^{−1} 𝒢(S) dS,  𝒢(S) = ∭exp(−S(x²+y²+v²)/4 − ixyv).

Integrando en v y en y (gaussianas, Re S > 0), y usando ∫₀^∞e^{−bR²}(c²+R²)^{−1/2}dR = ½e^{bc²/2}K₀(bc²/2) con R = 2x, b = S/16, c = S:
𝒢(S) = 2πe^{S³/32}K₀(S³/32), primero para S > 0 y luego en Re S > 0 por prolongación analítica. Con ζ = S³/32, dS/S = dζ/(3ζ):

  ∫₀^∞Ai⁴ = (1/(16π³)) · (1/3i)∫ e^{5ζ/3}K₀(ζ)dζ/ζ.

El integrando es O(|ζ|^{−3/2}e^{2 Re ζ/3}) para |arg ζ| < 3π/2, así que el contorno se deforma a arg ζ = ±π más un arco de radio ρ. Como
K₀(ye^{iπ})−K₀(ye^{−iπ}) = −2πiI₀(y), rayos y arco dan −(2π/3)[∫_ρ^∞e^{−5y/3}I₀(y)dy/y + ln(ρ/2)+γ] + o(1). Ahora
∫_ρ^∞e^{−Ay}I₀(y)dy/y = −lnρ − γ − ln((A+√(A²−1))/2) + o(1) (derivar en A: −1/√(A²−1); fijar la constante con A → ∞). Con A = 5/3,
√(A²−1) = 4/3 y A+√(A²−1) = 3: el corchete vale −ln3. Total: (1/(16π³))(2π/3)ln3. ∎

### 2B. Información en el pliegue `[DEM]`

**Definición.** *Experimento de fluctuaciones*: se observa el OU de tasa κ(t) = 2kξ̄(k(t_c−t)) y ruido σ (lo que queda tras quitar la
tendencia, a primer orden en ε), con (a,ν) conocidos, desde el pasado remoto hasta t_c − z/k.

**Teorema 2B.** La información de Fisher sobre t_c es **k²J_A(z)**, J_A(z) = ∫_z^∞4ξ̄'(x)²V(x)dx, y:
(i) J_A es finita para todo z ≥ 0; **J_A(0) = 0.60335…** `[ARB]`: ni en el propio pliegue hay divergencia.
(ii) Para z > 0: 1/(2√z) − 11/(64z²) ≤ J_A(z) ≤ 1/(2√z); se recupera I ≃ κ_T/(4H) lejos del pliegue.
(iii) z²J_A(z) = 1 tiene una única raíz z* = 1.7137 `[ARB]`. Por Cramér–Rao, ningún estimador insesgado basado en fluctuaciones tiene error
relativo sd(t̂_c)/H < 1 si **H ≤ z\*(aν)^{−1/3}**.

*Demostración.* ∂κ/∂t_c = 2k²ξ̄', ṽ = V/k, dt = dz/k, y la información es ∫(∂κ)²ṽdt (Corolario 0.1 a segundo orden). **Cotas.**
(1) ξ̄' > 0: ξ̄'' = 2ξ̄ξ̄'−1; si ξ̄'(z₀) ≤ 0 entonces ξ̄'' ≤ −1 mientras ξ̄' ≤ 0, lo que persiste, y ξ̄ → −∞, imposible porque ξ̄ > 0. Luego
ξ̄ > √z. (2) ξ̄'' ≤ 0, es decir ξ̄' ≤ 1/(2ξ̄): si 2ξ̄ξ̄' > 1 en z₀, ξ̄' crece desde ahí y no tiende a 0, contra ξ̄' = ξ̄²−z → 0.
(3) ξ̄'' ≥ −ξ̄'²/ξ̄: sea h = ξ̄''+ξ̄'²/ξ̄; ξ̄''' = 2ξ̄h. Si h(z₀) < 0, h' = 2ξ̄h+2ξ̄'ξ̄''/ξ̄−ξ̄'³/ξ̄² < 0, h sigue negativa, ξ̄'' es negativa y
decreciente y ξ̄' → −∞, contra (1). Luego ξ̄' ≥ (1/2ξ̄)(1−1/(4ξ̄³)). (4) V ≤ 1/(4ξ̄): V' = 4ξ̄V−1 y V' > 0 en un punto implicaría
V'' = 4ξ̄'V+4ξ̄V' > 0 después y V creciente no acotada, contra V → 0. (5) V' ≥ −ξ̄'V/ξ̄: igual que (3), con g = V'+ξ̄'V/ξ̄, V'' = 4ξ̄g y
(ξ̄'/ξ̄)' ≤ 0. Luego V ≥ (1/4ξ̄)(1−1/(8ξ̄³)). Con (2) y (4), 4ξ̄'²V ≤ 1/(4ξ̄³) ≤ 1/(4z^{3/2}): (i) y la cota superior de (ii). Con (3), (5) y
ξ̄² ≤ z+1/(2√z), 4ξ̄'²V ≥ ¼z^{−3/2}(1−(11/8)z^{−3/2}); integrar. *(Convexidad, usada en el certificado.)* Por (3) ξ̄''' = 2ξ̄h ≥ 0 y por (5) V'' = 4ξ̄g ≥ 0: ξ̄' y V son positivas,
decrecientes y convexas, luego 4ξ̄'²V también; trapecio y punto medio la encierran. (iii) En z ≤ 1, z²J_A ≤ J_A(0) < 1. En z ≥ 1,
(z²J_A)' = z(2J_A−4zξ̄'²V) ≥ z(1/√z−11/(32z²)−1/(4√z)) > 0, y z²J_A ~ z^{3/2}/2 → ∞. ∎

### 2C. Sustituto κ = c√(t_c−t): techo de varianza y divergencia logarítmica espuria `[DEM][LEAN: el techo]`

Con h = c^{2/3}(t_c−t): Var = σ²c^{−2/3}w(h), w(h) = ∫_h^∞exp(−(4/3)(x^{3/2}−h^{3/2}))dx, w(0) = w₀ = (3/4)^{2/3}Γ(5/3); y la información
sobre t_c es (c^{4/3}/4)J(h), J(h) = ∫_h^∞w dx/x, con

  J(h) = w₀[ln(1/h) + C] + o(1),  **C = (2/3)(π/√3 − γ_E − ln(4/3)) = 0.632601…**

*Demostración.* La sustitución es directa. Con y = x^{3/2}, P = h^{3/2}: w = (2/3)∫₀^∞(P+Q)^{−1/3}e^{−4Q/3}dQ. Transformada de Mellin, α = 2s/3 ∈ (0,1/3):
∫₀^∞h^{s−1}w dh = (4/9)(Γ(α)Γ(1/3−α)/Γ(1/3))Γ(α+2/3)(3/4)^{α+2/3} = w₀[1/s+(2/3)(−γ−ψ(1/3)+ψ(2/3)+ln(3/4))]+O(s), y ψ(2/3)−ψ(1/3) = π cot(π/3).
Como w−w₀ = O(h) en 0 y w es integrable frente a dx/x en ∞, la parte finita en s = 0 es lim[J(h)+w₀ln h]. ∎

**Corolario 2D (sesgo del sustituto).** Con c = 2√(aν), el sustituto sobrestima la varianza en el pliegue por el factor universal
(3/8)^{2/3}Γ(5/3)·24π²Ai(0)⁴/ln3 = **1.60806…** `[ARB]` y predice información infinita donde la hay finita. *Causa*: ∂κ/∂t_c ~ (t_c−t)^{−1/2}
solo en el sustituto.

**Proposición 2E (régimen cuasi-estacionario)** `[DEM][LEAN]`. Con ṽ = 1/(2κ), registro de longitud T y h = √(H/t_c):
I_{tt} = κ_T/(4H)·(1−h); con c desconocida, I_{tt}−I_{tc}²/I_{cc} = κ_T/(4H)·(1−h)³/(1+h+h²).
*Dem.* I_{tt} = (c/4)(H^{−1/2}−t_c^{−1/2}), I_{tc} = (√t_c−√H)/2, I_{cc} = (t_c^{3/2}−H^{3/2})/(3c). Con A = √t_c, B = √H:
(c/4)(A−B)[1/(AB) − 3/(A²+AB+B²)] = (c/4)(A−B)³/(AB(A²+AB+B²)). ∎

### 2F. Pliegue calibrado completo `[DEM]`

Si X se observa en coordenadas absolutas y (a,ν) son conocidos, la Proposición 0 da KL(t_c‖t_c+δ) = ν²δ²E[T∧ζ]/(2σ²): la información sobre t_c es
exactamente **ν²E[T∧ζ]/σ²** (T medido desde el inicio). El sondeo no aparece salvo a través de la supervivencia E[T∧ζ].

---

## 3. Teorema 3 — Enmascaramiento no normal

Máscara: Z' = −λ₁Z+γW+σẆ₁, W' = −λ₂W+sẆ₂, con λ₁, λ₂ > 0; solo se observa Z. Su densidad espectral es
σ²(ω²+η²)/((ω²+λ₁²)(ω²+λ₂²)), η² = λ₂²+γ²s²/σ² ≥ λ₂². Resiliencia de la máscara: min(λ₁,λ₂).

### 3A. Máscara exacta de varianza `[DEM][LEAN: identidad]`

Sea κ ∈ C[0,T], κ(t) < λ, y v la varianza del OU con tasa κ, v(0) = σ²/(2κ(0)), κ(0) > 0. Con λ₁ = λ₂ = λ, s = 1 y
γ(t) = (λ−κ)v/√P, donde P' = −4λP+(λ−κ)v/λ, P(0) = (λ−κ(0))v(0)/(4λ²), se tiene E Z(t)² = v(t) para todo t, con los **autovalores
congelados constantes e iguales a −λ**.
*Demostración.* r = E W² = 1/(2λ). Con p = E ZW = √P: p' = −2λp+γr ⟺ P' = −4λP+2rγp, y γp = (λ−κ)v. Además
(E Z²)' = −2λE Z²+2γp+σ² tiene a v como solución: −2λv+2(λ−κ)v+σ² = −2κv+σ². P > 0 porque P(0) > 0 y el forzamiento es > 0. La
covarianza inicial es admisible: P(0) ≤ v(0)/(2λ) ⟺ λ−κ(0) ≤ 2λ. ∎

La varianza (en todo instante, no solo asintóticamente) no distingue pérdida de resiliencia de un sistema resiliente no normal. Que la no
normalidad puede fingir una bifurcación es `[CONOCIDO]` (Troude, Lera, Wu y Sornette 2026); lo nuestro es la igualdad exacta y la tasa.

### 3B. Obstrucción a igualar también la autocorrelación `[DEM][LEAN: (i) polos distintos; (ii) suficiencia]`

(i) Si OU(κ) y una máscara estacionaria con el mismo σ y polos λ₁, λ₂ > κ tienen la misma varianza, entonces ρ_máscara(Δ) < e^{−κΔ} para **todo** Δ > 0.
(ii) Si solo hay muestras a paso Δ y σ es libre, dentro de la familia λ₁ = λ₂ = λ se pueden igualar varianza y lag-1 ⟺ **e^{−κΔ} < e^{−λΔ}(1+λΔ)**.
*Demostración.* (i) D(Δ) = C_máscara−C_OU es combinación de e^{−λ₁Δ}, e^{−λ₂Δ} (o Δe^{−λΔ}) y e^{−κΔ}, este con coeficiente −v. D(0) = 0 y
D'(0⁺) = −σ²/2+σ²/2 = 0: cero doble. Una suma no nula de tres de esas funciones tiene a lo sumo dos ceros reales con multiplicidad (sistema de
Chebyshev). Luego D no se anula en Δ > 0, y su signo es el del término dominante en ∞, −ve^{−κΔ} < 0. (ii)
ρ_η(Δ) = e^{−λΔ}(1+λΔ(η²−λ²)/(η²+λ²)), η ∈ [λ,∞), recorre [e^{−λΔ}, e^{−λΔ}(1+λΔ)); la varianza se ajusta con σ. ∎

### 3C. Tasa de información y ley cuártica `[DEM][LEAN: álgebra]`

Observando Z en continuo con σ común, la KL de OU(κ) frente a la máscara crece a razón

  𝓡 = (A²ηκ + B²)/(4ηκ(η+κ)),  A = λ₁+λ₂−η−κ, B = λ₁λ₂−ηκ.

(i) 𝓡 ≥ (λ₁−κ)²(λ₂−κ)²/(4κ(η+κ)²). (ii) Para λ₁ = λ₂ = λ y η = (λ−κ)+ϱ, ϱ = √((λ−κ)²+λ²), hay igualdad: 𝓡 = (λ−κ)⁴/(4κ(λ+ϱ)²).
(iii) Sobre todas las máscaras con λ₁,λ₂ ≥ λ₀ > κ: 𝓡 ≥ min{λ₀/4, (λ₀−κ)⁴/(4κ(4λ₀+κ)²)}, y cuando κ → λ₀, inf 𝓡 = (1+o(1))(λ₀−κ)⁴/(16λ₀³).

*Demostración.* Innovaciones estacionarias de la máscara: ((s+λ₁)(s+λ₂)/(s+η))Z, y el cociente es s+(λ₁+λ₂−η)+R/(s+η), R = (λ₁−η)(λ₂−η) = B−ηA.
Bajo OU(κ) la diferencia de derivas es AZ+RY, con Y' = −ηY+Z. E Z² = σ²/2κ, E ZY = σ²/(2κ(κ+η)), E Y² = E ZY/η. Por Girsanov con la filtración
observada (teorema de innovaciones `[CONOCIDO]`; el filtro de Kalman–Bucy converge exponencialmente a su régimen, luego la tasa es la estacionaria),
𝓡 = E(AZ+RY)²/(2σ²) = [A²η(κ+η)+2ARη+R²]/(4κη(κ+η)), y R = B−ηA lo reduce a la fórmula. (i) (λ₁−κ)(λ₂−κ) = B−κA, y por Cauchy–Schwarz
(B−κA)² ≤ (B²+ηκA²)(1+κ/η). (ii) Igualdad ⟺ ηA = −B ⟺ η²−2(λ−κ)η−λ² = 0; y η+κ = λ+ϱ. (iii) Si η ≤ 2(λ₁+λ₂), (i) da
√(4κ𝓡) ≥ (λ₁−κ)(λ₂−κ)/(2λ₁+2λ₂+κ), creciente en λ₁ y en λ₂. Si η > 2(λ₁+λ₂), −A ≥ (η+κ)/2 y 𝓡 ≥ A²/(4(η+κ)) ≥ (η+κ)/16 ≥ λ₀/4. Asintótica: en
máscaras con 𝓡 ≤ (λ₀−κ)⁴/(16λ₀³)(1+o(1)), A²/(4(η+κ)) ≤ 𝓡 fuerza η+κ = (λ₁+λ₂)(1+o(1)), y (i) con la misma monotonía da la cota inferior; (ii) la alcanza. ∎

Un OU de tasa λ₀ se distingue de OU(κ) a razón (λ₀−κ)²/(4κ): la máscara cambia un orden cuadrático por uno **cuártico**. Para κ → 0 la
tasa no tiende a 0: cerca del pliegue la máscara se rompe sola.

### 3D. El sondeo la rompe a orden cuadrático `[DEM]`

Con línea base conocida y sondeo determinista u que actúa sobre Z, la KL adicional es
(1/2σ²)∥𝓛u∥², 𝓛(s) = (λ₁−κ)(s+λ₂)/((s+η)(s+κ)). Para u₀ constante, por unidad de tiempo: u₀²(λ₁−κ)²λ₂²/(2σ²η²κ²).
*Demostración.* La innovación de la máscara es ((s+λ₁)(s+λ₂)/(s+η))(Z−u/(s+λ₁)); bajo OU(κ) la media de Z es u/(s+κ). ∎

---

## 4. Teorema 4 — Sondeo seguro

### 4A. Seguridad por comparación `[DEM][LEAN: versión discreta y continua]`

Sean X⁰ y X^u soluciones de dX = (f(t,X)+u)dt+σdW, f localmente Lipschitz en x, con el mismo W y el mismo dato inicial, y u ≥ 0 no anticipativo,
localmente integrable. Entonces X^u ≥ X⁰ hasta la primera explosión y, para todo nivel L, τ_L(X^u) ≥ τ_L(X⁰) y ζ^u ≥ ζ⁰ (explosiones a −∞).
*Demostración.* D = X^u−X⁰ no tiene parte browniana: D' = ℓ(t)D+u, ℓ = cociente incremental de f, localmente acotado. D(t) = ∫₀^t exp(∫_s^tℓ)u ds ≥ 0. ∎

*Alcance.* Protege frente a escapes **hacia abajo**. En el tridente subcrítico simétrico o en Hopf la salida puede ser por el otro lado y el sondeo
aumenta el riesgo `[NUM]`. Hay que conocer la orientación del pliegue.

### 4B. Con línea base conocida, la seguridad es gratis `[DEM][LEAN: finito]`

Modelo lineal dX = (−κ_θ(t)X+u)dt+σdW, θ ∈ ℝ^p, κ continua, E X₀ = 0. Sea K u(t) = ∫₀^te^{−∫_s^tκ}u(s)ds. Para u determinista,
M(u) = M(0)+σ^{−2}∫(∇κ)(∇κ)ᵀ(Ku)²dt. Entonces **M(|u|) ⪰ M(u)**. Para todo criterio creciente en el orden de Loewner (D, A, c, E, Schur) y toda
restricción que dependa solo de |u|, el supremo se alcanza (si se alcanza) en un sondeo u ≥ 0, seguro por 4A. Lo mismo vale para la KL entre dos
curvas κ₁, κ₂ cualesquiera.
*Demostración.* |Ku| ≤ K|u| porque el núcleo es > 0. ∎

Para p = 1 y energía fija, el óptimo es la autofunción principal de K*κ̇²K `[CONOCIDO: Mehra 1974]`; con κ̇ ≠ 0 c.t.p. es única y estrictamente positiva
en [0,T) (Jentzsch). Con κ y κ̇ constantes es sen(ω(T−t)), ω cot(ωT) = −κ, ω ∈ (π/2T, π/T), con ganancia κ̇²E/(σ²(κ²+ω²)).

**Pulsos** (κ constante, periodo P, duración d): su eficiencia respecto al sondeo constante de igual energía es
1 − 2sinh(κd/2)sinh(κ(P−d)/2)/(κd sinh(κP/2)): vale el ciclo de trabajo d/P si κP → 0 y ≈ κd/2 si κd ≪ 1 ≪ κP.
*Dem.* La media de m² en un periodo es (1/κ²)[d/P − (2/(κP))·sinh(κd/2)sinh(κ(P−d)/2)/sinh(κP/2)] resolviendo la EDO periódica a trozos; dividir por d/P. ∎

### 4C. Ley de la varianza total: qué informa con línea base desconocida `[DEM][LEAN: descomposición de varianza]`

dX = (h(t)+u−κ_θ(t)X)dt+σdW, con **h ∈ L²[0,T] desconocida** y u cualquier política no anticipativa (incluidas realimentación y aleatorización) con E₁∫₀^T(X²+u²)dt < ∞.
(La Proposición 0 se extiende a derivas h ∈ L² localizando además en ∫₀^th² y en ∫₀^tX².)

**Teorema 4C.** (i) min_{h₂} KL(P_{κ₁,h₁}‖P_{κ₂,h₂}) = (1/2σ²)∫₀^T(κ₁−κ₂)² **Var₁(X_t)** dt, con mínimo en h₂ = h₁+(κ₂−κ₁)E₁X_t. La información eficiente es
σ^{−2}∫κ̇²Var(X_t)dt. (ii) Si u es **determinista**, Var₁(X_t) no depende de u: ninguna energía ni forma mejora nada (la cota es la pasiva, y es independiente de σ).
(iii) Si u es **aleatorizado** con independencia de W, Var₁(X_t) = v₁(t)+Var((Ku)(t)). (iv) Con presupuesto de energía esperada E, el supremo de la
ganancia sobre políticas aleatorizadas en lazo abierto y seguras (u ≥ 0) es (E/σ²)λ₁(K*κ̇²K), el mismo que con línea base conocida; con energía ≤ E en
cada realización, está entre ¼ y 1 veces ese valor.
*Demostración.* (i) La diferencia de derivas es h₁−h₂−(κ₁−κ₂)X_t; en cada t el mínimo de E₁(c−(κ₁−κ₂)X_t)² sobre c es la varianza, y h₂ ∈ L² porque
E₁X² es integrable. La regla de la cadena elimina la aleatorización, cuya ley es común. Información eficiente: proyección de la función de puntuación
−σ^{−1}∫κ̇X dW sobre {σ^{−1}∫g dW : g ∈ L²}. (ii) X−EX resuelve la ecuación sin u ni h. (iii) Independencia. (iv) Cota superior:
Var(Ku) ≤ E(Ku)² y ⟨u,Gu⟩ ≤ λ₁‖u‖². Inferior: u = φ√(E/π) con probabilidad π y 0 en otro caso, φ ≥ 0 la autofunción: la ganancia es (1−π)λ₁E/σ², π → 0.
Con energía casi segura, π = ½ y amplitud φ√E da ¼. ∎

*Advertencias.* (iv) con π → 0 maximiza información media, no potencia: casi siempre no se sondea; los bloques encendido/apagado independientes evitan
ese extremo. En (i) h se fija **antes** de la aleatorización: es el principio del ensayo aleatorizado de Fisher. Un sondeo aleatorio de signo libre es
más eficiente, pero no seguro.

**Con gemelo de control** (dos réplicas con el mismo h, una con u determinista): la ganancia es (1/2σ²)∫κ̇²(Ku)²dt. *Dem.* min_c Σ_i(c−δκ m_i)² = δκ²m_u²/2. ∎

**No linealidad.** Para dX = (h+u+f(t,X;θ))dt+σdW la misma prueba da (1/2σ²)∫Var₁(f(·,X;θ₁)−f(·,X;θ₂))dt. En el pliegue, con f = −aX²,
Var(X²) ≃ 4m²v: un sondeo determinista que desplaza m sí informa sobre la curvatura, con ganancia de orden O(1) en σ, no 1/σ².

### 4D. Precio de la seguridad con línea base en dimensión finita `[DEM][LEAN]`

Si h ∈ 𝓗, dim 𝓗 < ∞, y u es determinista, la ganancia es σ^{−2}⟨u,Gu⟩ con G = (κ̇K)*P_𝓗^⊥(κ̇K) ⪰ 0 compacto (media de fondo absorbida por 𝓗). Entonces
(i) sup_{u≥0,‖u‖²≤E}⟨u,Gu⟩ ≥ **½**·sup_{‖u‖²≤E}⟨u,Gu⟩, y ½ es óptima en la clase de los G ⪰ 0;
(ii) sup_{0≤u≤U}⟨u,Gu⟩ ≥ **¼**·sup_{|u|≤U}⟨u,Gu⟩, con igualdad si G1 = 0.
*Demostración.* (i) φ = φ₊−φ₋ autofunción principal: λ₁ = ‖G^{½}φ₊−G^{½}φ₋‖² ≤ 2(‖G^{½}φ₊‖²+‖G^{½}φ₋‖²) ≤ 2max(R₊,R₋)(‖φ₊‖²+‖φ₋‖²). Óptima: G = ψ⊗ψ, ψ = (φ₁−φ₂)/√2 con φ₁,φ₂ ≥ 0
ortonormales de soporte disjunto. (ii) u = u₁−u₂, u₁ = (U+u)/2, u₂ = (U−u)/2 ∈ [0,U]: ⟨u,Gu⟩ ≤ (‖G^{½}u₁‖+‖G^{½}u₂‖)² ≤ 4max. Si G1 = 0, G^{½}u = G^{½}(u−U/2) y |u−U/2| ≤ U/2. ∎

*Alcance.* ½ y ¼ son resultados de **respuesta lineal**. En el pliegue no lineal, con sondeos grandes, el lado seguro es más rígido y satura; el
cociente de errores observado llega a 2.9 (K17, hipótesis N4 de `PHASE4_RESULTS.md`). `[NUM]`

---

## 5. Teorema 5 — Certificado secuencial

**Lema 5.0 (linealidad exacta).** Sea Z = X+b, con b sesgo constante desconocido y X el pliegue con rampa lineal. Entonces
dZ = (θ·f(t,Z)+u)dt+σdW, f = (1, t, Z, −Z²), θ = (νt_c−ab², −ν, 2ab, a), y q(t) = 4aμ(t) = 4θ₃(θ₀+θ₁t)+θ₂². *Dem.* Expandir. ∎

**Teorema 5** `[DEM][LEAN: tiempo discreto, mezcla finita]`. Sean θ* el parámetro verdadero, G_t = ∫₀^tffᵀ, s_t = ∫₀^tf(dZ−u ds), R ≻ 0, θ₀ fijo, V = R+G,
θ̂ = V^{−1}(s+Rθ₀). Para cualquier u no anticipativo,

  C_t = {θ : θᵀG_tθ−2θ·s_t+θ̂ᵀVθ̂−θ₀ᵀRθ₀ ≤ σ²(2ln(1/α)+ln(det V/det R))}

cumple P(∃t < ζ : θ* ∉ C_t) ≤ α. En particular vale en cualquier tiempo de parada, y para cualquier funcional: P(∃t: q(·) ∉ q(C_t)) ≤ α.
*Demostración.* ℓ_t(θ) = exp(σ^{−2}(θ·s_t−½θᵀG_tθ)). ℓ_t(θ)/ℓ_t(θ*) = exp(σ^{−1}∫(θ−θ*)·f dW−(1/2σ²)∫((θ−θ*)·f)²) es martingala local
positiva hasta ζ, luego supermartingala de valor inicial 1; su mezcla con N(θ₀,σ²R^{−1}) también (Tonelli). La integral gaussiana vale
√(det R/det V)·exp((θ̂ᵀVθ̂−θ₀ᵀRθ₀)/(2σ²))/ℓ_t(θ*). Desigualdad de Ville. ∎

El método (mezcla gaussiana y Ville) es `[CONOCIDO]` (de la Peña, Klass y Lai 2004; Abbasi-Yadkori, Pál y Szepesvári 2011). Lo propio es 5.0: sin linealizar
y con sesgo de sensor. El teorema vale igual para Z_{n+1} = Z_n+(θ·f_n+u_n)Δ+σ√Δ ξ_n, que es lo que usan los experimentos.

**Límite (T1 ∧ T5).** C_t certifica q en [0,T]; extender el certificado a t > T exige una clase para q. Con rampa exactamente lineal da un intervalo
para t_c; en 𝓠(M) con m ≥ ½ ningún certificado de colapso es posible (1A).

---

## 6. Qué se reclama

| Resultado | Estado |
|---|---|
| 1A regla del 50 %, 1B exponente m^{−3/2} | nuevo hasta donde alcanza `PRIORITY_AUDIT.md` |
| 2B finitud y 2C constante C, 2D sesgo 1.608 | nuevo; 2A y ∫Ai⁴ conocidos |
| 3A igualdad exacta, 3B, 3C ley cuártica | nuevo; el fenómeno es conocido |
| 4B monotonía de Loewner, 4C varianza total, 4D constantes ½ y ¼ | nuevo en este contexto; pruebas cortas; Mehra y Fisher atribuidos |
| 5 | aplicación; método conocido |
