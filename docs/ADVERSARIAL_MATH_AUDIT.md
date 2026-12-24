# Auditoría matemática adversaria (Fase 2)

Cada fila es un intento de romper una línea de `THEORY.md`. «Reparado» significa que el texto cambió; «resiste» que el ataque falla y por qué.

## A. Girsanov, Novikov y explosión

| Ataque | Resultado |
|---|---|
| Novikov para (a₁−a₂)X² es falso: X² no tiene momentos exponenciales y X explota en tiempo finito | **Resiste.** No se usa Novikov global. Derivas truncadas hasta τ_R (diferencia acotada), y paso al límite por convergencia monótona a la derecha y continuidad de la KL a lo largo de σ-álgebras crecientes a la izquierda |
| Las leyes P₁ y P₂ podrían no ser absolutamente continuas en 𝓖 | La identidad es en [0,∞]; si el lado derecho es finito, la KL es finita y hay continuidad absoluta de P₁ |
| ¿Se pierde información en el instante de explosión? | 𝓖 = ⋁𝓕_{T∧τ_R} contiene ζ∧T. Lo que ocurre después de ζ (reinyección) no se modela |
| El sondeo adaptativo cambia la medida | Es funcional del pasado observado, el mismo bajo ambas hipótesis; se cancela en b₁−b₂ |
| h ∈ L² no es localmente acotada (4C) | **Reparado**: localización adicional en ∫h² y ∫X², e hipótesis E₁∫(X²+u²) < ∞ |

## B. Teorema 1

| Ataque | Resultado |
|---|---|
| Con m > ½ y q''=c constante no se alcanzan tiempos de colapso > 2H | **Reparado** en (ii): meseta intermedia y descenso posterior |
| En m = ½ la meseta toca q = 0 | Se declara q ≥ 0 (no cruza). Para holgura q ≥ q_min hay condición propia |
| La cota (a) usa ṽ₀ ≤ 1/(2κ₀): falsa si el inicio tiene varianza mayor | Hipótesis explícita sobre la ley inicial (Lema 0.2) |
| (√(x+d)−√x)² ≤ d²/(4x) es falso para d < 0 | Correcto; por eso se usa d²/x, que vale siempre. La tabla certificada usa la expresión exacta |
| En (b), D puede oscilar para anular ∫D² | Es lo que excluye la dicotomía: segunda diferencia (caso 1) o primera (caso 2) |
| ¿(b) implica que se puede certificar con N ≍ m^{3/2}? | **No**, y el texto lo dice: es una cota de KL, no un test uniforme sobre la clase |
| 1B no trata la media del pliegue no lineal | Cierto; alcance declarado. Con línea base libre la media no informa (4C) |
| La clase 𝓠(M) la elige el analista | Cierto e inevitable: M debe declararse; m es el número que hay que reportar |

## C. Teorema 2

| Ataque | Resultado |
|---|---|
| Γ(5/3) no es el techo del pliegue | **Muerta la afirmación original** (K2) |
| La linealización falla cerca de z = 0 | A ε fijo sí. V y J_A son el límite ε → 0 condicionado a no escape (Berglund–Gentz); Fokker–Planck: +0.3 % en ε = 0.1, +1 % en 0.2, +4 % en 0.4 |
| ln 3: deformación de contorno con K₀ sobre su corte | K₀ se usa en la superficie de Riemann del logaritmo con \|arg ζ\| < 3π/2, donde vale K₀ ~ √(π/2ζ)e^{−ζ}. Comprobación independiente: integral directa en Arb coincide a 4·10⁻³² |
| J_A(0) es numérico | Certificado: 4ξ̄'²V es convexa y decreciente (demostrado), trapecio ≥ ∫ ≥ punto medio, con cola explícita |
| t_c con (a,ν) desconocidos | 2B los supone conocidos: es una cota **optimista**. 2E da el Schur en el caso cuasi-estacionario |
| «Horizonte» z* es un convenio | Sí: umbral de error relativo 1 para estimadores insesgados. No es un horizonte de detección |

## D. Teorema 3

| Ataque | Resultado |
|---|---|
| γ(t) singular si P(0) = 0 | Se toma P(0) > 0 estacionario; covarianza inicial admisible comprobada |
| La máscara exige acoplo γ grande cuando κ → 0 | Cierto, y por eso la tasa de KL crece: se reporta como ruptura natural |
| Tasa con filtro no estacionario | El filtro converge exponencialmente (polos −η, −λ₂); no cambia la tasa. La KL a T finito se calcula con el filtro exacto |
| Autovalor doble: ¿es genérico? | 3B(i) y 3C valen para λ₁ ≠ λ₂; 3A usa λ₁ = λ₂ solo por comodidad |
| Observación con ruido de medida | No tratado: añadirlo solo puede reducir la información (procesamiento de datos) |

## E. Teorema 4

| Ataque | Resultado |
|---|---|
| «Ningún sondeo aporta» con línea base libre | **Falso** con aleatorización o realimentación (K15). Sustituido por la ley de la varianza total |
| Compacidad del operador de Green | Núcleo continuo en [0,T]² con κ acotada: Hilbert–Schmidt. Junto al pliegue κ sigue acotada y > 0 en el pliegue verdadero |
| Autofunción > 0 en s = T | Se anula en T (un impulso final no tiene efecto); positividad estricta en [0,T) |
| 4A: ¿y si el sondeo depende del propio X^u? | Vale: D' = ℓD+u es una identidad trayectorial |
| Discretización: Euler explícito no preserva el orden | Correcto (K11): solo si x ≤ 1/(2aΔ). Se usa el flujo de Riccati exacto en los experimentos; Lean trata mapas monótonos |
| 4C(iv): el supremo con π → 0 es artificial | Se advierte: maximiza información media, no potencia |
| 4D: ¿sobreviven ½ y ¼ con media de fondo m₀ ∉ 𝓗? | No demostrado; se supone m₀ absorbida. Declarado |
| Signo del pliegue desconocido | Con la orientación equivocada u ≥ 0 empuja hacia el escape: la garantía desaparece |

## F. Teorema 5

| Ataque | Resultado |
|---|---|
| Elegir el instante de análisis a posteriori | Permitido: Ville es uniforme en el tiempo |
| σ desconocida | En tiempo continuo la da la variación cuadrática; con datos discretos hay que inflar. Límite declarado |
| b variable en el tiempo | Rompe 5.0; solo sesgo constante |
| El certificado es muy conservador | Cierto (cobertura empírica 1.0 en q). Se reporta la anchura |

## Dictamen

Los cinco teoremas quedan demostrados con el alcance escrito. Dos reparaciones de fondo (K15 y tiempos de colapso > 2H) y una de hipótesis.
