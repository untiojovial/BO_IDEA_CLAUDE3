# Fase 0 — Auditoría de prioridad científica (2009–2026)

Fecha de la auditoría: 23-12-2026. Fuentes consultadas: arXiv (texto completo), OpenAlex (metadatos y
abstracts) y buscador web. `pmc.ncbi.nlm.nih.gov`, `www.nature.com`, `journals.plos.org` y
`royalsocietypublishing.org` están bloqueados por la red de esta sesión; lo publicado solo ahí no se ha leído.

**Nivel de lectura** (columna L):

- **T** — texto de arXiv abierto y leídas las secciones pertinentes (no necesariamente el artículo entero).
- **A** — solo el abstract (OpenAlex o arXiv).
- **M** — solo metadatos verificados (título, autores, revista, DOI). **Pendiente de cotejo en original.**

Todo lo que no es **T** está pendiente de cotejo en original y figura así en `paper/SUBMISSION_CHECKLIST.md`.

## 1. Literatura auditada

### 1.1 Señales de alerta temprana y clima

| Trabajo | L | Qué contiene (relevante aquí) | Efecto sobre nuestras afirmaciones |
|---|---|---|---|
| Scheffer et al., *Nature* 461, 53 (2009), 10.1038/nature08227 | M | Revisión fundacional de EWS/CSD | Contexto |
| Lenton, *Nat. Clim. Change* 1, 201 (2011), 10.1038/nclimate1143 | M | EWS en clima | Contexto |
| Ashwin–Wieczorek–Vitolo–Cox, *Phil. Trans. A* 370, 1166 (2012), 10.1098/rsta.2011.0306 | M | Clasificación B-/N-/R-tipping | Contexto |
| Kuehn, *Physica D* 240, 1020 (2011), arXiv:1101.2899 | M | Marco rápido–lento para transiciones críticas | Contexto |
| Kuehn, *J. Nonlinear Sci.* 23, 457 (2013), arXiv:1101.2908 | T (Teor. 5.1 y región R1/R2) | Leyes de escala de la varianza cerca de pliegues **en la región normalmente hiperbólica (R1)** | `[CONOCIDO]`: v ∝ y^{-1/2}. No trata la constante en la zona interior |
| Berglund–Gentz, libro Springer (2006), 10.1007/1-84628-186-5 | M | Teoría trayectorial de EDE lentas–rápidas | **Zona de deslinde**; ver §2 |
| Berglund–Gentz, arXiv:cond-mat/0110180 | T (Teor. 3.1 y §3) | Umbral σ_c = (a₀∨ε)^{3/4}; dispersión σ/(√\|t\| ∨ σ_c^{1/3}); escapes en ventana σ^{2/3} | `[CONOCIDO]`: saturación de la varianza y ventana de escape, **como leyes de escala** |
| **Peters–Le Berre–Pomeau, *Phys. Rev. E* 86, 026207 (2012), arXiv:1204.1551** | T (§III.A, ecs. 14–16) | Pliegue dinámico: x₀ = −Y'/Y con Y = Ai(−t) y **varianza ⟨x₁²⟩ = Y^{-4}∫Y⁴** | **`[CONOCIDO]`: la fórmula integral de la varianza es suya.** No evalúan el valor en el pliegue ni tratan información |
| Li–Ye–Qian–Huang, *Physica D* 395, 7 (2019), 10.1016/j.physd.2019.02.005 | M | Silla-nodo no autónoma, «breaking time» | Contexto del retardo ε^{-1/3} |
| Bergeot–Berglund–Zogheib, arXiv:2512.10460 | A | Pliegue dinámico con ruido en la variable **lenta**; momentos con Airy | Problema distinto |
| Herbert–Bouchet, *Phys. Rev. E* 96, 030201 (2017), arXiv:1703.01450 | T (pp. 1–2) | Un solo parámetro adimensional gobierna el escape; régimen Freidlin–Wentzell y régimen Eyring–Kramers | `[CONOCIDO]`: la dicotomía de 2B en su forma cualitativa |
| Boers, *Nat. Clim. Change* 11, 680 (2021), 10.1038/s41558-021-01097-4 | M | EWS en índices AMOC | Contexto |
| Ditlevsen–Ditlevsen, *Nat. Commun.* 14, 4254 (2023); preprint arXiv:2304.09160 | T (preprint) / A (versión final) | Ajuste paramétrico (momentos y MLE con *Strang splitting*). El **preprint** da −Aλ₀ = 2.34 a⁻², τ_r = 133 a, t₀ = 1924, t_c = 2057 e IC 95 % 2034–2128 | Comparador paramétrico |
| Ditlevsen–Ditlevsen, **Author Correction**, *Nat. Commun.* 16, 7794 (2025), 10.1038/s41467-025-63201-y | A | Dos errores de código; **«the tipping time estimate changes by 8 years»** | El intervalo [2025, 2095] del prompt es de la versión previa a la corrección. **No se usará** |
| Ben-Yami–Morr–Bathiany–Boers, *Sci. Adv.* 10, eadl4841 (2024) | A | Incertidumbres demasiado grandes para predecir tiempos de vuelco | Argumento empírico; nuestro 1B es su contrapartida de cota inferior |
| Rietkerk et al., *Nat. Clim. Change* 15, 479 (2025) | M | Ambigüedad de EWS | Contexto |
| **Papapicco–Smith–Donovan, arXiv:2611.35398 (26-11-2026)** | T (§4.1) | Extrapolación de tiempos de vuelco; ventana óptima 1/(2√(ε(τ−t))) ≪ T_w ≪ 2(τ−t); **cita Cramér–Rao para la tasa OU estacionaria** (ec. 46) | Muy próximo a 1B en objetivo. No da información sobre t_c ni cota minimax ni tratamiento conjunto (c,t_c) |
| Du Plessis et al., arXiv:2610.01677 (10-2026) | A | Destreza y utilidad de pronósticos | Contexto |
| Lohmann, arXiv:2609.10378 (2026) | A | Límites del EWS fuera de equilibrio | Contexto |
| **Chang–Tang–Wang, arXiv:2612.12602 (5-12-2026)** | T (pp. 1–2) | Velocidad de Fisher–Rao de la **distribución marginal** cuasi-estacionaria: v_Σ(t_c−t) ≃ β√(r/2) | **Próximo a 1A.** Métrica de marginales ds²=½(d ln κ)², no de trayectorias (2‖δ√κ‖²). Hay que citarlo y distinguirlo |
| Global Tipping Points Report 2025, 10.5281/zenodo.18163976 | M | Informe | Contexto |
| Dijkstra–van Westen, *Annu. Rev. Mar. Sci.* (2026) | — | **No localizado** en OpenAlex/arXiv | No se citará salvo que el autor lo verifique |

### 1.2 Detección, falsas alarmas y sistemas no normales

| Trabajo | L | Contenido | Efecto |
|---|---|---|---|
| **Boettiger–Hastings, *J. R. Soc. Interface* 9, 2527 (2012), arXiv:1204.6231** | T (métodos) | Razón de verosimilitudes entre OU de tasa constante y OU con tasa decreciente; curvas ROC por simulación | **Zona de deslinde.** El uso de la LR como estadístico de EWS es suyo |
| Boettiger–Hastings, *Proc. R. Soc. B* 279, 4734 (2012), 10.1098/rspb.2012.2085 | A | Falacia del fiscal; señalan que los **experimentos con réplicas** evitan el sesgo | Relevante para el diseño con gemelo de control |
| Hastings–Wysham, *Ecol. Lett.* 13, 464 (2010) | A | Cambios de régimen sin aviso | Contexto |
| **Troude–Lera–Wu–Sornette, *Commun. Phys.* 9, 289 (2026), arXiv:2412.01833** | A | «Pseudo-bifurcaciones»: la no normalidad reproduce el conjunto de EWS | **El fenómeno del enmascaramiento es suyo**, anterior al trabajo citado en el prompt |
| Looker–Rock–Dyson, arXiv:2601.14869 (v1 01-2026, v2 09-2026) | A | Crecimiento *critical-like* en epidemias por no normalidad | Ídem |
| Morr–Boers, *Phys. Rev. X* 14, 021037 (2024) | M | Ruido rojo | Contexto |

### 1.3 Sondeo activo y diseño de entradas

| Trabajo | L | Contenido | Efecto |
|---|---|---|---|
| **Mehra, *IEEE TAC* 19, 192 (1974), 10.1109/tac.1974.1100554** | A | «*the optimal energy constrained input is an eigenfunction of a positive self-adjoint operator corresponding to its largest eigenvalue*» | **`[CONOCIDO]`: la mitad variacional de 4B es de Mehra.** |
| Mehra, *IEEE TAC* 19, 753 (1974), 10.1109/tac.1974.1100701 | A | Panorama; incluye restricciones de estado | Ídem |
| Goodwin–Payne, *Dynamic System Identification* (Academic Press, 1977) | M | Libro de referencia | **Zona de deslinde** |
| Hooker–Lin–Rogers, *SIAM/ASA JUQ* 3, 234 (2015), arXiv:1210.3739 | T (intro) | Control óptimo estocástico que maximiza Fisher en difusiones, incl. un modelo biestable y neuronas | `[CONOCIDO]`: diseño de entradas por Fisher en difusiones no lineales. No tratan seguridad ni línea base desconocida |
| Brouste–Cai, *Stoch. Dyn.* 13, 1250025 (2013) | A | Entrada óptima asintótica para OU fraccionario | Caso ergódico |
| van Nes–Scheffer, *Am. Nat.* 169, 738 (2007); Veraart et al., *Nature* 481, 357 (2012) | A / M | Recuperación tras perturbación como indicador | El sondeo **no** es solo cosa de epilepsia |
| Kalitzin–Velis–Lopes da Silva, *Epilepsy Behav.* 17, 310 (2010); Freestone et al., *Epilepsy Behav.* 22, S110 (2011); Maturana et al., *Nat. Commun.* 11, 2172 (2020) | M | Sondeo y CSD en epilepsia | Contexto |
| **Carvalho et al., *PLoS Comput. Biol.* 17, e1008377 (2021)** | A | Estímulos periódicos cada 2 s en modelos de masas neuronales; «*no pro-ictal effects*», aunque provocan picos interictales | Comparador; sin teoría óptima (según abstract) |
| Gradina, arXiv:2612.11287 (12-2026) | A | Coste de la exploración cuando solo la fracción de varianza que **sobrevive al ajuste por confusión** informa | Paralelo conceptual de la proyección sobre el complemento de la línea base. Citar |

### 1.4 Estadística de difusiones e inferencia secuencial

Clásicos usados como herramientas, `[CONOCIDO]`, todos M: Liptser–Shiryaev (10.1007/978-3-662-13043-8);
Kutoyants (10.1007/978-1-4471-3866-2); Le Cam (10.1007/978-1-4612-4946-7); Bickel–Klaassen–Ritov–Wellner
(proyección semiparamétrica); Gill–Levit, *Bernoulli* 1, 59 (1995), van Trees; Ikeda–Watanabe, *Osaka J. Math.*
14, 619 (1977), comparación; de la Peña–Klass–Lai, *Ann. Probab.* 32, 1902 (2004); Abbasi-Yadkori–Pál–Szepesvári,
NIPS 24, 2312 (2011); Howard et al., *Ann. Statist.* 49, 1055 (2021); Ramdas et al., *Statist. Sci.* 38, 576 (2023).

## 2. Deslinde exacto

**Berglund–Gentz.** Suyo: concentración de trayectorias, escala de la varianza \|t\|^{-1/2} saturada en la zona
interior, umbral σ_c ~ ε^{3/4} (con barrera residual nula), ventana de escape σ^{2/3}. Con Peters et al. (2012) también es
previa la solución de Airy y la varianza integral. No encontrado en lo leído: constantes cerradas de información de
trayectoria sobre t_c, ni la comparación con el sustituto lineal κ = c√(t_c−t) que usa la estadística de EWS.

**Boettiger–Hastings.** Suyo: LR de OU con tasa constante frente a decreciente como prueba de EWS y su evaluación
por ROC. No encontrado: valor exacto de la KL, cota de Cramér–Rao para t_c, complemento de Schur, clases no paramétricas.

**Mehra / Goodwin–Payne.** Suyo: la entrada óptima con energía acotada es la autofunción principal de un operador
positivo; diseño D-óptimo; métodos en dominio temporal con restricciones de estado. No encontrado (con Goodwin–Payne
pendiente de lectura directa): signo constante de esa autofunción **como propiedad de seguridad** en un pliegue,
coste de la restricción de signo, y efecto de una línea base desconocida.

## 3. Dictamen de Fase 0

| Bloque del prompt | Estado |
|---|---|
| 1A Cancelación de σ | `[CONOCIDO]` en esencia (Girsanov/Kutoyants). Solo se presenta como lema |
| 1A Métrica 2‖δ√κ‖² | Forma equivalente de la información OU clásica 1/(2κ). Observación, no teorema estrella |
| 1B Cota de t_c, Schur cerrado | No encontrado en la literatura consultada → candidato nuevo (elemental) |
| 1B Pliegue frente a meseta no paramétrico | No encontrado → candidato nuevo |
| 2A Techo de varianza | Escala y fórmula integral `[CONOCIDO]`. **Alerta:** κ = c√(t_c−t) es un sustituto; la linealización del pliegue real es 2a·x̄(t) con x̄ de Airy. La constante Γ(5/3) puede no ser la del pliegue |
| 2B Censura | Dicotomía conocida (Berglund–Gentz, Herbert–Bouchet). La identidad de información con parada, por comprobar |
| 3 Enmascaramiento | Fenómeno `[CONOCIDO]` (Troude et al.). La cuantificación exacta (KL de innovaciones) no encontrada |
| 4A Comparación | Herramienta clásica (Ikeda–Watanabe); aplicación al sondeo de pliegues no encontrada |
| 4A Ganancia E/σ² | **Alerta:** supone línea base conocida. Es lo contrario del supuesto que hace O(1) la información pasiva |
| 4B Autofunción | `[CONOCIDO]` (Mehra). Positividad = seguridad: candidato nuevo |
| 5 Anytime-valid | Técnica `[CONOCIDO]`; aplicación |

«No encontrado» significa no encontrado en esta búsqueda, no inexistente.

**Decisión: GO a Fase 1**, con dos alertas que deben resolverse primero (2A y 4A).

## 4. Plan de falsación de la Fase 1 (fijado antes de ejecutar)

| # | Afirmación | Prueba | Se mata si |
|---|---|---|---|
| F1 | σ cancela en KL | KL exacta (≥40 dígitos) y Monte Carlo con dos σ | difiere |
| F2 | I^{qs}(t_c)=κ(T)/(4H)(1−√(H/t_c)) | cuadratura | error > 1e-30 |
| F3 | El Schur (c,t_c) queda acotado cuando H→0 (sugerencia del prompt) | asíntota de alta precisión | sigue divergiendo |
| F4 | Γ(5/3) es el techo de varianza **del pliegue** | comparar con la linealización sobre la solución lenta no lineal y con EDE completa | difiere |
| F5 | La información sobre t_c diverge como log(1/H) en el pliegue | ídem | queda acotada |
| F6 | Existe un horizonte minimax H*(T,M) finito | par menos favorable; programa convexo | hay pares con KL = 0 |
| F7 | Máscara no normal que iguala varianza **y** autocorrelación lag-1 | construcción explícita / obstrucción | imposible |
| F8 | KL de innovaciones y tiempo de desenmascaramiento | fórmula cerrada frente a filtro numérico | difiere |
| F9 | Autofunción principal ≥ 0 para toda κ > 0 | discretización del operador de Green | cambia de signo |
| F10 | Ganancia O(E/σ²) del sondeo | con línea base conocida, desconocida, suave y con gemelo | desaparece en algún caso realista |
| F11 | P_u(τ≤T) ≤ P_0(τ≤T) para u ≥ 0 | Fokker–Planck con frontera absorbente + MC acoplado | se viola |
| F12 | Alcance: tridente simétrico y Hopf | EDE | el sondeo aumenta el escape |
| F13 | Cobertura del certificado | MC con parada adversaria | cobertura < 1−α |
