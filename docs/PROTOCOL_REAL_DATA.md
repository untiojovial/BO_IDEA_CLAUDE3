# Análisis con datos reales (exploratorio, no prerregistrado en la Fase 4)

Escrito **antes** de abrir las series, cuando la red pasó a permitir el acceso. El protocolo congelado de la Fase 4 no se toca.

**Pregunta.** No es «cuándo colapsa la AMOC». Es: con el índice que usa la literatura, ¿qué horizonte H y qué número de memorias κ_T·H salen, con qué
incertidumbre, y qué m bastaría para que la fecha no sea certificable?

**Elecciones fijadas de antemano.**

| Elección | Principal | Alternativas (todas se publican) |
|---|---|---|
| Datos | HadISST1 mensual | ERSST v5 |
| Índice | media del giro subpolar − 2 × media global (Ditlevsen–Ditlevsen) | − 1 × media global |
| Región | caja 46–61° N, 55–20° O. **Aproximación** al polígono de la literatura | — |
| Preproceso | anomalías respecto a la climatología mensual de todo el registro | — |
| Periodo | t₀ = 1924 hasta diciembre de 2020 | desde 1870; hasta el último mes disponible |
| Línea base (desconocida) | spline natural con 5 grados de libertad, ajustado junto con el resto | 3 y 9 |

**Modelo.** Solo fluctuaciones: OU con κ² = q(t) lineal en t, ruido constante, transición mensual exacta, máxima verosimilitud. Se informan q_T, r, H = q_T/r y
N = κ_T·H; intervalos por bootstrap paramétrico (200 réplicas). Contraste de r = 0 por razón de verosimilitudes calibrada con el mismo bootstrap.

**Qué se dirá en cada caso.** Si r no difiere de 0, no hay horizonte que extrapolar y se dice. Si difiere, se da H y la tabla del Teorema 4 (longitud mínima
honesta según m). Si las alternativas discrepan entre sí, se publica la discrepancia. En ningún caso se da una fecha como predicción.
