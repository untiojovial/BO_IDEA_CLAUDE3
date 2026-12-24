# Protocolo confirmatorio (Fase 4)

Congelado antes de generar cualquier dato confirmatorio: `results/phase4/FREEZE.json` guarda el SHA-256 de este archivo, del código que se ejecuta
y del análisis; el commit que lo contiene es anterior al de los resultados. Semilla base confirmatoria **2026122400**, no usada antes. El desarrollo usó
las semillas 1, 5 y 7000+ (`results/phase4_dev/`, tamaño reducido). Nada se reajusta después; toda desviación se anota al final de `docs/PHASE4_RESULTS.md`.

Ejecución: `python experiments/phase4/confirmatory.py {nf,wc,volt,climate,masks,baseline}` y `analyse.py`.

## Datos reales

Los índices SST públicos (Met Office, NOAA) no son accesibles desde el entorno de ejecución. Se aplica la alternativa prevista: **protocolo sintético** con
la calibración publicada en el preprint arXiv:2304.09160 (Aλ₀ = −2.34 a⁻², τ_r = 133 a, t₀ = 1924; ε = 3.37 a partir de σ² = 0.29 y λ₀ = −2.82).
**Ningún resultado es una predicción sobre la AMOC real.**

## Bancos

1. **Clima**: caja de Stommel–Cessi, ẏ = p − y(1+6.2(1−y)²), con escala de tiempo elegida para reproducir aν de la calibración.
2. **Neuro**: (nf) pliegue estocástico normal, σ = 0.3; (wc) masa neuronal excitación–inhibición tipo Wilson–Cowan cuya crisis es el nodo-silla del estado
   de baja actividad; el certificado y el diseño están **mal especificados** en ella a propósito. Es un modelo, no evidencia clínica.
3. **Red eléctrica** (volt): carga única con tensión V, exactamente cuadrática; u ≥ 0 es apoyo reactivo temporal. **Ecología**: pastoreo de May hacia su pliegue
   frente a un gemelo lineal resiliente no normal con la misma trayectoria de varianza.

Políticas, con el mismo presupuesto de energía: pasiva; periódica (pulsos seguros); simétrica; *adhoc* (pulsos hacia el pliegue); SAFE-PROBE-OED.
n = 600 por celda, 13 celdas (testbed × energía), semillas comunes entre políticas.

Métricas: error relativo mediano de κ(T); |t̂_c−t_c| mediano; escapes antes de T; alarma puntual (cota superior al 95 % de κ por debajo de 0.75κ(0)) y
anticipación t_c − t_alarma (0 si no hay); alarma certificada (cota de la secuencia de confianza por debajo de κ(0)); violaciones de la secuencia.

## Hipótesis y criterios (todos se publican, se cumplan o no)

| | Hipótesis | Se cumple si |
|---|---|---|
| C1 | La varianza en el pliegue es la de Airy, no la del sustituto | desviación ≤ 10 % de Airy y ≥ 30 % del sustituto en ε = 0.1, 0.2, 0.4 |
| C2 | La meseta certificada es tan indistinguible como dice la cota | suma de errores del test óptimo ≥ 1−√(KL/2) − 3 e.e., m = 0.1, 0.2, 0.3 |
| C3 | La banda paramétrica es correcta si la rampa es lineal y afirma un colapso en fecha finita con datos que son idénticos bajo la meseta | cobertura ≥ 90 % y ≥ 50 % de bandas acotadas |
| N1 | SAFE-PROBE-OED estima κ(T) mejor que los pulsos seguros periódicos | gana en ≥ 11 de 13 celdas |
| N2 | Las políticas seguras no añaden escapes | escapes ≤ pasiva en las 13 celdas |
| N3 | Empujar hacia el pliegue provoca escapes | adhoc ≥ 10 % y simétrica > SAFE con la energía máxima de nf |
| N4 | *(en contra)* A alta energía el sondeo simétrico es más informativo que el seguro | menor error en nf (360) y volt (9) |
| N5 | SAFE anticipa al menos tanto como la pasiva | ≥ 10 de 13 celdas |
| N6 | La secuencia de confianza respeta α = 0.05 en los modelos bien especificados | violación ≤ 0.05 en toda celda de nf y volt |
| M1 | La tendencia de varianza no distingue el pliegue de la máscara | alarma en el gemelo ≥ alarma en May − 0.05 y AUC ∈ [0.35, 0.60] |
| M2 | El detector de innovaciones de Kalman–Bucy sí informa | AUC ≥ 0.80 |
| M3 | El sondeo seguro (amplitud σ) rompe la máscara | AUC ≥ 0.97 |
| B1 | Con línea base libre, un sondeo determinista no ayuda y uno aleatorizado seguro sí | \|Δ error\| ≤ 0.02 (A = 6 frente a 0) y suma de errores aleatorizada ≤ 0.25 |

Limitación de M2–M3: el detector conoce ambos modelos (hipótesis simples); mide información disponible, no el rendimiento de un detector ciego.
