# TIPPING-OED

¿Puede una trayectoria ruidosa predecir un punto de vuelco? Límites exactos de información, enmascaramiento no normal y sondeo seguro.

**Manuscrito:** [`paper/main.pdf`](paper/main.pdf) · **Teoría:** [`docs/THEORY.md`](docs/THEORY.md) · **Resultados:** [`docs/PHASE4_RESULTS.md`](docs/PHASE4_RESULTS.md) ·
**Lo que falló:** [`docs/ERRATA_AND_KILLS.md`](docs/ERRATA_AND_KILLS.md) · **Pendiente del autor:** [`paper/SUBMISSION_CHECKLIST.md`](paper/SUBMISSION_CHECKLIST.md)

## Resultados principales

1. **Regla del 50 %.** Si el ritmo de la rampa puede cambiar un 50 % antes de la fecha extrapolada, un futuro con colapso y otro sin él tienen exactamente el mismo pasado.
2. **Techo de información.** En el pliegue verdadero la información de las fluctuaciones sobre t_c es finita; la ley κ ∝ √(t_c−t) exagera la varianza un 61 % y predice una divergencia que no existe.
3. **Máscaras.** Un sistema resiliente no normal puede copiar exactamente la varianza de uno que pierde resiliencia, pero no también su autocorrelación.
4. **Sondeo seguro.** Empujar en contra del pliegue nunca adelanta el vuelco. Con línea base desconocida solo informa si se aleatoriza.

La campaña confirmatoria es sintética. Hay además un análisis **exploratorio** del índice SST real ([`docs/REAL_DATA_RESULTS.md`](docs/REAL_DATA_RESULTS.md)).
Nada de esto predice la AMOC real ni es evidencia clínica.

## Reproducir

```bash
uv sync
uv run python experiments/phase3/certify.py              # constantes con Arb (≈10 s)
uv run python experiments/phase4/freeze.py check         # protocolo congelado
for p in nf wc volt climate masks baseline; do uv run python experiments/phase4/confirmatory.py $p; done   # ≈2 min
uv run python experiments/phase4/analyse.py && uv run python experiments/phase4/report.py
uv run python experiments/phase5/real_index.py && uv run python experiments/phase5/report.py    # datos reales, desde data/ (≈1.5 min)
uv run python experiments/phase5/validate_estimator.py   # el estimador, con parámetros conocidos
uv run python paper/make_macros.py && uv run python paper/make_figures.py
(cd paper && latexmk -pdf main.tex) && uv run python paper/check_numbers.py
uv run pytest -q
(cd lean && lake exe cache get && lake build)            # 34 teoremas, sin sorry
```

El PDF necesita LaTeX: `tools/setup_env.sh` instala los paquetes en Debian/Ubuntu (se ejecuta desde la carpeta que contiene el repositorio).
Para rehacer la serie real desde los campos originales: `uv run --with netCDF4 python experiments/phase5/fetch.py <dir>` y después `real_index.py <dir>`, también con netCDF4.
`paper/check_bib.py` contrasta los DOI con OpenAlex (necesita red).

## Estructura

`src/tippingoed` biblioteca · `experiments/phase1–5` falsación, comprobaciones, certificados, campaña y datos reales · `data` serie mensual real y su atribución · `results` salidas JSON · `lean` formalización · `paper` manuscrito · `docs` auditorías.

Licencia: por elegir por el autor (ver `LICENSE`).
