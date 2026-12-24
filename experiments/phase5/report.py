"""docs/REAL_DATA_RESULTS.md from results/phase5/real_index.json"""
import sys, json, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); from common import ROOT
D = json.load(open(ROOT / "results/phase5/real_index.json")); f = lambda v, d=1: "∞" if v is None else ("<0.1" if v < .1 else f"{v:.{d}f}")
L = ["# Índice SST real: análisis exploratorio", "", "Generado por `experiments/phase5/report.py`. Elecciones fijadas en `PROTOCOL_REAL_DATA.md` antes de abrir los datos. **No es una predicción.**", "",
     "| Configuración | κ inicial (1/año) | κ_T | H (años) | IC 95 % de H | κ_T·H | IC 95 % | p (ritmo constante) |", "|---|---|---|---|---|---|---|---|"]
L += [f"| {r['config'].replace('had', 'HadISST1').replace('er,', 'ERSSTv5,')} | {f(r['kappa0'])} | {f(r['kappaT'])} | {f(r['H'])} | {f(r['H_ci'][0])} – {f(r['H_ci'][1], 0)} | {f(r['N'])} | {f(r['N_ci'][0])} – {f(r['N_ci'][1], 0)} | {r['p_value']:.3f} |" for r in D["rows"]]
sg = [r for r in D["rows"] if r["p_value"] < .05]
g = lambda m: .95 * (((1 - (1 - 2 * m) ** .5) - ((1 + 2 * m) ** .5 - 1)) / m)      # Theorem 4: minimal expected length / H
L += ["", "Longitud mínima honesta (años) de un intervalo del 95 % si el ritmo de la rampa puede cambiar una fracción m a lo largo de H (Teorema 4), en el H estimado:", "",
      "| Configuración (solo con caída significativa) | m = 0.1 | m = 0.25 | m = 0.4 | m → 0.5 |", "|---|---|---|---|---|"]
L += [f"| {r['config'].replace('had', 'HadISST1').replace('er,', 'ERSSTv5,')} | " + " | ".join(f(g(m) * r["H"]) for m in (.1, .25, .4, .5)) + " |" for r in sg]
L += ["", "Desde m = 0.5 la meseta es posible y ningún intervalo acotado es honesto. Son cotas inferiores que toman H por conocido: la incertidumbre estadística de la tabla anterior se suma.", "", "## Lectura", "", f"- La tasa de recuperación baja de forma significativa en {len(sg)} de {len(D['rows'])} configuraciones, que comparten datos y no son independientes. En ERSSTv5 desde 1870 no.",
      "- H se cuenta desde el final de cada registro y **supone una rampa exactamente lineal**. Aun así, el límite superior va de " + f"{min(r['H_ci'][1] for r in sg):.0f} a {max(r['H_ci'][1] for r in sg):.0f} años.",
      "- Al añadir los meses posteriores a 2020 la fecha extrapolada se retrasa más de una década en ambos conjuntos: justo lo que cabe esperar de una extrapolación sin información suficiente.",
      f"- κ_T·H vale como mucho {max(r['N'] for r in sg):.0f} en los ajustes significativos; harían falta 198 para descartar una meseta con m = 0.1 (Teorema 7). Algunos límites superiores sí pasan de 198.",
      "- Límites: caja en lugar del polígono del giro; cobertura observacional cambiante; innovaciones con autocorrelación residual de hasta " + f"{max(abs(v) for r in D['rows'] for v in r['innovation_acf']):.2f}; varias estimaciones de κ_T están pegadas a 0."]
(ROOT / "docs/REAL_DATA_RESULTS.md").write_text("\n".join(L) + "\n"); print("ok")
