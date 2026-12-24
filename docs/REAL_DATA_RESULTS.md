# Índice SST real: análisis exploratorio

Generado por `experiments/phase5/report.py`. Elecciones fijadas en `PROTOCOL_REAL_DATA.md` antes de abrir los datos. **No es una predicción.**

| Configuración | κ inicial (1/año) | κ_T | H (años) | IC 95 % de H | κ_T·H | IC 95 % | p (ritmo constante) |
|---|---|---|---|---|---|---|---|
| HadISST1, -2xGM, 1924-2020, df 5 | 4.1 | 0.6 | 2.0 | <0.1 – 40 | 1.1 | <0.1 – 69 | 0.005 |
| HadISST1, -1xGM, 1924-2020, df 5 | 4.3 | 0.8 | 3.2 | <0.1 – 83 | 2.5 | <0.1 – 191 | 0.005 |
| HadISST1, -2xGM, 1924-2020, df 3 | 3.9 | 1.1 | 8.1 | <0.1 – 95 | 8.6 | <0.1 – 195 | 0.005 |
| HadISST1, -2xGM, 1924-2020, df 9 | 4.2 | 1.8 | 20.9 | <0.1 – 366 | 36.7 | <0.1 – 1135 | 0.020 |
| HadISST1, -2xGM, 1870-2020, df 5 | 3.9 | 1.3 | 18.4 | 1.5 – 97 | 23.9 | 0.6 – 213 | 0.005 |
| HadISST1, -2xGM, 1924-latest, df 5 | 4.0 | 1.3 | 11.7 | <0.1 – 135 | 14.9 | <0.1 – 356 | 0.005 |
| ERSSTv5, -2xGM, 1924-2020, df 5 | 3.6 | <0.1 | <0.1 | <0.1 – 43 | <0.1 | <0.1 – 72 | 0.005 |
| ERSSTv5, -1xGM, 1924-2020, df 5 | 4.0 | <0.1 | <0.1 | <0.1 – 41 | <0.1 | <0.1 – 75 | 0.005 |
| ERSSTv5, -2xGM, 1924-2020, df 3 | 3.3 | 0.8 | 6.5 | <0.1 – 96 | 5.5 | <0.1 – 162 | 0.005 |
| ERSSTv5, -2xGM, 1924-2020, df 9 | 4.0 | 1.3 | 10.6 | <0.1 – 135 | 13.3 | <0.1 – 386 | 0.005 |
| ERSSTv5, -2xGM, 1870-2020, df 5 | 2.6 | 2.0 | 236.7 | 38.6 – ∞ | 479.0 | 49.6 – ∞ | 0.388 |
| ERSSTv5, -2xGM, 1924-latest, df 5 | 3.4 | 0.8 | 6.6 | <0.1 – 196 | 5.5 | <0.1 – 487 | 0.005 |

Longitud mínima honesta (años) de un intervalo del 95 % si el ritmo de la rampa puede cambiar una fracción m a lo largo de H (Teorema 4), en el H estimado:

| Configuración (solo con caída significativa) | m = 0.1 | m = 0.25 | m = 0.4 | m → 0.5 |
|---|---|---|---|---|
| HadISST1, -2xGM, 1924-2020, df 5 | 0.2 | 0.5 | 1.0 | 2.2 |
| HadISST1, -1xGM, 1924-2020, df 5 | 0.3 | 0.8 | 1.6 | 3.6 |
| HadISST1, -2xGM, 1924-2020, df 3 | 0.8 | 2.1 | 4.0 | 9.0 |
| HadISST1, -2xGM, 1924-2020, df 9 | 2.0 | 5.4 | 10.5 | 23.3 |
| HadISST1, -2xGM, 1870-2020, df 5 | 1.8 | 4.8 | 9.2 | 20.5 |
| HadISST1, -2xGM, 1924-latest, df 5 | 1.1 | 3.0 | 5.9 | 13.0 |
| ERSSTv5, -2xGM, 1924-2020, df 5 | <0.1 | <0.1 | <0.1 | <0.1 |
| ERSSTv5, -1xGM, 1924-2020, df 5 | <0.1 | <0.1 | <0.1 | <0.1 |
| ERSSTv5, -2xGM, 1924-2020, df 3 | 0.6 | 1.7 | 3.3 | 7.3 |
| ERSSTv5, -2xGM, 1924-2020, df 9 | 1.0 | 2.7 | 5.3 | 11.8 |
| ERSSTv5, -2xGM, 1924-latest, df 5 | 0.6 | 1.7 | 3.3 | 7.3 |

Desde m = 0.5 la meseta es posible y ningún intervalo acotado es honesto. Son cotas inferiores que toman H por conocido: la incertidumbre estadística de la tabla anterior se suma.

## Lectura

- La tasa de recuperación baja de forma significativa en 11 de 12 configuraciones, que comparten datos y no son independientes. En ERSSTv5 desde 1870 no.
- H se cuenta desde el final de cada registro y **supone una rampa exactamente lineal**. Aun así, el límite superior va de 40 a 366 años.
- Al añadir los meses posteriores a 2020 la fecha extrapolada se retrasa más de una década en ambos conjuntos: justo lo que cabe esperar de una extrapolación sin información suficiente.
- κ_T·H vale como mucho 37 en los ajustes significativos; harían falta 198 para descartar una meseta con m = 0.1 (Teorema 7). Algunos límites superiores sí pasan de 198.
- Límites: caja en lugar del polígono del giro; cobertura observacional cambiante; innovaciones con autocorrelación residual de hasta 0.13; varias estimaciones de κ_T están pegadas a 0.
