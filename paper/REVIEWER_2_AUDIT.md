# Auditoría del revisor 2

Objeciones hostiles al manuscrito, con la respuesta y el lugar del texto. **Abierta** significa que la objeción es justa y no está resuelta.

## 1. Rigor

| Objeción | Respuesta | Estado |
|---|---|---|
| «Girsanov exige Novikov, y con deriva cuadrática y explosión falla» | No se usa Novikov global. Prop. 1: derivas truncadas hasta τ_R, convergencia monótona y continuidad de la KL en σ-álgebras crecientes. La identidad vale en [0,∞] | Resuelta |
| «El Teorema 4 (50 %) es trivial» | Es elemental y el texto lo dice (Observación 5). Su contenido es que ninguna estadística puede evitarlo, y que m hace explícito el supuesto oculto de una fecha. Las partes (b) y (d) dan la longitud mínima honesta | Resuelta; el juicio de interés es del editor |
| «El exponente −3/2 es óptimo, ¿para qué problema?» | Para la divergencia entre la rampa y la mejor meseta. **No** hay un test uniforme que lo alcance; se declara en el texto y como problema abierto | **Abierta** |
| «La constante c del Teorema 7(b) es ridícula» | Cierto: solo se afirma que existe | Aceptada |
| «El Teorema 10 es lineal en el ruido; en ε finito hay escapes» | Observación 13, y simulación a tres niveles de ruido. No hay teorema a ε finito | **Abierta** |
| «Cramér–Rao solo acota estimadores insesgados» | Dicho en el enunciado 10(c). z* es un umbral convencional, no un horizonte de detección | Aceptada |
| «Suponéis a y ν conocidos» | Hace la cota más favorable al estadístico: con parámetros desconocidos hay menos información | Resuelta |

## 2. Sondeo

| Objeción | Respuesta | Estado |
|---|---|---|
| «¿Sobrevive la ganancia si se desconoce el signo del pliegue?» | La **información** en respuesta lineal sí (es igual para u y −u). La **garantía de seguridad no**: un sondeo del lado equivocado acelera el vuelco. Sección 9 | Resuelta: es un límite, y se dice |
| «Con línea base desconocida el sondeo no enseña nada» | Correcto si es determinista (Teorema 17(b)); falso si se aleatoriza (17(c)–(d)). Comprobado por simulación (B1) | Resuelta |
| «Vuestro diseño pierde frente al sondeo simétrico» | Sí, por un factor 2.9 y 2.4 en error. Se prerregistró en contra (N4) y aparece en el resumen | Aceptada |
| «Y en muchas celdas el simétrico tampoco provocó escapes» | Cierto y escrito en 8.3. La ventaja del diseño unilateral es una garantía que no exige conocer el margen, no siempre un riesgo observado menor | Aceptada |
| «El precio 2 se viola en los experimentos» | El Teorema 18 es de respuesta lineal; el texto lo avisa. El precio no lineal exacto queda abierto | **Abierta** |
| «El algoritmo no tiene garantía de optimalidad» | Cierto y dicho. Seguridad y validez no dependen del optimizador | Aceptada |

## 3. Novedad

| Resultado | Clásico | Nuestro (no encontrado en la búsqueda) |
|---|---|---|
| Pliegue dinámico | Solución de Airy y varianza integral (Peters et al.); escalas y escape (Berglund–Gentz, Kuehn, Herbert–Bouchet) | Información sobre t_c finita, sus cotas y constantes; error de 61 % del sustituto |
| ∫Ai⁴ = ln 3/(24π²) | Literatura de momentos de Airy (Laurenzi 1993, **pendiente de leer**) | Solo una demostración propia; no se reclama el valor |
| Entrada óptima | Autofunción principal (Mehra 1974; Goodwin–Payne 1977) | Monotonía de Loewner bajo \|u\|; coste ½ y ¼ de la seguridad; ley de la varianza total |
| Aleatorización | Fisher 1935 | Su forma exacta para difusiones con línea base libre |
| Enmascaramiento | Pseudobifurcaciones (Troude et al. 2026) | Igualdad exacta de varianza, obstrucción de la autocorrelación, ley cuártica |
| Certificado | Mezclas gaussianas (de la Peña et al.; Abbasi-Yadkori et al.) | Linealidad exacta del pliegue con sesgo de sensor |

Riesgo residual: Goodwin–Payne (1977) y la literatura de experimentos con restricción de signo no se han leído directamente. Hay que
hacerlo **antes** de enviar: un factor 2 para entradas no negativas podría existir allí en otra forma.

## 4. Realismo

| Objeción | Respuesta | Estado |
|---|---|---|
| «AMOC no es un pliegue con ruido blanco aditivo» | Caja de Stommel–Cessi calibrada; «climate-scaled», nunca predicción. El límite del 50 % no depende del modelo; los números sí | Aceptada |
| «No hay datos reales» | La campaña congelada es sintética. La sección 8.3 añade un análisis exploratorio con HadISST1 y ERSSTv5, con las elecciones escritas antes de abrir los datos | Atendida en parte: caja en vez de polígono, y es un indicador indirecto |
| «En vuestro propio ajuste el horizonte sale casi nulo: ¿anunciáis un colapso?» | No. Es la extrapolación que el artículo critica: al añadir los meses posteriores a 2020 la fecha se retrasa 16 y 12 años, los intervalos llegan a siglos, y κ_T·H es menor de lo que haría falta para descartar una meseta | Resuelta; vigilar cómo se cita |
| «Nadie puede sondear el Atlántico» | Sección 9, limitación 1: relevancia conceptual | Aceptada |
| «Una masa neuronal no es epilepsia» | Modelo mal especificado a propósito; se muestra que ahí la fecha estimada es mala | Aceptada |
| «El detector de Kalman–Bucy conoce la respuesta» | Dicho: mide información disponible, no rendimiento ciego | Aceptada |
| «Ruido coloreado y error de medida» | No tratados (limitación 3) | **Abierta** |

## 5. Estadística y reproducibilidad

| Objeción | Respuesta |
|---|---|
| «13 de 13 hipótesis: sospechoso» | Se fijaron tras un ensayo de desarrollo; el texto dice que se confirma replicación, no predicción a ciegas |
| «N2 se cumple trivialmente» | Sí. Suplemento con escapes reales, marcado como **no prerregistrado** |
| «Lean no verifica el artículo» | La Tabla 6 delimita qué está formalizado; nada de cálculo estocástico en tiempo continuo lo está |
| «Números a mano» | `check_numbers.py` regenera macros y tablas y rechaza decimales escritos en el texto |

## Dictamen

Sin errores conocidos en los enunciados tal como están escritos. Debilidades principales ante una revista de primer nivel: (1) falta un test minimax que
alcance el Teorema 7; (2) los Teoremas 10 y 16–18 son de primer orden; (3) los datos reales son solo exploratorios. Encaje razonable: SIADS o SIAM/ASA JUQ.
CPAM o Ann. Appl. Probab. exigirían probablemente resolver (1) o (2).
