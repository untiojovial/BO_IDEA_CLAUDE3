# Lista de comprobación para el envío

## Comprobado automáticamente

- [x] `check_numbers.py`: macros y tablas idénticas a las regeneradas desde `results/`; sin decimales a mano; citas = bibliografía;
      nombres de Lean existentes; resumen ≤ 250 palabras; 24–34 páginas; protocolo congelado intacto.
- [x] 34 teoremas en Lean sin `sorry` ni axiomas propios. Constantes certificadas con Arb.
- [x] Metadatos (título, autores, revista, volumen, páginas, DOI) de las referencias con DOI contrastados con OpenAlex.
      Se corrigió así un DOI equivocado (Freestone et al. 2011). Repetible con `paper/check_bib.py` (título, año y primer autor); Kutoyants 2004 sale como
      «CHECK» porque el registro no trae autores.
- [x] Condiciones de uso de HadISST1 leídas (Open Government Licence): la atribución exigida está en el manuscrito y en `data/README.md`.

## Solo puede hacerlo el autor

- [ ] **Autoría**: nombres, afiliaciones, ORCID, contribuciones, financiación, conflictos de interés.
- [ ] **Declaración sobre uso de IA**, según la política de la revista. El desarrollo, el código y el borrador se hicieron con ayuda de un
      asistente de IA; el autor debe revisar cada demostración y asumir la responsabilidad.
- [ ] **Elegir licencia** (`LICENSE` es un marcador) y depositar el código con DOI.
- [ ] **Autosolapamiento**: comprobar que el Teorema 4 no duplica el resultado de imposibilidad de BO_Big (no se ha leído ese repositorio).
- [ ] Decidir revista y adaptar formato.
- [ ] Opcional: repetir la sección 8.3 con el polígono del giro subpolar de la literatura en vez de la caja 46–61° N, 20–55° O.

## Referencias pendientes de cotejo en original

Leído en texto completo (secciones pertinentes): Berglund–Gentz 2002, Kuehn 2013, Peters et al. 2012, Herbert–Bouchet 2017, Ditlevsen–Ditlevsen 2023
(preprint), Boettiger–Hastings 2012a, Papapicco et al. 2026, Chang et al. 2026, Hooker et al. 2015. Todo lo demás está **pendiente**:

| Prioridad | Referencias | Por qué |
|---|---|---|
| **Alta** | Goodwin–Payne 1977; Mehra 1974a, 1974b | Deslinde de los Teoremas 16 y 18 (entradas con signo restringido) |
| **Alta** | Troude et al. 2026 (versión publicada) | Deslinde del Teorema 14 |
| **Alta** | Laurenzi 1993 | Atribución de ∫Ai⁴ = ln 3/(24π²) |
| **Alta** | Berglund–Gentz 2006 (libro) | Deslinde del Teorema 10 |
| **Alta** | Caesar et al. 2018 | Se le atribuye el índice con g = 1 sin haber leído el original |
| Media (solo resumen leído) | Ditlevsen–Ditlevsen 2025 (corrección), Ben-Yami et al. 2024, Boettiger–Hastings 2012b, Hastings–Wysham 2010, Carvalho et al. 2021, Gradina 2026, Looker et al. 2026, Iolov et al. 2017, van Nes–Scheffer 2007 | Se citan por afirmaciones de su resumen |
| Baja (contexto, solo metadatos) | Scheffer 2009, Lenton 2011, Ashwin 2012, Kuehn 2011, Boers 2021, Morr–Boers 2024, Veraart 2012, Kalitzin 2010, Freestone 2011, Maturana 2020, Stommel 1961, Cessi 1994, May 1977, Wilson–Cowan 1972, Dobson 1992, Rayner 2003 y Huang 2017 (resumen leído) | Citas de contexto |
| Baja (herramientas) | Liptser–Shiryaev, Kutoyants, Ikeda–Watanabe, de la Peña et al., Abbasi-Yadkori et al., Howard et al., Ramdas et al., Tsybakov (confirmar la sección citada, 2.4), Jentzsch 1912, Johansson 2017, Lean, Mathlib | Resultados estándar |
| Baja (sin DOI: ficha bibliográfica sin contrastar) | Fisher 1935; Ville 1939 (editorial) | Clásicos |

nature.com ya está permitido en la red de la sesión, pero el 24-12-2026 devolvía un error 503: la corrección de 2025, Troude et al. y Caesar et al. siguen sin leerse.

No citado por no haberse localizado: Dijkstra–van Westen, *Annu. Rev. Mar. Sci.* (2026).
