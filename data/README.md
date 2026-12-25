# Datos

`sst_monthly_means.csv`: medias mensuales ponderadas por área, en °C, de la caja 46–61° N, 20–55° O (`subpolar_box_degC`) y del océano global (`global_degC`), desde enero de 1870.
Es una serie **derivada**; los campos originales no se incluyen (≈0.9 GB) y se descargan y verifican con `experiments/phase5/fetch.py`.

| `dataset` | Fuente | Hasta | Descarga | SHA-256 |
|---|---|---|---|---|
| `had` | HadISST1, `HadISST_sst.nc.gz`, https://www.metoffice.gov.uk/hadobs/hadisst/ | 10-2026 | 24-12-2026 | `8d57b740e25cbe2dc6e576b1defb0c3f96625e65542988ea36f46d0c2cc536b8` |
| `er` | ERSSTv5, 1883 archivos mensuales, https://www.ncei.noaa.gov/pub/data/cmb/ersst/v5/netcdf/ | 11-2026 | 24-12-2026 | `1b2faa005351063ef74557de248a47ab36047b7d41a11980c3b565d40dc4194e` (concatenados por fecha) |

Los servidores revisan los meses recientes: una descarga posterior puede dar valores algo distintos.

**Atribución obligatoria.** HadISST data were obtained from https://www.metoffice.gov.uk/hadobs/hadisst/ and are © British Crown Copyright, Met Office, 2003, provided under an
Open Government Licence https://www.nationalarchives.gov.uk/doc/open-government-licence/version/2/. Citar además Rayner et al. (2003) y, para ERSSTv5, Huang et al. (2017).
Esta licencia rige los valores derivados de HadISST1, con independencia de la que el autor elija para el código.
