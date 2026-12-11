# Incertidumbre de política económica y volatilidad de la BVL, 2016-2025

Datos y códigos en R de la tesis **"Impacto de la incertidumbre de política económica nacional en la volatilidad del mercado bursátil del Perú, 2016-2025"**.

**Autor:** Herly Ricardo Quispe Jorge

La tesis evalúa tres hipótesis con tres modelos:

| Hipótesis | Modelo | Script |
|---|---|---|
| H1: el EPU eleva la volatilidad de largo plazo | GARCH-MIDAS | `01_GARCH_MIDAS_H1.R` |
| H2: los cambios del EPU predicen los retornos | BVAR(4) con prior de Minnesota, y VAR(4) como robustez | `02_BVAR_VAR_H2.R` |
| H3: los eventos de incertidumbre generan retornos anormales negativos | Event study (40 eventos, incluidos en el script) | `03_Event_Study_H3.R` |

## Contenido

| Archivo | Descripción | Lo usa |
|---|---|---|
| `bvl_diario_2016_2025.csv` | Índice General BVL (IGBVL) diario, desde 01/01/2016 | Scripts 1 y 2 |
| `bvl_diario_2015_2025.csv` | Igual, desde 01/01/2015 (la ventana de estimación de los primeros eventos de 2016 necesita 130 días bursátiles previos) | Script 3 |
| `epu_mensual.csv` | Índice EPU Perú (all press), mensual | Script 1 |
| `modelo_var.csv` | Variables mensuales del sistema BVAR: EPU, tipo de cambio, tasa de referencia y precio del cobre | Script 2 |

Los archivos usan `;` como separador y fechas en formato día/mes/año.

## Cómo ejecutar

1. Descarga o clona el repositorio y deja los archivos `.csv` y `.R` en la misma carpeta.
2. Abre cada script en RStudio con codificación UTF-8 (File > Reopen with Encoding > UTF-8).
3. Establece como directorio de trabajo la carpeta de los archivos (Session > Set Working Directory > To Source File Location).
4. Ejecuta los scripts, de forma independiente, en este orden: `01`, `02`, `03`.

Si faltan paquetes, cada script se detiene y te indica qué instalar.

Paquetes principales:
- **Script 1:** `dplyr`, `tidyr`, `lubridate`, `readr`, `tseries`, `FinTS`, `forecast`, `rugarch`, `mfGARCH`, `ggplot2`, `flextable`, `officer`
- **Script 2:** `dplyr`, `lubridate`, `readr`, `tseries`, `vars`, `car`, `BVAR`, `strucchange`, `coda`, `tidyr`, `stringr`, `ggplot2`, `scales`, `flextable`, `officer`, `patchwork`, `sandwich`, `FinTS`
- **Script 3:** `tidyverse`, `lubridate`, `fixest`, `flextable`, `officer`, `showtext`, `sysfonts`

## Resultados que generan

Cada script crea su propia carpeta de salida con las tablas y figuras de la tesis en Word y en PNG a 300 dpi, además de archivos de respaldo en CSV.
- Script 1: carpeta `resultados/`
- Script 2: carpeta `resultados_H2/`
- Script 3: la carpeta de trabajo

La numeración de tablas y figuras sigue el orden de cada script. En el encabezado de cada script hay una tabla de correspondencia con la numeración de la tesis.

## Tamaño de las muestras

| Serie | Observaciones |
|---|---|
| IGBVL diario, 2016-2025 | 2 547 precios, de los que resultan 2 546 retornos (04/01/2016 a 31/12/2025) |
| EPU mensual | 120 meses (2016-01 a 2025-12), más diciembre de 2015 en el archivo |
| `modelo_var.csv` | 120 meses (2016-01 a 2025-12); el sistema BVAR usa 118 (desde 2016-03) |

## Fuentes de los datos

- **EPU Perú (all press):** Policy Uncertainty, https://www.policyuncertainty.com
- **IGBVL, tipo de cambio, tasa de referencia y cobre:** Banco Central de Reserva del Perú (BCRP), portal estadístico BCRPData

## Nota sobre los datos

El precio del IGBVL del 21/06/2024 fue corregido a 29 781.32 tras verificarlo. El valor ya está en los archivos y los scripts lo aplican explícitamente.

## Referencia

Quispe Jorge, H. R. (2026). *Impacto de la incertidumbre de política económica nacional en la volatilidad del mercado bursátil del Perú, 2016-2025* [Tesis]. https://github.com/HerlyRicardo/tesis-epu-volatilidad-bvl
