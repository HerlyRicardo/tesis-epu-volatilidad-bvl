# ==============================================================================
# Script 2 de 3: Modelo VAR / BVAR (Hipótesis 2)

# Tesis: Impacto de la incertidumbre de política económica nacional en la
#        volatilidad del mercado bursátil del Perú, 2016-2025
# Autor: Herly Ricardo Quispe Jorge

# H2: los cambios del EPU Granger-causan los retornos del mercado bursátil
#     peruano; los valores pasados del EPU tienen poder predictivo sobre los
#     retornos de la BVL.

# Metodología: modelo principal BVAR(4) con prior de Minnesota. Robustez con
# VAR(4) frecuentista (Wald conjunto e IRF bootstrap), VAR bivariado, orden de
# Cholesky alterno y estabilidad estructural (Chow y QLR). Extensiones: Granger
# bayesiano y sensibilidad al prior, sensibilidad al número de rezagos, Wald
# robusto (HC3, HAC, wild bootstrap), sensibilidad a outliers y umbrales
# unificados de significancia.

# Entradas (en el directorio de trabajo): modelo_var.csv, bvl_diario_2016_2025.csv
#   modelo_var.csv: Fecha, EPU_PER_allpress, tipo_cambio, tasa_referencia, cobre
#   bvl_diario_2016_2025.csv: Fecha, igbvl (serie de la BVL desde el 01/01/2016)
# Salidas (carpeta "resultados_H2"): H2_Tablas.docx, H2_Figuras.docx,
#   H2_Extensiones.docx, H2_Anexo.docx, archivos CSV de respaldo y gráficos de
#   diagnóstico (ACF, descomposición estacional, convergencia MCMC).

# Estructura: el bloque principal (secciones 0-12) se ejecuta primero y, a
# continuación, en la misma sesión, el bloque de extensiones y anexo (A-F).
# Las tablas y figuras de la tesis usan el mismo estilo que el script del event
# study (Script 3 de 3).

# Nota sobre la numeración: las tablas y figuras de este script se numeran en el
# orden en que las produce el script, no en el orden de la tesis. Correspondencia
# con la tesis:
#   Tabla 1  Estadísticos descriptivos            -> Tabla 6
#   Tabla 2  Pruebas de raíz unitaria             -> Tabla 8
#   Tabla 2a Selección de rezagos                 -> Tabla 13
#   Tabla 2b Portmanteau por número de rezagos    -> Tabla 14
#   Tabla 3  Especificación y diagnóstico VAR     -> Tabla 15
#   Tabla 4  Test de Wald, ambas direcciones      -> Tabla 29
#   Tabla 5  Coeficientes posteriores del BVAR    -> Tabla 16
#   Tabla 6  Descomposición de varianza (FEVD)    -> Tabla 17
#   Tabla 7a IRF puntual (BVAR)                   -> Tabla C1
#   Tabla 7b IRF acumulada (VAR(4) bootstrap)     -> Tabla C2
#   Tabla 8  Robustez al orden de Cholesky        -> Tabla C3
#   Tabla 9  Granger bayesiano                    -> Tabla 18
#   Tabla 10 Sensibilidad del Wald a los rezagos  -> Tabla C4
#   Tabla 11 Wald robusto                         -> Tabla 19
#   Tabla A1 Chow y QLR                           -> Tabla C6
#   Tabla A2 VAR bivariado                        -> Tabla C7
#   Tabla A3 ESS (convergencia MCMC)              -> Tabla C8
#   Tabla A4 Estabilidad del BVAR(4)              -> Tabla C9
#   Tabla A5 Umbrales unificados de la IRF        -> Tabla C5
#   Figura 1 Retorno de la BVL y ΔEPU             -> Figura 3
#   Figura 2 IRF puntual                          -> Figura 6
#   Figura 3 IRF acumulada                        -> Figura 7
#   Figura 4 FEVD                                 -> Figura D5
#   Figura 5 Coeficientes de ΔEPU por rezago      -> Figura D6
#   Figura 6 Sensibilidad del Wald a los rezagos  -> Figura D7
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. LIBRERÍAS
# ------------------------------------------------------------------------------
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")

library(dplyr)
library(lubridate)
library(readr)
library(tseries)
library(vars)
library(car)
library(BVAR)
library(strucchange)
library(coda)
library(tidyr)
library(stringr)
library(ggplot2)
library(scales)
library(flextable)
library(officer)

recode <- dplyr::recode   # evita el conflicto entre car::recode y dplyr::recode

DIR_OUT <- "resultados_H2"
dir.create(DIR_OUT, showWarnings = FALSE)
DEC <- "."   # marca decimal en tablas y figuras

# --- Formato numérico (definido aquí porque se usa desde la sección 8) --------
# Punto decimal, coma de miles y signo menos tipográfico (−).
fmt <- function(x, d = 2) ifelse(is.na(x), "–",
                                 gsub("-", "−", formatC(x, format = "f", digits = d, decimal.mark = DEC, big.mark = ","), fixed = TRUE))
fmt_p <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, paste0("<0", DEC, "001"),
                                                  formatC(p, format = "f", digits = 3, decimal.mark = DEC)))

# ==============================================================================
# 1. CARGA Y UNIÓN DE DATOS
# ==============================================================================

datos_var <- read_delim("modelo_var.csv", delim = ";",
                        col_types = cols(Fecha = col_character(),
                                         EPU_PER_allpress = col_double(),
                                         tipo_cambio = col_double(),
                                         tasa_referencia = col_double(),
                                         cobre = col_double())) %>%
  mutate(year_month = floor_date(dmy(Fecha), "month"))

bvl <- read_delim("bvl_diario_2016_2025.csv", delim = ";",
                  col_types = cols(Fecha = col_character(), igbvl = col_double())) %>%
  mutate(Fecha = dmy(Fecha)) %>%
  arrange(Fecha) %>%
  mutate(igbvl = if_else(Fecha == as.Date("2024-06-21"), 29781.32, igbvl))  # corrección de dato verificado (21/06/2024)

bvl_mensual <- bvl %>%
  mutate(year_month = floor_date(Fecha, "month")) %>%
  group_by(year_month) %>%
  slice_max(Fecha, n = 1) %>%
  ungroup() %>%
  arrange(year_month) %>%
  mutate(retorno_bvl = 100 * (log(igbvl) - log(lag(igbvl)))) %>%
  filter(!is.na(retorno_bvl)) %>%
  dplyr::select(year_month, retorno_bvl)

datos <- bvl_mensual %>%
  inner_join(datos_var, by = "year_month") %>%
  arrange(year_month)

cat("Observaciones finales:", nrow(datos), "\n")
cat("Rango:", format(min(datos$year_month)), "a", format(max(datos$year_month)), "\n")
stopifnot(sum(is.na(datos)) == 0)

# --- Verificación de la alineación de fechas ---
cat("\n=== VERIFICACIÓN: primeras fechas de cada fuente tras el merge ===\n")
print(head(datos_var %>% dplyr::select(Fecha, year_month, EPU_PER_allpress), 6))
print(
  bvl %>% mutate(year_month = floor_date(Fecha, "month")) %>%
    group_by(year_month) %>% slice_max(Fecha, n = 1) %>%
    ungroup() %>% dplyr::select(year_month, Fecha) %>% head(6)
)
cat("Confirmar manualmente que el día de cierre de la BVL cae dentro del mismo\n")
cat("mes calendario que la fecha reportada de EPU_PER_allpress, y que no hay\n")
cat("rezago de publicación sistemático en la fuente original del índice EPU.\n")

# ==============================================================================
# 2. DIFERENCIACIÓN, ESTACIONALIDAD Y ESTACIONARIEDAD
# ==============================================================================

# --- 2.1 Construcción de las variables en diferencias ---------------------
datos <- datos %>%
  mutate(
    d_epu   = EPU_PER_allpress - lag(EPU_PER_allpress),
    d_tc    = 100 * (log(tipo_cambio) - log(lag(tipo_cambio))),
    d_tasa  = tasa_referencia - lag(tasa_referencia),
    d_cobre = 100 * (log(cobre) - log(lag(cobre)))
  ) %>%
  filter(!is.na(d_epu)) %>%
  mutate(mes = month(year_month))

cat("\nObservaciones tras diferenciar:", nrow(datos), "\n")

# --- Período real de la muestra (se usa en títulos y notas de tablas/figuras) ---
per_ini <- format(min(datos$year_month), "%Y-%m")
per_fin <- format(max(datos$year_month), "%Y-%m")
cat(sprintf("Período muestral (tras diferenciar): %s a %s | %d meses | VAR(4): %d obs. efectivas\n",
            per_ini, per_fin, nrow(datos), nrow(datos) - 4))
if (per_ini != "2016-03")
  warning("La muestra no empieza en 2016-03, pero var_ts usa start = c(2016, 3). Revisar.")

# --- 2.2 Estructura de datos y estadísticas descriptivas -------------------
cat("\n", strrep("=", 80), "\n", sep = "")
cat("ESTRUCTURA DE DATOS\n")
cat(strrep("=", 80), "\n", sep = "")
cat("Período:", format(min(datos$year_month)), "a", format(max(datos$year_month)), "\n")
cat("Observaciones:", nrow(datos), "\n\n")

cat(strrep("-", 80), "\n", sep = "")
cat("VALORES FALTANTES\n")
cat(strrep("-", 80), "\n", sep = "")
faltantes <- sapply(datos, function(x) sum(is.na(x)))
if (sum(faltantes) > 0) print(faltantes[faltantes > 0]) else cat("No hay valores faltantes\n")

cat("\n", strrep("-", 80), "\n", sep = "")
cat("ESTADÍSTICAS DESCRIPTIVAS (niveles y variables finales del VAR)\n")
cat(strrep("-", 80), "\n", sep = "")
print(summary(datos[, c("retorno_bvl", "EPU_PER_allpress", "tipo_cambio",
                        "tasa_referencia", "cobre", "d_epu", "d_tc", "d_tasa", "d_cobre")]))

# --- 2.3 Estacionalidad: descomposición + Kruskal-Wallis + ACF -------------
variables_nivel <- c("EPU_PER_allpress", "tipo_cambio", "tasa_referencia", "cobre")

cat("\n", strrep("=", 80), "\n", sep = "")
cat("DESCOMPOSICIÓN ESTACIONAL (modelo aditivo, periodo = 12 meses)\n")
cat(strrep("=", 80), "\n", sep = "")

fecha_inicio <- c(year(min(datos$year_month)), month(min(datos$year_month)))

for (v in variables_nivel) {
  cat("Descomponiendo:", v, "\n")
  serie_ts <- ts(datos[[v]], start = fecha_inicio, frequency = 12)
  descomp  <- decompose(serie_ts, type = "additive")
  
  png(file.path(DIR_OUT, paste0("Descomposicion_", v, ".png")), width = 900, height = 700, res = 120)
  plot(descomp)
  dev.off()
}
cat("Gráficos exportados como Descomposicion_<variable>.png\n")

cat("\n", strrep("=", 80), "\n", sep = "")
cat("TEST DE KRUSKAL-WALLIS PARA ESTACIONALIDAD\n")
cat(strrep("=", 80), "\n", sep = "")
cat("H0: no existen diferencias significativas entre meses | alpha = 0.05\n\n")

for (v in variables_nivel) {
  kw  <- kruskal.test(datos[[v]] ~ factor(datos$mes))
  sig <- ifelse(kw$p.value < 0.05, "Estacionalidad significativa", "No significativo")
  cat(sprintf("%-20s | H = %8.3f | p-valor = %.4f | %s\n",
              v, kw$statistic, kw$p.value, sig))
}

cat("\n", strrep("=", 80), "\n", sep = "")
cat("ACF — rezagos estacionales resaltados en k = 12, 24, 36\n")
cat(strrep("=", 80), "\n", sep = "")

for (v in variables_nivel) {
  png(file.path(DIR_OUT, paste0("ACF_", v, ".png")), width = 800, height = 500, res = 120)
  acf(datos[[v]], lag.max = min(36, nrow(datos) - 1), main = paste("ACF:", v))
  abline(v = c(12, 24, 36), col = "red", lty = 2)
  dev.off()
}
cat("Gráficos ACF exportados como ACF_<variable>.png\n")
cat("NOTA: con ~10 años de datos mensuales el patrón estacional (si existe)\n")
cat("se estima con pocos ciclos completos; usar Kruskal-Wallis como criterio\n")
cat("principal y el ACF como apoyo visual, no al revés.\n")

# --- 2.4 Estacionariedad: ADF + KPSS + Phillips-Perron (desempate) ---------
# Si ADF (H0: raíz unitaria) y KPSS (H0: estacionaria) coinciden, esa
# es la conclusión. Si discrepan, Phillips-Perron (H0: raíz unitaria) desempata.

es_estacionaria <- function(serie) {
  serie   <- na.omit(serie)
  adf_ok  <- suppressWarnings(adf.test(serie)$p.value)  < 0.05
  kpss_ok <- suppressWarnings(kpss.test(serie, null = "Level")$p.value) > 0.05
  if (adf_ok == kpss_ok) return(adf_ok)
  suppressWarnings(pp.test(serie)$p.value) < 0.05   # desempate
}

diagnosticar_estacionariedad <- function(serie, nombre, max_d = 2) {
  serie <- na.omit(serie)
  adf_nivel  <- suppressWarnings(adf.test(serie))
  kpss_nivel <- suppressWarnings(kpss.test(serie, null = "Level"))
  pp_nivel   <- suppressWarnings(pp.test(serie))
  adf_ok  <- adf_nivel$p.value  < 0.05
  kpss_ok <- kpss_nivel$p.value > 0.05
  discrepan <- adf_ok != kpss_ok
  
  s <- serie
  orden <- NA_integer_
  for (d in 0:max_d) {
    if (es_estacionaria(s)) { orden <- d; break }
    s <- diff(s)
  }
  etiqueta <- if (is.na(orden)) paste0("I(", max_d + 1, ")+") else paste0("I(", orden, ")")
  
  data.frame(
    Variable    = nombre,
    ADF_stat    = round(unname(adf_nivel$statistic), 4),
    ADF_p       = round(adf_nivel$p.value, 4),
    KPSS_stat   = round(unname(kpss_nivel$statistic), 4),
    KPSS_p      = round(kpss_nivel$p.value, 4),
    PP_p        = round(pp_nivel$p.value, 4),
    Discrepan_ADF_KPSS = discrepan,
    Orden       = etiqueta,
    stringsAsFactors = FALSE
  )
}

cat("\n", strrep("=", 80), "\n", sep = "")
cat("ESTACIONARIEDAD EN NIVEL — ADF + KPSS + PHILLIPS-PERRON\n")
cat(strrep("=", 80), "\n", sep = "")

tabla_estac_nivel <- do.call(rbind, lapply(variables_nivel, function(v) {
  diagnosticar_estacionariedad(datos[[v]], v)
}))
print(tabla_estac_nivel, row.names = FALSE)

cat("\n", strrep("=", 80), "\n", sep = "")
cat("ESTACIONARIEDAD — VARIABLES FINALES DEL VAR (retorno_bvl y diferencias)\n")
cat(strrep("=", 80), "\n", sep = "")

variables_diff <- c("retorno_bvl", "d_epu", "d_tc", "d_tasa", "d_cobre")
tabla_estac_diff <- do.call(rbind, lapply(variables_diff, function(v) {
  diagnosticar_estacionariedad(datos[[v]], v)
}))
print(tabla_estac_diff, row.names = FALSE)

cat("\nNOTA: 'retorno_bvl' se construye por definición como un log-retorno\n")
cat("(ya diferenciado); se incluye aquí como verificación final de que el\n")
cat("VAR se estima enteramente sobre series I(0), no porque exista una\n")
cat("versión en nivel de esta variable dentro del sistema.\n")

if (any(tabla_estac_diff$Discrepan_ADF_KPSS)) {
  vars_disc <- tabla_estac_diff$Variable[tabla_estac_diff$Discrepan_ADF_KPSS]
  cat("\nNOTA: ADF y KPSS discreparon para:", paste(vars_disc, collapse = ", "),
      "; se usó Phillips-Perron como desempate (ver columna PP_p).\n")
}

if (all(tabla_estac_diff$Orden == "I(0)")) {
  cat("\nTodas las variables finales del VAR se diagnostican como I(0):\n")
  cat("queda justificado empíricamente el uso de un VAR en diferencias\n")
  cat("(no se requiere VECM).\n")
} else {
  vars_no_i0 <- tabla_estac_diff$Variable[tabla_estac_diff$Orden != "I(0)"]
  cat("\n*** ALERTA: no se diagnostican como I(0):", paste(vars_no_i0, collapse = ", "), "\n")
  cat("Revisar antes de continuar — estimar un VAR sobre series no estacionarias\n")
  cat("puede producir resultados espurios. Alternativas: diferenciar de nuevo,\n")
  cat("o evaluar cointegración/VECM.\n")
}

niveles_i0 <- tabla_estac_nivel$Variable[tabla_estac_nivel$Orden == "I(0)"]
if (length(niveles_i0) > 0) {
  cat("\nNOTA: en nivel, se diagnostican como I(0):", paste(niveles_i0, collapse = ", "), "\n")
  cat("Diferenciarlas igual es una decisión conservadora (el VAR modela el cambio\n")
  cat("de la variable, no su nivel), no un requisito estadístico estricto.\n")
}

write.csv(tabla_estac_nivel, file.path(DIR_OUT, "Estacionariedad_niveles.csv"), row.names = FALSE)
write.csv(tabla_estac_diff,  file.path(DIR_OUT, "Estacionariedad_diferencias.csv"), row.names = FALSE)

# ==============================================================================
# 3. CONTEXTO NARRATIVO — meses de mayor variación EPU (sin eliminar nada)
# ==============================================================================

eventos_epu <- datos %>%
  filter(abs(d_epu) >= 200) %>%
  arrange(desc(abs(d_epu))) %>%
  dplyr::select(year_month, d_epu, EPU_PER_allpress)

cat("\n=== CONTEXTO NARRATIVO: meses con mayor variación de EPU ===\n")
print(eventos_epu)

# ==============================================================================
# 4. MATRIZ DE VARIABLES ENDÓGENAS — ORDEN ORIGINAL (retorno_bvl primero)
#    Justificación teórica: Hipótesis de Mercados Adaptativos (Lo, 2004).
#    Justificación empírica: ver correlación residual del VAR(4), sección 6.2.
# ==============================================================================

var_names <- c("retorno_bvl", "d_epu", "d_tc", "d_tasa", "d_cobre")

var_data <- datos %>%
  dplyr::select(all_of(var_names)) %>%
  as.data.frame()

lag_select <- VARselect(var_data, lag.max = 6, type = "const")
print(lag_select$selection)
print(lag_select$criteria)
cat("\nSe usa p = 4 (AIC/FPE) sobre p = 1 (BIC/HQ): ver justificación extendida\n")
cat("en el capítulo de metodología — el VAR(1) está mal especificado por\n")
cat("autocorrelación residual (sección 5).\n")

cat("\n=== MATRIZ DE CORRELACIÓN ENTRE VARIABLES DE CONTROL ===\n")
cor_reg <- cor(datos[, c("d_epu", "d_tc", "d_tasa", "d_cobre")])
print(round(cor_reg, 3))
max_cor_reg <- max(abs(cor_reg[upper.tri(cor_reg)]))
if (max_cor_reg < 0.5) {
  cat(sprintf("Máxima |correlación| entre controles = %.3f: sin evidencia de\n", max_cor_reg))
  cat("multicolinealidad severa que distorsione los errores estándar del VAR.\n")
} else {
  cat(sprintf("Máxima |correlación| entre controles = %.3f: revisar sensibilidad\n", max_cor_reg))
  cat("de los errores estándar a la colinealidad.\n")
}

cat("\n=== AUTOCORRELACIÓN DE d_epu CON SUS PROPIOS REZAGOS ===\n")
acf_d_epu <- acf(datos$d_epu, lag.max = 4, plot = FALSE)
print(acf_d_epu)
lag_matrix <- embed(var_data$d_epu, 5)
colnames(lag_matrix) <- c("d_epu_t", "d_epu_l1", "d_epu_l2", "d_epu_l3", "d_epu_l4")
cat("\nCorrelación entre rezagos de d_epu (patrón de sobre-reacción/corrección):\n")
print(round(cor(lag_matrix[, -1]), 3))
rho1_depu <- acf_d_epu$acf[2]
if (rho1_depu < -0.3) {
  cat(sprintf("\nAutocorrelación de primer orden = %.3f: patrón alternante (pico\n", rho1_depu))
  cat("seguido de corrección). Relevante para interpretar el patrón temporal de\n")
  cat("los coeficientes en el VAR; mencionar como matiz en la discusión.\n")
} else {
  cat(sprintf("\nAutocorrelación de primer orden = %.3f: sin patrón alternante marcado.\n", rho1_depu))
}

# ==============================================================================
# 5. VAR(1) DE REFERENCIA Y DIAGNÓSTICO
# ==============================================================================

var_model <- VAR(var_data, p = 1, type = "const")

cat("\n=== DIAGNÓSTICO DE AUTOCORRELACIÓN RESIDUAL — VAR(1) ===\n")
pt_var1 <- serial.test(var_model, lags.pt = 12, type = "PT.asymptotic")
print(pt_var1)

cat("\n--- Granger: d_epu -> sistema (VAR(1), referencia) ---\n")
print(causality(var_model, cause = "d_epu"))

cat("\n--- Granger: retorno_bvl -> sistema (chequeo de causalidad inversa) ---\n")
print(causality(var_model, cause = "retorno_bvl"))

resid_var1 <- residuals(var_model)
cat("\n=== ARCH-LM EN RESIDUOS DEL VAR(1) ===\n")
if (requireNamespace("FinTS", quietly = TRUE)) {
  library(FinTS)
  for (col in colnames(resid_var1)) {
    cat("\n---", col, "---\n")
    print(ArchTest(resid_var1[, col], lags = 10))
  }
  cat("\nAusencia de ARCH fuerte en los residuos del VAR no contradice el uso\n")
  cat("de un modelo GARCH-MIDAS en H1: mencionar como complementariedad explícita\n")
  cat("entre hipótesis específicas en el capítulo de discusión.\n")
} else {
  cat("Paquete FinTS no disponible; instalar con install.packages('FinTS') para\n")
  cat("correr este chequeo.\n")
}

# ==============================================================================
# 6. VAR(4) — DIAGNÓSTICO DE SOBREPARAMETRIZACIÓN + WALD CONJUNTO
# ==============================================================================

var_model_4 <- VAR(var_data, p = 4, type = "const")

n_obs <- nrow(var_data) - 4
n_params_por_ecuacion <- 5 * 4 + 1
n_params_ecuaciones <- 5 * n_params_por_ecuacion   # no incluye Sigma (15 parámetros más)
cat("\nObs. efectivas:", n_obs,
    "| Parámetros por ecuación:", n_params_por_ecuacion,
    "| Obs./parámetro (por ecuación):", round(n_obs / n_params_por_ecuacion, 2), "\n")
cat("Parámetros de las 5 ecuaciones (sin contar Sigma, que agrega 15 más):",
    n_params_ecuaciones,
    "| Obs./parámetro (sistema):", round(n_obs / n_params_ecuaciones, 2), "\n")
if (n_obs / n_params_ecuaciones < 5) {
  cat("El sistema completo está ajustado con poca holgura (razón obs/parámetro\n")
  cat("baja a nivel de todo el sistema, aunque cada ecuación individual tiene\n")
  cat("una razón más cómoda). Por eso el VAR(4) se usa como robustez puntual\n")
  cat("(Wald conjunto, IRF bootstrap), no como modelo principal de inferencia\n")
  cat("— ese rol lo cumple el BVAR con shrinkage (sección 8).\n")
}

# --- 6.1 Autocorrelación residual del VAR(4) --------------------------------
cat("\n=== DIAGNÓSTICO DE AUTOCORRELACIÓN RESIDUAL — VAR(4) ===\n")
pt_var4 <- serial.test(var_model_4, lags.pt = 12, type = "PT.asymptotic")
print(pt_var4)

# --- Portmanteau para p = 1..6 (respalda la regla de desempate de la tesis:
#     entre criterios en conflicto, se elige el p que elimina la autocorrelación serial) ---
pt_por_p <- do.call(rbind, lapply(1:6, function(p) {
  vm <- vars::VAR(var_data, p = p, type = "const")
  st <- vars::serial.test(vm, lags.pt = 12, type = "PT.asymptotic")
  data.frame(p = p, Chi2 = unname(st$serial$statistic),
             gl = unname(st$serial$parameter), p_valor = st$serial$p.value)
}))
cat("\n=== PORTMANTEAU POR NÚMERO DE REZAGOS (lags.pt = 12) ===\n")
print(pt_por_p %>% mutate(across(c(Chi2, p_valor), ~ round(.x, 4))), row.names = FALSE)
p_limpio <- pt_por_p$p[which(pt_por_p$p_valor > 0.05)[1]]
cat("Menor p sin autocorrelación residual al 5%:", ifelse(is.na(p_limpio), "ninguno", p_limpio), "\n")
if (!is.na(p_limpio) && p_limpio != 4)
  cat("*** AVISO: el menor p que limpia la autocorrelación NO es 4; revisar la elección de p = 4.\n")

# --- 6.2 Diagnósticos adicionales del VAR(4) -------------------------
cat("\n=== DIAGNÓSTICOS ADICIONALES DEL VAR(4) ===\n")
cat("Raíces del polinomio característico:\n")
print(round(roots(var_model_4), 4))
raiz_max_var4 <- max(roots(var_model_4))
cat(sprintf("Raíz máxima: %.4f | Estable (< 1): %s\n", raiz_max_var4, raiz_max_var4 < 1))

cat("\n--- Normalidad multivariada de los residuos (Jarque-Bera) ---\n")
jb_var4 <- normality.test(var_model_4, multivariate.only = TRUE)
print(jb_var4)

cat("\n--- ARCH multivariado en los residuos ---\n")
arch_var4 <- arch.test(var_model_4, lags.multi = 5, multivariate.only = TRUE)
print(arch_var4)

cat("\n--- Correlación contemporánea de los residuos del VAR(4) ---\n")
cor_resid_var4 <- cor(residuals(var_model_4))
print(round(cor_resid_var4, 3))
cor_bvl_epu <- cor_resid_var4["retorno_bvl", "d_epu"]
cat(sprintf("\nCorrelación residual retorno_bvl-d_epu = %.3f: %s\n", cor_bvl_epu,
            if (abs(cor_bvl_epu) < 0.15) {
              "cercana a cero, lo que explica empíricamente por qué el ordenamiento\nde Cholesky (sección 9) apenas altera la IRF: hay poco efecto contemporáneo\nque asignar a una u otra variable."
            } else {
              "no despreciable: el orden de Cholesky sí podría influir en el reparto\ndel efecto contemporáneo entre retorno_bvl y d_epu."
            }))

y <- var_data$retorno_bvl[5:nrow(var_data)]
X <- cbind(
  lag(var_data$retorno_bvl, 1)[5:nrow(var_data)], lag(var_data$d_epu, 1)[5:nrow(var_data)],
  lag(var_data$d_tc, 1)[5:nrow(var_data)], lag(var_data$d_tasa, 1)[5:nrow(var_data)],
  lag(var_data$d_cobre, 1)[5:nrow(var_data)],
  lag(var_data$retorno_bvl, 2)[5:nrow(var_data)], lag(var_data$d_epu, 2)[5:nrow(var_data)],
  lag(var_data$d_tc, 2)[5:nrow(var_data)], lag(var_data$d_tasa, 2)[5:nrow(var_data)],
  lag(var_data$d_cobre, 2)[5:nrow(var_data)],
  lag(var_data$retorno_bvl, 3)[5:nrow(var_data)], lag(var_data$d_epu, 3)[5:nrow(var_data)],
  lag(var_data$d_tc, 3)[5:nrow(var_data)], lag(var_data$d_tasa, 3)[5:nrow(var_data)],
  lag(var_data$d_cobre, 3)[5:nrow(var_data)],
  lag(var_data$retorno_bvl, 4)[5:nrow(var_data)], lag(var_data$d_epu, 4)[5:nrow(var_data)],
  lag(var_data$d_tc, 4)[5:nrow(var_data)], lag(var_data$d_tasa, 4)[5:nrow(var_data)],
  lag(var_data$d_cobre, 4)[5:nrow(var_data)],
  1
)
colnames(X) <- c(
  "retorno_bvl.l1","d_epu.l1","d_tc.l1","d_tasa.l1","d_cobre.l1",
  "retorno_bvl.l2","d_epu.l2","d_tc.l2","d_tasa.l2","d_cobre.l2",
  "retorno_bvl.l3","d_epu.l3","d_tc.l3","d_tasa.l3","d_cobre.l3",
  "retorno_bvl.l4","d_epu.l4","d_tc.l4","d_tasa.l4","d_cobre.l4",
  "const"
)
lm_retorno <- lm(y ~ X - 1)

cat("\n=== TEST WALD: d_epu.l1 = d_epu.l2 = d_epu.l3 = d_epu.l4 = 0 ===\n")
cat("(Ecuación de retorno_bvl: d_epu -> retorno_bvl)\n")
wald_epu <- linearHypothesis(lm_retorno,
                             c("Xd_epu.l1 = 0", "Xd_epu.l2 = 0", "Xd_epu.l3 = 0", "Xd_epu.l4 = 0"),
                             test = "F")
print(wald_epu)

# --- 6.3 Wald en la dirección inversa: retorno_bvl -> d_epu ---------
cat("\n=== TEST WALD (DIRECCIÓN INVERSA): retorno_bvl.l1 = ... = retorno_bvl.l4 = 0 ===\n")
cat("(Ecuación de d_epu: retorno_bvl -> d_epu; evalúa retroalimentación)\n")
eq_d_epu <- var_model_4$varresult[["d_epu"]]
wald_bvl_sobre_epu <- linearHypothesis(
  eq_d_epu, paste0("retorno_bvl.l", 1:4, " = 0"), test = "F"
)
print(wald_bvl_sobre_epu)
if (wald_bvl_sobre_epu$`Pr(>F)`[2] < 0.05) {
  cat("\nHay retroalimentación: retorno_bvl también predice d_epu en el VAR(4).\n")
  cat("H2 se sostiene, pero debe reportarse junto con esta causalidad inversa,\n")
  cat("no como un canal unidireccional aislado.\n")
} else {
  cat("\nSin evidencia de causalidad inversa significativa en el VAR(4).\n")
}

coef_v4 <- coef(var_model_4)$retorno_bvl
coef_v4_epu <- coef_v4[grep("d_epu", rownames(coef_v4)), c("Estimate", "Std. Error", "Pr(>|t|)")]
cat("\n=== VAR(4) frecuentista — coeficientes individuales de d_epu (referencia) ===\n")
print(coef_v4_epu)

# --- 6.4 IRF bootstrap frecuentista ------------------------------------------
cat("\n=== IRF BOOTSTRAP (VAR(4) frecuentista, 500 réplicas, CI 95%) ===\n")
set.seed(123)
irf_epu_bvl_boot <- vars::irf(var_model_4, impulse = "d_epu", response = "retorno_bvl",
                              n.ahead = 11, ci = 0.95, boot = TRUE, runs = 500)
print(irf_epu_bvl_boot)
cat("Esta IRF no depende de un prior bayesiano; su similitud con la IRF del BVAR\n")
cat("(sección 8.5) muestra robustez al método de estimación DENTRO de la misma\n")
cat("especificación (mismos datos, mismos rezagos) — no son fuentes independientes.\n")

# --- 6.5 IRF acumulada del VAR(4) bootstrap -------------------------
cat("\n=== IRF ACUMULADA (VAR(4) bootstrap) ===\n")
set.seed(123)
irf_epu_bvl_boot_acum <- vars::irf(var_model_4, impulse = "d_epu", response = "retorno_bvl",
                                   n.ahead = 11, ci = 0.95, boot = TRUE, runs = 500,
                                   cumulative = TRUE)
tabla_irf_acum_var4 <- data.frame(
  Mes      = 0:11,
  Estimado = round(irf_epu_bvl_boot_acum$irf$d_epu[, 1], 4),
  IC95_inf = round(irf_epu_bvl_boot_acum$Lower$d_epu[, 1], 4),
  IC95_sup = round(irf_epu_bvl_boot_acum$Upper$d_epu[, 1], 4)
)
tabla_irf_acum_var4$Sig95 <- ifelse(tabla_irf_acum_var4$IC95_inf > 0 | tabla_irf_acum_var4$IC95_sup < 0, "Si", "No")
print(tabla_irf_acum_var4)
cat("Si el IC95% del efecto acumulado no se separa de cero en los horizontes\n")
cat("largos, no corresponde afirmar un signo agregado del efecto; reportar como\n")
cat("'poder predictivo con dinámica oscilante', que es lo único que exige H2.\n")

cat("\n=== VAR REDUCIDO (bivariado retorno_bvl, d_epu), p=4 para comparación justa ===\n")
var_data_reducido <- datos %>% dplyr::select(retorno_bvl, d_epu) %>% as.data.frame()
var_model_r4 <- vars::VAR(var_data_reducido, p = 4, type = "const")
caus_r4 <- vars::causality(var_model_r4, cause = "d_epu")   # se guarda para el anexo
print(caus_r4)
coef_r4 <- coef(var_model_r4)$retorno_bvl
coef_r4_epu <- coef_r4[grep("d_epu", rownames(coef_r4)), c("Estimate", "Pr(>|t|)")]
print(coef_r4_epu)
cat("Nota: sin controles, la significancia individual de d_epu.l3/l4 baja al\n")
cat("10% (no se mantiene al 5%); el test conjunto de Granger sí pasa al 5%\n")
cat("pero de forma marginal. Reportar como atenuación del efecto, no como\n")
cat("evidencia más fuerte — el efecto sí depende en parte de d_tc/d_tasa/d_cobre.\n")

# ==============================================================================
# 7. CHOW + QLR (usa el 100% de las observaciones)
# ==============================================================================

fecha_corte <- as.Date("2020-03-01")
fechas_modelo <- datos$year_month[5:nrow(datos)]
grupo_post <- fechas_modelo >= fecha_corte

df_chow <- data.frame(y = y, X[, -ncol(X)])
chow_test <- sctest(y ~ ., data = df_chow, type = "Chow", point = sum(!grupo_post))
cat("\n=== TEST DE CHOW (fecha fija:", format(fecha_corte), ") ===\n")
print(chow_test)

qlr_test <- Fstats(y ~ ., data = df_chow, from = 0.15, to = 0.85)

# qlr_test$breakpoint ya está referido a la muestra completa.
punto_optimo <- fechas_modelo[qlr_test$breakpoint]
from_efectivo <- qlr_test$breakpoint - which.max(qlr_test$Fstats) + 1
to_efectivo   <- from_efectivo + length(qlr_test$Fstats) - 1
cat(sprintf("\nRango efectivo evaluado por el QLR: observaciones %d a %d de %d (%.1f%%-%.1f%%)\n",
            from_efectivo, to_efectivo, length(fechas_modelo),
            100 * from_efectivo / length(fechas_modelo), 100 * to_efectivo / length(fechas_modelo)))
cat("\n=== QLR: punto de quiebre óptimo =", format(punto_optimo), "===\n")
qlr_sup <- sctest(qlr_test, type = "supF")
print(qlr_sup)
cat("Redactar como evidencia MARGINAL si p ~ 0.07 (no concluyente al 5%).\n")

# ==============================================================================
# 8. BVAR(4) MINNESOTA — MODELO PRINCIPAL (prior por defecto, b=1)
# ==============================================================================

var_ts <- ts(var_data, start = c(2016, 3), frequency = 12)  # marzo 2016: primer mes tras diferenciar

set.seed(123)
bvar_model <- BVAR::bvar(var_ts, lags = 4, n_draw = 10000, n_burn = 5000)  # prior default

lambda_optimo <- as.numeric(bvar_model$optim$par["lambda"])
cat("\nLambda óptimo (prior default b=1):", round(lambda_optimo, 5), "\n")
summary(bvar_model)

# --- 8.1 Coeficientes de d_epu en la ecuación de retorno_bvl, IC 90% ---
post <- bvar_model$beta
n_coef <- dim(post)[2]
n_eq   <- dim(post)[3]

coef_names <- c("const", paste0(rep(var_names, times = 4), ".l", rep(1:4, each = 5)))
stopifnot(length(coef_names) == n_coef)

bvar_summary <- data.frame()
for (eq in 1:n_eq) {
  for (j in 1:n_coef) {
    draws <- post[, j, eq]
    bvar_summary <- rbind(bvar_summary, data.frame(
      Ecuacion = var_names[eq],
      Coeficiente = coef_names[j],
      Mediana = median(draws),
      P05 = as.numeric(quantile(draws, 0.05)),
      P95 = as.numeric(quantile(draws, 0.95)),
      Significativo_90 = ifelse(as.numeric(quantile(draws, 0.05)) > 0 |
                                  as.numeric(quantile(draws, 0.95)) < 0, "Si", "No")
    ))
  }
}

# IC_90 con fmt(): sin notación científica (ej. "4e-04"), punto decimal y signo "−".
# Se conservan P05 y P95 numéricos para la Figura 5.
tabla_epu_bvl <- bvar_summary %>%
  dplyr::filter(Ecuacion == "retorno_bvl", grepl("d_epu", Coeficiente)) %>%
  dplyr::mutate(IC_90 = paste0("[", fmt(P05, 4), "; ", fmt(P95, 4), "]"),
                Mediana = round(Mediana, 4)) %>%
  dplyr::select(Coeficiente, Mediana, P05, P95, IC_90, Significativo_90)

cat("\n=== BVAR(4) — coeficientes de d_epu en la ecuación de retorno_bvl ===\n")
print(tabla_epu_bvl)
cat("NOTA: esta tabla es sensible a la especificación del prior. Usar la IRF\n")
cat("(8.5) como evidencia principal, no esta tabla en solitario.\n")

# --- 8.2 Diagnóstico de convergencia MCMC ---
png(file.path(DIR_OUT, "MCMC_convergencia.png"), width = 900, height = 400, res = 120)
plot(bvar_model)
dev.off()

idx_epu_coefs <- grep("d_epu", coef_names)
ess_epu <- sapply(idx_epu_coefs, function(j) effectiveSize(as.mcmc(post[, j, 1])))
names(ess_epu) <- coef_names[idx_epu_coefs]
cat("\nESS para coeficientes de d_epu:\n")
print(round(ess_epu, 0))
cat("Regla práctica: ESS > 1000 (de 5000 sorteos post-burn-in) es aceptable.\n")

# --- 8.3 Estabilidad: distribución posterior de la raíz máxima ---
K <- bvar_model$meta$K; M <- bvar_model$meta$M; lags <- bvar_model$meta$lags
n_draws <- dim(post)[1]
raiz_max_draws <- numeric(n_draws)
for (i in 1:n_draws) {
  comp_i <- BVAR:::get_beta_comp(post[i, , ], K, M, lags)
  raiz_max_draws[i] <- max(Mod(eigen(comp_i, only.values = TRUE)$values))
}
pct_estables <- mean(raiz_max_draws < 1) * 100
cat("\nEstabilidad BVAR(4) — Media raíz máx:", round(mean(raiz_max_draws), 4),
    "| % sorteos estables:", round(pct_estables, 2), "%\n")

# --- 8.4 FEVD (índices dinámicos según var_names) ---
bvar_fevd <- BVAR::fevd(bvar_model)
quants_fevd <- bvar_fevd$quants

idx_resp_bvl <- which(var_names == "retorno_bvl")

fevd_table <- data.frame(
  Mes         = 1:6,
  retorno_bvl = round(quants_fevd["50%", idx_resp_bvl, 1:6, which(var_names == "retorno_bvl")], 4),
  d_epu       = round(quants_fevd["50%", idx_resp_bvl, 1:6, which(var_names == "d_epu")], 4),
  d_tc        = round(quants_fevd["50%", idx_resp_bvl, 1:6, which(var_names == "d_tc")], 4),
  d_tasa      = round(quants_fevd["50%", idx_resp_bvl, 1:6, which(var_names == "d_tasa")], 4),
  d_cobre     = round(quants_fevd["50%", idx_resp_bvl, 1:6, which(var_names == "d_cobre")], 4)
)
cat("\n=== FEVD BVAR(4): varianza del retorno_bvl explicada por cada shock ===\n")
print(fevd_table)
cat("\nA 6 meses, EPU explica el", round(fevd_table$d_epu[6] * 100, 2),
    "% de la varianza del error de predicción del retorno BVL.\n")

# --- 8.5 IRF: gráfico + tabla numérica — evidencia principal para H2 ---
bvar_irf <- BVAR::irf(bvar_model, conf_bands = 0.05)
irf_quants <- bvar_irf$quants

percentile_labels <- dimnames(irf_quants)[[1]]
p_low  <- percentile_labels[1]
p_mid  <- percentile_labels[grepl("50", percentile_labels)][1]
p_high <- percentile_labels[length(percentile_labels)]

idx_imp_epu  <- which(var_names == "d_epu")
horizonte_irf <- 12

tabla_irf_epu_bvl <- data.frame(
  Mes     = 0:(horizonte_irf - 1),
  P_low   = round(irf_quants[p_low,  idx_resp_bvl, 1:horizonte_irf, idx_imp_epu], 4),
  Mediana = round(irf_quants[p_mid,  idx_resp_bvl, 1:horizonte_irf, idx_imp_epu], 4),
  P_high  = round(irf_quants[p_high, idx_resp_bvl, 1:horizonte_irf, idx_imp_epu], 4)
) %>%
  mutate(Significativo_90 = ifelse(P_low > 0 | P_high < 0, "Si", "No"))

cat("\n=== IRF: respuesta de retorno_bvl a shock de d_epu (orden original:",
    "mes 0 forzado a 0, coherente con Mercados Adaptativos) ===\n")
print(tabla_irf_epu_bvl)
n_sig_irf <- sum(tabla_irf_epu_bvl$Significativo_90 == "Si")
cat(sprintf("\nHorizontes significativos al 90%%: %d de %d probados.\n",
            n_sig_irf, nrow(tabla_irf_epu_bvl)))

png(file.path(DIR_OUT, "IRF_BVAR_panel_completo.png"), width = 900, height = 600, res = 120)
plot(bvar_irf)
dev.off()

# ==============================================================================
# 9. ROBUSTEZ: COMPARACIÓN CON ORDEN DE CHOLESKY ALTERNATIVO (d_epu primero)
# ==============================================================================

var_names_alt <- c("d_epu", "retorno_bvl", "d_tc", "d_tasa", "d_cobre")
var_data_alt  <- datos %>% dplyr::select(all_of(var_names_alt)) %>% as.data.frame()
var_ts_alt    <- ts(var_data_alt, start = c(2016, 3), frequency = 12)

set.seed(123)
bvar_model_alt <- BVAR::bvar(var_ts_alt, lags = 4, n_draw = 10000, n_burn = 5000)  # mismo prior default

bvar_irf_alt <- BVAR::irf(bvar_model_alt, conf_bands = 0.05)
irf_quants_alt <- bvar_irf_alt$quants

idx_resp_bvl_alt <- which(var_names_alt == "retorno_bvl")
idx_imp_epu_alt  <- which(var_names_alt == "d_epu")

tabla_irf_alt <- data.frame(
  Mes     = 0:(horizonte_irf - 1),
  Mediana_orden_alt = round(irf_quants_alt[p_mid, idx_resp_bvl_alt, 1:horizonte_irf, idx_imp_epu_alt], 4)
)

comparacion_cholesky <- data.frame(
  Mes = 0:(horizonte_irf - 1),
  Mediana_orden_original_bvl_primero = tabla_irf_epu_bvl$Mediana,
  Mediana_orden_alt_epu_primero = tabla_irf_alt$Mediana_orden_alt
)
cat("\n=== ROBUSTEZ: comparación de ordenamientos de Cholesky (mismo prior) ===\n")
print(comparacion_cholesky)

desde_mes1  <- comparacion_cholesky$Mes >= 1
mismo_signo <- sign(comparacion_cholesky$Mediana_orden_original_bvl_primero[desde_mes1]) ==
  sign(comparacion_cholesky$Mediana_orden_alt_epu_primero[desde_mes1])
dif_max     <- max(abs(comparacion_cholesky$Mediana_orden_original_bvl_primero[desde_mes1] -
                         comparacion_cholesky$Mediana_orden_alt_epu_primero[desde_mes1]))
cat(sprintf("\nDesde el mes 1: signo coincidente en %.0f%% de los horizontes; diferencia\n",
            100 * mean(mismo_signo)))
cat(sprintf("máxima entre medianas = %.4f.\n", dif_max))
if (all(mismo_signo) && dif_max < 0.1) {
  cat("El resultado de H2 no depende de esta decisión de identificación. Se\n")
  cat("reporta aquí como evidencia de robustez, manteniendo el orden original\n")
  cat("como especificación principal (ver la correlación residual de la\n")
  cat("sección 6.2, que es la base empírica de este resultado).\n")
} else {
  cat("ADVERTENCIA: el ordenamiento altera el signo o la magnitud en algún\n")
  cat("horizonte; revisar antes de reportar la robustez como automática.\n")
}

# ==============================================================================
# 10. EXPORTAR RESULTADOS EN CSV (respaldo bruto)
# ==============================================================================

write.csv(tabla_epu_bvl, file.path(DIR_OUT, "BVAR_coeficientes_d_epu.csv"), row.names = FALSE)
write.csv(fevd_table, file.path(DIR_OUT, "FEVD_BVAR_mediana.csv"), row.names = FALSE)
write.csv(tabla_irf_epu_bvl, file.path(DIR_OUT, "IRF_EPU_sobre_BVL.csv"), row.names = FALSE)
write.csv(tabla_irf_acum_var4, file.path(DIR_OUT, "IRF_acumulada_VAR4_bootstrap.csv"), row.names = FALSE)
write.csv(comparacion_cholesky, file.path(DIR_OUT, "Comparacion_Cholesky.csv"), row.names = FALSE)
write.csv(eventos_epu, file.path(DIR_OUT, "Contexto_eventos_EPU.csv"), row.names = FALSE)

cat("\n========================================\n")
cat("RESUMEN PARA LA TESIS (H2)\n")
cat("========================================\n")
cat("Modelo principal: BVAR(4) Minnesota, prior por defecto (b=1), orden\n")
cat("retorno_bvl->d_epu->d_tc->d_tasa->d_cobre, lambda =", round(lambda_optimo, 5), "\n")
cat("Wald conjunto del VAR(4) (d_epu -> retorno_bvl): F=", round(wald_epu$F[2], 4),
    ", p=", round(wald_epu$`Pr(>F)`[2], 4), "\n", sep = "")
cat("Wald inverso (retorno_bvl -> d_epu): p=", round(wald_bvl_sobre_epu$`Pr(>F)`[2], 4),
    " (retroalimentación)\n", sep = "")
cat("IRF puntual significativa en", n_sig_irf, "de", nrow(tabla_irf_epu_bvl), "horizontes (mes 3).\n")
cat("IRF ACUMULADA no significativa en ningún horizonte: no corresponde afirmar\n")
cat("signo agregado del efecto — reportar como dinámica oscilante.\n")
cat("Robusto al orden de Cholesky (sección 9).\n")

# ==============================================================================
# 11. TABLAS EN WORD (formato de la tesis; mismo estilo que el script del event study)
# ==============================================================================

# --- Funciones de estilo -------------------------------------------------------
# (fmt y fmt_p se definen en la sección 0)
estrellas <- function(p) case_when(is.na(p) ~ "", p < .01 ~ "***", p < .05 ~ "**", p < .10 ~ "*", TRUE ~ "")

ft_apa <- function(df, etiquetas = NULL, spanner = NULL) {
  gruesa <- fp_border(color = "black", width = 1.5)
  fina   <- fp_border(color = "black", width = 0.75)
  ft <- flextable(df)
  if (!is.null(etiquetas)) ft <- set_header_labels(ft, values = etiquetas)
  if (!is.null(spanner))   ft <- add_header_row(ft, values = spanner$valores, colwidths = spanner$anchos)
  ft %>% border_remove() %>%
    hline_top(border = gruesa, part = "header") %>%
    hline_bottom(border = fina, part = "header") %>%
    hline_bottom(border = gruesa, part = "body") %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 10, part = "all") %>%
    align(align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    padding(padding.top = 2, padding.bottom = 2, part = "all") %>%
    autofit()
}

tf <- function(...) fp_text(font.family = "Times New Roman", font.size = 11, ...)
add_tabla <- function(doc, num, titulo, ft, nota) {
  doc %>%
    body_add_fpar(fpar(ftext(paste0("Tabla ", num), tf(bold = TRUE)))) %>%
    body_add_fpar(fpar(ftext(titulo, tf(italic = TRUE)))) %>%
    body_add_flextable(ft, align = "center") %>%
    body_add_fpar(fpar(ftext("Nota. ", tf(italic = TRUE)), ftext(nota, tf()))) %>%
    body_add_par("")
}
add_fig <- function(doc, num, titulo, archivo, w, h, nota) {
  doc %>%
    body_add_fpar(fpar(ftext(paste0("Figura ", num), tf(bold = TRUE)))) %>%
    body_add_fpar(fpar(ftext(titulo, tf(italic = TRUE)))) %>%
    body_add_img(file.path(DIR_OUT, archivo), width = w, height = h) %>%
    body_add_fpar(fpar(ftext("Nota. ", tf(italic = TRUE)), ftext(nota, tf()))) %>%
    body_add_par("")
}

# --- Tema gráfico de nivel publicación (estilo revista / banco central) --------
# Fondo blanco, solo rejilla horizontal tenue, eje X con marcas, tipografía serif.
tema_tesis <- function(base = 10) {
  theme_minimal(base_size = base, base_family = "serif") +
    theme(
      legend.position = "bottom", legend.title = element_blank(),
      legend.key.height = unit(10, "pt"), legend.text = element_text(size = base - 1),
      panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey88", linewidth = .3),
      axis.line.x = element_line(color = "grey20", linewidth = .35),
      axis.ticks.x = element_line(color = "grey20", linewidth = .3),
      axis.ticks.length.x = unit(3, "pt"),
      axis.title = element_text(size = base),
      axis.text = element_text(color = "grey15"),
      strip.background = element_blank(), strip.text = element_text(face = "bold"),
      plot.tag = element_text(face = "bold", family = "serif"),
      plot.margin = margin(6, 12, 6, 6))
}
# Guardado con ragg (antialiasing superior) si está instalado; si no, png estándar.
guardar <- function(p, nombre, w, h) {
  dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggsave(file.path(DIR_OUT, nombre), p, width = w, height = h, dpi = 300, bg = "white", device = dev)
}
# Etiquetas de ejes: punto decimal y signo menos tipográfico
lab_num <- scales::label_number(decimal.mark = DEC, big.mark = ",", style_negative = "minus")
lab_pct <- scales::label_percent(decimal.mark = DEC, accuracy = 1)

sig_txt <- "* p < 0.10, ** p < 0.05, *** p < 0.01."
COL_MOD <- c("BVAR (mediana posterior)" = "#2166AC", "VAR(4) frecuentista (bootstrap)" = "#B2182B")

etiq_desc <- c(retorno_bvl = "Retorno BVL (%)", EPU_PER_allpress = "EPU (nivel)",
               tipo_cambio = "Tipo de cambio (S/ por US$)", tasa_referencia = "Tasa de referencia (%)",
               cobre = "Precio del cobre (US¢/lb)", d_epu = "ΔEPU", d_tc = "Retorno tipo de cambio (%)",
               d_tasa = "Δ Tasa de referencia (pp)", d_cobre = "Retorno cobre (%)")

# --- Tabla 1: estadísticos descriptivos (con N) ---------------------------------
cols_desc <- names(etiq_desc)
t1 <- datos %>%
  summarise(across(all_of(cols_desc),
                   list(N = ~ sum(!is.na(.x)), Media = ~ mean(.x, na.rm = TRUE),
                        DE = ~ sd(.x, na.rm = TRUE), Min = ~ min(.x, na.rm = TRUE),
                        Max = ~ max(.x, na.rm = TRUE)))) %>%
  pivot_longer(everything(), names_to = c("Variable", "Estad"), names_sep = "_(?=[^_]+$)") %>%
  pivot_wider(names_from = Estad, values_from = value) %>%
  mutate(Variable = unname(etiq_desc[Variable]),
         N = as.character(as.integer(N)),
         across(c(Media, DE, Min, Max), ~ fmt(.x, 2)))
ft1 <- ft_apa(t1, c(N = "N", Media = "Media", DE = "Desv. estándar", Min = "Mínimo", Max = "Máximo"))

# --- Tabla 2: estacionariedad (con p de ADF) -------------------------------------
t2a <- tabla_estac_nivel %>% transmute(Variable = unname(etiq_desc[Variable]),
                                       ADF = fmt(ADF_stat, 3), ADF_p = fmt_p(ADF_p),
                                       KPSS = fmt(KPSS_stat, 3),
                                       PP_p = fmt_p(PP_p), Orden)
t2b <- tabla_estac_diff %>% transmute(Variable = unname(etiq_desc[Variable]),
                                      ADF = fmt(ADF_stat, 3), ADF_p = fmt_p(ADF_p),
                                      KPSS = fmt(KPSS_stat, 3),
                                      PP_p = fmt_p(PP_p), Orden)
t2 <- bind_rows(t2a %>% mutate(Serie = "En nivel"), t2b %>% mutate(Serie = "Final (VAR)")) %>%
  relocate(Serie, .before = Variable)
ft2 <- ft_apa(t2, c(Serie = "Serie", ADF = "ADF (t)", ADF_p = "p (ADF)", KPSS = "KPSS",
                    PP_p = "p (PP)", Orden = "Orden"))

# --- Tabla 2a: selección de rezagos --------------------------------------
crit <- t(lag_select$criteria)                      # filas = p; columnas AIC(n), HQ(n), SC(n), FPE(n)
colnames(crit) <- c("AIC", "HQ", "BIC", "FPE")
fmt_fpe <- function(x) gsub("-", "−", formatC(x, format = "g", digits = 4, decimal.mark = DEC), fixed = TRUE)
t_lag <- data.frame(p = as.character(1:6),
                    AIC = fmt(crit[, "AIC"], 3), HQ = fmt(crit[, "HQ"], 3),
                    BIC = fmt(crit[, "BIC"], 3), FPE = fmt_fpe(crit[, "FPE"]),
                    stringsAsFactors = FALSE)
ft_lag <- ft_apa(t_lag, c(p = "Rezagos (p)"))
for (cn in c("AIC", "HQ", "BIC", "FPE"))            # negrita en el mínimo de cada criterio
  ft_lag <- bold(ft_lag, i = which.min(crit[, cn]), j = cn, part = "body")

# --- Tabla 2b: Portmanteau por número de rezagos ----------------------------
t_pt <- data.frame(p = as.character(pt_por_p$p), Chi2 = fmt(pt_por_p$Chi2, 2),
                   gl = as.character(as.integer(pt_por_p$gl)), pv = fmt_p(pt_por_p$p_valor),
                   stringsAsFactors = FALSE)
ft_pt <- ft_apa(t_pt, c(p = "Rezagos (p)", Chi2 = "χ² (Portmanteau)", gl = "gl", pv = "p"))
if (!is.na(p_limpio))   # negrita en el menor p sin autocorrelación residual (p > 0.05)
  ft_pt <- bold(ft_pt, i = which(pt_por_p$p == p_limpio), part = "body")

# --- Tabla 3: especificación y diagnóstico del VAR -----------------------------
t3 <- tibble(
  Indicador = c("Observaciones efectivas", "Parámetros por ecuación", "Parámetros del sistema (5 ecuaciones)",
                "Razón obs./parámetros (sistema)", "Autocorrelación residual — VAR(1), p (Portmanteau)",
                "Autocorrelación residual — VAR(4), p (Portmanteau)",
                "Raíz máxima del polinomio característico — VAR(4)",
                "Normalidad multivariada — VAR(4), p (Jarque-Bera)", "ARCH multivariado — VAR(4), p"),
  Valor = c(as.character(n_obs), as.character(n_params_por_ecuacion), as.character(n_params_ecuaciones),
            fmt(n_obs / n_params_ecuaciones, 2), fmt_p(pt_var1$serial$p.value), fmt_p(pt_var4$serial$p.value),
            paste0(fmt(raiz_max_var4, 4), if (raiz_max_var4 < 1) " (estable)" else " (inestable)"),
            fmt_p(jb_var4$jb.mul$JB$p.value), fmt_p(arch_var4$arch.mul$p.value))
)
ft3 <- ft_apa(t3, c(Indicador = "Indicador", Valor = "Valor"))

# --- Tabla 4: causalidad de Wald (ambas direcciones) ---------------------------
t4 <- tibble(
  Direccion = c("ΔEPU → Retorno BVL", "Retorno BVL → ΔEPU"),
  F = c(fmt(wald_epu$F[2], 4), fmt(wald_bvl_sobre_epu$F[2], 4)),
  gl1 = c(4, 4), gl2 = c(wald_epu$Res.Df[2], wald_bvl_sobre_epu$Res.Df[2]),
  p = c(paste0(fmt_p(wald_epu$`Pr(>F)`[2]), estrellas(wald_epu$`Pr(>F)`[2])),
        paste0(fmt_p(wald_bvl_sobre_epu$`Pr(>F)`[2]), estrellas(wald_bvl_sobre_epu$`Pr(>F)`[2])))
)
ft4 <- ft_apa(t4, c(Direccion = "Hipótesis nula conjunta (H0: los 4 rezagos = 0)",
                    F = "F", gl1 = "gl1", gl2 = "gl2", p = "p"))

# --- Tabla 5: coeficientes del BVAR (ΔEPU en la ecuación de retorno_bvl) -------
t5 <- tabla_epu_bvl %>% transmute(
  Rezago = paste0("ΔEPU(t−", 1:4, ")"), Mediana = fmt(Mediana, 4), `IC 90%` = IC_90,
  Significativo = ifelse(Significativo_90 == "Si", "Sí", "No"))
ft5 <- ft_apa(t5, c(Rezago = "Rezago de ΔEPU", Significativo = "Significativo (90%)"))

# --- Tabla 6: descomposición de varianza (FEVD) --------------------------------
t6 <- fevd_table %>% transmute(
  Mes = as.character(Mes), retorno_bvl = fmt(retorno_bvl * 100, 2), d_epu = fmt(d_epu * 100, 2),
  d_tc = fmt(d_tc * 100, 2), d_tasa = fmt(d_tasa * 100, 2), d_cobre = fmt(d_cobre * 100, 2))
ft6 <- ft_apa(t6, c(Mes = "Mes", retorno_bvl = "Retorno BVL (%)", d_epu = "ΔEPU (%)",
                    d_tc = "Δ Tipo de cambio (%)", d_tasa = "Δ Tasa (%)", d_cobre = "Δ Cobre (%)"))

# --- Tabla 7a: IRF puntual (BVAR, IC 90%) ----------------------------------------
t7a <- tabla_irf_epu_bvl %>% filter(Mes <= 11) %>%
  transmute(Mes = as.character(Mes), Mediana = fmt(Mediana, 4),
            IC = paste0("[", fmt(P_low, 4), "; ", fmt(P_high, 4), "]"),
            Sig = ifelse(Significativo_90 == "Si", "Sí", "No"))
ft7a <- ft_apa(t7a, c(Mes = "Mes", Mediana = "Respuesta (mediana posterior)",
                      IC = "IC 90%", Sig = "Sig. (90%)"))

# --- Tabla 7b: IRF acumulada (VAR(4) bootstrap, IC 95%) --------------------------
t7b <- tabla_irf_acum_var4 %>%
  transmute(Mes = as.character(Mes), Estimado = fmt(Estimado, 4),
            IC = paste0("[", fmt(IC95_inf, 4), "; ", fmt(IC95_sup, 4), "]"),
            Sig = ifelse(Sig95 == "Si", "Sí", "No"))
ft7b <- ft_apa(t7b, c(Mes = "Mes", Estimado = "Efecto acumulado",
                      IC = "IC 95%", Sig = "Sig. (95%)"))

# --- Tabla 8: robustez al orden de Cholesky ------------------------------------
t8 <- comparacion_cholesky %>% filter(Mes <= 11) %>% transmute(
  Mes = as.character(Mes), Original = fmt(Mediana_orden_original_bvl_primero, 4),
  Alterno = fmt(Mediana_orden_alt_epu_primero, 4),
  Diferencia = fmt(Mediana_orden_original_bvl_primero - Mediana_orden_alt_epu_primero, 4))
ft8 <- ft_apa(t8, c(Mes = "Mes", Original = "Orden original\n(Retorno BVL primero)",
                    Alterno = "Orden alterno\n(ΔEPU primero)", Diferencia = "Diferencia"))

# --- Documento de tablas --------------------------------------------------------
nota_shock <- "Shock de 1 desviación estándar del residuo de ΔEPU; respuesta en puntos porcentuales del retorno mensual."
doc_t <- read_docx()
doc_t <- doc_t %>%
  add_tabla(1, paste0("Estadísticos descriptivos de las variables del sistema, ", per_ini, " a ", per_fin), ft1,
            paste0("Período muestral: ", per_ini, " a ", per_fin, " (N = ", nrow(datos),
                   " observaciones mensuales; el VAR(4) usa ", n_obs, " observaciones efectivas). ",
                   "El retorno de la BVL y las variables en diferencias (Δ) son las que entran al VAR/BVAR. Elaboración propia.")) %>%
  add_tabla(2, "Pruebas de raíz unitaria (ADF, KPSS y Phillips-Perron)", ft2,
            paste0("H0(ADF): raíz unitaria. H0(KPSS): estacionariedad. Phillips-Perron desempata cuando ADF y KPSS discrepan. ",
                   "«Orden» indica el orden de integración diagnosticado. Elaboración propia.")) %>%
  add_tabla("2a", "Selección del número de rezagos del VAR por criterio de información", ft_lag,
            paste0("Criterios de VARselect (rezago máximo = 6, con constante). Negrita: mínimo de cada criterio. ",
                   "Se usa p = 4 (AIC/FPE) sobre p = 1 (BIC/HQ): el VAR(1) presenta autocorrelación residual (ver Tabla 3). ",
                   "Elaboración propia.")) %>%
  add_tabla("2b", "Autocorrelación residual (Portmanteau) según el número de rezagos del VAR", ft_pt,
            paste0("Prueba Portmanteau asintótica con 12 rezagos. H0: sin autocorrelación serial en los residuos. ",
                   "Negrita: menor p con p-valor > 0.05, criterio de desempate entre AIC/FPE y BIC/HQ. Elaboración propia.")) %>%
  add_tabla(3, "Especificación y diagnóstico del VAR(1) y el VAR(4)", ft3,
            paste0("La razón obs./parámetros considera los coeficientes de las cinco ecuaciones del sistema (no incluye Σ). ",
                   "El VAR(4) es la especificación usada para el test de Wald y la IRF bootstrap (robustez); ",
                   "el BVAR(4) con prior de Minnesota es el modelo principal, dado el bajo margen de holgura del VAR(4) frecuentista. Elaboración propia.")) %>%
  add_tabla(4, "Test de Wald: causalidad conjunta de los cuatro rezagos, ambas direcciones (VAR(4))", ft4,
            paste0(sig_txt, " Ecuación estimada sobre las mismas ", n_obs, " observaciones efectivas. Elaboración propia.")) %>%
  add_tabla(5, paste0("Coeficientes posteriores de ΔEPU en la ecuación del retorno de la BVL (BVAR, prior de Minnesota, λ = ",
                      fmt(lambda_optimo, 5), ")"), ft5,
            "Mediana e intervalo de credibilidad al 90% de la distribución posterior (10,000 sorteos, 5,000 de calentamiento). Elaboración propia.") %>%
  add_tabla(6, "Descomposición de la varianza del error de predicción del retorno de la BVL (FEVD, BVAR)", ft6,
            "Mediana posterior de la proporción de la varianza explicada por cada shock, por horizonte. Elaboración propia.") %>%
  add_tabla("7a", "Función de impulso-respuesta de ΔEPU sobre el retorno de la BVL: efecto puntual (BVAR)", ft7a,
            paste0("Mediana posterior del BVAR con intervalo de credibilidad al 90%. ", nota_shock,
                   " El único horizonte puntual significativo es el mes 3. Elaboración propia.")) %>%
  add_tabla("7b", "Función de impulso-respuesta de ΔEPU sobre el retorno de la BVL: efecto acumulado (VAR(4) bootstrap)", ft7b,
            paste0("Estimación bootstrap del VAR(4) frecuentista (500 réplicas) con IC 95%. ", nota_shock,
                   " El efecto acumulado no es significativo al 95%. Elaboración propia.")) %>%
  add_tabla(8, "Robustez al orden de identificación de Cholesky (mediana de la IRF, BVAR)", ft8,
            paste0("Correlación residual contemporánea retorno BVL-ΔEPU en el VAR(4) = ", fmt(cor_bvl_epu, 3),
                   ", base empírica de por qué el orden de identificación apenas altera la IRF. Elaboración propia."))
print(doc_t, target = file.path(DIR_OUT, "H2_Tablas.docx"))

# ==============================================================================
# 12. FIGURAS (Word) — diseño de nivel publicación
# ==============================================================================

C_AZUL <- "#2166AC"; C_ROJO <- "#B2182B"

# --- Fig. 1: series de retorno_bvl y ΔEPU (panel A/B, eje temporal compartido) ----
fecha_min_ret <- datos$year_month[which.min(datos$retorno_bvl)]
ev <- datos %>% filter(abs(d_epu) >= 200)
escala_t <- scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = .01))

f1a <- ggplot(datos, aes(year_month, retorno_bvl)) +
  geom_hline(yintercept = 0, linewidth = .3, color = "grey30") +
  geom_vline(xintercept = fecha_corte, linetype = "dashed", linewidth = .3, color = "grey45") +
  annotate("text", x = fecha_corte, y = Inf, label = paste0("  Corte de Chow (", format(fecha_corte, "%Y-%m"), ")"),
           hjust = 0, vjust = 1.6, size = 2.8, family = "serif", color = "grey35") +
  geom_line(color = C_AZUL, linewidth = .55) +
  geom_point(data = filter(datos, year_month == fecha_min_ret), color = C_ROJO, size = 2) +
  geom_text(data = filter(datos, year_month == fecha_min_ret),
            aes(label = format(year_month, "%Y-%m")), vjust = 1.8, size = 2.8, family = "serif", color = C_ROJO) +
  escala_t + scale_y_continuous(labels = lab_num, expand = expansion(mult = c(.12, .08))) +
  labs(x = NULL, y = "Retorno BVL (%)") + tema_tesis() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())

f1b <- ggplot(datos, aes(year_month, d_epu)) +
  geom_hline(yintercept = 0, linewidth = .3, color = "grey30") +
  geom_vline(xintercept = fecha_corte, linetype = "dashed", linewidth = .3, color = "grey45") +
  geom_col(aes(fill = abs(d_epu) >= 200), width = 22, show.legend = FALSE) +
  geom_text(data = ev, aes(label = format(year_month, "%Y-%m"), vjust = ifelse(d_epu > 0, -.4, 1.3)),
            size = 2.6, family = "serif", color = C_ROJO) +
  scale_fill_manual(values = c(`TRUE` = C_ROJO, `FALSE` = "grey60")) +
  escala_t + scale_y_continuous(labels = lab_num, expand = expansion(mult = .14)) +
  labs(x = NULL, y = "ΔEPU") + tema_tesis()

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  guardar((f1a / f1b) + plot_annotation(tag_levels = "A"), "fig1_series_retorno_epu.png", 9, 5.8)
  fig1_archivo <- "fig1_series_retorno_epu.png"
} else {
  guardar(f1a, "fig1a_serie_retorno.png", 9, 3)
  guardar(f1b, "fig1b_serie_depu.png", 9, 3)
  fig1_archivo <- "fig1a_serie_retorno.png"
  message("Paquete 'patchwork' no disponible: se guardaron fig1a y fig1b por separado.")
}

# --- Fig. 2: IRF puntual — fan chart BVAR (bandas 68% y 90%) + VAR(4) bootstrap ----
fan <- tryCatch({
  q  <- BVAR::irf(bvar_model, conf_bands = c(0.05, 0.16))$quants
  lb <- dimnames(q)[[1]]
  stopifnot(length(lb) == 5)       # 5%, 16%, 50%, 84%, 95%
  g  <- function(i) q[lb[i], idx_resp_bvl, 1:horizonte_irf, idx_imp_epu]
  data.frame(Mes = 0:(horizonte_irf - 1), med = g(3), l90 = g(1), l68 = g(2), u68 = g(4), u90 = g(5))
}, error = function(e) {
  message("Bandas 68%/90% no disponibles (", e$message, "): se usa solo la banda de 90%.")
  data.frame(Mes = tabla_irf_epu_bvl$Mes, med = tabla_irf_epu_bvl$Mediana,
             l90 = tabla_irf_epu_bvl$P_low, u90 = tabla_irf_epu_bvl$P_high, l68 = NA_real_, u68 = NA_real_)
})
fan$sig <- tabla_irf_epu_bvl$Significativo_90 == "Si"
vfr <- data.frame(Mes = 0:(length(irf_epu_bvl_boot$irf$d_epu[, 1]) - 1),
                  est = irf_epu_bvl_boot$irf$d_epu[, 1],
                  lo  = irf_epu_bvl_boot$Lower$d_epu[, 1], up = irf_epu_bvl_boot$Upper$d_epu[, 1])

f2 <- ggplot() +
  geom_hline(yintercept = 0, linewidth = .35, color = "grey30") +
  geom_ribbon(data = fan, aes(Mes, ymin = l90, ymax = u90), fill = C_AZUL, alpha = .14) +
  geom_ribbon(data = fan, aes(Mes, ymin = l68, ymax = u68), fill = C_AZUL, alpha = .28, na.rm = TRUE) +
  geom_line(data = vfr, aes(Mes, lo), color = C_ROJO, linetype = "dashed", linewidth = .35) +
  geom_line(data = vfr, aes(Mes, up), color = C_ROJO, linetype = "dashed", linewidth = .35) +
  geom_line(data = fan, aes(Mes, med, color = "BVAR (mediana posterior)"), linewidth = .95) +
  geom_line(data = vfr, aes(Mes, est, color = "VAR(4) frecuentista (bootstrap)"), linewidth = .8) +
  geom_point(data = fan, aes(Mes, med, fill = sig), shape = 21, color = C_AZUL, size = 2.6, stroke = .7) +
  scale_color_manual(values = COL_MOD) +
  scale_fill_manual(values = c(`TRUE` = C_AZUL, `FALSE` = "white"),
                    labels = c(`TRUE` = "BVAR: significativo (90%)", `FALSE` = "BVAR: no significativo")) +
  scale_x_continuous(breaks = 0:11) + scale_y_continuous(labels = lab_num) +
  guides(color = guide_legend(order = 1, nrow = 2), fill = guide_legend(order = 2, nrow = 2,
                                                                        override.aes = list(shape = 21, color = C_AZUL))) +
  labs(x = "Meses", y = "Respuesta del retorno (p.p.)") + tema_tesis()
guardar(f2, "fig2_irf_puntual.png", 8, 5.2)

# --- Fig. 3: IRF acumulada (VAR(4) bootstrap, IC 95%) --------------------------
f3d <- tabla_irf_acum_var4 %>% mutate(sig = Sig95 == "Si")
f3 <- ggplot(f3d, aes(Mes, Estimado)) +
  geom_hline(yintercept = 0, linewidth = .35, color = "grey30") +
  geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), fill = C_ROJO, alpha = .16) +
  geom_line(color = C_ROJO, linewidth = .9) +
  geom_point(aes(fill = sig), shape = 21, color = C_ROJO, size = 2.6, stroke = .7, show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = C_ROJO, `FALSE` = "white")) +
  scale_x_continuous(breaks = 0:11) + scale_y_continuous(labels = lab_num) +
  labs(x = "Meses", y = "Efecto acumulado sobre el retorno (p.p.)") + tema_tesis()
guardar(f3, "fig3_irf_acumulada.png", 8, 5)

# --- Fig. 4: FEVD apilada con etiquetas directas ---------------------------------
niv4 <- c("Retorno BVL", "ΔEPU", "Δ Tipo de cambio", "Δ Tasa", "Δ Cobre")
f4d <- fevd_table %>% pivot_longer(-Mes, names_to = "Variable", values_to = "Proporcion") %>%
  mutate(Variable = dplyr::recode(Variable, retorno_bvl = "Retorno BVL", d_epu = "ΔEPU",
                                  d_tc = "Δ Tipo de cambio", d_tasa = "Δ Tasa", d_cobre = "Δ Cobre"),
         Variable = factor(Variable, levels = niv4),
         etiqueta = ifelse(Proporcion >= .05, scales::percent(Proporcion, accuracy = .1, decimal.mark = DEC), ""))
col4 <- c("Retorno BVL" = "#2166AC", "ΔEPU" = "#B2182B", "Δ Tipo de cambio" = "#67A9CF",
          "Δ Tasa" = "#D1E5F0", "Δ Cobre" = "#7F7F7F")
txt4 <- c("Retorno BVL" = "white", "ΔEPU" = "white", "Δ Tipo de cambio" = "grey10",
          "Δ Tasa" = "grey10", "Δ Cobre" = "white")
f4 <- ggplot(f4d, aes(Mes, Proporcion, fill = Variable)) +
  geom_col(width = .78, color = "white", linewidth = .3) +
  geom_text(aes(label = etiqueta, color = Variable), position = position_stack(vjust = .5),
            size = 2.7, family = "serif", show.legend = FALSE) +
  scale_fill_manual(values = col4) + scale_color_manual(values = txt4) +
  scale_y_continuous(labels = lab_pct, expand = expansion(mult = c(0, .02))) +
  scale_x_continuous(breaks = 1:6) +
  labs(x = "Meses", y = "Proporción de la varianza explicada") + tema_tesis()
guardar(f4, "fig4_fevd.png", 7, 5)

# --- Fig. 5: coeficientes de ΔEPU por rezago (BVAR, mediana e IC 90%) ------------
niv5 <- paste0("ΔEPU(t−", 1:4, ")")
f5d <- tabla_epu_bvl %>% mutate(Rezago = factor(niv5, levels = rev(niv5)), sig = Significativo_90 == "Si")
f5 <- ggplot(f5d, aes(Mediana, Rezago, color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .35, color = "grey40") +
  geom_linerange(aes(xmin = P05, xmax = P95), linewidth = 1) +
  geom_point(size = 2.8) +
  scale_color_manual(values = c(`TRUE` = C_ROJO, `FALSE` = "grey45"), guide = "none") +
  scale_x_continuous(labels = lab_num) +
  labs(x = "Coeficiente (mediana e IC 90%)", y = NULL) + tema_tesis() +
  theme(panel.grid.major.x = element_line(color = "grey92", linewidth = .3),
        panel.grid.major.y = element_blank(), axis.line.y = element_line(color = "grey20", linewidth = .35))
guardar(f5, "fig5_coeficientes_rezago.png", 6.5, 3.5)

# --- Documento de figuras --------------------------------------------------------
doc_f <- read_docx()
doc_f <- doc_f %>%
  add_fig(1, paste0("Retorno mensual de la BVL y variación mensual del EPU, ", per_ini, " a ", per_fin),
          fig1_archivo, 6.3, 4.1,
          paste0("Panel A: retorno de la BVL; en rojo, el mes de mayor caída (", format(fecha_min_ret, "%Y-%m"),
                 "). Panel B: barras en rojo = meses con |ΔEPU| ≥ 200. Línea discontinua: fecha de corte del test de Chow. Elaboración propia.")) %>%
  add_fig(2, "Respuesta del retorno de la BVL a un shock de ΔEPU: IRF puntual", "fig2_irf_puntual.png", 6.3, 4.1,
          paste0("BVAR: mediana posterior y bandas de credibilidad al 68% (oscura) y 90% (clara); punto lleno = horizonte significativo al 90%. ",
                 "VAR(4): estimación puntual (línea roja continua) e IC 95% bootstrap (líneas rojas discontinuas). ",
                 "Shock de 1 desviación estándar; respuesta en puntos porcentuales. Elaboración propia.")) %>%
  add_fig(3, "Efecto acumulado de un shock de ΔEPU sobre el retorno de la BVL", "fig3_irf_acumulada.png", 6.3, 3.9,
          "Estimación bootstrap del VAR(4) frecuentista (500 réplicas), IC 95%. El efecto acumulado no se distingue de cero en ningún horizonte. Elaboración propia.") %>%
  add_fig(4, "Descomposición de la varianza del error de predicción del retorno de la BVL", "fig4_fevd.png", 6.0, 4.3,
          "Mediana posterior del BVAR, meses 1 a 6. Se rotulan los segmentos ≥ 5%. Elaboración propia.") %>%
  add_fig(5, "Coeficientes de ΔEPU por rezago en la ecuación del retorno de la BVL (BVAR)", "fig5_coeficientes_rezago.png", 6.0, 3.2,
          "Rojo: intervalo de credibilidad al 90% que no cruza cero. Elaboración propia.")
print(doc_f, target = file.path(DIR_OUT, "H2_Figuras.docx"))

cat("\nListo. Archivos en:", normalizePath(DIR_OUT), "\n")
cat("- H2_Tablas.docx y H2_Figuras.docx (5 figuras)\n")
cat("- CSV de respaldo y gráficos de diagnóstico (ACF, descomposición, MCMC)\n")

# ==============================================================================
# H2 — EXTENSIONES AL PIPELINE (se ejecuta a continuación del bloque anterior, en la misma sesión)
#   A. Granger BAYESIANO dentro del BVAR, y sensibilidad al prior (λ)
#   B. Sensibilidad del Granger al número de rezagos (p = 1..6)
#   C. Wald robusto: HC3, HAC y wild bootstrap
#   D. Sensibilidad a outliers: dummy del mes extremo y winsorización
#   E. Umbrales unificados (90% y 95%) para BVAR y VAR(4); IRF acumulada BVAR
#   F. Tablas 9-11, Figura 6 y ANEXO (Chow/QLR, VAR bivariado, ESS,
#      estabilidad BVAR, umbrales unificados)
# ==============================================================================

if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich")
library(sandwich)

set.seed(123)

# ------------------------------------------------------------------------------
# A. GRANGER BAYESIANO DENTRO DEL BVAR
# ------------------------------------------------------------------------------
# Distancia de Mahalanobis del origen respecto a la nube posterior del bloque de
# 4 rezagos de la variable "causa". p bayesiano = masa posterior con menor
# densidad que el origen (aproximación gaussiana; equivalente bayesiano del Wald).

granger_bayes <- function(bvar_obj, causa, efecto, var_names, coef_names, etiqueta) {
  post <- bvar_obj$beta
  eq   <- which(var_names == efecto)
  idx  <- grep(paste0("^", causa, "\\.l"), coef_names)
  B    <- post[, idx, eq, drop = FALSE][, , 1]
  m    <- colMeans(B)
  S    <- cov(B)
  d0   <- as.numeric(t(m) %*% solve(S) %*% m)
  d_i  <- mahalanobis(B, center = m, cov = S)
  nivel <- mean(d_i <= d0)
  data.frame(Especificacion = etiqueta,
             Direccion = paste(causa, "→", efecto),
             D2_origen = d0, Nivel_cred_incluye_0 = nivel, p_bayes = 1 - nivel,
             stringsAsFactors = FALSE)
}

res_bayes <- bind_rows(
  granger_bayes(bvar_model, "d_epu",       "retorno_bvl", var_names, coef_names, "BVAR principal"),
  granger_bayes(bvar_model, "retorno_bvl", "d_epu",       var_names, coef_names, "BVAR principal")
)

# --- A.2 Sensibilidad al prior: λ fijo ----------------------------------------
lambdas <- c(0.05, 0.10, 0.20, 0.40, 1.00)
for (lam in lambdas) {
  b_lam <- tryCatch(
    BVAR::bvar(var_ts, lags = 4, n_draw = 10000, n_burn = 5000,
               priors = BVAR::bv_priors(
                 hyper = "lambda",
                 mn = BVAR::bv_mn(lambda = BVAR::bv_lambda(mode = lam, sd = 0.001,
                                                           min = lam * 0.99, max = lam * 1.01)))),
    error = function(e) { message("λ = ", lam, " falló: ", e$message); NULL })
  if (!is.null(b_lam)) {
    res_bayes <- bind_rows(res_bayes,
                           granger_bayes(b_lam, "d_epu", "retorno_bvl", var_names, coef_names,
                                         paste0("BVAR, λ fijo = ", lam)))
  }
}

# --- A.3 BVAR con retorno winsorizado (ver también sección D) -------------------
w_lim <- quantile(var_data$retorno_bvl, c(.01, .99))
var_data_w <- var_data
var_data_w$retorno_bvl <- pmin(pmax(var_data$retorno_bvl, w_lim[1]), w_lim[2])
var_ts_w <- ts(var_data_w, start = c(2016, 3), frequency = 12)
bvar_w <- BVAR::bvar(var_ts_w, lags = 4, n_draw = 10000, n_burn = 5000)
res_bayes <- bind_rows(res_bayes,
                       granger_bayes(bvar_w, "d_epu", "retorno_bvl", var_names, coef_names,
                                     "BVAR, retorno winsorizado (1%-99%)"))

cat("\n=== GRANGER BAYESIANO (Mahalanobis sobre sorteos posteriores) ===\n")
print(res_bayes %>% mutate(across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
cat("Lectura: p_bayes pequeño = el origen queda en una zona de baja densidad posterior.\n")
cat("Si p_bayes es estable entre valores de λ, el resultado no depende del prior.\n")

# ------------------------------------------------------------------------------
# B. SENSIBILIDAD AL NÚMERO DE REZAGOS
# ------------------------------------------------------------------------------
sens_lags <- do.call(rbind, lapply(1:6, function(p) {
  vm <- vars::VAR(var_data, p = p, type = "const")
  fila <- function(efecto, causa) {
    eq <- vm$varresult[[efecto]]
    h  <- paste0(causa, ".l", 1:p, " = 0")
    w  <- linearHypothesis(eq, h, test = "F")
    data.frame(p = p, Direccion = paste(causa, "→", efecto),
               F = w$F[2], p_valor = w$`Pr(>F)`[2],
               AIC = AIC(vm$varresult[[efecto]]), stringsAsFactors = FALSE)
  }
  rbind(fila("retorno_bvl", "d_epu"), fila("d_epu", "retorno_bvl"))
}))
cat("\n=== SENSIBILIDAD DEL WALD AL NÚMERO DE REZAGOS ===\n")
print(sens_lags %>% mutate(across(c(F, p_valor, AIC), ~ round(.x, 4))), row.names = FALSE)
cat("Nota: la muestra efectiva cambia con p (se pierden p observaciones).\n")

# ------------------------------------------------------------------------------
# C. WALD ROBUSTO (usa el lm limpio y ~ X - 1 de la sección 6.2)
# ------------------------------------------------------------------------------
lm_bvl  <- lm(y ~ X - 1)
h_epu_X <- paste0("Xd_epu.l", 1:4, " = 0")
h_epu   <- paste0("d_epu.l", 1:4, " = 0")     # se usa en la sección D

w_clasico <- linearHypothesis(lm_bvl, h_epu_X, test = "F")
stopifnot(abs(w_clasico$F[2] - 4.1811) < 1e-3)   # control: debe replicar el Wald clásico de la sección 6.2

w_hc3 <- linearHypothesis(lm_bvl, h_epu_X, test = "F",
                          vcov. = sandwich::vcovHC(lm_bvl, type = "HC3"))
w_hac <- linearHypothesis(lm_bvl, h_epu_X, test = "F",
                          vcov. = sandwich::vcovHAC(lm_bvl))

wald_wild_boot <- function(y, X, cau, B = 2000) {
  n <- nrow(X); k <- ncol(X); q <- length(cau)
  X0 <- X[, -cau, drop = FALSE]
  F_de <- function(y_) {
    rss1 <- sum(lm.fit(X,  y_)$residuals^2)
    rss0 <- sum(lm.fit(X0, y_)$residuals^2)
    ((rss0 - rss1) / q) / (rss1 / (n - k))
  }
  f0 <- lm.fit(X0, y); e0 <- f0$residuals; yhat0 <- y - e0
  F_obs <- F_de(y)
  F_b <- replicate(B, F_de(yhat0 + e0 * sample(c(-1, 1), n, replace = TRUE)))
  list(F = F_obs, p = mean(F_b >= F_obs))
}
set.seed(123)
wb <- wald_wild_boot(y, X, grep("^d_epu\\.l", colnames(X)))

# --- D. Sensibilidad a outliers en el VAR(4) frecuentista ----------------------
fecha_min <- datos$year_month[which.min(datos$retorno_bvl)]
cat("\nMes con el retorno más extremo:", format(fecha_min),
    "| retorno =", round(min(datos$retorno_bvl), 2), "%\n")
dum <- matrix(as.numeric(datos$year_month == fecha_min), ncol = 1,
              dimnames = list(NULL, "dum_extremo"))
vm_dum <- vars::VAR(var_data, p = 4, type = "const", exogen = dum)
w_dum  <- linearHypothesis(vm_dum$varresult[["retorno_bvl"]], h_epu, test = "F")

vm_w  <- vars::VAR(var_data_w, p = 4, type = "const")
w_win <- linearHypothesis(vm_w$varresult[["retorno_bvl"]], h_epu, test = "F")

tabla_wald_rob <- data.frame(
  Variante = c("Clásico (referencia)", "Errores robustos HC3", "Errores HAC (Newey-West)",
               "Wild bootstrap (2,000 réplicas)",
               paste0("Con dummy del mes extremo (", format(fecha_min, "%Y-%m"), ")"),
               "Retorno winsorizado (1%-99%)"),
  F = c(w_clasico$F[2], w_hc3$F[2], w_hac$F[2], wb$F, w_dum$F[2], w_win$F[2]),
  p = c(w_clasico$`Pr(>F)`[2], w_hc3$`Pr(>F)`[2], w_hac$`Pr(>F)`[2], wb$p,
        w_dum$`Pr(>F)`[2], w_win$`Pr(>F)`[2]),
  stringsAsFactors = FALSE)
cat("\n=== WALD ROBUSTO (d_epu -> retorno_bvl, VAR(4)) ===\n")
print(tabla_wald_rob %>% mutate(across(c(F, p), ~ round(.x, 4))), row.names = FALSE)
cat("Si p < 0.05 se mantiene en todas las variantes, la no normalidad, el ARCH\n")
cat("y los outliers no explican el resultado.\n")

# ------------------------------------------------------------------------------
# E. UMBRALES UNIFICADOS (90% y 95%) PARA BVAR Y VAR(4)
# ------------------------------------------------------------------------------
sig_ci <- function(l, u) ifelse(l > 0 | u < 0, "Sí", "No")

irf95  <- BVAR::irf(bvar_model, conf_bands = 0.025)$quants
lab95  <- dimnames(irf95)[[1]]
bvar95 <- data.frame(
  Mes = 0:(horizonte_irf - 1),
  B95_l = irf95[lab95[1],               idx_resp_bvl, 1:horizonte_irf, idx_imp_epu],
  B95_u = irf95[lab95[length(lab95)],   idx_resp_bvl, 1:horizonte_irf, idx_imp_epu])

set.seed(123)
v90  <- vars::irf(var_model_4, impulse = "d_epu", response = "retorno_bvl", n.ahead = 11,
                  ci = 0.90, boot = TRUE, runs = 500)
set.seed(123)
v90c <- vars::irf(var_model_4, impulse = "d_epu", response = "retorno_bvl", n.ahead = 11,
                  ci = 0.90, boot = TRUE, runs = 500, cumulative = TRUE)

bvar_acum <- tryCatch({
  arr <- bvar_irf$irf
  x   <- arr[, idx_resp_bvl, 1:horizonte_irf, idx_imp_epu]
  cs  <- t(apply(x, 1, cumsum))
  data.frame(Mes = 0:(horizonte_irf - 1),
             BA_med = apply(cs, 2, median),
             BA_l90 = apply(cs, 2, quantile, 0.05), BA_u90 = apply(cs, 2, quantile, 0.95),
             BA_l95 = apply(cs, 2, quantile, 0.025), BA_u95 = apply(cs, 2, quantile, 0.975))
}, error = function(e) { message("IRF acumulada del BVAR omitida: ", e$message); NULL })

irf_unif <- data.frame(
  Mes = 0:11,
  BVAR_punt   = tabla_irf_epu_bvl$Mediana,
  BVAR_p90    = tabla_irf_epu_bvl$Significativo_90,
  BVAR_p95    = sig_ci(bvar95$B95_l, bvar95$B95_u),
  VAR_punt    = irf_epu_bvl_boot$irf$d_epu[, 1],
  VAR_p90     = sig_ci(v90$Lower$d_epu[, 1],  v90$Upper$d_epu[, 1]),
  VAR_p95     = sig_ci(irf_epu_bvl_boot$Lower$d_epu[, 1], irf_epu_bvl_boot$Upper$d_epu[, 1]),
  VAR_acum    = tabla_irf_acum_var4$Estimado,
  VARac_p90   = sig_ci(v90c$Lower$d_epu[, 1], v90c$Upper$d_epu[, 1]),
  VARac_p95   = tabla_irf_acum_var4$Sig95,
  stringsAsFactors = FALSE)
irf_unif$BVAR_p90 <- ifelse(irf_unif$BVAR_p90 == "Si", "Sí", "No")
irf_unif$VARac_p95 <- ifelse(irf_unif$VARac_p95 == "Si", "Sí", "No")
if (!is.null(bvar_acum)) {
  irf_unif$BVARac_p90 <- sig_ci(bvar_acum$BA_l90, bvar_acum$BA_u90)
  irf_unif$BVARac_p95 <- sig_ci(bvar_acum$BA_l95, bvar_acum$BA_u95)
}
cat("\n=== IRF CON UMBRALES UNIFICADOS (90% y 95%) ===\n")
print(irf_unif %>% mutate(across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)

# ------------------------------------------------------------------------------
# F. TABLAS Y FIGURA EN WORD
# ------------------------------------------------------------------------------
rotulo_dir <- function(x) gsub("d_epu", "ΔEPU", gsub("retorno_bvl", "Retorno BVL", x))

t9 <- res_bayes %>% transmute(
  Especificacion, Direccion = rotulo_dir(Direccion),
  D2 = fmt(D2_origen, 2), Nivel = fmt(100 * Nivel_cred_incluye_0, 1), p = fmt_p(p_bayes))
ft9 <- ft_apa(t9, c(Especificacion = "Especificación", Direccion = "Dirección",
                    D2 = "Distancia² del origen",
                    Nivel = "Nivel de credibilidad mínimo que incluye el 0 (%)",
                    p = "p bayesiano"))

t10 <- sens_lags %>% transmute(
  p = as.character(p), Direccion = rotulo_dir(Direccion),
  F = fmt(F, 3), pv = paste0(fmt_p(p_valor), estrellas(p_valor)))
ft10 <- ft_apa(t10, c(p = "Rezagos (p)", Direccion = "Dirección", F = "F", pv = "p"))

t11 <- tabla_wald_rob %>% transmute(Variante, F = fmt(F, 3), p = paste0(fmt_p(p), estrellas(p)))
ft11 <- ft_apa(t11, c(Variante = "Variante del test", F = "F", p = "p"))

# Tabla 12 (umbrales unificados) pasa al ANEXO como Tabla A5
t12 <- irf_unif %>% transmute(Mes = as.character(Mes), `BVAR 90%` = BVAR_p90, `BVAR 95%` = BVAR_p95,
                              `VAR(4) 90%` = VAR_p90, `VAR(4) 95%` = VAR_p95,
                              `Acum. VAR(4) 90%` = VARac_p90, `Acum. VAR(4) 95%` = VARac_p95)
t12[t12 == "Si"] <- "Sí"
if (!is.null(bvar_acum)) { t12$`Acum. BVAR 90%` <- irf_unif$BVARac_p90; t12$`Acum. BVAR 95%` <- irf_unif$BVARac_p95
t12[t12 == "Si"] <- "Sí" }
ft12 <- ft_apa(t12)

doc_x <- read_docx() %>%
  add_tabla(9, "Test de Granger bayesiano en el BVAR: sensibilidad al prior y a outliers", ft9,
            paste0("Distancia de Mahalanobis del origen respecto a la distribución posterior del bloque de cuatro rezagos. ",
                   "p bayesiano = masa posterior con menor densidad que el origen. Elaboración propia.")) %>%
  add_tabla(10, "Sensibilidad del test de Wald al número de rezagos del VAR", ft10,
            paste0(sig_txt, " La muestra efectiva se reduce en p observaciones al aumentar p. Elaboración propia.")) %>%
  add_tabla(11, "Test de Wald de ΔEPU sobre el retorno de la BVL: variantes robustas (VAR(4))", ft11,
            paste0(sig_txt, " HC3: errores robustos a heterocedasticidad; HAC: Newey-West; wild bootstrap con pesos de Rademacher. Elaboración propia."))

# Figura 6: p-valor del Wald por número de rezagos
f6d <- sens_lags %>% mutate(Direccion = rotulo_dir(Direccion))
f6 <- ggplot(f6d, aes(p, p_valor, color = Direccion)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = .05, fill = "grey85", alpha = .45) +
  geom_hline(yintercept = .05, linetype = "dashed", linewidth = .35, color = "grey30") +
  geom_hline(yintercept = .10, linetype = "dotted", linewidth = .35, color = "grey30") +
  annotate("text", x = 6.05, y = .05, label = "5%",  hjust = 0, vjust = 1.4, size = 2.8, family = "serif") +
  annotate("text", x = 6.05, y = .10, label = "10%", hjust = 0, vjust = -.4, size = 2.8, family = "serif") +
  geom_line(linewidth = .85) + geom_point(size = 2.3) +
  scale_x_continuous(breaks = 1:6, expand = expansion(mult = c(.04, .10))) +
  scale_y_continuous(labels = lab_num, limits = c(0, 1)) +
  scale_color_manual(values = c(C_AZUL, C_ROJO)) +
  labs(x = "Número de rezagos del VAR", y = "p-valor del test de Wald conjunto") + tema_tesis()
guardar(f6, "fig6_sensibilidad_rezagos.png", 7, 4.5)

doc_x <- doc_x %>%
  add_fig(6, "Sensibilidad del test de Wald al número de rezagos", "fig6_sensibilidad_rezagos.png", 6.0, 3.8,
          "Zona sombreada: p < 0.05. Líneas horizontales: umbrales de 5% (discontinua) y 10% (punteada). Elaboración propia.")
print(doc_x, target = file.path(DIR_OUT, "H2_Extensiones.docx"))

# ------------------------------------------------------------------------------
# ANEXO: resultados calculados en consola que se exportan a Word
# ------------------------------------------------------------------------------
# A1. Chow y QLR (sección 7)
tA1 <- tibble(
  Prueba = c(paste0("Chow (corte fijo en ", format(fecha_corte, "%Y-%m"), ")"),
             "QLR / sup-F (corte desconocido, rango 15%–85%)"),
  Estadistico = c(fmt(unname(chow_test$statistic), 3), fmt(unname(qlr_sup$statistic), 3)),
  p = c(fmt_p(chow_test$p.value), fmt_p(qlr_sup$p.value)),
  Quiebre = c(format(fecha_corte, "%Y-%m"), format(punto_optimo, "%Y-%m")))
ftA1 <- ft_apa(tA1, c(Prueba = "Prueba", Estadistico = "Estadístico (F)", p = "p",
                      Quiebre = "Fecha de quiebre"))

# A2. VAR bivariado (retorno_bvl, ΔEPU), p = 4
g_r4 <- caus_r4$Granger
tA2 <- tibble(
  Termino = c(paste0("ΔEPU(t−", 1:4, ")"),
              sprintf("Granger conjunto: F(%s, %s)", g_r4$parameter[1], g_r4$parameter[2])),
  Estimacion = c(fmt(coef_r4_epu[, "Estimate"], 4), fmt(unname(g_r4$statistic), 3)),
  p = c(fmt_p(coef_r4_epu[, "Pr(>|t|)"]), fmt_p(g_r4$p.value)))
ftA2 <- ft_apa(tA2, c(Termino = "Término (ecuación del retorno BVL)", Estimacion = "Estimación / F", p = "p"))

# A3. ESS de los coeficientes de ΔEPU (BVAR)
tA3 <- tibble(Rezago = paste0("ΔEPU(t−", 1:4, ")"), ESS = fmt(as.numeric(ess_epu), 0))
ftA3 <- ft_apa(tA3, c(Rezago = "Coeficiente", ESS = "Tamaño efectivo de muestra (ESS)"))

# A4. Estabilidad posterior del BVAR
tA4 <- tibble(
  Indicador = c("Raíz máxima, media posterior", "Raíz máxima, percentil 95 posterior",
                "Sorteos estables (raíz máxima < 1), %"),
  Valor = c(fmt(mean(raiz_max_draws), 4), fmt(as.numeric(quantile(raiz_max_draws, .95)), 4),
            fmt(pct_estables, 2)))
ftA4 <- ft_apa(tA4, c(Indicador = "Indicador", Valor = "Valor"))

doc_a <- read_docx() %>%
  add_tabla("A1", "Estabilidad estructural: tests de Chow y QLR (sup-F)", ftA1,
            paste0("Regresión de la ecuación del retorno de la BVL sobre los rezagos del sistema (", n_obs,
                   " observaciones efectivas). H0: sin cambio estructural. Evidencia marginal si p ≈ 0.07. Elaboración propia.")) %>%
  add_tabla("A2", "VAR bivariado (retorno de la BVL, ΔEPU), p = 4: coeficientes de ΔEPU y causalidad de Granger", ftA2,
            "Sin variables de control. Coeficientes individuales con su p-valor; la última fila es el test conjunto de Granger (ΔEPU → Retorno BVL). Elaboración propia.") %>%
  add_tabla("A3", "Convergencia MCMC: tamaño efectivo de muestra de los coeficientes de ΔEPU (BVAR)", ftA3,
            "Cadena de 5,000 sorteos posteriores tras el calentamiento. Regla práctica: ESS > 1,000 es aceptable. Elaboración propia.") %>%
  add_tabla("A4", "Estabilidad del BVAR(4): distribución posterior de la raíz máxima", ftA4,
            "Raíz máxima del polinomio característico de la forma companion, calculada en cada sorteo posterior. Elaboración propia.") %>%
  add_tabla("A5", "Significancia de la IRF de ΔEPU con umbrales unificados (90% y 95%)", ft12,
            "«Sí» indica que el intervalo no incluye cero. Acum.: efecto acumulado. Elaboración propia.")
print(doc_a, target = file.path(DIR_OUT, "H2_Anexo.docx"))

write.csv(res_bayes,       file.path(DIR_OUT, "Granger_bayesiano.csv"), row.names = FALSE)
write.csv(sens_lags,       file.path(DIR_OUT, "Sensibilidad_rezagos.csv"), row.names = FALSE)
write.csv(tabla_wald_rob,  file.path(DIR_OUT, "Wald_robusto.csv"), row.names = FALSE)
write.csv(irf_unif,        file.path(DIR_OUT, "IRF_umbrales_unificados.csv"), row.names = FALSE)

cat("\nListo. H2_Extensiones.docx (Tablas 9-11, Figura 6), H2_Anexo.docx (A1-A5) y CSV en:",
    normalizePath(DIR_OUT), "\n")