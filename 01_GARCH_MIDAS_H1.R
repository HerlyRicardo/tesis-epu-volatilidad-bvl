# ============================================================
# Script 1 de 3: Modelo GARCH-MIDAS (Hipótesis 1)
#
# Tesis: Impacto de la incertidumbre de política económica nacional en la
#        volatilidad del mercado bursátil del Perú, 2016-2025
# Autor: Herly Ricardo Quispe Jorge
#
# H1: el EPU tiene un efecto positivo y significativo sobre el componente de
#     largo plazo de la volatilidad.  H0: theta <= 0  vs.  H1: theta > 0.
#
# Entradas (en el directorio de trabajo): bvl_diario_2016_2025.csv (serie de la BVL
#   desde el 01/01/2016) y epu_mensual.csv
# Salidas (carpeta "resultados"):
#   - tablas_y_figuras_tesis.docx  (tablas y figuras en formato académico)
#   - figuras/*.png                (300 dpi, al tamaño final del documento)
#   - resultados_midas.rds, sessionInfo.txt
#
# Codificación del archivo: UTF-8.
# ============================================================

# Nota sobre la numeración: las tablas y figuras de este script se numeran en
# el orden en que las produce el script (NUM_TAB y NUM_FIG), no en el orden de la
# tesis, porque la tesis las distribuye entre las tres hipótesis y los anexos.
# Correspondencia con la tesis:
#   Tabla 1  Estadísticos descriptivos          -> Tabla 5
#   Tabla 2  Pruebas previas                    -> Tabla 7
#   Tabla 3  Estimación GARCH-MIDAS             -> Tabla 9
#   Tabla 4  Contraste de H1                    -> Tabla 27
#   Tabla 4b Magnitud del efecto                -> Tabla 28
#   Tabla 5  Comparación de modelos             -> Tabla 10
#   Tabla 6  Diagnóstico de residuos            -> Tabla 11
#   Tabla 7  Robustez de theta                  -> Tabla 12
#   Figura 1 Retornos diarios                   -> Figura 1
#   Figura 2 EPU                                -> Figura 2
#   Figura 3 Volatilidad condicional            -> Figura 5
#   Figura 4 Ponderación Beta                   -> Figura D1
#   Figura 5 Sensibilidad de theta a K          -> Figura D2
#   Figura 6 ACF de z^2                         -> Figura D3
#   Figura 7 Gráfico Q-Q                        -> Figura D4
# Las notas de las tablas exportadas citan la numeración del script.

# ---- 0. CONFIGURACIÓN Y PAQUETES -----------------------------------------
paquetes <- c("dplyr", "tidyr", "lubridate", "readr", "tseries", "FinTS",
              "forecast", "rugarch", "mfGARCH", "ggplot2", "flextable", "officer")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) {
  stop("Faltan paquetes. Ejecuta: install.packages(c(",
       paste0('"', faltan, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages(invisible(lapply(paquetes, library, character.only = TRUE)))

# Directorio de trabajo: carpeta que contiene los archivos de datos
# (en RStudio: Session > Set Working Directory > To Source File Location).
ARCHIVO_BVL <- "bvl_diario_2016_2025.csv"
ARCHIVO_EPU <- "epu_mensual.csv"
K_GRID  <- c(12, 24)       # rezagos con muestra común (comparables en AIC/BIC)
K_PRINCIPAL <- 24          # fijado a priori; K = 12 se reporta como sensibilidad
K_EXTRA <- 36              # rezago adicional, en su propia muestra (no comparable en BIC)
ALFA    <- 0.05            # nivel de significancia del contraste de H1
DIR_OUT <- "resultados"
dir.create(file.path(DIR_OUT, "figuras"), recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# ---- Numeración y referencias cruzadas (se modifican solo aquí) --------------
# Números de tablas y figuras del documento exportado. Todas las notas y
# referencias se construyen a partir de estas variables.
NUM_TAB <- list(eventos = 1,       # tabla de cambios de presidente (se presenta en la tesis, no en este script)
                desc = 1, pruebas = 2, estim = 3, contraste = 4, magnitud = "4b",
                comparacion = 5, diagnostico = 6, robustez = 7)
NUM_FIG <- list(retornos = 1, epu = 2, volatilidad = 3, pesos = 4,
                theta_k = 5, acf = 6, qq = 7)
SEC_MUESTRA <- "5.1.3"     # sección donde se describe la muestra efectiva
ref_tab <- function(k) paste0("Tabla ", NUM_TAB[[k]])
K_TXT   <- paste(K_GRID, collapse = " y ")

# ---- Formato numérico: una sola función para todos los valores ---------------
FUENTE   <- "Times New Roman"                 # misma fuente en tablas, notas y figuras
DEC      <- c(coef = 4, stat = 3, p = 3)      # decimales por tipo de número
MENOS    <- "\u2212"                          # signo menos tipográfico (−), no guion
ESTRELLAS <- c("***" = 0.01, "**" = 0.05, "*" = 0.10)   # siempre este orden

estrellas <- function(p) {
  out <- rep("", length(p))
  for (s in rev(names(ESTRELLAS))) out[!is.na(p) & p < ESTRELLAS[[s]]] <- s
  out
}

# tipo: "coef" (4 dec.), "stat" (3 dec.), "p" (p-valor, 3 dec.), "n" (entero)
# p = vector de p-valores: si se da, se agregan las estrellas después del número.
fmt <- function(x, tipo = "stat", p = NULL) {
  if (tipo == "p") {
    umbral <- 10^(-DEC[["p"]])
    out <- ifelse(x < umbral,
                  paste0("<", formatC(umbral, digits = DEC[["p"]], format = "f")),
                  formatC(x, digits = DEC[["p"]], format = "f"))
  } else {
    d   <- if (tipo == "n") 0 else DEC[[tipo]]
    out <- formatC(x, digits = d, format = "f")
    out <- sub("^-(0\\.?0*)$", "\\1", out)    # evita "−0.000"
    out <- sub("^-", MENOS, out)
  }
  out[is.na(x)] <- "—"
  if (!is.null(p)) out <- paste0(out, estrellas(p))
  out
}

nota_est <- paste0(paste(paste0(names(ESTRELLAS), " p < ", format(ESTRELLAS, nsmall = 2)),
                         collapse = ", "), " (bilateral).")

fmt_fecha <- function(d) format(d, "%d/%m/%Y")
rango_txt <- function(ini, fin, n) paste0(fmt_fecha(ini), " – ", fmt_fecha(fin), " (N = ", n, ")")

# Toda nota termina en "Elaboración propia."; la fuente solo se pasa en la primera de cada bloque
cierre_nota <- function(..., fuente = NULL) {
  partes <- trimws(unlist(list(...)))
  partes <- partes[nzchar(partes)]
  if (!is.null(fuente)) partes <- c(partes, paste0("Fuente: ", fuente))
  partes <- c(partes, "Elaboración propia")
  partes <- ifelse(grepl("\\.$", partes), partes, paste0(partes, "."))
  paste(partes, collapse = " ")
}
FUENTE_DATOS <- "BCRP; Policy Uncertainty (EPU Perú, all press)"

# ---- Figuras: paleta Okabe-Ito (segura para daltonismo), tema único ---------
PAL <- c(azul = "#0072B2", naranja = "#E69F00", verde = "#009E73",
         celeste = "#56B4E9", bermellon = "#D55E00", purpura = "#CC79A7")
GRIS_BASE <- "#A6A6A6"                         # serie de fondo cuando otra se resalta
USAR_RAGG <- requireNamespace("ragg", quietly = TRUE)
FAMILIA_GG <- if (USAR_RAGG) FUENTE else "serif"

theme_tesis <- function(base = 10) {
  theme_minimal(base_size = base, base_family = FAMILIA_GG) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.3),
          axis.line.x  = element_line(colour = "grey30", linewidth = 0.4),
          axis.ticks.x = element_line(colour = "grey30", linewidth = 0.4),
          axis.ticks.length = unit(2, "pt"),
          axis.text    = element_text(colour = "grey25"),
          axis.title   = element_text(colour = "grey15"),
          legend.position = "bottom", legend.title = element_blank(),
          strip.text   = element_text(face = "bold", hjust = 0),
          panel.spacing = unit(0.8, "lines"),
          plot.margin  = margin(4, 8, 4, 4))
}
lab_minus <- function(x) sub("^-", MENOS, format(x, trim = TRUE, scientific = FALSE))

# Tamaño final (pulgadas) de cada figura: se guarda y se inserta en Word con estas medidas
FIG_DIM <- list(retornos = c(6, 3.4), epu = c(6, 3.0), volatilidad = c(6, 4.8),
                pesos = c(6, 3.0), theta_k = c(4.5, 3.2), acf = c(6, 3.0), qq = c(4.5, 3.6))
guardar_fig <- function(p, clave) {
  d <- FIG_DIM[[clave]]
  ruta <- file.path(DIR_OUT, "figuras", paste0("fig", NUM_FIG[[clave]], "_", clave, ".png"))
  if (USAR_RAGG) {
    ggsave(ruta, p, device = ragg::agg_png, width = d[1], height = d[2],
           units = "in", dpi = 300, bg = "white")
  } else {
    ggsave(ruta, p, width = d[1], height = d[2], units = "in", dpi = 300, bg = "white")
  }
  ruta
}

# ---- 1. CARGA Y LIMPIEZA DE DATOS ------------------------------------------
bvl <- read_delim(ARCHIVO_BVL, delim = ";",
                  col_types = cols(Fecha = col_character(), igbvl = col_double())) %>%
  mutate(Fecha = dmy(Fecha)) %>%
  arrange(Fecha)

epu_raw <- read_delim(ARCHIVO_EPU, delim = ";",
                      col_types = cols(Fecha = col_character(), EPU_PER_allpress = col_double())) %>%
  mutate(mes = floor_date(dmy(Fecha), "month")) %>%
  arrange(mes)

# Corrección de un dato verificado (21/06/2024); se documenta en la nota de datos de la tesis
bvl <- bvl %>% mutate(igbvl = if_else(Fecha == as.Date("2024-06-21"), 29781.32, igbvl))

cat("Fechas duplicadas en BVL :", sum(duplicated(bvl$Fecha)), "\n")
cat("Valores faltantes IGBVL  :", sum(is.na(bvl$igbvl)), "\n")
cat("Meses duplicados en EPU  :", sum(duplicated(epu_raw$mes)), "\n")

# Retornos logarítmicos en % (el paquete recomienda escalar por 100)
bvl <- bvl %>%
  mutate(retorno = 100 * (log(igbvl) - log(dplyr::lag(igbvl)))) %>%
  filter(!is.na(retorno))

cat("\nMayores retornos absolutos (revisar posibles errores de datos):\n")
print(as.data.frame(bvl %>% arrange(desc(abs(retorno))) %>%
                      dplyr::select(Fecha, igbvl, retorno) %>% head(8)))

epu <- epu_raw %>% transmute(mes, epu = EPU_PER_allpress, log_epu = log(EPU_PER_allpress))

datos <- bvl %>%
  mutate(mes = floor_date(Fecha, "month")) %>%
  left_join(epu, by = "mes") %>%
  filter(!is.na(epu)) %>%
  rename(date = Fecha)

# Definición única del EPU mensual (mismo N y mes inicial en todas las tablas)
epu_mensual <- datos %>% distinct(mes, epu, log_epu)
cat("\nObservaciones diarias:", nrow(datos), "|", format(min(datos$date)), "a",
    format(max(datos$date)), "| meses de EPU:", nrow(epu_mensual), "\n")

# ---- 2. ESTADÍSTICOS DESCRIPTIVOS Y PRUEBAS PREVIAS -------------------------
momentos <- function(x) {
  m <- mean(x); s <- sqrt(mean((x - m)^2))
  c(asim = mean((x - m)^3) / s^3, curt = mean((x - m)^4) / s^4)
}
desc_fila <- function(x, nombre) {
  mo <- momentos(x); jb <- tseries::jarque.bera.test(x)
  data.frame(Variable = nombre, N = length(x), Media = mean(x), DE = sd(x),
             Min = min(x), Max = max(x), Asim = mo[["asim"]], Curt = mo[["curt"]],
             JB = unname(jb$statistic), pJB = jb$p.value, stringsAsFactors = FALSE)
}
tab1_num <- rbind(desc_fila(datos$retorno, "Retorno diario IGBVL (%)"),
                  desc_fila(epu_mensual$epu, "EPU Perú, all press (índice mensual)"))
tab1 <- data.frame(Variable = tab1_num$Variable,
                   N = fmt(tab1_num$N, "n"),
                   Media = fmt(tab1_num$Media), `Desv. est.` = fmt(tab1_num$DE),
                   Mínimo = fmt(tab1_num$Min), Máximo = fmt(tab1_num$Max),
                   Asimetría = fmt(tab1_num$Asim), Curtosis = fmt(tab1_num$Curt),
                   `Jarque-Bera` = fmt(tab1_num$JB), `p (JB)` = fmt(tab1_num$pJB, "p"),
                   check.names = FALSE, stringsAsFactors = FALSE)
periodo_desc <- paste0("Retorno diario: ", rango_txt(min(datos$date), max(datos$date), nrow(datos)),
                       ". EPU mensual: ", format(min(epu_mensual$mes), "%m/%Y"), " – ",
                       format(max(epu_mensual$mes), "%m/%Y"), " (N = ", nrow(epu_mensual), " meses)")

# --- Funciones compartidas de pruebas estadísticas ---
fila <- function(prueba, h0, t) {
  data.frame(Prueba = prueba, H0 = h0, Estadístico = unname(t$statistic),
             p = t$p.value, check.names = FALSE, stringsAsFactors = FALSE)
}
decision_final <- function(p_adf, p_pp, p_kpss) {
  est_adf  <- p_adf  < ALFA      # ADF: estacionaria si rechaza raíz unitaria
  est_kpss <- p_kpss >= ALFA     # KPSS: estacionaria si NO rechaza estacionariedad
  est_pp   <- p_pp   < ALFA
  est <- if (est_adf == est_kpss) est_adf else est_pp   # si discrepan, PP desempata
  if (est) "Estacionaria" else "No estacionaria"
}
# Una sola función: corre ADF, PP y KPSS sobre una serie (diaria o mensual) con las
# mismas opciones (constante y tendencia; rezagos del ADF = trunc((N-1)^(1/3))).
pruebas_raiz <- function(x, nombre) {
  adf <- suppressWarnings(tseries::adf.test(x, k = trunc((length(x) - 1)^(1/3))))
  pp  <- suppressWarnings(tseries::pp.test(x, type = "Z(t_alpha)"))
  kp  <- suppressWarnings(tseries::kpss.test(x, null = "Level"))
  out <- rbind(fila(paste0("ADF – ", nombre),  "Raíz unitaria",   adf),
               fila(paste0("PP – ", nombre),   "Raíz unitaria",   pp),
               fila(paste0("KPSS – ", nombre), "Estacionariedad", kp))
  out$final <- decision_final(adf$p.value, pp$p.value, kp$p.value)
  out
}
tabla_pruebas_raiz <- function(series) {
  do.call(rbind, lapply(names(series), function(nm) pruebas_raiz(series[[nm]], nm)))
}
formatear_pruebas <- function(df) {
  p_txt <- fmt(df$p, "p")
  cota  <- function(v, signo) paste0(signo, formatC(v, digits = DEC[["p"]], format = "f"))
  # tseries trunca los p-valores de ADF/PP (rango 0.01-0.99) y KPSS (máx. 0.10): se reportan como cotas
  esc <- grepl("^(ADF|PP)", df$Prueba); kps <- grepl("^KPSS", df$Prueba)
  p_txt[esc & df$p <= 0.01] <- cota(0.01, "<")
  p_txt[esc & df$p >= 0.99] <- cota(0.99, ">")
  p_txt[kps & df$p >= 0.10] <- cota(0.10, ">")
  out <- data.frame(Prueba = df$Prueba, H0 = df$H0, Estadístico = fmt(df$Estadístico, "stat"),
                    `p-valor` = p_txt,
                    Decisión = ifelse(df$p < ALFA, "Rechaza H0", "No rechaza H0"),
                    check.names = FALSE, stringsAsFactors = FALSE)
  if ("final" %in% names(df)) out[["Decisión final"]] <- df$final
  out
}
# --- fin de funciones compartidas ---

raiz <- tabla_pruebas_raiz(list("Retorno diario" = datos$retorno,
                                "EPU"            = epu_mensual$epu,
                                "ln(EPU)"        = epu_mensual$log_epu))
otras <- rbind(
  fila("Ljung-Box (10) – Retorno", "Sin autocorrelación",
       Box.test(datos$retorno, lag = 10, type = "Ljung-Box")),
  fila("Ljung-Box (10) – Retorno²", "Sin autocorrelación",
       Box.test(datos$retorno^2, lag = 10, type = "Ljung-Box")),
  fila("ARCH-LM (10) – Retorno", "Sin efectos ARCH",
       FinTS::ArchTest(datos$retorno - mean(datos$retorno), lags = 10))
)
otras$final <- ""
pruebas_previas <- rbind(raiz, otras)
tab2 <- formatear_pruebas(pruebas_previas)
print(tab2)

# ---- 3. ECUACIÓN DE LA MEDIA -------------------------------------------------
# Con media constante, el Ljung-Box sobre los residuos estandarizados rechazó (p = 0.003 con
# 10 rezagos): queda autocorrelación en la media. Se usa el pre-filtrado ARMA como
# especificación principal (theta casi no cambia) y la media constante pasa a robustez.
# Y_MAIN define la serie principal; cambiarla a "retorno" invierte los roles (la tabla de
# robustez muestra el Ljung-Box de z en ambas especificaciones).
arma_fit <- forecast::auto.arima(datos$retorno, max.p = 5, max.q = 5, seasonal = FALSE,
                                 stepwise = FALSE, approximation = FALSE)
print(arma_fit)
datos$retorno_arma <- as.numeric(residuals(arma_fit))
Y_MAIN <- "retorno_arma"
ord <- forecast::arimaorder(arma_fit)                   # (p, d, q)
orden_arma <- if (ord[2] > 0) sprintf("ARIMA(%d,%d,%d)", ord[1], ord[2], ord[3]) else
  sprintf("ARMA(%d,%d)", ord[1], ord[3])
nota_prefiltro <- if (Y_MAIN == "retorno_arma") {
  paste0("Retornos prefiltrados con ", orden_arma, " (auto.arima, selección por AICc).")
} else "Sin prefiltro ARMA (media constante)."

# Transformaciones del EPU para robustez (el índice es muy persistente: ADF no rechaza al 5%)
epu_extra <- epu_mensual %>% arrange(mes) %>%
  mutate(d_epu = epu - dplyr::lag(epu),
         epu_dev12 = epu - as.numeric(zoo::rollapplyr(epu, 12, mean, fill = NA))) %>%
  dplyr::select(mes, d_epu, epu_dev12)
datos <- left_join(datos, epu_extra, by = "mes")

# ---- 4. ESTIMACIÓN GARCH-MIDAS EN MUESTRA COMÚN -----------------------------
# mfGARCH descarta los primeros K meses como rezagos, así que cada K usa una
# muestra distinta si no se corrige. Aquí se fija una muestra efectiva común
# (la que corresponde a K máximo) para que log-verosimilitud, AIC y BIC sean comparables.
ajustar <- function(d, y, x, K, simetrico = FALSE) {
  args <- list(data = d, y = y, x = x, low.freq = "mes", K = K)
  if (simetrico) args$gamma <- FALSE   # argumento de mfGARCH; ver ?fit_mfgarch
  do.call(fit_mfgarch, args)
}

K_MAX   <- max(K_GRID)
fit_ref <- ajustar(datos, Y_MAIN, "epu", K_MAX)
d_ref   <- fit_ref$df.fitted[!is.na(fit_ref$df.fitted$tau), ]
mes_ini_comun <- floor_date(min(d_ref$date), "month")
meses_disp    <- sort(unique(datos$mes))
desfase <- (which(meses_disp == mes_ini_comun) - 1) - K_MAX     # meses descartados por el paquete - K
inicio_K <- function(K) mes_ini_comun %m-% period(months = K + desfase)

fits <- lapply(K_GRID, function(K) {
  if (K == K_MAX) return(fit_ref)
  ajustar(dplyr::filter(datos, mes >= inicio_K(K)), Y_MAIN, "epu", K)
})
names(fits) <- paste0("K", K_GRID)

n_efectivo <- vapply(fits, function(f) sum(!is.na(f$df.fitted$tau)), numeric(1))
cat("\nObservaciones efectivas por K:\n"); print(n_efectivo)
if (length(unique(n_efectivo)) != 1) {
  warning("Las muestras efectivas difieren entre K: revisar 'desfase' antes de comparar BIC.")
}

resumir <- function(f, y = Y_MAIN) {
  d   <- f$df.fitted[!is.na(f$df.fitted$tau), ]
  b   <- f$broom.mgarch
  est <- function(t, col = "estimate") b[[col]][b$term == t]
  gam <- if ("gamma" %in% b$term) est("gamma") else 0
  # Log-verosimilitud gaussiana recalculada (misma fórmula que en rugarch)
  ll  <- sum(dnorm(d[[y]], mean = est("mu"), sd = sqrt(d$g * d$tau), log = TRUE))
  k <- nrow(b); n <- nrow(d)
  list(ll = ll, ll_paquete = f$llh, k = k, n = n,
       aic = -2 * ll + 2 * k, bic = -2 * ll + k * log(n),
       persistencia = est("alpha") + est("beta") + gam / 2,
       vr = f$variance.ratio, ini = min(d$date), fin = max(d$date))
}
res <- lapply(fits, resumir)
cat("\nVerificación log-verosimilitud (recalculada vs. paquete):\n")
print(sapply(res, function(r) c(recalculada = r$ll, paquete = r$ll_paquete)))

# K_EXTRA se ajusta sobre todos los datos disponibles, en su propia muestra efectiva
# (más corta, porque consume más meses como rezagos). No es comparable en AIC/BIC con
# K_GRID: solo sirve para ver si theta se mantiene positivo y significativo.
fit_extra   <- ajustar(datos, Y_MAIN, "epu", K_EXTRA)
fits_todos  <- c(fits, setNames(list(fit_extra), paste0("K", K_EXTRA)))
res_todos   <- c(res,  setNames(list(resumir(fit_extra)), paste0("K", K_EXTRA)))
res_extra   <- res_todos[[paste0("K", K_EXTRA)]]
K_GRID_TODOS <- c(K_GRID, K_EXTRA)
cat("\nMuestra propia de K =", K_EXTRA, ":", rango_txt(res_extra$ini, res_extra$fin, res_extra$n),
    "(distinta de la muestra común de K =", K_TXT, ")\n")

# K principal fijado a priori (no por datos); el BIC en muestra común se informa como referencia
K_bic   <- K_GRID[which.min(vapply(res, function(r) r$bic, numeric(1)))]
K_sel   <- K_PRINCIPAL
fit_sel <- fits[[paste0("K", K_sel)]]
cat("\n>>> K principal:", K_sel, "| K con menor BIC en muestra común:", K_bic, "\n")

# Muestra efectiva: todo se arma desde los datos (nada escrito a mano)
muestra_txt <- rango_txt(res[[1]]$ini, res[[1]]$fin, res[[1]]$n)
anios_rezago <- local({
  a <- as.integer(format(meses_disp[seq_len(K_MAX)], "%Y"))
  if (min(a) == max(a)) as.character(min(a)) else paste0(min(a), "-", max(a))
})
cat(">>> Muestra efectiva de estimación:", muestra_txt, "\n")
cat(">>> Los primeros", K_MAX, "meses de datos actúan como rezagos previos del EPU (",
    anios_rezago, ")\n")

# Tabla de estimación: errores estándar robustos entre paréntesis, pegados bajo el coeficiente
filas <- c("mu", "alpha", "beta", "gamma", "m", "theta", "w2")
etiq  <- c("μ", "α", "β", "γ (asimetría GJR)", "m", "θ (efecto del EPU)", "w₂ (peso Beta)")
lab   <- as.vector(rbind(etiq, ""))
col_cuerpo <- function(f) {
  b <- f$broom.mgarch
  unlist(lapply(filas, function(t) {
    r <- b[b$term == t, ]
    c(fmt(r$estimate, "coef", p = r$p.value),
      paste0("(", fmt(r$rob.std.err, "coef"), ")"))
  }))
}
col_pie <- function(r) c(fmt(r$persistencia), fmt(r$vr), fmt(r$ll), fmt(r$aic), fmt(r$bic),
                         fmt(r$n, "n"))
pie_lab <- c("Persistencia (α + β + γ/2)", "Ratio de varianza de τ (%)",
             "Log-verosimilitud", "AIC", "BIC", "Observaciones")
cuerpo <- do.call(cbind, lapply(fits_todos, col_cuerpo))
pie    <- do.call(cbind, lapply(res_todos, col_pie))
tab3 <- data.frame(c(lab, pie_lab), rbind(cuerpo, pie), stringsAsFactors = FALSE)
colnames(tab3) <- c("Parámetro", paste0("K = ", K_GRID_TODOS))
print(tab3)

# ---- 5. CONTRASTE DE H1 (UNA COLA) -------------------------------------------
# En mfGARCH: tau_t = exp(m + theta * sum_k phi_k(w) * EPU_{t-k}), con pesos que suman 1.
# Por eso theta es una semi-elasticidad: un aumento sostenido de 1 unidad del EPU
# multiplica tau por exp(theta). Se usa el error estándar robusto (Bollerslev-Wooldridge),
# apropiado porque los residuos no son normales (Jarque-Bera).
sd_epu <- sd(epu_mensual$epu)
contraste_h1 <- function(f, K) {
  b  <- f$broom.mgarch[f$broom.mgarch$term == "theta", ]
  th <- b$estimate; se <- b$rob.std.err; z <- th / se
  p1 <- pnorm(z, lower.tail = FALSE)                   # H1: theta > 0
  q  <- qnorm(0.975)
  data.frame(K = K, theta = th, ee = se, z = z, p1 = p1,
             efv = 100 * (exp(th * sd_epu / 2) - 1),
             ef = 100 * (exp(th * sd_epu) - 1),
             lo = 100 * (exp((th - q * se) * sd_epu) - 1),
             hi = 100 * (exp((th + q * se) * sd_epu) - 1),
             decision = ifelse(th > 0 & p1 < ALFA, "Rechaza H0", "No rechaza H0"),
             stringsAsFactors = FALSE)
}
tab4_num <- do.call(rbind, lapply(seq_along(K_GRID_TODOS), function(i) contraste_h1(fits_todos[[i]], K_GRID_TODOS[i])))

# Contraste (ancho reducido): K, θ, EE, z, p, decisión
tab4 <- data.frame(K = fmt(tab4_num$K, "n"),
                   `θ` = fmt(tab4_num$theta, "coef"),
                   `EE robusto` = fmt(tab4_num$ee, "coef"),
                   z = fmt(tab4_num$z),
                   `p (una cola)` = fmt(tab4_num$p1, "p"),
                   Decisión = tab4_num$decision,
                   check.names = FALSE, stringsAsFactors = FALSE)
# Magnitud: K, efecto en √τ, efecto en τ con IC
tab4b <- data.frame(K = fmt(tab4_num$K, "n"),
                    `Efecto en √τ (%)` = fmt(tab4_num$efv),
                    `Efecto en τ (%) [IC 95%]` =
                      paste0(fmt(tab4_num$ef), " [", fmt(tab4_num$lo), "; ", fmt(tab4_num$hi), "]"),
                    check.names = FALSE, stringsAsFactors = FALSE)
cat("\n===== CONTRASTE DE H1: H0: theta <= 0  vs  H1: theta > 0 =====\n"); print(tab4); print(tab4b)

# ---- 6. DIAGNÓSTICO DEL MODELO SELECCIONADO ----------------------------------
d_sel  <- fit_sel$df.fitted[!is.na(fit_sel$df.fitted$tau), ]
mu_sel <- fit_sel$broom.mgarch$estimate[fit_sel$broom.mgarch$term == "mu"]
z <- (d_sel[[Y_MAIN]] - mu_sel) / sqrt(d_sel$g * d_sel$tau)

# Prueba de sesgo de signo de Engle-Ng con rezago (z_t^2 sobre variables en t-1)
# y errores robustos HC1.
sesgo_signo <- function(z) {
  n <- length(z)
  d <- data.frame(y = z[-1]^2, Sneg = as.numeric(z[-n] < 0),
                  SnegZ = as.numeric(z[-n] < 0) * z[-n], SposZ = as.numeric(z[-n] >= 0) * z[-n])
  m <- lm(y ~ Sneg + SnegZ + SposZ, data = d)
  X <- model.matrix(m); e <- resid(m); nn <- nrow(X); k <- ncol(X)
  XtXi <- solve(crossprod(X))
  V <- XtXi %*% crossprod(X * e) %*% XtXi * nn / (nn - k)
  b <- coef(m); tv <- b / sqrt(diag(V))
  W <- as.numeric(t(b[-1]) %*% solve(V[-1, -1]) %*% b[-1])
  data.frame(Prueba = c("Sesgo de signo (S⁻)", "Sesgo de tamaño negativo (S⁻·z)",
                        "Sesgo de tamaño positivo (S⁺·z)", "Conjunta (Wald, 3 gl)"),
             H0 = "Sin sesgo de asimetría",
             Estadístico = c(tv[-1], W),
             p = c(2 * pnorm(-abs(tv[-1])), pchisq(W, 3, lower.tail = FALSE)),
             check.names = FALSE, stringsAsFactors = FALSE)
}

diag_num <- rbind(
  fila("Ljung-Box z (10)",  "Sin autocorrelación", Box.test(z,   lag = 10, type = "Ljung-Box")),
  fila("Ljung-Box z (20)",  "Sin autocorrelación", Box.test(z,   lag = 20, type = "Ljung-Box")),
  fila("Ljung-Box z² (10)", "Sin autocorrelación", Box.test(z^2, lag = 10, type = "Ljung-Box")),
  fila("Ljung-Box z² (20)", "Sin autocorrelación", Box.test(z^2, lag = 20, type = "Ljung-Box")),
  fila("ARCH-LM (10)",      "Sin efectos ARCH",    FinTS::ArchTest(z, lags = 10)),
  fila("ARCH-LM (20)",      "Sin efectos ARCH",    FinTS::ArchTest(z, lags = 20)),
  fila("Jarque-Bera",       "Normalidad",          tseries::jarque.bera.test(z)),
  sesgo_signo(z)
)
tab6 <- formatear_pruebas(diag_num)
cat("\n===== DIAGNÓSTICO (K =", K_sel, ") =====\n"); print(tab6)

# ---- 7. COMPARACIÓN DE MODELOS (MISMA MUESTRA, MISMA VEROSIMILITUD) ----------
# Se compara contra GARCH(1,1) y GJR-GARCH(1,1), ambos con errores normales, igual que
# la verosimilitud de mfGARCH, y sobre exactamente las mismas observaciones.
y_comun <- d_sel[[Y_MAIN]]
espec <- function(modelo) ugarchspec(
  variance.model = list(model = modelo, garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "norm")
fit_g   <- ugarchfit(espec("sGARCH"),   data = y_comun)
fit_gjr <- ugarchfit(espec("gjrGARCH"), data = y_comun)
info <- function(nombre, ll, k, n) data.frame(Modelo = nombre, Parámetros = k, LL = ll,
                                              AIC = -2 * ll + 2 * k, BIC = -2 * ll + k * log(n))
r_sel <- res[[paste0("K", K_sel)]]
cmp <- rbind(
  info("GARCH(1,1)",     fit_g@fit$LLH,   length(coef(fit_g)),   length(y_comun)),
  info("GJR-GARCH(1,1)", fit_gjr@fit$LLH, length(coef(fit_gjr)), length(y_comun)),
  info(paste0("GARCH-MIDAS (K = ", K_sel, ")"), r_sel$ll, r_sel$k, r_sel$n)
)
tab5 <- data.frame(Modelo = cmp$Modelo, Parámetros = fmt(cmp$Parámetros, "n"),
                   `Log-verosimilitud` = fmt(cmp$LL), AIC = fmt(cmp$AIC),
                   BIC = fmt(cmp$BIC), check.names = FALSE, stringsAsFactors = FALSE)
cat("\n===== COMPARACIÓN (N =", length(y_comun), ") =====\n"); print(tab5)

# ---- 8. ROBUSTEZ DE THETA ------------------------------------------------------
d_datos_sel <- dplyr::filter(datos, mes >= inicio_K(K_sel))
y_alt <- setdiff(c("retorno", "retorno_arma"), Y_MAIN)
variantes <- list(
  list(nom = paste0("Principal (K = ", K_sel, ")"), y = Y_MAIN, x = "epu", sim = FALSE, base = TRUE),
  list(nom = ifelse(y_alt == "retorno", "Media constante (retornos sin filtrar)", "Retornos filtrados con ARMA"),
       y = y_alt, x = "epu", sim = FALSE, base = FALSE),
  list(nom = "Sin asimetría (γ = 0)",                 y = Y_MAIN, x = "epu",       sim = TRUE,  base = FALSE),
  list(nom = "ln(EPU)",                               y = Y_MAIN, x = "log_epu",   sim = FALSE, base = FALSE),
  list(nom = "ΔEPU (primera diferencia mensual)",     y = Y_MAIN, x = "d_epu",     sim = FALSE, base = FALSE),
  list(nom = "EPU – media móvil de 12 meses",         y = Y_MAIN, x = "epu_dev12", sim = FALSE, base = FALSE)
)
tab7_num <- do.call(rbind, lapply(variantes, function(v) {
  d_v <- d_datos_sel[!is.na(d_datos_sel[[v$x]]), ]
  f <- if (v$base) fit_sel else tryCatch(ajustar(d_v, v$y, v$x, K_sel, v$sim), error = function(e) NULL)
  if (is.null(f)) return(data.frame(Especificación = v$nom, th = NA, ee = NA, z = NA, p1 = NA, lb = NA, n = NA))
  b  <- f$broom.mgarch
  bt <- b[b$term == "theta", ]
  dd <- f$df.fitted[!is.na(f$df.fitted$tau), ]
  zz <- (dd[[v$y]] - b$estimate[b$term == "mu"]) / sqrt(dd$g * dd$tau)
  data.frame(Especificación = v$nom, th = bt$estimate, ee = bt$rob.std.err,
             z = bt$estimate / bt$rob.std.err,
             p1 = pnorm(bt$estimate / bt$rob.std.err, lower.tail = FALSE),
             lb = Box.test(zz, lag = 10, type = "Ljung-Box")$p.value, n = nrow(dd))
}))
tab7 <- data.frame(Especificación = tab7_num$Especificación,
                   `θ` = fmt(tab7_num$th, "coef"), `EE robusto` = fmt(tab7_num$ee, "coef"),
                   z = fmt(tab7_num$z), `p (una cola)` = fmt(tab7_num$p1, "p"),
                   `LB(z), p` = fmt(tab7_num$lb, "p"), N = fmt(tab7_num$n, "n"),
                   Decisión = ifelse(!is.na(tab7_num$p1) & tab7_num$th > 0 & tab7_num$p1 < ALFA,
                                     "Rechaza H0", "No rechaza H0"),
                   check.names = FALSE, stringsAsFactors = FALSE)
print(tab7)

# ---- 9. FIGURAS -----------------------------------------------------------------
eventos <- data.frame(fecha = as.Date(c("2016-07-28", "2018-03-23", "2020-11-10", "2020-11-17",
                                        "2021-07-28", "2022-12-07", "2025-10-10")))  # cambios de presidente
df_sel <- d_sel %>% dplyr::select(date, g, tau) %>%
  left_join(datos %>% dplyr::select(date, epu), by = "date")
eventos <- eventos[eventos$fecha >= min(df_sel$date) & eventos$fecha <= max(df_sel$date), , drop = FALSE]

f1 <- ggplot(datos, aes(date, retorno)) +
  geom_line(linewidth = 0.25, colour = PAL[["azul"]]) +
  scale_y_continuous(labels = lab_minus) +
  labs(x = NULL, y = "Retorno diario (%)") + theme_tesis()
f2 <- ggplot(epu_mensual, aes(mes, epu)) +
  geom_line(linewidth = 0.5, colour = PAL[["azul"]]) +
  labs(x = NULL, y = "EPU Perú (índice)") + theme_tesis()

paneles <- c("Volatilidad condicional diaria (%)", "EPU Perú (índice)")
df_plot <- bind_rows(
  df_sel %>% transmute(date, panel = paneles[1], serie = "Volatilidad total", valor = sqrt(g * tau)),
  df_sel %>% transmute(date, panel = paneles[1], serie = "Componente de largo plazo", valor = sqrt(tau)),
  df_sel %>% transmute(date, panel = paneles[2], serie = "EPU", valor = epu)
) %>% mutate(panel = factor(panel, levels = paneles),
             serie = factor(serie, levels = c("Volatilidad total", "Componente de largo plazo", "EPU")))
f3 <- ggplot(df_plot, aes(date, valor, colour = serie)) +
  geom_vline(data = eventos, aes(xintercept = fecha), linetype = "dotted",
             colour = "grey55", linewidth = 0.3) +
  geom_line(linewidth = 0.45) +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("Volatilidad total" = GRIS_BASE,
                                 "Componente de largo plazo" = PAL[["azul"]],
                                 "EPU" = PAL[["bermellon"]])) +
  guides(colour = guide_legend(nrow = 1)) +
  labs(x = NULL, y = NULL) + theme_tesis()

pesos <- data.frame(rezago = seq_len(K_sel), peso = as.numeric(fit_sel$est.weighting))
f4 <- ggplot(pesos, aes(rezago, peso)) + geom_col(fill = PAL[["azul"]], width = 0.7) +
  scale_x_continuous(breaks = c(1, seq(4, K_sel, by = 4))) +
  labs(x = "Rezago (meses)", y = "Peso φₖ") + theme_tesis()

f5 <- ggplot(tab4_num, aes(factor(K), theta)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_pointrange(aes(ymin = theta - qnorm(0.975) * ee, ymax = theta + qnorm(0.975) * ee),
                  colour = PAL[["azul"]], size = 0.4) +
  scale_y_continuous(labels = lab_minus) +
  labs(x = "Rezagos K", y = "θ (IC 95%, EE robusto)") + theme_tesis()

ac <- acf(z^2, lag.max = 30, plot = FALSE)
df_ac <- data.frame(rezago = as.numeric(ac$lag)[-1], acf = as.numeric(ac$acf)[-1])
banda <- qnorm(0.975) / sqrt(length(z))
f6 <- ggplot(df_ac, aes(rezago, acf)) + geom_col(width = 0.35, fill = PAL[["azul"]]) +
  geom_hline(yintercept = c(-banda, banda), linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  scale_y_continuous(labels = lab_minus) +
  labs(x = "Rezago (días)", y = "Autocorrelación de z²") + theme_tesis()
f7 <- ggplot(data.frame(z = z), aes(sample = z)) +
  stat_qq(size = 0.7, colour = PAL[["azul"]], alpha = 0.6) +
  stat_qq_line(colour = PAL[["bermellon"]], linewidth = 0.5) +
  scale_x_continuous(labels = lab_minus) + scale_y_continuous(labels = lab_minus) +
  labs(x = "Cuantiles teóricos (normal)", y = "Cuantiles de z") + theme_tesis()

rutas <- list(retornos = guardar_fig(f1, "retornos"), epu = guardar_fig(f2, "epu"),
              volatilidad = guardar_fig(f3, "volatilidad"), pesos = guardar_fig(f4, "pesos"),
              theta_k = guardar_fig(f5, "theta_k"), acf = guardar_fig(f6, "acf"),
              qq = guardar_fig(f7, "qq"))

# ---- 10. EXPORTAR TABLAS Y FIGURAS A WORD (formato APA) -------------------------
txt <- function(...) fp_text(font.family = FUENTE, font.size = 11, ...)

# Que las tablas no se partan entre páginas. El nombre de la función cambia entre versiones
# de flextable: paginate() existe en las recientes; si no, se usa keep_with_next().
cat("flextable", as.character(packageVersion("flextable")), "->",
    if ("paginate" %in% getNamespaceExports("flextable")) "paginate(init = TRUE, hdr_ftr = TRUE)"
    else "keep_with_next(value = TRUE)", "\n")
no_partir <- function(ft) {
  if ("paginate" %in% getNamespaceExports("flextable")) {
    paginate(ft, init = TRUE, hdr_ftr = TRUE)
  } else {
    tryCatch(keep_with_next(ft, value = TRUE), error = function(e) ft)
  }
}

# Función única de tabla: misma fuente, interlineado, padding y ancho en todas
tab_flex <- function(df, panel = NULL, extra = NULL) {
  ft <- flextable(df)
  if (!is.null(panel)) ft <- add_header_row(ft, values = panel, colwidths = ncol(df), top = TRUE)
  ft <- theme_booktabs(ft)
  ft <- font(ft, fontname = FUENTE, part = "all")
  ft <- fontsize(ft, size = 10, part = "all")
  if (ncol(df) > 1) ft <- align(ft, j = 2:ncol(df), align = "center", part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
  if (!is.null(panel)) {
    ft <- italic(ft, i = 1, part = "header")
    ft <- align(ft, i = 1, align = "left", part = "header")
  }
  if (!is.null(extra)) ft <- extra(ft)
  ft <- no_partir(ft)
  set_table_properties(ft, layout = "autofit", width = 1)
}

# Ajustes específicos por tabla (se aplican dentro de tab_flex)
extra_estim <- function(ft) {                      # EE pegado debajo de su coeficiente
  i_coef <- seq(1, by = 2, length.out = length(filas)); i_ee <- i_coef + 1
  ft <- padding(ft, i = i_coef, padding.top = 3, padding.bottom = 0, part = "body")
  ft <- padding(ft, i = i_ee,   padding.top = 0, padding.bottom = 3, part = "body")
  hline(ft, i = 2 * length(filas), border = fp_border(width = 0.75), part = "body")
}
extra_pruebas <- function(ft) {                    # decisión final fusionada por serie
  for (g in 0:2) ft <- merge_at(ft, i = 3 * g + 1:3, j = 6, part = "body")
  ft <- valign(ft, j = 6, valign = "center", part = "body")
  hline(ft, i = c(3, 6, 9), border = fp_border(width = 0.5, color = "grey60"), part = "body")
}

add_tabla <- function(doc, num, titulo, df, nota, panel = NULL, extra = NULL) {
  kn <- fp_par(keep_with_next = TRUE)
  doc <- body_add_fpar(doc, fpar(ftext(paste0("Tabla ", num), txt(bold = TRUE)), fp_p = kn))
  doc <- body_add_fpar(doc, fpar(ftext(titulo, txt(italic = TRUE)), fp_p = kn))
  doc <- body_add_flextable(doc, tab_flex(df, panel, extra))
  doc <- body_add_fpar(doc, fpar(ftext("Nota. ", txt(italic = TRUE)), ftext(nota, txt())))
  body_add_par(doc, "", style = "Normal")
}
add_figura <- function(doc, clave, titulo, nota) {
  d  <- FIG_DIM[[clave]]
  kn <- fp_par(keep_with_next = TRUE)
  doc <- body_add_fpar(doc, fpar(ftext(paste0("Figura ", NUM_FIG[[clave]]), txt(bold = TRUE)), fp_p = kn))
  doc <- body_add_fpar(doc, fpar(ftext(titulo, txt(italic = TRUE)), fp_p = kn))
  doc <- body_add_fpar(doc, fpar(external_img(rutas[[clave]], width = d[1], height = d[2]),
                                 fp_p = fp_par(text.align = "center", keep_with_next = TRUE)))
  doc <- body_add_fpar(doc, fpar(ftext("Nota. ", txt(italic = TRUE)), ftext(nota, txt())))
  body_add_par(doc, "", style = "Normal")
}

# Notas: el texto de la muestra efectiva se define una vez; las demás tablas remiten a la sección
nota_muestra_larga <- paste0("Muestra efectiva: ", muestra_txt, "; los primeros ", K_MAX,
                             " meses del EPU (", anios_rezago, ") se usan como rezagos previos.")
nota_muestra_corta <- paste0("Muestra efectiva: ver ", SEC_MUESTRA, ".")
nota_k_extra <- paste0("K = ", K_EXTRA, " se estima en su propia muestra, más corta (",
                       rango_txt(res_extra$ini, res_extra$fin, res_extra$n), "); no es comparable con K = ",
                       K_TXT, " en AIC/BIC.")

tablas <- list(
  list(key = "desc", titulo = "Estadísticos descriptivos", df = tab1,
       panel = "Panel A. Retorno diario del IGBVL y EPU mensual",
       nota = c("Curtosis de una normal = 3. Jarque-Bera: H0 de normalidad.", periodo_desc)),
  list(key = "pruebas", titulo = "Pruebas previas: estacionariedad, autocorrelación y efectos ARCH",
       df = tab2, extra = extra_pruebas,
       nota = c("ADF y PP con constante y tendencia (tseries); KPSS de nivel.",
                "Decisión final: la serie es estacionaria cuando ADF y KPSS coinciden en ese resultado; cuando discrepan, Phillips-Perron desempata.",
                paste0("p-valores de ADF, PP y KPSS acotados por tseries. Nivel de significancia: ", fmt(ALFA, "p"), "."))),
  list(key = "estim", titulo = "Estimación del GARCH-MIDAS: efecto del EPU en el componente de largo plazo",
       df = tab3, extra = extra_estim,
       nota = c("Errores estándar robustos (Bollerslev-Wooldridge) entre paréntesis.", nota_est,
                nota_prefiltro,
                "Ponderación Beta restringida (w₁ = 1). Variable de baja frecuencia: EPU Perú (all press) en nivel.",
                "El ratio de varianza es la proporción de la varianza de ln(g·τ) explicada por ln(τ).",
                nota_muestra_larga, paste0(nota_k_extra, " Ver ", ref_tab("contraste"), "."))),
  list(key = "contraste", titulo = "Contraste de la hipótesis H1 (H0: θ ≤ 0 vs. H1: θ > 0)", df = tab4,
       nota = c("Prueba z de una cola con error estándar robusto.", nota_muestra_corta, nota_k_extra)),
  list(key = "magnitud", titulo = "Magnitud del efecto del EPU sobre la volatilidad de largo plazo", df = tab4b,
       nota = c(paste0("Efecto en τ = 100·[exp(θ·DE) ", MENOS, " 1] y en √τ (volatilidad de largo plazo) = 100·[exp(θ·DE/2) ",
                       MENOS, " 1], con DE = ", fmt(sd_epu), " (desviación estándar del EPU mensual), para un aumento sostenido del EPU durante K meses."),
                "IC al 95% con error estándar robusto.", nota_muestra_corta)),
  list(key = "comparacion", titulo = "Comparación de modelos en la misma muestra", df = tab5,
       nota = c("Todos los modelos con verosimilitud gaussiana y sobre las mismas observaciones.", nota_muestra_corta)),
  list(key = "diagnostico", titulo = paste0("Diagnóstico de los residuos estandarizados (GARCH-MIDAS, K = ", K_sel, ")"),
       df = tab6,
       nota = c(paste0("z = (retorno ", MENOS, " μ)/√(g·τ). Sesgo de signo de Engle-Ng con rezago y errores HC1."))),
  list(key = "robustez", titulo = "Robustez del coeficiente θ", df = tab7,
       nota = c("Mismo K en todas las especificaciones. La escala de θ depende de la variable (en ln(EPU) es una elasticidad).",
                "LB(z): p-valor de Ljung-Box (10 rezagos) sobre z. N puede diferir si la transformación pierde meses iniciales.",
                nota_muestra_corta))
)
tablas <- tablas[order(vapply(tablas, function(tb) as.numeric(gsub("[^0-9.]", "", NUM_TAB[[tb$key]])), numeric(1)))]

figuras <- list(
  list(key = "retornos", titulo = "Retornos logarítmicos diarios del Índice General BVL",
       nota = "Retorno diario en %.", fuente = "BCRP"),
  list(key = "epu", titulo = "Índice de incertidumbre de política económica (EPU) del Perú",
       nota = "Índice mensual, all press.", fuente = "Policy Uncertainty"),
  list(key = "volatilidad", titulo = "Volatilidad condicional total, componente de largo plazo y EPU",
       nota = paste0("Líneas punteadas: cambios de presidente (", ref_tab("eventos"), " de la tesis). Volatilidad diaria en %.")),
  list(key = "pesos", titulo = "Esquema de ponderación Beta del componente de largo plazo",
       nota = "Pesos estimados de los rezagos mensuales del EPU."),
  list(key = "theta_k", titulo = "Sensibilidad de θ al número de rezagos K",
       nota = paste0("Intervalos de confianza al 95% con errores estándar robustos. K = ", K_TXT,
                     " comparten la misma muestra (ver ", SEC_MUESTRA, "); K = ", K_EXTRA,
                     " usa su propia muestra, más corta (ver ", ref_tab("contraste"), ").")),
  list(key = "acf", titulo = "Autocorrelación de los residuos estandarizados al cuadrado",
       nota = "Bandas al 95% bajo la hipótesis de ruido blanco."),
  list(key = "qq", titulo = "Gráfico Q-Q de los residuos estandarizados",
       nota = "Las colas pesadas justifican el uso de errores estándar robustos.")
)
figuras <- figuras[order(vapply(figuras, function(fg) NUM_FIG[[fg$key]], numeric(1)))]

doc <- read_docx()
for (i in seq_along(tablas)) {
  tb <- tablas[[i]]
  doc <- add_tabla(doc, NUM_TAB[[tb$key]], tb$titulo, tb$df,
                   cierre_nota(tb$nota, fuente = if (i == 1) FUENTE_DATOS else NULL),
                   panel = tb$panel, extra = tb$extra)
}
doc <- body_add_break(doc)
for (fg in figuras) {
  doc <- add_figura(doc, fg$key, fg$titulo, cierre_nota(fg$nota, fuente = fg$fuente))
}
print(doc, target = file.path(DIR_OUT, "tablas_y_figuras_tesis.docx"))

# ---- 11. GUARDAR Y REPRODUCIBILIDAD --------------------------------------------
saveRDS(list(arma_fit = arma_fit, fits = fits, res = res, K_sel = K_sel,
             tab1 = tab1, tab2 = tab2, tab3 = tab3, tab4 = tab4, tab4b = tab4b, tab5 = tab5,
             tab6 = tab6, tab7 = tab7, z = z), file.path(DIR_OUT, "resultados_midas.rds"))
writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))

cat("\n================ CONCLUSIÓN H1 ================\n")
cat(sprintf("K = %d: theta = %.4f, z = %.3f, p (una cola) = %s -> %s\n",
            tab4_num$K, tab4_num$theta, tab4_num$z, fmt(tab4_num$p1, "p"), tab4_num$decision), sep = "")
cat("\n>>> Proceso finalizado. Resultados guardados en la carpeta '", DIR_OUT, "'.\n", sep = "")

# ---- 12. RESUMEN DE MUESTRAS (verificación de N y períodos) --------------------
# Datos crudos
cat("Retornos IGBVL (crudo) :", format(min(bvl$Fecha), "%d/%m/%Y"), "a",
    format(max(bvl$Fecha), "%d/%m/%Y"), "| N =", nrow(bvl), "\n")
cat("EPU (crudo)            :", format(min(epu_raw$mes), "%m/%Y"), "a",
    format(max(epu_raw$mes), "%m/%Y"), "| N =", nrow(epu_raw), "meses\n")

# Datos unidos (retorno diario + EPU del mes)
cat("Retornos en 'datos'    :", format(min(datos$date), "%d/%m/%Y"), "a",
    format(max(datos$date), "%d/%m/%Y"), "| N =", nrow(datos), "\n")
cat("EPU en 'datos'         :", format(min(epu_mensual$mes), "%m/%Y"), "a",
    format(max(epu_mensual$mes), "%m/%Y"), "| N =", nrow(epu_mensual), "meses\n")

# Muestra efectiva de cada modelo
for (k in names(res_todos)) {
  cat(sprintf("%-4s efectiva          : %s a %s | N = %d\n", k,
              format(res_todos[[k]]$ini, "%d/%m/%Y"),
              format(res_todos[[k]]$fin, "%d/%m/%Y"), res_todos[[k]]$n))
}

# Meses del EPU usados solo como rezagos previos
cat("Meses de EPU usados como rezago (K máx.):", format(meses_disp[1], "%m/%Y"), "a",
    format(meses_disp[K_MAX], "%m/%Y"), "\n")

# ============================================================
# CHEQUEO DE CONVERGENCIA DEL GARCH-MIDAS (por defecto K = 12)
# Se ejecuta a continuación del bloque anterior, en la misma sesión de R
# (usa los objetos fits_todos, res_todos, datos, ajustar, etc.).
# No modifica ningún objeto ni archivo del bloque principal.
# ============================================================

K_REVISAR <- 12          # K a revisar con detalle

# ---- Auxiliares (no dependen de nada del script principal) -------------------
clave <- function(K) paste0("K", K)

# Corre una expresión y devuelve su valor + todos los avisos/mensajes que emitió
capturar <- function(expr) {
  avisos <- character(0)
  val <- withCallingHandlers(expr,
                             warning = function(w) { avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") },
                             message = function(m) { avisos <<- c(avisos, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
  list(val = val, avisos = unique(avisos))
}

# Busca recursivamente un campo (p. ej. "convergence") dentro del objeto del ajuste
buscar_campo <- function(x, campo, ruta = "fit", prof = 0) {
  out <- list()
  if (prof > 4 || !is.list(x) || is.data.frame(x)) return(out)
  nms <- names(x)
  for (i in seq_along(x)) {
    nm <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else as.character(i)
    if (identical(nm, campo)) out[[paste0(ruta, "$", nm)]] <- x[[i]]
    out <- c(out, buscar_campo(x[[i]], campo, paste0(ruta, "$", nm), prof + 1))
  }
  out
}

# Busca recursivamente matrices cuadradas numéricas (Hessiana, varianzas, etc.)
buscar_matrices <- function(x, ruta = "fit", prof = 0) {
  out <- list()
  if (prof > 4) return(out)
  if (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && nrow(x) > 1) {
    out[[ruta]] <- x; return(out)
  }
  if (is.list(x) && !is.data.frame(x)) {
    nms <- names(x)
    for (i in seq_along(x)) {
      nm <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else as.character(i)
      out <- c(out, buscar_matrices(x[[i]], paste0(ruta, "$", nm), prof + 1))
    }
  }
  out
}

# Autovalores de una matriz: verifica si es definida (todos del mismo signo)
estado_matriz <- function(M) {
  if (anyNA(M) || any(!is.finite(M))) {
    return(list(ok = FALSE, texto = "contiene NA/NaN/Inf"))
  }
  ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values
  tipo <- if (all(ev > 0)) "definida positiva" else if (all(ev < 0)) "definida negativa" else "INDEFINIDA"
  list(ok = tipo != "INDEFINIDA",
       texto = sprintf("autovalores de %s a %s -> %s", format(min(ev), digits = 3),
                       format(max(ev), digits = 3), tipo))
}

# Errores estándar: NA, NaN, Inf o excesivamente grandes
revisar_se <- function(f) {
  b <- f$broom.mgarch
  cols <- intersect(c("std.err", "rob.std.err"), names(b))
  malos <- character(0)
  for (cn in cols) {
    se <- b[[cn]]; est <- b$estimate
    mal <- is.na(se) | !is.finite(se) | se > 10 * pmax(abs(est), 1)
    if (any(mal)) malos <- c(malos, paste0(b$term[mal], " (", cn, ")"))
  }
  list(columnas = cols, malos = unique(malos))
}

# ---- Requisitos ---------------------------------------------------------------
stopifnot(exists("fits_todos"), exists("res_todos"), exists("ajustar"),
          exists("datos"), exists("inicio_K"), exists("K_MAX"), exists("Y_MAIN"))
datos_para_K <- function(K) if (K >= K_MAX) datos else dplyr::filter(datos, mes >= inicio_K(K))
fit <- fits_todos[[clave(K_REVISAR)]]

cat("\nEscala de los retornos: sd =", format(sd(datos$retorno), digits = 4),
    "(ya están multiplicados por 100 en el script; no hace falta reescalar de nuevo)\n")

# ---- Chequeo 1. AVISOS DE LA CORRIDA --------------------------------------------------
cat("\n===== 1. AVISOS DE LA CORRIDA K =", K_REVISAR, "=====\n")
txt <- character(0); corrida <- NULL
txt <- capture.output(corrida <- capturar(
  ajustar(datos_para_K(K_REVISAR), Y_MAIN, "epu", K_REVISAR)))
todo <- c(corrida$avisos, txt)
if (length(corrida$avisos) == 0) cat("Sin warnings ni mensajes del paquete.\n") else {
  cat("Avisos/mensajes capturados:\n"); print(corrida$avisos)
}
hay_hess <- any(grepl("hessian", todo, ignore.case = TRUE))
cat("¿Aparece 'Inverting the Hessian failed'? ->", if (hay_hess) "SÍ (revisar sección 4)" else "no", "\n")

# ---- Chequeo 2. OBJETO DEL AJUSTE: convergencia ---------------------------------------
cat("\n===== 2. OBJETO DEL AJUSTE (K =", K_REVISAR, ") =====\n")
cat("names(fit):\n"); print(names(fit))
conv <- buscar_campo(fit, "convergence")
if (length(conv) == 0) {
  cat("No se encontró un campo 'convergence' en el objeto del ajuste. Revisar names(fit) y str(fit, max.level = 1).\n")
} else {
  for (nm in names(conv)) cat(nm, "=", format(conv[[nm]]),
                              if (identical(as.numeric(conv[[nm]]), 0)) "-> OK (0)" else "-> REVISAR (debe ser 0)", "\n")
}

# ---- Chequeo 3. ERRORES ESTÁNDAR (todos los K) ----------------------------------------
cat("\n===== 3. ERRORES ESTÁNDAR =====\n")
for (k in names(fits_todos)) {
  r <- revisar_se(fits_todos[[k]])
  cat(k, ": columnas", paste(r$columnas, collapse = ", "), "->",
      if (length(r$malos) == 0) "todos finitos y razonables" else paste("PROBLEMA en:", paste(r$malos, collapse = "; ")), "\n")
}
print(fit$broom.mgarch[, intersect(c("term", "estimate", "std.err", "rob.std.err", "p.value"),
                                   names(fit$broom.mgarch))], digits = 4)

# ---- Chequeo 4. HESSIANA --------------------------------------------------------------
cat("\n===== 4. HESSIANA / MATRICES GUARDADAS (K =", K_REVISAR, ") =====\n")
mats <- buscar_matrices(fit)
if (length(mats) == 0) {
  cat("El objeto no guarda matrices cuadradas. Se puede confiar solo en que los EE no sean NA (sección 3).\n")
} else {
  for (nm in names(mats)) {
    e <- estado_matriz(mats[[nm]])
    cat(nm, "(", nrow(mats[[nm]]), "x", ncol(mats[[nm]]), "):", e$texto, if (!e$ok) "<- REVISAR", "\n")
  }
  cat("(Signo esperado: si es la Hessiana de -logL, positiva; si es la de logL o su inversa, negativa.\n",
      " Lo importante es que NO sea indefinida.)\n")
}

# ---- Chequeo 5. w2 (peso Beta) --------------------------------------------------------
cat("\n===== 5. w2 =====\n")
b  <- fit$broom.mgarch
w2 <- b$estimate[b$term == "w2"]
cat("w2 =", format(w2, digits = 5), "\n")
if (length(w2) == 1 && w2 <= 1.05) {
  cat("w2 está en (o muy cerca de) su límite inferior (1): pesos casi planos. NO interpretar w2",
      "ni darle test t; su EE no es confiable.\n")
} else cat("w2 está claramente por encima de 1: no hay problema de frontera.\n")
pesos <- as.numeric(fit$est.weighting)
cat("Pesos de los rezagos: primero =", format(pesos[1], digits = 3),
    "| último =", format(pesos[length(pesos)], digits = 3), "\n")

# ---- Chequeo 6. OTROS VALORES INICIALES (multi.start) ---------------------------------
cat("\n===== 6. REAJUSTE CON VARIOS VALORES INICIALES =====\n")
ms <- tryCatch(
  capturar(do.call(fit_mfgarch, list(data = datos_para_K(K_REVISAR), y = Y_MAIN, x = "epu",
                                     low.freq = "mes", K = K_REVISAR, multi.start = TRUE))),
  error = function(e) e)
if (inherits(ms, "error")) {
  cat("La versión instalada de mfGARCH no aceptó multi.start:", conditionMessage(ms),
      "\nRevisar ?fit_mfgarch (argumento 'control' / par.start) para ver las opciones disponibles.\n")
} else {
  r0 <- resumir(fit); r1 <- resumir(ms$val)
  th <- function(f) f$broom.mgarch$estimate[f$broom.mgarch$term == "theta"]
  cat(sprintf("Corrida original : logL = %.4f | theta = %.5f\n", r0$ll, th(fit)))
  cat(sprintf("Multi-start      : logL = %.4f | theta = %.5f\n", r1$ll, th(ms$val)))
  cat(if (abs(r1$ll - r0$ll) < 0.01) "Llegan al mismo máximo -> bien.\n" else
    "Máximos distintos: el optimizador no es estable; se recomienda usar la corrida con mayor logL y reportarla.\n")
}

# ---- Chequeo 7. TEST DE RAZÓN DE VEROSIMILITUD (theta = 0), sin Hessiana --------------
# Modelo restringido (theta = 0): tau constante = exp(m) -> equivale a un GJR-GARCH(1,1)
# gaussiano sobre exactamente las mismas observaciones. Se ajusta con rugarch.
cat("\n===== 7. LR: completo vs. theta = 0 (K =", K_REVISAR, ") =====\n")
d_k   <- fit$df.fitted[!is.na(fit$df.fitted$tau), ]
y_k   <- d_k[[Y_MAIN]]
fit_r <- ugarchfit(espec("gjrGARCH"), data = y_k)
ll_f  <- resumir(fit)$ll
ll_r  <- fit_r@fit$LLH
LR    <- 2 * (ll_f - ll_r)
th_k  <- fit$broom.mgarch$estimate[fit$broom.mgarch$term == "theta"]
cat(sprintf("logL completo = %.3f | logL restringido = %.3f | LR = %.3f\n", ll_f, ll_r, LR))
if (LR < 0) {
  cat("LR negativo: el modelo restringido llegó a un máximo MÁS ALTO que el completo.",
      "El ajuste MIDAS no está en su máximo -> problema del optimizador.\n")
} else {
  p_2c <- pchisq(LR, df = 1, lower.tail = FALSE)
  cat(sprintf("p aprox. (chi2, 1 gl, bilateral) = %.4f | una cola (theta > 0, theta estimado %s) = %.4f\n",
              p_2c, if (th_k > 0) "> 0" else "<= 0", if (th_k > 0) p_2c / 2 else 1 - p_2c / 2))
  cat("Nota: bajo H0 el parámetro w2 no está identificado, por lo que la distribución chi-cuadrado",
      "es solo aproximada (problema de Davies). Se usa como respaldo de signo y magnitud, no como p-valor exacto.\n")
}

# ---- Chequeo 8. RESUMEN POR K ---------------------------------------------------------
cat("\n===== 8. RESUMEN =====\n")
resumen <- do.call(rbind, lapply(names(fits_todos), function(k) {
  f <- fits_todos[[k]]
  cv <- buscar_campo(f, "convergence"); cv <- if (length(cv)) as.numeric(cv[[1]]) else NA
  se <- revisar_se(f)
  mm <- buscar_matrices(f)
  he <- if (length(mm)) estado_matriz(mm[[1]])$ok else NA
  w  <- f$broom.mgarch$estimate[f$broom.mgarch$term == "w2"]
  data.frame(K = k, convergencia = cv, EE_problemas = length(se$malos),
             hessiana_ok = he, w2 = round(w, 4), w2_en_frontera = w <= 1.05,
             theta = round(f$broom.mgarch$estimate[f$broom.mgarch$term == "theta"], 5))
}))
print(resumen, row.names = FALSE)
cat("\nLectura: convergencia 0, EE_problemas 0, hessiana_ok TRUE y w2_en_frontera FALSE = sin alertas.\n",
    "Si K = 12 falla y no se corrige, se mantiene como sensibilidad y H1 se apoya en K = 24 (principal) y K = 36.\n", sep = "")