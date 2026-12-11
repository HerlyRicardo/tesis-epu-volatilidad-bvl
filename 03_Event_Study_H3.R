# ==============================================================================
# Script 3 de 3: Event study (Hipótesis 3)

# Tesis: Impacto de la incertidumbre de política económica nacional en la
#        volatilidad del mercado bursátil del Perú, 2016-2025
# Autor: Herly Ricardo Quispe Jorge

# H3: los principales eventos de incertidumbre política y económica del período
#     2016-2025 generaron retornos anormales negativos y estadísticamente
#     significativos en el Índice General BVL.

# Metodología: retorno esperado = media constante (Brown & Warner, 1985);
#   regresión apilada (Kolasinski & Kothari, 2023) con errores estándar agrupados
#   por fecha y evento; pruebas complementarias BMP, Corrado, signo generalizado
#   y bootstrap. Muestra: 40 eventos (E1-E40), incluidos en este script.

# Entradas (en el directorio de trabajo): bvl_diario_2015_2025.csv (columnas Fecha, igbvl).
#   Esta versión de la serie comienza en 2015 porque la ventana de estimación de los
#   primeros eventos de 2016 requiere 130 días bursátiles previos.
# Salidas (en la misma carpeta): H3_Tablas.docx, H3_Figuras.docx, figuras PNG
#   (300 dpi) y archivos CSV con los resultados (res_*.csv, car_por_evento_principal.csv).

# Antes de ejecutar:
#   - Establecer como directorio de trabajo la carpeta que contiene bvl_diario_2015_2025.csv
#     (en RStudio: Session > Set Working Directory > To Source File Location).
#   - Instalar los paquetes: install.packages(c("tidyverse", "lubridate", "fixest",
#     "flextable", "officer", "showtext", "sysfonts")).
#   - Abrir el archivo con codificación UTF-8
#     (RStudio: File > Reopen with Encoding > UTF-8).

# Nota sobre la numeración: las tablas y figuras de este script se numeran en el
# orden en que las produce el script, no en el orden de la tesis. Correspondencia
# con la tesis:
#   Tabla 2  CAAR en la ventana [-10,+10]            -> Tabla 20
#   Tabla 3  Pruebas complementarias                 -> Tabla 21
#   Tabla 4  CAAR por grupo y ventana                -> Tabla 22
#   Tabla 6  CAAR sin eventos solapados              -> Tabla 23
#   Tabla 5  Descomposición temporal del CAAR        -> Tabla 24
#   Tabla 7  CAAR por episodios independientes       -> Tabla 25
#   Tabla 10 Robustez ante cambios de muestra        -> Tabla 26
#   Tabla 9  Programados vs. no programados          -> Tabla C10
#   Tabla A1 Eventos y CAR por evento                -> Tabla B1
#   Figura 1 Índice General BVL y eventos            -> Figura 4
#   Figura 2 Trayectoria del CAAR                    -> Figura 8
#   Figura 3 AAR por día relativo                    -> Figura D8
#   Figura 4 CAR [-10,+10] por evento                -> Figura 9
#   Figura 5 CAAR por grupo y ventana                -> Figura D9
# ==============================================================================

pkgs  <- c("tidyverse", "lubridate", "fixest", "flextable", "officer",
           "showtext", "sysfonts")
falta <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(falta)) stop("Instala primero: install.packages(c(",
                        paste0('"', falta, '"', collapse = ", "), "))")
suppressPackageStartupMessages({
  library(tidyverse); library(lubridate); library(fixest)
  library(flextable); library(officer)
  library(showtext); library(sysfonts); library(grid)
})
setFixest_notes(FALSE)
set.seed(42)

# ------------------------------------------------------------------------------
# 0. PARÁMETROS
# ------------------------------------------------------------------------------
RUTA_DATOS  <- getwd()    # carpeta de datos y de resultados (directorio de trabajo actual)
if (!dir.exists(RUTA_DATOS)) stop("No existe la carpeta: ", RUTA_DATOS)
setwd(RUTA_DATOS)
ARCHIVO_BVL     <- "bvl_diario_2015_2025.csv"
if (!file.exists(ARCHIVO_BVL)) stop("No encuentro ", ARCHIVO_BVL, " en ", RUTA_DATOS)
DIR_OUT     <- RUTA_DATOS    # resultados en la misma carpeta (puede cambiarse a una subcarpeta, p. ej. "resultados_H3")
dir.create(DIR_OUT, showWarnings = FALSE)

# Eventos programados con anticipación (fecha conocida, resultado incierto).
# No se excluyen; solo se etiquetan para la robustez (Tablas 9 y 10).
# E1/E2 = presidenciales 2016, E11 = referéndum 2018, E17 = congresales 2020,
# E21/E23 = presidenciales 2021.
PROGRAMADOS <- c("E1", "E2", "E11", "E17", "E21", "E23")
# Códigos a excluir del agregado (por defecto ninguno):
EXCLUIR_IDS <- character(0)
# Evento que se excluye solo en la sensibilidad de la Tabla 10 (COVID)
SENS_EXCLUIR <- "E18"

EST_INICIO  <- -130          # ventana de estimación: t-130 ... t-11 (días bursátiles)
EST_FIN     <- -11
VENT_MAX    <- c(-10, 10)    # ventana de evento mas ancha (todas las demas se derivan de ella)
# Días calendario (no bursátiles) alrededor de la fecha de OTROS eventos
BUFFER_DIAS <- 15
B_BOOT      <- 9999
DEC         <- "."           # marca decimal en tablas (igual que H1 y H2)
MOSTRAR_CONSOLA <- TRUE      # imprime tablas y lectura de H3 en la consola
MOSTRAR_FIGURAS <- TRUE      # muestra cada figura en el panel Plots de RStudio
TITULOS_EN_FIGURA <- TRUE    # TRUE: titulo y subtitulo dentro de la imagen (estilo Economist)
options(width = 200)

VENTANAS  <- list("[-10,+10]" = c(-10, 10), "[-5,+5]" = c(-5, 5),
                  "[-3,+3]"   = c(-3, 3),   "[-1,+1]" = c(-1, 1))
VENT_DESC <- list("[-10,-1]" = c(-10, -1), "[0,+1]" = c(0, 1), "[0,+10]" = c(0, 10))
V_PRINC   <- "[-10,+10]"
VENT_TIPO <- c(VENT_DESC, VENTANAS[V_PRINC])   # ventanas de la Tabla 9

GRUPOS <- c("Incertidumbre_Politica_Regulatoria"      = "Política y regulatoria",
            "Incertidumbre_Macrofinanciera_Monetaria" = "Macrofinanciera y monetaria",
            "Incertidumbre_Fiscal_SectorPublico"      = "Fiscal y sector público")
lab_grupo     <- c(Todos = "Todos los eventos", GRUPOS)
lab_grupo_all <- GRUPOS
TIPOS         <- c("Programado", "No programado")

# ------------------------------------------------------------------------------
# 1. DATOS BVL
# ------------------------------------------------------------------------------
bvl <- read.csv(ARCHIVO_BVL, stringsAsFactors = FALSE, sep = ";", fileEncoding = "UTF-8-BOM") %>%
  rename(fecha = Fecha, precio = igbvl) %>%
  mutate(
    fecha  = dmy(fecha),
    precio = as.numeric(gsub(",", ".", precio)),
    # Dato corregido manualmente (21/06/2024); se documenta en la nota de datos de la tesis
    precio = if_else(fecha == as.Date("2024-06-21"), 29781.32, precio)
  ) %>%
  filter(!is.na(fecha), !is.na(precio)) %>%
  arrange(fecha) %>%
  mutate(retorno = log(precio / lag(precio))) %>%
  filter(!is.na(retorno))

if (anyDuplicated(bvl$fecha)) warning("Hay fechas duplicadas en ", ARCHIVO_BVL)
cat("Datos BVL:", nrow(bvl), "obs |", as.character(min(bvl$fecha)), "a",
    as.character(max(bvl$fecha)), "\n")
cat("Mayor salto entre observaciones:", max(as.numeric(diff(bvl$fecha))), "días |",
    "Retornos |r| > 7%:", sum(abs(bvl$retorno) > 0.07), "\n\n")

# ------------------------------------------------------------------------------
# 2. EVENTOS (E1-E40; incluidos en el script para no depender de un archivo externo)
#    Fuente: base de eventos de la tesis (Anexo B). Si se modifica una fecha o un
#    evento en la tesis, debe actualizarse también aquí.
# ------------------------------------------------------------------------------
eventos <- tribble(
  ~id, ~fecha_evento, ~evento, ~grupo,
  "E1", "2016-04-10", "Primera vuelta de las elecciones presidenciales de 2016", "Incertidumbre_Politica_Regulatoria",
  "E2", "2016-06-05", "Segunda vuelta de las elecciones presidenciales de 2016", "Incertidumbre_Politica_Regulatoria",
  "E3", "2016-06-24", "Resultado del referéndum del Brexit", "Incertidumbre_Macrofinanciera_Monetaria",
  "E4", "2016-12-21", "Revelación del caso Odebrecht: reconocimiento de sobornos en Perú", "Incertidumbre_Politica_Regulatoria",
  "E5", "2017-03-17", "Anuncio fiscal de reconstrucción por El Niño Costero", "Incertidumbre_Fiscal_SectorPublico",
  "E6", "2017-12-24", "Indulto humanitario a Alberto Fujimori", "Incertidumbre_Politica_Regulatoria",
  "E7", "2018-03-21", "Renuncia de PPK a la presidencia", "Incertidumbre_Politica_Regulatoria",
  "E8", "2018-03-22", "Anuncio de medidas arancelarias de Estados Unidos contra China", "Incertidumbre_Macrofinanciera_Monetaria",
  "E9", "2018-07-07", "Difusión de audios del escándalo CNM", "Incertidumbre_Politica_Regulatoria",
  "E10", "2018-08-10", "Escalada de la crisis cambiaria turca", "Incertidumbre_Macrofinanciera_Monetaria",
  "E11", "2018-12-09", "Referéndum Nacional 2018 sobre cuatro reformas constitucionales", "Incertidumbre_Politica_Regulatoria",
  "E12", "2019-02-04", "Bloqueo del corredor minero por la comunidad de Fuerabamba (Las Bambas)", "Incertidumbre_Politica_Regulatoria",
  "E13", "2019-08-05", "Designación de China como manipulador de divisas", "Incertidumbre_Macrofinanciera_Monetaria",
  "E14", "2019-08-09", "Suspensión de la licencia de construcción de Tía María", "Incertidumbre_Politica_Regulatoria",
  "E15", "2019-09-30", "Disolución del Congreso de la República", "Incertidumbre_Politica_Regulatoria",
  "E16", "2019-12-28", "Decreto de Urgencia 040-2019 de reconstrucción", "Incertidumbre_Fiscal_SectorPublico",
  "E17", "2020-01-26", "Elecciones congresales extraordinarias", "Incertidumbre_Politica_Regulatoria",
  "E18", "2020-03-15", "Declaración del estado de emergencia nacional y cuarentena obligatoria por COVID-19", "Incertidumbre_Politica_Regulatoria",
  "E19", "2020-04-30", "Promulgación congresal de la ley del primer retiro extraordinario de fondos de las AFP", "Incertidumbre_Fiscal_SectorPublico",
  "E20", "2020-11-09", "Vacancia presidencial de Martín Vizcarra", "Incertidumbre_Politica_Regulatoria",
  "E21", "2021-04-11", "Primera vuelta de las elecciones presidenciales de 2021", "Incertidumbre_Politica_Regulatoria",
  "E22", "2021-05-07", "Promulgación por insistencia de la ley del 4.º retiro extraordinario de fondos de las AFP", "Incertidumbre_Fiscal_SectorPublico",
  "E23", "2021-06-06", "Segunda vuelta de las elecciones presidenciales de 2021", "Incertidumbre_Politica_Regulatoria",
  "E24", "2021-07-28", "Inicio del gobierno de Pedro Castillo y configuración inicial del gabinete ministerial", "Incertidumbre_Politica_Regulatoria",
  "E25", "2021-10-31", "Suspensión de operaciones de Antamina por conflicto social", "Incertidumbre_Politica_Regulatoria",
  "E26", "2021-12-03", "Anuncio de posible paralización de operaciones de Las Bambas", "Incertidumbre_Politica_Regulatoria",
  "E27", "2022-02-24", "Invasión rusa a gran escala de Ucrania", "Incertidumbre_Macrofinanciera_Monetaria",
  "E28", "2022-03-14", "Admisión a debate de la segunda moción de vacancia presidencial contra Pedro Castillo", "Incertidumbre_Politica_Regulatoria",
  "E29", "2022-04-02", "Convocatoria al paro nacional de transportistas y otros gremios", "Incertidumbre_Politica_Regulatoria",
  "E30", "2022-04-19", "Anuncio de suspensión de operaciones de Las Bambas por conflicto social", "Incertidumbre_Politica_Regulatoria",
  "E31", "2022-08-04", "Aprobación de la Ley 31541: retorno gradual a las reglas macrofiscales", "Incertidumbre_Fiscal_SectorPublico",
  "E32", "2022-12-07", "Intento de disolución del Congreso y vacancia de Pedro Castillo", "Incertidumbre_Politica_Regulatoria",
  "E33", "2023-01-31", "Moody’s cambia la perspectiva crediticia del Perú de estable a negativa", "Incertidumbre_Fiscal_SectorPublico",
  "E34", "2023-03-10", "Cierre de Silicon Valley Bank y turbulencia bancaria internacional", "Incertidumbre_Macrofinanciera_Monetaria",
  "E35", "2024-04-18", "Promulgación de la ley del séptimo retiro extraordinario de fondos de AFP (4 UIT)", "Incertidumbre_Fiscal_SectorPublico",
  "E36", "2024-04-25", "Reducción de la calificación soberana del Perú por S&P", "Incertidumbre_Fiscal_SectorPublico",
  "E37", "2024-07-08", "Decreto Legislativo 1621: modificación de la trayectoria de retorno a las reglas macrofiscales", "Incertidumbre_Fiscal_SectorPublico",
  "E38", "2024-09-13", "Aprobación de medidas extraordinarias de apoyo financiero a Petroperú (D. U. 013-2024)", "Incertidumbre_Fiscal_SectorPublico",
  "E39", "2025-04-02", "Anuncio de medidas arancelarias de Estados Unidos", "Incertidumbre_Macrofinanciera_Monetaria",
  "E40", "2025-10-10", "Vacancia presidencial de Dina Boluarte", "Incertidumbre_Politica_Regulatoria"
) %>%
  mutate(fecha_evento = ymd(fecha_evento))

if (anyNA(eventos$fecha_evento)) stop("Hay fechas invalidas en la lista de eventos.")
if (anyDuplicated(eventos$id))     stop("Codigos de evento duplicados en la lista de eventos.")
if (anyDuplicated(eventos$evento)) stop("Nombres de evento duplicados en la lista de eventos.")
if (!all(PROGRAMADOS %in% eventos$id)) stop("PROGRAMADOS contiene codigos que no estan en la lista de eventos: ",
                                            paste(setdiff(PROGRAMADOS, eventos$id), collapse = ", "))
if (!all(EXCLUIR_IDS %in% eventos$id)) stop("EXCLUIR_IDS contiene codigos que no estan en la lista de eventos.")
if (!all(SENS_EXCLUIR %in% eventos$id)) stop("SENS_EXCLUIR contiene codigos que no estan en la lista de eventos.")

eventos <- eventos %>%
  mutate(programado = id %in% PROGRAMADOS,
         tipo       = if_else(programado, "Programado", "No programado"),
         excluir    = id %in% EXCLUIR_IDS,
         en_muestra = !excluir) %>%
  arrange(fecha_evento)

cat("Eventos cargados:", nrow(eventos), "| programados:", sum(eventos$programado),
    "| excluidos:", sum(eventos$excluir), "\n")
print(table(Grupo = unname(lab_grupo_all[eventos$grupo])))
cat("\n")

# ------------------------------------------------------------------------------
# 3. FUNCIONES
# ------------------------------------------------------------------------------
buscar_dia_bursatil <- function(fecha_evento, fechas_bursatiles) {
  if (fecha_evento %in% fechas_bursatiles) return(fecha_evento)
  post <- fechas_bursatiles[fechas_bursatiles > fecha_evento]
  if (length(post) == 0) stop("No hay días bursátiles posteriores a ", fecha_evento)
  min(post)
}

# Día bursátil del evento (el mismo para ventana de estimación y de evento)
fb <- vapply(eventos$fecha_evento,
             function(f) as.numeric(buscar_dia_bursatil(f, bvl$fecha)), numeric(1))
eventos$fecha_bursatil <- as.Date(fb, origin = "1970-01-01")
eventos$idx_bursatil   <- match(eventos$fecha_bursatil, bvl$fecha)

# Solapamiento: ventanas de evento que se tocan con la de otro evento de la muestra
# (se mide en días bursátiles: distancia entre posiciones en la serie)
eventos$dist_min <- vapply(seq_len(nrow(eventos)), function(i) {
  if (!eventos$en_muestra[i]) return(NA_real_)
  otros <- eventos$idx_bursatil[eventos$en_muestra & seq_len(nrow(eventos)) != i]
  min(abs(otros - eventos$idx_bursatil[i]))
}, numeric(1))
eventos$solapado <- eventos$en_muestra & eventos$dist_min <= (VENT_MAX[2] - VENT_MAX[1])

# Episodios: cadenas de eventos cuyas ventanas se tocan (distancia <= largo de la ventana)
ev_ord <- eventos %>% filter(en_muestra) %>% arrange(idx_bursatil)
ev_ord$episodio <- cumsum(c(1, diff(ev_ord$idx_bursatil) > (VENT_MAX[2] - VENT_MAX[1])))
eventos$episodio <- ev_ord$episodio[match(eventos$id, ev_ord$id)]

cat("Eventos:", nrow(eventos), "| en muestra:", sum(eventos$en_muestra),
    "| con ventana solapada:", sum(eventos$solapado, na.rm = TRUE),
    "| episodios independientes:", n_distinct(eventos$episodio, na.rm = TRUE), "\n\n")

calcular_evento <- function(i) {
  ev  <- eventos[i, ]
  idx <- ev$idx_bursatil
  if (idx + EST_INICIO < 1 || idx + VENT_MAX[1] < 1 || idx + VENT_MAX[2] > nrow(bvl)) return(NULL)
  otras <- eventos$fecha_evento[-i]
  # El buffer es de +-BUFFER_DIAS días calendario alrededor de
  # la FECHA (calendario) de cada otro evento. seq(f - 15, f + 15, by = "day") genera
  # días calendario, y luego se descartan de la ventana de estimación las fechas
  # bursátiles que caen en ese rango. La ventana de estimación en si ([-130,-11]) y la
  # de evento se miden en días bursátiles (posiciones en la serie).
  excl  <- do.call(c, lapply(otras, function(f) seq(f - BUFFER_DIAS, f + BUFFER_DIAS, by = "day")))
  est   <- bvl[(idx + EST_INICIO):(idx + EST_FIN), ] %>% filter(!(fecha %in% excl))
  if (nrow(est) < 30) return(NULL)
  mu    <- mean(est$retorno)
  sigma <- sd(est$retorno)
  if (is.na(sigma) || sigma == 0) return(NULL)
  p_pos <- mean(est$retorno - mu > 0)   # calculado antes del mutate (evita colision con la columna mu)
  n_est <- nrow(est)
  ar <- bvl[(idx + VENT_MAX[1]):(idx + VENT_MAX[2]), ] %>%
    mutate(dia_relativo = VENT_MAX[1]:VENT_MAX[2], AR = retorno - mu,
           evento = ev$evento, id = ev$id, fecha_evento = ev$fecha_evento,
           grupo = ev$grupo, tipo = ev$tipo, programado = ev$programado,
           en_muestra = ev$en_muestra, solapado = ev$solapado,
           mu = mu, sigma = sigma, n_est = n_est, p_pos = p_pos)
  list(ar = ar, est_dm = est$retorno - mu)
}

res_ev <- lapply(seq_len(nrow(eventos)), calcular_evento)
names(res_ev) <- eventos$evento
ok <- !vapply(res_ev, is.null, logical(1))
if (any(!ok)) {
  cat("AVISO: eventos NO procesados (ventana de estimacion o de evento insuficiente):\n")
  cat(paste0("  ", eventos$id[!ok], " (", format(eventos$fecha_evento[!ok]), ") ", eventos$evento[!ok]), sep = "\n")
  cat("  -> Datos BVL disponibles desde", as.character(min(bvl$fecha)),
      "; la ventana de estimacion necesita", abs(EST_INICIO), "dias bursatiles antes del evento.\n\n")
}
AR_panel <- bind_rows(lapply(res_ev[ok], `[[`, "ar"))
EST      <- lapply(res_ev[ok], `[[`, "est_dm")
AR_split <- split(AR_panel, AR_panel$evento)

# ---- Pruebas ----
# Regresión apilada AR = a + e con EE agrupados por fecha y evento.
# gl = N de eventos - 1 de forma explicita (mismo criterio en TODAS las
# tablas y figuras); p_izq = pt(t, N - 1) es el p unilateral de H1: CAAR < 0.
test_cluster <- function(d) {
  m  <- feols(AR ~ 1, data = d, cluster = ~ fecha + evento)
  b  <- unname(coef(m)[1]); s <- unname(se(m)[1])
  gl <- n_distinct(d$evento) - 1
  t  <- b / s
  list(b = b, s = s, t = t, gl = gl, p_bil = 2 * pt(-abs(t), gl), p_izq = pt(t, gl))
}

boot_media <- function(x, B = B_BOOT) {
  n  <- length(x)
  mb <- colMeans(matrix(x[sample.int(n, n * B, replace = TRUE)], nrow = n))
  p_izq <- (sum(mb >= 0) + 1) / (B + 1)
  p_der <- (sum(mb <= 0) + 1) / (B + 1)
  list(li = unname(quantile(mb, .025)), ls = unname(quantile(mb, .975)),
       p_izq = p_izq, p_bil = min(1, 2 * min(p_izq, p_der)))
}

corrado_U <- function(est_dm, ar_ev, a, b) {
  x  <- c(est_dm, ar_ev$AR)
  Tn <- length(x)
  U  <- (rank(x) - (Tn + 1) / 2) / sqrt((Tn + 1) * (Tn - 1) / 12)
  Ue <- tail(U, nrow(ar_ev))
  sel <- ar_ev$dia_relativo >= a & ar_ev$dia_relativo <= b
  sum(Ue[sel]) / sqrt(sum(sel))
}

# por = "grupo": Todos + los 3 grupos temáticos | por = "tipo": Programado vs No programado
# excluir_ids: códigos que se sacan SOLO de esta corrida (sensibilidad sin E18)
analizar_ventana <- function(a, b, nombre, sin_solape = FALSE, por = "grupo", excluir_ids = character(0)) {
  base <- AR_panel %>% filter(en_muestra, dia_relativo >= a, dia_relativo <= b, !(id %in% excluir_ids))
  if (sin_solape) base <- base %>% filter(!solapado)
  L <- b - a + 1
  niveles <- if (por == "grupo") c("Todos", names(GRUPOS)) else intersect(TIPOS, unique(base$tipo))
  bind_rows(lapply(niveles, function(g) {
    d  <- if (g == "Todos") base else if (por == "grupo") filter(base, grupo == g) else filter(base, tipo == g)
    ce <- d %>% group_by(evento) %>%
      summarise(CAR = sum(AR), sigma = first(sigma), p_pos = first(p_pos), .groups = "drop") %>%
      mutate(SCAR = CAR / (sigma * sqrt(L)))
    n   <- nrow(ce)
    tc  <- test_cluster(d)
    bt  <- boot_media(ce$CAR)
    tb  <- mean(ce$SCAR) / (sd(ce$SCAR) / sqrt(n))
    U   <- vapply(ce$evento, function(e) corrado_U(EST[[e]], AR_split[[e]], a, b), numeric(1))
    zc  <- mean(U) / (sd(U) / sqrt(n))
    w   <- sum(ce$CAR > 0); ph <- mean(ce$p_pos)
    tibble(ventana = nombre, grupo = g, N = n,
           CAAR = tc$b * L, EE = tc$s * L, t = tc$t, gl = tc$gl,
           p_bil = tc$p_bil, p_izq = tc$p_izq,
           ic_li = bt$li, ic_ls = bt$ls, p_boot_izq = bt$p_izq, p_boot_bil = bt$p_bil,
           BMP_t = tb, p_BMP_izq = pt(tb, n - 1), p_BMP_bil = 2 * pt(-abs(tb), n - 1),
           Corr_Z = zc, p_Corr_izq = pt(zc, n - 1), p_Corr_bil = 2 * pt(-abs(zc), n - 1),
           W_pos = w, GS_Z = (w - n * ph) / sqrt(n * ph * (1 - ph)),
           p_GS_izq = pbinom(w, n, ph),
           p_GS_bil = min(1, 2 * min(pbinom(w, n, ph), 1 - pbinom(w - 1, n, ph))),
           pct_neg = mean(ce$CAR < 0),
           # pruebas complementarias con p unilateral < 0.05 (de 4): BMP, Corrado, signo, bootstrap
           n_comp = sum(c(pt(tb, n - 1), pt(zc, n - 1), pbinom(w, n, ph), bt$p_izq) < 0.05))
  }))
}

por_ventanas <- function(lista, ...) bind_rows(lapply(names(lista), function(n)
  analizar_ventana(lista[[n]][1], lista[[n]][2], n, ...)))

# ------------------------------------------------------------------------------
# 4. ESTIMACIÓN
# ------------------------------------------------------------------------------
cat("Estimando (bootstrap con", B_BOOT, "réplicas)...\n")
res_vent     <- por_ventanas(VENTANAS)
res_desc     <- por_ventanas(VENT_DESC)
res_nosolape <- por_ventanas(VENTANAS, sin_solape = TRUE)
res_tipo     <- por_ventanas(VENT_TIPO, por = "tipo")     # robustez: programados vs no programados

# Sensibilidad: la prueba principal ([-10,+10], regresión apilada) sin E18
res_sinE18 <- analizar_ventana(VENT_MAX[1], VENT_MAX[2], V_PRINC, excluir_ids = SENS_EXCLUIR) %>%
  filter(grupo == "Todos")

# Episodios: los eventos con ventanas solapadas se promedian en un solo episodio
# (sus CAR miden en buena parte la misma caida). Los episodios ya no se solapan
# entre sí, así que el error estándar transversal simple es valido.
analizar_episodios <- function(a, b, nombre) {
  ce <- AR_panel %>% filter(en_muestra, dia_relativo >= a, dia_relativo <= b) %>%
    group_by(id) %>% summarise(CAR = sum(AR), .groups = "drop") %>%
    left_join(eventos %>% dplyr::select(id, episodio), by = "id") %>%
    group_by(episodio) %>% summarise(CAR = mean(CAR), n_ev = n(), .groups = "drop")
  n <- nrow(ce); m <- mean(ce$CAR); s <- sd(ce$CAR) / sqrt(n); t <- m / s
  bt <- boot_media(ce$CAR)
  tibble(ventana = nombre, N = n, N_eventos = sum(ce$n_ev), CAAR = m, EE = s, t = t, gl = n - 1,
         p_bil = 2 * pt(-abs(t), n - 1), p_izq = pt(t, n - 1),
         ic_li = bt$li, ic_ls = bt$ls, p_boot_izq = bt$p_izq, pct_neg = mean(ce$CAR < 0))
}
res_episodios <- bind_rows(lapply(names(VENTANAS), function(n)
  analizar_episodios(VENTANAS[[n]][1], VENTANAS[[n]][2], n)))

# Tabla de robustez: una fila por especificacion, siempre en [-10,+10]
tab_robustez <- bind_rows(
  res_vent     %>% filter(ventana == V_PRINC, grupo == "Todos") %>%
    transmute(espec = "Todos los eventos", N, CAAR, EE, t),
  res_nosolape %>% filter(ventana == V_PRINC, grupo == "Todos") %>%
    transmute(espec = "Sin eventos solapados", N, CAAR, EE, t),
  res_episodios %>% filter(ventana == V_PRINC) %>%
    transmute(espec = "Episodios independientes", N, CAAR, EE, t),
  res_tipo     %>% filter(ventana == V_PRINC, grupo == "No programado") %>%
    transmute(espec = "Sin eventos programados", N, CAAR, EE, t),
  res_sinE18   %>% transmute(espec = paste0("Sin ", paste(SENS_EXCLUIR, collapse = ", ")), N, CAAR, EE, t)
) %>% mutate(p_uni = pt(t, df = N - 1))     # cola inferior: H1 es CAAR < 0

N_ESPERADO <- c(40, 24, 31, 34, 39)
if (nrow(tab_robustez) != length(N_ESPERADO) || any(tab_robustez$N != N_ESPERADO))
  cat("AVISO: los N de la tabla de robustez (", paste(tab_robustez$N, collapse = ", "),
      ") no coinciden con los esperados (", paste(N_ESPERADO, collapse = ", "), "). Revisa antes de usar la Tabla 10.\n", sep = "")

car_evento <- function(a, b) {
  L <- b - a + 1
  AR_panel %>% filter(dia_relativo >= a, dia_relativo <= b) %>%
    group_by(id, evento, fecha_evento, grupo, tipo, programado, en_muestra, solapado, n_est) %>%
    summarise(CAR = sum(AR), sigma = first(sigma), .groups = "drop") %>%
    mutate(t_ind = CAR / (sigma * sqrt(L)),
           p_bil = 2 * pt(-abs(t_ind), n_est - 1), p_izq = pt(t_ind, n_est - 1))
}
ce_princ <- car_evento(VENT_MAX[1], VENT_MAX[2])
ce_1     <- car_evento(-1, 1)

write.csv(res_vent,      file.path(DIR_OUT, "res_ventanas.csv"),         row.names = FALSE)
write.csv(res_desc,      file.path(DIR_OUT, "res_pre_post.csv"),         row.names = FALSE)
write.csv(res_nosolape,  file.path(DIR_OUT, "res_sin_solapamiento.csv"), row.names = FALSE)
write.csv(res_episodios, file.path(DIR_OUT, "res_episodios.csv"),        row.names = FALSE)
write.csv(res_tipo,      file.path(DIR_OUT, "res_programados_vs_no.csv"), row.names = FALSE)
write.csv(tab_robustez,  file.path(DIR_OUT, "res_robustez.csv"),         row.names = FALSE)
write.csv(ce_princ,      file.path(DIR_OUT, "car_por_evento_principal.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. TABLAS: se muestran en la consola Y se guardan en Word (estilo APA)
# ------------------------------------------------------------------------------
# fmt: "-" -> "−" y miles con coma. (Lo usan porcentajes, IC, t, EE, etc.)
fmt <- function(x, d = 2) ifelse(is.na(x), "–",
                                 gsub("-", "−", formatC(x, format = "f", digits = d, decimal.mark = DEC, big.mark = ","), fixed = TRUE))
fmt_p <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, paste0("<0", DEC, "001"),
                                                  formatC(p, format = "f", digits = 3, decimal.mark = DEC)))
estrellas <- function(p) case_when(is.na(p) ~ "", p < .01 ~ "***", p < .05 ~ "**", p < .10 ~ "*", TRUE ~ "")
# Solo para mostrar etiquetas de ventana con signo menos tipográfico: "[-10,+10]" -> "[−10,+10]"
vlab  <- function(x) gsub("-", "−", x, fixed = TRUE)
V_TXT <- vlab(V_PRINC)

d05 <- paste0("0", DEC, "05")
# asteriscos unilaterales (se calculan con estrellas(p_izq)); H0/H1
sig_uni <- paste0("* p < 0", DEC, "10, ** p < 0", DEC, "05, *** p < 0", DEC, "01 (unilaterales).")
sig_bil <- paste0("* p < 0", DEC, "10, ** p < 0", DEC, "05, *** p < 0", DEC, "01 (bilaterales).")
H0_H1   <- "contrasta H₀: CAAR ≥ 0 frente a H₁: CAAR < 0"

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

# La nota indica explícitamente "días calendario" (debe coincidir con el capítulo de metodología)
nota_base <- paste0("CAAR: retorno anormal acumulado promedio; EE: error estándar. Día 0 = día bursátil del evento. ",
                    "Retorno esperado: media constante estimada en la ventana [", fmt(EST_INICIO, 0), ", ", fmt(EST_FIN, 0),
                    "] de días bursátiles, excluyendo los días calendario comprendidos en ±", BUFFER_DIAS,
                    " días alrededor de la fecha de otros eventos. ")

tf <- function(...) fp_text(font.family = "Times New Roman", font.size = 11, ...)
doc_t <- read_docx()
doc_t <- body_set_default_section(doc_t, prop_section(page_size = page_size(orient = "landscape"), type = "continuous"))

mostrar_tabla <- function(num, titulo, df, etiq, nota) {
  if (!MOSTRAR_CONSOLA) return(invisible(NULL))
  cat("\n", strrep("=", 110), "\nTABLA ", num, ". ", titulo, "\n", strrep("-", 110), "\n", sep = "")
  d <- as.data.frame(df, stringsAsFactors = FALSE); names(d) <- etiq
  print(d, row.names = FALSE, right = FALSE)
  cat(strrep("-", 110), "\nNota. ", paste(strwrap(nota, 108), collapse = "\n"), "\n", sep = "")
}

# etiq: encabezados en el orden de las columnas. Se muestra en consola y se guarda en Word.
registrar_tabla <- function(num, titulo, df, etiq, nota, spanner = NULL, etiq_consola = etiq,
                            alinear_izq = 1, negrita_impares = FALSE) {
  mostrar_tabla(num, titulo, df, etiq_consola, nota)
  ft <- ft_apa(df, setNames(etiq, names(df)), spanner) %>% align(j = alinear_izq, align = "left", part = "all")
  if (negrita_impares) ft <- bold(ft, i = seq(1, nrow(df), 2), j = 1)
  if (identical(num, "A1")) ft <- fontsize(ft, size = 9, part = "all")
  doc_t <<- doc_t %>%
    body_add_fpar(fpar(ftext(paste0("Tabla ", num), tf(bold = TRUE)))) %>%
    body_add_fpar(fpar(ftext(titulo, tf(italic = TRUE)))) %>%
    body_add_flextable(ft, align = "center") %>%
    body_add_fpar(fpar(ftext("Nota. ", tf(italic = TRUE)), ftext(nota, tf()))) %>%
    body_add_par("")
  invisible(ft)
}

# --- Tabla 2: resultados principales ---
t2 <- res_vent %>% filter(ventana == V_PRINC) %>% transmute(
  g = unname(lab_grupo[grupo]), N = as.character(N),
  caar = paste0(fmt(CAAR * 100), estrellas(p_izq)),
  ee = fmt(EE * 100), t = fmt(t),
  pb = fmt_p(p_bil), pu = fmt_p(p_izq),
  ic = paste0("[", fmt(ic_li * 100), "; ", fmt(ic_ls * 100), "]"), neg = fmt(pct_neg * 100, 0))
registrar_tabla(2, paste0("Retornos anormales acumulados promedio (CAAR) en la ventana ", V_TXT), t2,
                c("Grupo de eventos", "N", "CAAR (%)", "EE (%)", "t", "p bilateral", "p unilateral", "IC 95% bootstrap (%)", "% CAR < 0"),
                paste0(nota_base, "EE y t provienen de la regresión apilada AR = a + e con errores estándar agrupados por fecha y por evento (gl = N de eventos − 1). El p unilateral ", H0_H1, ". IC: percentil bootstrap (", format(B_BOOT, big.mark = ""), " réplicas, remuestreo de eventos). ", sig_uni, " Elaboración propia."))

# --- Tabla 3: pruebas complementarias ---
# última columna = pruebas con p < 0.05 entre las cuatro complementarias
# asteriscos unilaterales sobre el estadístico de cada prueba (en bootstrap, sobre el p)
t3 <- res_vent %>% filter(ventana == V_PRINC) %>% mutate(
  n_rechazan = rowSums(cbind(p_BMP_izq, p_Corr_izq, p_GS_izq, p_boot_izq) < 0.05)) %>% transmute(
    g = unname(lab_grupo[grupo]),
    bmp = paste0(fmt(BMP_t), estrellas(p_BMP_izq)), bmp_p = fmt_p(p_BMP_izq),
    cor = paste0(fmt(Corr_Z), estrellas(p_Corr_izq)), cor_p = fmt_p(p_Corr_izq),
    sg = paste0(W_pos, "/", N, estrellas(p_GS_izq)), sg_p = fmt_p(p_GS_izq),
    bt_p = paste0(fmt_p(p_boot_izq), estrellas(p_boot_izq)),
    ns = paste0(n_rechazan, " de 4"))
registrar_tabla(3, paste0("Pruebas complementarias en la ventana ", V_TXT), t3,
                c("Grupo de eventos", "t", "p", "Z", "p", "CAR > 0", "p", "p", paste0("Pruebas con p < ", d05)),
                paste0("Todos los p son unilaterales (", H0_H1, "). BMP: Boehmer, Musumeci y Poulsen (1991). Corrado: prueba de rangos con error estándar transversal (Corrado, 1989). Signo generalizado: Cowan (1992); «CAR > 0» es el número de eventos con CAR positivo y el p es binomial exacto. Última columna: pruebas con p < ", d05, " entre las cuatro complementarias (BMP, Corrado, signo y bootstrap); la prueba t con errores agrupados (Tabla 2) es la principal y no se cuenta aquí. Los asteriscos se asignan según el p de cada prueba. ", sig_uni, " Elaboración propia."),
                spanner = list(valores = c("", "BMP", "Corrado", "Signo generalizado", "Bootstrap", ""), anchos = c(1, 2, 2, 2, 1, 1)),
                etiq_consola = c("Grupo de eventos", "BMP t", "BMP p", "Corrado Z", "Corrado p", "CAR>0", "Signo p", "Boot. p", paste0("Pruebas p<", d05, " (de 4)")))

# --- Tablas 4, 5, 6, 9: CAAR (EE) por grupo (o tipo) y ventana ---
# asteriscos con p_izq. extra_v: agrega t y p unilateral de esa ventana.
tabla_car_ee <- function(res, ventanas, niveles = c("Todos", names(GRUPOS)), etiquetas = lab_grupo, extra_v = NULL) {
  res_v <- res %>% filter(ventana %in% ventanas)
  filas <- lapply(niveles, function(g) {
    d  <- res_v %>% filter(grupo == g); d <- d[match(ventanas, d$ventana), ]
    r1 <- c(paste0(unname(etiquetas[g]), " (N = ", d$N[1], ")"), paste0(fmt(d$CAAR * 100), estrellas(d$p_izq)))
    r2 <- c("", paste0("(", fmt(d$EE * 100), ")"))
    if (!is.null(extra_v)) {
      e  <- res %>% filter(ventana == extra_v, grupo == g)
      r1 <- c(r1, fmt(e$t), fmt_p(pt(e$t, df = e$N - 1)))     # p_uni = pt(t, N - 1)
      r2 <- c(r2, "", "")
    }
    rbind(r1, r2)
  })
  df <- as.data.frame(do.call(rbind, filas), stringsAsFactors = FALSE)
  names(df) <- c("g", paste0("v", seq_along(ventanas)), if (!is.null(extra_v)) c("t", "pu"))
  rownames(df) <- NULL
  df
}
registrar_tabla(4, "CAAR (%) por grupo de eventos y ventana de evento", tabla_car_ee(res_vent, names(VENTANAS)),
                c("Grupo de eventos", vlab(names(VENTANAS))),
                paste0(nota_base, "Entre paréntesis, error estándar agrupado por fecha y evento. ", sig_uni, " Elaboración propia."),
                negrita_impares = TRUE)
registrar_tabla(5, "Descomposición temporal del CAAR (%)", tabla_car_ee(res_desc, names(VENT_DESC)),
                c("Grupo de eventos", vlab(names(VENT_DESC))),
                paste0(nota_base, vlab("[-10,-1]"), " mide el periodo previo al evento; ", vlab("[0,+1]"), " y ", vlab("[0,+10]"), ", la reacción posterior. ", sig_uni, " Elaboración propia."),
                negrita_impares = TRUE)
# Tabla 6: sin solapados, con t y p unilateral de [-10,+10]
registrar_tabla(6, "CAAR (%) excluyendo eventos con ventanas solapadas",
                tabla_car_ee(res_nosolape, names(VENTANAS), extra_v = V_PRINC),
                c("Grupo de eventos", vlab(names(VENTANAS)), paste0("t ", V_TXT), paste0("p unilateral ", V_TXT)),
                paste0(nota_base, "Solo eventos cuya ventana ", V_TXT, " no se cruza con la de otro evento de la muestra. Entre paréntesis, error estándar agrupado por fecha y evento. Las columnas t y p unilateral corresponden a la ventana ", V_TXT, ": regresión apilada de la Tabla 2 aplicada al subconjunto sin solapados; p unilateral = pt(t, N − 1), con N = número de eventos del subconjunto, ", H0_H1, ". ", sig_uni, " Elaboración propia."),
                negrita_impares = TRUE)

# --- Tabla 7: por episodios ---
t7 <- res_episodios %>% transmute(
  v = vlab(ventana), n = as.character(N), ne = as.character(N_eventos),
  caar = paste0(fmt(CAAR * 100), estrellas(p_izq)),
  ee = fmt(EE * 100), t = fmt(t),
  pb = fmt_p(p_bil), pu = fmt_p(p_izq),
  ic = paste0("[", fmt(ic_li * 100), "; ", fmt(ic_ls * 100), "]"), neg = fmt(pct_neg * 100, 0))
registrar_tabla(7, "CAAR de todos los eventos agrupados por episodios independientes", t7,
                c("Ventana", "N episodios", "N eventos", "CAAR (%)", "EE (%)", "t", "p bilateral", "p unilateral", "IC 95% bootstrap (%)", "% CAR < 0"),
                paste0(nota_base, "Los eventos con ventanas solapadas se agrupan en un mismo episodio y se promedian sus CAR; los episodios no se solapan entre sí. EE: error estándar transversal entre episodios; gl = N episodios − 1. El p unilateral ", H0_H1, ". ", sig_uni, " Elaboración propia."))

# --- Tabla 9: programados vs no programados (robustez; no se excluye ningun evento) ---
if (nrow(res_tipo) > 0) {
  niv_tipo <- unique(res_tipo$grupo)
  registrar_tabla(9, "CAAR (%) de eventos programados y no programados, por ventana",
                  tabla_car_ee(res_tipo, names(VENT_TIPO), niveles = niv_tipo, etiquetas = setNames(niv_tipo, niv_tipo)),
                  c("Tipo de evento", vlab(names(VENT_TIPO))),
                  paste0(nota_base, "«Programado»: evento con fecha conocida con anticipación (elecciones y referéndum). ", vlab("[-10,-1]"), " mide el periodo previo al evento (anticipación). Entre paréntesis, error estándar agrupado por fecha y evento. ", sig_uni, " Elaboración propia."),
                  negrita_impares = TRUE)
}

# --- Tabla 10: robustez de la prueba principal (la usa la regla de decisión; ver capítulo de resultados) ---
t10 <- tab_robustez %>% transmute(
  e    = paste0(espec, " (N = ", N, ")"),
  caar = paste0(fmt(CAAR * 100), estrellas(p_uni)),
  ee   = fmt(EE * 100), t = fmt(t), pu = fmt_p(p_uni))
registrar_tabla(10, paste0("Robustez del CAAR en la ventana ", V_TXT, " ante cambios de muestra"), t10,
                c("Especificación", "CAAR (%)", "EE (%)", "t", "p unilateral"),
                paste0(nota_base, "N: número de eventos (en «Episodios independientes», número de episodios). «Sin eventos solapados»: se excluyen los eventos cuya ventana se cruza con la de otro. «Sin eventos programados»: se excluyen elecciones y referéndum. «Sin ", paste(SENS_EXCLUIR, collapse = ", "), "»: se excluye el evento de la declaración de emergencia por COVID-19. EE y t provienen de la regresión apilada con errores estándar agrupados por fecha y evento, salvo en la fila de episodios (error estándar transversal entre episodios). El p unilateral = pt(t, N − 1) ", H0_H1, ". ", sig_uni, " Elaboración propia."))

# --- Tabla A1 (anexo): eventos considerados y CAR por evento ---
tA1 <- eventos %>%
  left_join(ce_princ %>% dplyr::select(id, CAR, t_ind, p_bil), by = "id") %>%
  left_join(ce_1 %>% dplyr::select(id, CAR1 = CAR, p1 = p_bil), by = "id") %>%
  arrange(fecha_evento) %>% transmute(
    N = id, Fecha = format(fecha_evento, "%d/%m/%Y"), Evento = evento,
    Grupo = unname(lab_grupo_all[grupo]), Tipo = tipo,
    Episodio = ifelse(en_muestra, sprintf("Ep. %02d", episodio), "–"),
    Solap = ifelse(solapado, "Sí", "No"),
    car  = paste0(fmt(CAR * 100), estrellas(p_bil)), t = fmt(t_ind),
    car1 = paste0(fmt(CAR1 * 100), estrellas(p1)))
registrar_tabla("A1", "Eventos considerados y retorno anormal acumulado (CAR) por evento (2016-2025)", tA1,
                c("N.º", "Fecha", "Evento", "Grupo", "Tipo", "Episodio", "Ventana solapada",
                  paste0("CAR ", V_TXT, " (%)"), "t", paste0("CAR ", vlab("[-1,+1]"), " (%)")),
                paste0("Se incluyen los ", sum(eventos$en_muestra), " eventos de la base. «Programado»: evento con fecha conocida con anticipación (elecciones y referéndum); no se excluye porque, aunque la fecha era conocida, su resultado no lo era. «Ventana solapada»: la ventana ", V_TXT, " se cruza (distancia ≤ ", VENT_MAX[2] - VENT_MAX[1], " días bursátiles) con la de otro evento de la muestra; los eventos solapados comparten «Episodio» (Ep.). t: CAR estandarizado por la desviación estándar de la ventana de estimación. «–»: evento no procesado. ", sig_bil, " Tests por evento bilaterales (descriptivos); no forman parte de la regla de decisión, que usa el CAAR agregado unilateral. Elaboración propia."),
                alinear_izq = c(3, 4, 5))

print(doc_t, target = file.path(DIR_OUT, "H3_Tablas.docx"))

# ------------------------------------------------------------------------------
# 6. FIGURAS (estilo The Economist). Se guardan como PNG y en Word.
# ------------------------------------------------------------------------------
ECO <- c(rojo = "#E3120B", azul = "#006BA2", celeste = "#3EBCD2", verde = "#379A8B",
         amarillo = "#EBB434", gris = "#758D99", fondo = "#D7E6EE", texto = "#1A1A1A")
COL <- c("Todos los eventos" = ECO[["texto"]], "Política y regulatoria" = ECO[["rojo"]],
         "Macrofinanciera y monetaria" = ECO[["azul"]], "Fiscal y sector público" = ECO[["verde"]])

graphics.off()   # cierra dispositivos gráficos que hayan quedado abiertos de una corrida fallida

# Fuente tipográfica: la más cercana a Econ Sans disponible gratuitamente (requiere internet la primera vez; si no, se usa "sans")
FUENTE <- tryCatch({ font_add_google("Roboto Condensed", "econ"); "econ" },
                   error = function(e) { message("Sin acceso a Google Fonts: uso la fuente 'sans'."); "sans" })
showtext_auto()

tema_econ <- function(base = 12) {
  theme_minimal(base_size = base, base_family = FUENTE) +
    theme(
      plot.background    = element_rect(fill = ECO[["fondo"]], colour = NA),
      panel.background   = element_rect(fill = ECO[["fondo"]], colour = NA),
      panel.grid.major.y = element_line(colour = "white", linewidth = 0.6),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.spacing      = unit(14, "pt"),
      axis.line.x        = element_line(colour = ECO[["texto"]], linewidth = 0.5),
      axis.ticks.x       = element_line(colour = ECO[["texto"]], linewidth = 0.4),
      axis.ticks.length.x = unit(4, "pt"),
      axis.text          = element_text(colour = ECO[["texto"]], size = rel(0.9)),
      axis.title         = element_text(colour = ECO[["texto"]], size = rel(0.9)),
      axis.title.x       = element_text(margin = margin(t = 8)),
      axis.title.y       = element_blank(),
      plot.title         = element_text(face = "bold", size = rel(1.35), hjust = 0, colour = ECO[["texto"]],
                                        margin = margin(b = 4)),
      plot.subtitle      = element_text(size = rel(1), hjust = 0, colour = ECO[["texto"]], margin = margin(b = 12)),
      plot.caption       = element_text(hjust = 0, size = rel(0.75), colour = ECO[["gris"]], margin = margin(t = 12)),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      plot.margin        = margin(30, 16, 12, 16),
      legend.position    = "top", legend.justification = "left", legend.title = element_blank(),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold", hjust = 0, colour = ECO[["texto"]])
    )
}
# Variante para gráficos con categorias en el eje Y (Figuras 4 y 5): rejilla vertical
tema_econ_h <- function(base = 12) {
  tema_econ(base) + theme(panel.grid.major.y = element_blank(),
                          panel.grid.major.x = element_line(colour = "white", linewidth = 0.6),
                          axis.title.y = element_blank())
}
ttl <- function(x, w = 95) if (TITULOS_EN_FIGURA) str_wrap(x, w) else NULL
FUENTE_TXT <- "Fuente: BCRP; elaboración propia."

# Linea roja superior + etiqueta roja arriba a la izquierda
marca_economist <- function() {
  grid.lines(x = c(0, 1), y = unit(c(1, 1), "npc") - unit(1, "pt"), gp = gpar(col = ECO[["rojo"]], lwd = 3))
  grid.rect(x = 0, y = 1, width = unit(0.5, "in"), height = unit(0.12, "in"),
            just = c("left", "top"), gp = gpar(fill = ECO[["rojo"]], col = NA))
}
guardar <- function(p, nombre, w, h) {
  ruta <- file.path(DIR_OUT, nombre)
  showtext_opts(dpi = 300)
  png(ruta, width = w, height = h, units = "in", res = 300)
  # finally: cierra siempre el dispositivo, aunque el gráfico falle (evita PNG de 0 KB)
  tryCatch({ print(p); marca_economist() }, finally = invisible(dev.off()))
  if (!file.exists(ruta) || file.size(ruta) < 5000)
    stop("La figura ", nombre, " quedó vacía o no se creó. Cierra el archivo si lo tienes abierto, ",
         "reinicia R (Ctrl+Shift+F10) y vuelve a correr.")
  if (MOSTRAR_FIGURAS && interactive()) {   # panel Plots de RStudio (flechas para volver a las anteriores)
    showtext_opts(dpi = 96); print(p); marca_economist()
  }
  invisible(p)
}

# Fig. 1: serie con eventos
ev_m <- eventos %>% filter(en_muestra) %>%
  mutate(grupo_f = factor(unname(lab_grupo[grupo]), levels = unname(lab_grupo)))
f1 <- ggplot(bvl, aes(fecha, precio)) +
  geom_vline(data = ev_m, aes(xintercept = fecha_bursatil, color = grupo_f), linewidth = .35, alpha = .7) +
  geom_line(linewidth = .5, color = ECO[["texto"]]) +
  geom_text(data = ev_m, aes(x = fecha_bursatil, y = Inf, label = id, color = grupo_f),
            angle = 90, hjust = 1.1, vjust = -.4, size = 2.6, check_overlap = TRUE, show.legend = FALSE,
            family = FUENTE) +
  scale_color_manual(values = COL, breaks = unname(GRUPOS)) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  scale_y_continuous(labels = function(x) fmt(x, 0), position = "right") +
  labs(title = ttl("La bolsa y los eventos de incertidumbre"),
       subtitle = ttl("Índice General BVL (puntos) y día bursátil de cada evento, 2016-2025"),
       x = NULL, caption = paste0(FUENTE_TXT, " Los códigos remiten a la Tabla A1.")) +
  tema_econ(12)
guardar(f1, "fig1_serie_eventos.png", 9, 5)

# --- Trayectorias con EE agrupados de la regresión apilada ---
# Para cada día tau, se estima la regresión apilada AR = a + e con EE agrupados por fecha y
# evento (la misma de la Tabla 2): en la ventana [-10, tau] da CAAR(tau) = b * L y EE = se * L;
# en un solo día (tau) da el AAR y su EE. IC al 95% con t de N - 1 gl, como la Tabla 2 y la Fig. 5.
grupos_fig <- c("Todos", names(GRUPOS))
caar_dia <- bind_rows(lapply(grupos_fig, function(g) bind_rows(lapply(VENT_MAX[1]:VENT_MAX[2], function(tau) {
  d <- AR_panel %>% filter(en_muestra, dia_relativo <= tau)
  if (g != "Todos") d <- d %>% filter(grupo == g)
  L <- tau - VENT_MAX[1] + 1
  tc <- test_cluster(d)
  tibble(grupo_f = unname(lab_grupo[g]), dia_relativo = tau, n = n_distinct(d$evento),
         CAAR = tc$b * L, EE = tc$s * L, gl = tc$gl)
})))) %>% mutate(grupo_f = factor(grupo_f, levels = unname(lab_grupo)),
                 li = CAAR - qt(.975, gl) * EE, ls = CAAR + qt(.975, gl) * EE)

aar_dia <- bind_rows(lapply(grupos_fig, function(g) bind_rows(lapply(VENT_MAX[1]:VENT_MAX[2], function(tau) {
  d <- AR_panel %>% filter(en_muestra, dia_relativo == tau)
  if (g != "Todos") d <- d %>% filter(grupo == g)
  tc <- test_cluster(d)
  tibble(grupo_f = unname(lab_grupo[g]), dia_relativo = tau, n = n_distinct(d$evento),
         AAR = tc$b, EE = tc$s, gl = tc$gl)
})))) %>% mutate(grupo_f = factor(grupo_f, levels = unname(lab_grupo)),
                 li = AAR - qt(.975, gl) * EE, ls = AAR + qt(.975, gl) * EE)

eje_dias <- scale_x_continuous(breaks = seq(-10, 10, 5), labels = function(x) fmt(x, 0))

# Fig. 2: trayectoria del CAAR
f2 <- ggplot(caar_dia, aes(dia_relativo, CAAR * 100)) +
  geom_hline(yintercept = 0, colour = ECO[["texto"]], linewidth = .4) +
  geom_vline(xintercept = 0, colour = ECO[["texto"]], linetype = "22", linewidth = .4) +
  geom_ribbon(aes(ymin = li * 100, ymax = ls * 100, fill = grupo_f), alpha = .22) +
  geom_line(aes(color = grupo_f), linewidth = 1.1) + geom_point(aes(color = grupo_f), size = 1.6) +
  scale_color_manual(values = COL, guide = "none") + scale_fill_manual(values = COL, guide = "none") +
  eje_dias + scale_y_continuous(labels = function(x) fmt(x, 1), position = "right") +
  facet_wrap(~grupo_f, ncol = 2) +
  labs(title = ttl("Retorno anormal acumulado alrededor de los eventos"),
       subtitle = ttl("CAAR por grupo de eventos, %; banda: IC 95% con errores estándar agrupados por fecha y evento"),
       x = "Día relativo al evento", caption = FUENTE_TXT) +
  tema_econ(12)
guardar(f2, "fig2_trayectoria_CAAR.png", 8, 6.5)

# Fig. 3: AAR por día
f3 <- ggplot(aar_dia, aes(dia_relativo, AAR * 100)) +
  geom_col(aes(fill = AAR < 0), width = .7) +
  geom_errorbar(aes(ymin = li * 100, ymax = ls * 100), width = .3, linewidth = .35, colour = ECO[["texto"]]) +
  geom_hline(yintercept = 0, colour = ECO[["texto"]], linewidth = .4) +
  geom_vline(xintercept = 0, colour = ECO[["texto"]], linetype = "22", linewidth = .4) +
  scale_fill_manual(values = c("TRUE" = ECO[["rojo"]], "FALSE" = ECO[["azul"]]), guide = "none") +
  eje_dias + scale_y_continuous(labels = function(x) fmt(x, 1), position = "right") +
  facet_wrap(~grupo_f, ncol = 2) +
  labs(title = ttl("Retorno anormal promedio por día"),
       subtitle = ttl("AAR por grupo de eventos, %; barras de error: IC 95% con errores estándar agrupados por fecha y evento"),
       x = "Día relativo al evento", caption = FUENTE_TXT) +
  tema_econ(12)
guardar(f3, "fig3_AAR_diario.png", 8, 6.5)

# Fig. 4: CAR por evento ("(prog.)" = evento programado). Se mantiene el p bilateral, como la Tabla A1.
lab_sig <- paste0("p < ", d05, " (bilateral)")
f4d <- ce_princ %>% filter(en_muestra) %>% arrange(grupo, fecha_evento) %>%
  mutate(grupo_f = factor(unname(lab_grupo[grupo]), levels = unname(GRUPOS)),
         etiqueta = paste0(id, " · ", str_trunc(evento, 42), ifelse(programado, " (prog.)", "")),
         sig = ifelse(p_bil < .05, lab_sig, "No significativo")) %>%
  arrange(grupo_f, desc(fecha_evento)) %>% mutate(etiqueta = factor(etiqueta, levels = unique(etiqueta)))
f4 <- ggplot(f4d, aes(CAR * 100, etiqueta, color = grupo_f)) +
  geom_vline(xintercept = 0, colour = ECO[["texto"]], linewidth = .4) +
  geom_segment(aes(x = 0, xend = CAR * 100, yend = etiqueta), linewidth = .6) +
  geom_point(aes(shape = sig), size = 2.6, fill = ECO[["fondo"]], stroke = .9) +
  scale_color_manual(values = COL, guide = "none") +
  scale_shape_manual(values = setNames(c(16, 21), c(lab_sig, "No significativo"))) +
  scale_x_continuous(labels = function(x) fmt(x, 0)) +
  facet_grid(grupo_f ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
  labs(title = ttl("Cada evento, su retorno"),
       subtitle = ttl(paste0("CAR ", V_TXT, " por evento, %; círculo lleno: significativo al 5% (bilateral)")),
       x = paste0("CAR ", V_TXT, " (%)"), y = NULL,
       caption = paste0(FUENTE_TXT, " Tests por evento bilaterales (descriptivos); no forman parte de la regla de decisión.")) +
  tema_econ_h(11) + theme(strip.text.y = element_text(angle = 0, hjust = 0), axis.text.y = element_text(size = rel(0.85)))
guardar(f4, "fig4_CAR_por_evento.png", 8, 11.5)

# Fig. 5: robustez por ventana
f5d <- res_vent %>% mutate(grupo_f = factor(unname(lab_grupo[grupo]), levels = unname(lab_grupo)),
                           ventana = factor(vlab(ventana), levels = rev(vlab(names(VENTANAS)))),
                           li = CAAR - qt(.975, gl) * EE, ls = CAAR + qt(.975, gl) * EE)
f5 <- ggplot(f5d, aes(CAAR * 100, ventana, color = grupo_f)) +
  geom_vline(xintercept = 0, colour = ECO[["texto"]], linetype = "22", linewidth = .4) +
  geom_pointrange(aes(xmin = li * 100, xmax = ls * 100), size = .55, linewidth = .8) +
  scale_color_manual(values = COL, guide = "none") +
  scale_x_continuous(labels = function(x) fmt(x, 1)) +
  facet_wrap(~grupo_f, ncol = 2) +
  labs(title = ttl("¿Depende el efecto de la ventana?"),
       subtitle = ttl("CAAR por grupo y ventana de evento, % con IC 95% (errores estándar agrupados por fecha y evento)"),
       x = "CAAR (%)", y = NULL, caption = FUENTE_TXT) +
  tema_econ_h(12)
guardar(f5, "fig5_robustez_ventanas.png", 8, 6)

doc_f <- read_docx()
add_fig <- function(doc, num, titulo, archivo, w, h, nota) {
  doc %>%
    body_add_fpar(fpar(ftext(paste0("Figura ", num), tf(bold = TRUE)))) %>%
    body_add_fpar(fpar(ftext(titulo, tf(italic = TRUE)))) %>%
    body_add_img(file.path(DIR_OUT, archivo), width = w, height = h) %>%
    body_add_fpar(fpar(ftext("Nota. ", tf(italic = TRUE)), ftext(nota, tf()))) %>%
    body_add_par("")
}
# las bandas de las Figuras 2 y 3 ya usan EE agrupados (regresión apilada)
ic_nota <- "Bandas e intervalos al 95% con errores estándar agrupados por fecha y evento (regresión apilada de la Tabla 2; distribución t con N − 1 grados de libertad). "
doc_f <- doc_f %>%
  add_fig(1, "Índice General BVL y eventos de la muestra, 2016-2025", "fig1_serie_eventos.png", 6.3, 3.5,
          "Las líneas verticales marcan el día bursátil de cada evento; los códigos remiten a la Tabla A1. Fuente: BCRP. Elaboración propia.") %>%
  add_fig(2, "Trayectoria del retorno anormal acumulado promedio (CAAR) alrededor del evento", "fig2_trayectoria_CAAR.png", 6.3, 5.1,
          paste0(ic_nota, "El CAAR en el día τ acumula los AAR desde el día ", fmt(VENT_MAX[1], 0), " hasta τ. Elaboración propia.")) %>%
  add_fig(3, "Retorno anormal promedio (AAR) por día relativo al evento", "fig3_AAR_diario.png", 6.3, 5.1,
          paste0(ic_nota, "Elaboración propia.")) %>%
  add_fig(4, paste0("CAR ", V_TXT, " por evento"), "fig4_CAR_por_evento.png", 5.4, 7.7,
          "Círculo lleno: CAR significativo al 5% (prueba t bilateral con CAR estandarizado). «(prog.)»: evento programado con anticipación. Tests por evento bilaterales (descriptivos); no forman parte de la regla de decisión, que usa el CAAR agregado unilateral. Elaboración propia.") %>%
  add_fig(5, "CAAR por grupo de eventos y ventana", "fig5_robustez_ventanas.png", 6.3, 4.7,
          "Intervalos al 95% con errores estándar agrupados por fecha y evento (distribución t). Elaboración propia.")
print(doc_f, target = file.path(DIR_OUT, "H3_Figuras.docx"))

# ------------------------------------------------------------------------------
# 7. LECTURA DE H3 EN CONSOLA
# ------------------------------------------------------------------------------
if (MOSTRAR_CONSOLA) {
  rp <- res_vent     %>% filter(ventana == V_PRINC)
  ns <- res_nosolape %>% filter(ventana == V_PRINC)
  ep <- res_episodios %>% filter(ventana == V_PRINC)
  # ---- REGLA DE DECISIÓN DE H3 (capítulo de metodología) ----
  # Solo decide el CAAR agregado ("Todos") en la ventana principal; H0: CAAR >= 0 vs H1: CAAR < 0, 5% unilateral.
  # Los grupos temáticos son exploratorios y NO deciden. Los tests por evento (bilaterales) tampoco.
  r_t   <- rp %>% filter(grupo == "Todos")
  ns_t  <- ns %>% filter(grupo == "Todos")
  crit1  <- r_t$CAAR < 0 && r_t$p_izq < 0.05                 # principal (condicion necesaria)
  crit2  <- r_t$n_comp >= 3                                   # confirmacion: >= 3 de 4
  crit3a <- ns_t$CAAR < 0 && ns_t$p_izq < 0.05               # robustez: sin solapados
  crit3b <- ep$CAAR < 0 && ep$p_izq < 0.05                    # robustez: por episodios
  crit3  <- crit3a && crit3b                                  # en ambos casos
  si_no  <- function(x) ifelse(x, "Sí", "No")
  dec <- tibble(
    Criterio = c(paste0("1. Principal (necesario): CAAR < 0 y p unilateral < ", d05, " (regresión apilada)"),
                 paste0("2. Confirmación: al menos 3 de 4 pruebas complementarias con p < ", d05),
                 "3a. Robustez: sin eventos solapados",
                 "3b. Robustez: por episodios independientes"),
    Resultado = c(sprintf("CAAR = %s%%, p = %s", fmt(r_t$CAAR * 100), fmt_p(r_t$p_izq)),
                  sprintf("%d de 4 (N = %d)", r_t$n_comp, r_t$N),
                  sprintf("CAAR = %s%%, p = %s (N = %d)", fmt(ns_t$CAAR * 100), fmt_p(ns_t$p_izq), ns_t$N),
                  sprintf("CAAR = %s%%, p = %s (N = %d episodios)", fmt(ep$CAAR * 100), fmt_p(ep$p_izq), ep$N)),
    Cumple = si_no(c(crit1, crit2, crit3a, crit3b)))
  cat("\n", strrep("=", 110), "\nDECISIÓN DE H3 · ventana ", V_TXT, " · CAAR agregado · H₀: CAAR ≥ 0 frente a H₁: CAAR < 0 (unilateral, 5%)\n",
      strrep("-", 110), "\n", sep = "")
  print(as.data.frame(dec), row.names = FALSE, right = FALSE)
  nivel <- if (!crit1) "SIN RESPALDO" else if (crit2 && crit3) "RESPALDO COMPLETO" else "RESPALDO PARCIAL"
  cat(strrep("-", 110), "\nNivel de respaldo a H3: ", nivel, "\n", sep = "")
  if (!crit1) cat("  El criterio principal falla: no hay respaldo sin importar los demás criterios.\n")
  if (crit1 && !crit2) cat("  Falla la confirmación: menos de 3 de las 4 pruebas complementarias tienen p < ", d05, ".\n", sep = "")
  if (crit1 && !crit3) cat("  Falla la robustez: el efecto es sensible al solapamiento",
                           ifelse(!crit3a & !crit3b, " (ni sin solapados ni por episodios).\n",
                                  ifelse(!crit3a, " (falla sin solapados).\n", " (falla por episodios).\n")), sep = "")
  cat("Los grupos temáticos son exploratorios y no deciden. Los tests por evento (Tabla A1, Figura 4) son bilaterales y descriptivos.\n")
  
  # Grupos temáticos (exploratorio)
  expl <- rp %>% filter(grupo != "Todos") %>% transmute(
    Grupo = unname(lab_grupo[grupo]), N, `CAAR (%)` = fmt(CAAR * 100), `p unilat.` = fmt_p(p_izq),
    comp = paste0(n_comp, " de 4"))
  names(expl)[5] <- paste0("Compl. p<", d05)
  cat("\n", strrep("-", 110), "\nGRUPOS TEMÁTICOS (exploratorio; no deciden)\n", sep = "")
  print(as.data.frame(expl, check.names = FALSE), row.names = FALSE, right = FALSE)
  
  # --- Programados vs no programados (robustez) ---
  if (nrow(res_tipo) > 0) {
    rt <- res_tipo %>% filter(ventana == V_PRINC)
    rpre <- res_tipo %>% filter(ventana == "[-10,-1]")
    tipo_tab <- tibble(
      Tipo = rt$grupo, N = rt$N, caar = fmt(rt$CAAR * 100), pu = fmt_p(rt$p_izq),
      pb = fmt_p(rt$p_bil), neg = fmt(rt$pct_neg * 100, 0),
      ns = paste0(rt$n_comp, " de 4"),
      pre = fmt(rpre$CAAR[match(rt$grupo, rpre$grupo)] * 100),
      pre_p = fmt_p(rpre$p_bil[match(rt$grupo, rpre$grupo)]))
    names(tipo_tab) <- c("Tipo", "N", "CAAR (%)", "p unilat.", "p bilat.", "% CAR<0",
                         paste0("Compl. p<", d05, " (de 4)"), "Previo [−10,−1]: CAAR (%)", "p bilat. previo")
    cat("\n", strrep("=", 110), "\nROBUSTEZ · PROGRAMADOS vs NO PROGRAMADOS · ventana ", V_TXT, " (ningún evento se excluye)\n",
        strrep("-", 110), "\n", sep = "")
    print(as.data.frame(tipo_tab, check.names = FALSE), row.names = FALSE, right = FALSE)
    cmp <- ce_princ %>% filter(en_muestra)
    if (n_distinct(cmp$tipo) == 2 && all(table(cmp$tipo) >= 2)) {
      tt <- t.test(CAR ~ tipo, data = cmp)
      dif <- mean(cmp$CAR[cmp$tipo == "Programado"]) - mean(cmp$CAR[cmp$tipo == "No programado"])
      cat(sprintf("Diferencia de CAR medio (Programado − No programado) = %s pp | Welch: t = %s, p bilateral = %s\n",
                  fmt(dif * 100), fmt(unname(tt$statistic)), fmt_p(tt$p.value)))
      cat("(Indicativo: la prueba de Welch no corrige el solapamiento entre ventanas ni la muestra pequeña de programados.)\n")
    }
  }
}
cat("\nListo. Archivos en:", normalizePath(DIR_OUT), "\n")
