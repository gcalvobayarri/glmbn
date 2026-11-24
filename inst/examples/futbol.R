# Cada fila simula a un jugador en un partido.
library(mixedbn)

set.seed(42)
n <- 1800
datos <- data.frame(
  localia = factor(sample(c("visita", "local"), n, replace = TRUE),
                   levels = c("visita", "local")),
  pases = rpois(n, lambda = 32)
)
en_casa <- datos$localia == "local"

# La media de tiros sube con el total de pases.
datos$tiros <- rpois(n, lambda = 2.7 * exp(0.025 * (datos$pases - 32)))

# El total de tiros fija los ensayos y modifica la probabilidad de gol por tiro.
p_gol <- plogis(-2.3 + 0.13 * datos$tiros + 0.5 * en_casa)
datos$goles <- rbinom(n, size = datos$tiros, prob = p_gol)

# Los pases son los ensayos para las asistencias.
# La probabilidad por pase depende de los tiros y de si se juega en casa.
p_asistencia <- plogis(-5.7 + 0.22 * datos$tiros + 0.7 * en_casa)
datos$asistencias <- rbinom(n, size = datos$pases, prob = p_asistencia)

familias <- c(localia = "categorical", pases = "poisson", tiros = "poisson",
              goles = "binomial", asistencias = "binomial")
ensayos <- list(
  goles = list(size = "tiros", predictor = TRUE),
  asistencias = "pases"
)

# Las flechas tiros -> goles y pases -> asistencias son obligatorias.
red <- learn_network(datos, familias, trials = ensayos)
ajuste <- fit_network(red, datos, familias)
print(bnlearn::arcs(red))
print(coef(ajuste)[c("goles", "asistencias")])

# Compara cada escenario con el primero, cambiando una variable por vez.
escenarios <- data.frame(
  localia = factor(c("visita", "visita", "visita", "local"),
                   levels = levels(datos$localia)),
  pases = c(30, 30, 50, 30),
  tiros = c(3, 6, 3, 3)
)
pred_goles <- conditional_parameters(ajuste, "goles", escenarios)
pred_asistencias <- conditional_parameters(ajuste, "asistencias", escenarios)
predicciones <- cbind(escenarios,
                      prob_gol_por_tiro = round(pred_goles$prob, 4),
                      goles_esperados = round(pred_goles$mean, 3),
                      prob_asistencia_por_pase = round(pred_asistencias$prob, 4),
                      asistencias_esperadas = round(pred_asistencias$mean, 3))
print(predicciones, row.names = FALSE)

if (interactive()) plot(ajuste, main = "Red aprendida: jugador y partido")
