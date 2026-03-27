# ========================================
# PROYECTO: Predicción de Series Temporales (Inflación/IPC de Paraguay)
# MODELOS: ARIMA + ARCH/GARCH
# Autor: Marcos Alonso Ruiz
# ========================================


library(readxl)
library(rugarch)
library(forecast)
library(tseries)
library(FinTS)
library(lmtest)
library(descomponer)
library(nortest)


# -------------------------------------------
# 1. CARGA DE DATOS Y EXTRACCIÓN DE LA SERIE
# -------------------------------------------

datos <- read.csv("paraguay_cpi.csv")
paraguay <- datos$Inflacion         

IPC <- ts(paraguay, start = 1960, frequency = 1)

plot(IPC, main = "Paraguay (1960-2022)", ylab = "Valor", xlab = "Año")
dev.copy(png, filename = "images/fig1_serie_original.png", width = 800, height = 500)
dev.off()


# -------------------------------------------
# 2. ESTACIONARIEDAD
# -------------------------------------------

# Análisis espectral 
periodograma(IPC)
gperiodograma(IPC)

# Aplicamos Dickey-Fuller
adf.test(IPC)

# No es estacionaria (p-value = 0.6777)



# -------------------------------------------
# 3. DIFERENCIACIÓN
# -------------------------------------------

# Vemos cuántas diferenciaciones necesitamos

n_diffs = ndiffs(IPC)
# 1 diferenciación

IPC_diff <- diff(IPC, n_diffs)

plot(IPC_diff, main = "Primera diferencia", ylab = "Variación", xlab = "Año")
dev.copy(png, filename = "images/fig2_serie_diferenciada.png", width = 800, height = 500)
dev.off()

# Comprobamos estacionariedad
adf.test(IPC_diff)
# Es estacionaria (p-value < 0.01)

# KPSS para confirmar
kpss.test(IPC_diff)
# No rechazamos estacionariedad (p-valor > 0.1)

# Análisis de autocorrelación (FAS y FAP) para intuir el modelo
par(mfrow = c(1, 2))
acf(IPC_diff, main = "FAS - Serie Diferenciada", lag.max = 20)
pacf(IPC_diff, main = "FAP - Serie Diferenciada", lag.max = 20)
dev.copy(png, filename = "images/fig3_acf_pacf_diferenciada.png", width = 1000, height = 500)
dev.off()
par(mfrow = c(1, 1))

# FAS no tiene pico que corte a cero, y los primeros retardos son negativos
# FAP empieza con retardos negativos que van bajando

# Por tanto, modelo AR y MA

# Segun esta forma, probamos con p, q <= 3


# -------------------------------------------
# 4. AJUSTE DE MODELOS ARIMA
# -------------------------------------------

# p, d = 1, q

# Búsqueda inicial con auto.arima
modelo_auto <- auto.arima(IPC, allowdrift = FALSE, trace = TRUE)
print(summary(modelo_auto))

# Probamos estos órdenes 
ordenes <- list(c(0,1,0), c(1,1,0), c(0,1,1), c(1,1,1), c(2,1,0), c(0,1,2),
                c(2,1,1), c(1,1,2), c(2,1,2), c(3,1,1), c(1,1,3), c(3,1,2))

# Guardamos los resultados en un Dataframe

resultados <- data.frame(
  p = numeric(),
  d = numeric(),
  q = numeric(),
  AIC = numeric(),
  BIC = numeric(),
  LogLik = numeric(),
  stringsAsFactors = FALSE
)

mejor_fit <- NULL
mejor_aic <- Inf

for (orden in ordenes){
  p <- orden[1]
  d <- orden[2]
  q <- orden[3]
  
  fit <- arima(IPC, orden, method = "ML")
  
  aic_val <- AIC(fit)
  bic_val <- BIC(fit)
  loglik <- logLik(fit)[1]
  
  resultados <- rbind(resultados, data.frame(p = p, d = d, q = q, 
                        AIC = aic_val, BIC = bic_val, LogLik = loglik))
  
  if (aic_val < mejor_aic) {
    mejor_aic <- aic_val
    mejor_fit <- fit
  }
}


# Tabla ordenada por AIC
print(resultados[order(resultados$AIC), ])

cat("\nMejor modelo por AIC: ARIMA(", mejor_fit$arma[1], ",", mejor_fit$arma[6], ",", mejor_fit$arma[2], 
    ") → AIC =", round(mejor_aic, 3), "\n")

# Mejor modelo ARIMA(2, 1, 2) -> AIC = 399.902

fitARIMA <- mejor_fit
summary(fitARIMA)
coeftest(fitARIMA)
# Los 4 coeficientes altamente significativos

checkresiduals(fitARIMA)
# Ljung-Box test p-value = 0.7726 -> no queda autocorrelación


# -------------------------------------------
# 5. HETEROCEDASTICIDAD Y ARCH
# -------------------------------------------

# Residuos ARIMA(2,1,2)
res <- residuals(fitARIMA)

# Contraste de Normalidad de Kolmogorov-S..Lillie... mejor para (n >= 50)
# El Shapiro es mejor para n < 50
lillie.test(res)
# p-value 0.2758
# Hay evidencia para no rechazar la hipótesis nula de normalidad





# Comprobamos homocedasticidad
bptest(res ~ seq_along(res), studentize = FALSE)   
# p-value =  0.008397 < 0.05 → Heterocedasticidad

# Residuos al cuadrado 
res_cuad <- res^2

# Gráfico de residuos al cuadrado
plot(res_cuad, main = "Residuos al cuadrado - ARIMA(2,1,2)")
dev.copy(png, filename = "images/fig4_residuos_cuadrado.png", width = 800, height = 500)
dev.off()

# ACF Y PACF de residuos al cuadrado
par(mfrow = c(1, 2))
acf(res_cuad, main = "ACF - Residuos al cuadrado", lag.max = 12)
pacf(res_cuad, main = "PACF - Residuos al cuadrado", lag.max = 12)
dev.copy(png, filename = "images/fig5_acf_pacf_residuos_cuadrado.png", width = 1000, height = 500)
dev.off()
par(mfrow = c(1, 1))

# Probamos ARCHTest
ArchTest(res, lags = 1, demean = TRUE)
# Lag = 1 : p-valor = 0.03552 < 0.05 -> Hay efectos GARCH
ArchTest(res, lags = 2, demean = TRUE)
ArchTest(res, lags = 3, demean = TRUE)
ArchTest(res, lags = 4, demean = TRUE)
ArchTest(res, lags = 8, demean = TRUE)   



# -------------------------------------------
# 6. MODELO GARCH
# -------------------------------------------

# Le pasamos la serie ya diferenciada al rugarch (explicado en la memoria)
# Matemáticamente, estimar un ARMA(2,2)-GARCH(1,1) sobre las primeras diferencias 
# es exactamente equivalente a un ARIMA(2,1,2)-GARCH(1,1) sobre la serie original.


# Primero probamos GARCH(1,1)

ug_spec_1 <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1)),
  mean.model     = list(armaOrder = c(2,2), include.mean = TRUE),
  distribution.model = "norm" # Utilizamos normal
)

ugfit_1 <- ugarchfit(spec = ug_spec_1, data = IPC_diff)

print(ugfit_1) 

# Componentes no significativos, probamos ARCH(1)


ug_spec_2 <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,0)), 
  mean.model     = list(armaOrder = c(2,2), include.mean = TRUE),
  distribution.model = "norm" 
)

ugfit_2 <- ugarchfit(spec = ug_spec_2, data = IPC_diff)

print(ugfit_2)

# Ahora sí salen significativos
# coeficientes estructurales de la media (ar1, ar2, ma1, ma2) son altamente significativos
# efecto arch: alpha1 (p-valor = 0.0179)
# omega con p-valor 0.075, lo conservamos porque el tamaño muestral es pequeño

print(ugfit_2@fit$coef)


# Extraemos varianza condicional y residuos al cuadrado
ug_var <- ugfit_2@fit$var
ug_res <- (ugfit_2@fit$residuals)^2

# Graficamos
plot(ug_res, type="l", main="Residuos al cuadrado vs Varianza Condicional")
lines(ug_var, col="green")
dev.copy(png, filename = "images/fig6_varianza_condicional.png", width = 800, height = 600)
dev.off()

par(mfrow = c(2, 2))
plot(ugfit_2, which = 3)   
plot(ugfit_2, which = 8)   
plot(ugfit_2, which = 9)   
plot(ugfit_2, which = 11)  
par(mfrow = c(1, 1))

# Extraemos los residuos finales 
res_std <- residuals(ugfit_2, standardize = TRUE)

# Aplicamos el Test ARCH 
ArchTest(res_std, lags = 1, demean = TRUE)  
# p-value = 0.6563 > 0.05 
ArchTest(res_std, lags = 4, demean = TRUE)
# p-value = 0.8527 > 0.05 

# p-valores altos, aceptamos hipótesis nula, no quedan efectos ARCH


# -------------------------------------------
# 7. PREDICCIÓN 
# -------------------------------------------

# Predicción de los próximos 5 años (diferencias)
ug_fore <- ugarchforecast(ugfit_2, n.ahead = 5)

pred_diff <- as.numeric(fitted(ug_fore))

ultimo_valor_IPC <- as.numeric(tail(IPC, 1))

# Obtenemos las predicciones reales a partir de las diferencias
predicciones_reales <- ultimo_valor_IPC + cumsum(pred_diff)

# Imprimimos los valores por consola
print(predicciones_reales)

# Graficamos el resultado
predicciones_unidas <- c(ultimo_valor_IPC, predicciones_reales)
pred_ts <- ts(predicciones_unidas, start = 2022, frequency = 1)

plot(IPC, 
     xlim = c(1960, 2027), 
     ylim = range(c(IPC, predicciones_unidas)), 
     main = "Evolución y Predicción del IPC en Paraguay (1960-2027)", 
     ylab = "Valor del IPC", 
     xlab = "Año")
lines(pred_ts, col = "red", lwd = 2)
dev.copy(png, filename = "images/fig7_prediccion_final.png", width = 800, height = 600)
dev.off()


