# Predicción de la Inflación en Paraguay: Modelos ARIMA-GARCH

**Autor:** Marcos Alonso Ruiz  
*Máster en Tratamiento Estadístico Computacional de la Información (TECI)*

### Objetivo del proyecto
Análisis completo de la serie anual de inflación (IPC) de Paraguay (1960-2022) con el objetivo de:
- Modelizar la dinámica de la media con un modelo **ARIMA**.
- Capturar y modelizar la volatilidad condicional (heterocedasticidad) mediante modelos **ARCH/GARCH**.
- Realizar predicciones a 5 años vista.

### Metodología principal
- Diagnóstico de estacionariedad (ADF + KPSS)
- Diferenciación y análisis de autocorrelaciones (ACF/PACF)
- Selección del mejor modelo ARIMA por criterio AIC (resultado: **ARIMA(2,1,2)**)
- Diagnóstico de residuos: normalidad, autocorrelación y heterocedasticidad (Breusch-Pagan + ARCH Test)
- Ajuste de modelo **ARMA(2,2)-GARCH(1,0)** sobre la serie diferenciada (equivalente a ARIMA(2,1,2)-ARCH(1))
- Validación de residuos estandarizados y predicción

## Herramientas y Librerías
* **Paquetes clave:** `rugarch`, `forecast`, `tseries`, `FinTS`, `lmtest`.

## Contenido del Repositorio
* `arima_garch_model.R`: Script completo con el análisis, desde la carga hasta el forecasting.
* `Analisis_Inflacion_ARIMA_GARCH.pdf`: Reporte técnico detallado con la justificación matemática.
* `paraguay_cpi.csv`: Dataset histórico limpio.
* `images/`: Carpeta con los 7 gráficos técnicos generados por el script.



