# Plan de desarrollo de nodos Gamma y Beta en mixedbn

**Estado al 1 de diciembre de 2026.** Desarrollo de Gamma y Beta y estudio de la fase 5 disponibles en la rama de pruebas basada en [mixedbn v0.4.0](https://github.com/gcalvobayarri/mixedbn/tree/v0.4.0).

## Qué problema resolver primero

Propongo desarrollar **Gamma, después Beta y a continuación retomar la binomial negativa**. La prioridad es ampliar los tipos de variables continuas que admite una red mixta. Gamma permite modelar una magnitud estrictamente positiva cuya distribución condicional es asimétrica, como un tiempo de espera. Beta permite modelar una fracción continua estrictamente entre cero y uno, como la fracción de una superficie cubierta por vegetación. Empezar por Gamma permite verificar por separado la estimación de la media y la de la forma antes de abordar la estimación conjunta de media y precisión en Beta.

La elección depende también de cómo se obtuvo la observación. Si se registran éxitos y ensayos, la binomial agrupada conserva el denominador. Un lote con 1 pieza defectuosa de 2 y otro con 10 de 20 dan la misma proporción observada, pero el segundo aporta más información sobre la probabilidad de defecto bajo el modelo binomial. La binomial negativa tendría prioridad si el objetivo principal pasara a ser modelar conteos cuya varianza, una vez considerados los padres, supera la media.

## Fase 1. Fijar los dos modelos y su contrato en R

| Decisión | Nodo `gamma` | Nodo `beta` |
| --- | --- | --- |
| Respuesta admitida | Continua, finita, `y > 0` | Continua, finita, `0 < y < 1` |
| Media condicional | `mu = exp(X b)` | `mu = plogis(X b)` |
| Parámetro adicional | Forma `k > 0`, constante en el nodo | Precisión `phi > 0`, constante en el nodo |
| Distribución de cada fila | `shape = k`, `scale = mu / k` | `shape1 = mu * phi`, `shape2 = (1 - mu) * phi` |
| Salida acordada de `conditional_parameters()` | `family`, `mean`, `shape`, `scale` | `family`, `mean`, `precision`, `shape1`, `shape2` |

Los padres entran en la media mediante el predictor aditivo habitual. Con `q` columnas en la matriz de diseño, incluido el intercepto, ambas familias estiman `q + 1` parámetros. La forma o precisión es escalar por nodo. La media, la escala Gamma y las dos formas Beta tienen un valor por fila. La asignación de familias es explícita. Se comparan grafos con esa asignación y las mismas observaciones. [Distribución Gamma en R](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/GammaDist.html) · [Distribución Beta en R](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/Beta.html)

**Criterio de cierre.** Escribir primero casos de prueba de raíz y nodo con padres. Fijar las salidas para una y varias filas, y el error ante ceros en Gamma o extremos exactos en Beta. Conservar los valores observados al validar. Cuando existan extremos reales en una proporción, documentar cómo se midió antes de elegir un modelo que los admita.

### Contrato ejecutable

Los dos conjuntos fijos tienen ocho observaciones. La mitad corresponde a `X = 0` y la otra mitad a `X = 1`. Con cada conjunto se ajustará una raíz y luego un nodo con padre `X`. Las referencias usan la log-verosimilitud completa en la escala original de la respuesta. [Datos Gamma y Beta](../../tests/testthat/fixtures-gamma-beta.R)

| Nodo | Media si X = 0 | Media si X = 1 | Forma o precisión | Log-verosimilitud | Parámetros |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gamma raíz | 3 | 3 | 3,981307 | −13,900996 | 2 |
| Gamma con padre | 2 | 4 | 7,114659 | −11,432443 | 3 |
| Beta raíz | 0,5 | 0,5 | 2,781114 | 0,264918 | 2 |
| Beta con padre | 0,249054 | 0,750946 | 13,558683 | 6,401965 | 3 |

Al omitir `newdata`, la salida sigue las filas de entrenamiento. Al predecir, conserva el orden solicitado, incluso para una sola fila. Con cero filas devuelve vectores numéricos vacíos en los campos por observación y conserva el escalar de forma o precisión. Para una raíz basta un data frame con el número deseado de filas. Las pruebas incluyen una predicción en `X = 0,25` que distingue la interpolación en la escala del enlace de la interpolación directa entre medias.

Los valores de referencia se verificaron mediante las ecuaciones de máxima verosimilitud y la suma de log-densidades de R. Pasaron las 12 comprobaciones numéricas. Los seis casos de aceptación de la API se ejecutaron contra v0.4.0 y se detuvieron en la validación de familias. Son tres por familia: soporte de los datos, raíz y nodo con padre. [Comprobación de las referencias](../../tests/testthat/test-family-references.R) · [Casos Gamma](../../tests/testthat/test-gamma.R) · [Casos Beta](../../tests/testthat/test-beta.R)

Para repetirlos desde la raíz del repositorio en R:

```r
pkgload::load_all(".")
testthat::test_local(filter = "family-references")
testthat::test_local(filter = "gamma")  # regresiones de la fase 2
testthat::test_local(filter = "beta")   # regresiones de la fase 3
```

Al implementar cada familia, conectarla al registro para probarla por la API pública y pasar sus casos de aceptación a la suite habitual. La fase 4 cubrirá las combinaciones entre familias y la búsqueda de la estructura.

## Fase 2. Implementar y verificar Gamma

Empezaría por Gamma porque permite verificar por separado los coeficientes de la media y la forma. Ajustar la media con `stats::glm(..., family = Gamma(link = "log"))`, estimar la forma por máxima verosimilitud perfilada y calcular la log-verosimilitud completa con `sum(dgamma(y, shape = k, scale = mu/k, log = TRUE))`. La dispersión que devuelve el resumen del GLM es una aproximación. Usar como referencia independiente el ajuste de la media y `MASS::gamma.shape()` para la forma. [Documentación de MASS](https://stat.ethz.ch/R-manual/R-patched/library/MASS/html/gamma.shape.glm.html)

**Criterio de cierre.** En datos fijos, contrastar coeficientes, forma, log-verosimilitud y predicción con la referencia. Verificar el número de parámetros y los tres scores de `fit_local()`. Incluir una respuesta constante, un ajuste perfecto con padres en el que la forma tiende a infinito y un ajuste próximo pero estimable. La predicción debe identificar la fila si la media o la escala desbordan o se redondean a cero.

El ajuste Gamma ya está disponible en la copia de desarrollo. Las pruebas cubren las referencias de la fase 1, el ajuste perfecto y uno casi perfecto, los cambios de unidad por factores de 10 elevado a ±200 y la identificación de filas al desbordar la media o redondear la escala a cero. En tres simulaciones con formas generadoras de 0,2, 2 y 25, los tres criterios coincidieron con el cálculo independiente basado en MASS dentro de una tolerancia absoluta de 1e-6. [Implementación](../../R/gamma.R) · [Pruebas](../../tests/testthat/test-gamma.R)

## Fase 3. Implementar y verificar Beta

Ajustar conjuntamente los coeficientes de la media y `log(phi)` por máxima verosimilitud. Contrastar con una regresión Beta clásica de precisión constante en `betareg`, con enlace logit y estimación ML. Recalcular la log-verosimilitud como suma de `dbeta(..., log = TRUE)`. Usar el ajuste de referencia para las pruebas y decidir por separado si el paquete instalado necesita una dependencia adicional. [Cribari-Neto y Zeileis, *Beta Regression in R*](https://www.jstatsoft.org/article/view/v034i02)

**Criterio de cierre.** Verificar media, precisión y scores frente a la referencia. Probar respuestas interiores cercanas a ambos extremos, ajuste perfecto con precisión divergente y predictores extremos que redondean la media a 0 o 1. Aceptar un óptimo interior con gradiente pequeño e información bien condicionada según las tolerancias documentadas. Distinguir un conjunto de padres inestimable de un error de implementación al aplicar la política de rechazos.

La copia de desarrollo ajusta los nodos Beta con R base. Las pruebas cubren la raíz, el nodo con padre, los extremos, la precisión divergente y el diagnóstico por fila en predicción. La comparación independiente usa 400 observaciones por simulación, un padre numérico y uno categórico, y precisiones generadoras de 1,8, 8 y 40. Se exige un error inferior a 1e-6 en los coeficientes, las medias y las puntuaciones, y el mismo umbral de error relativo en la precisión. [Implementación](../../R/beta.R) · [Comparación reproducible con betareg](../../scripts/check-beta-reference.R)

## Fase 4. Integrar ambas familias en redes completas

- Registrar soporte, ajuste, recuento de parámetros y predicción en `family_specs()` de `R/families.R`. Revisar los mensajes de `node_families()` en `R/validation.R`. Los modelos deben conservar los términos, niveles de factores y filas utilizados, y responder a `coef()`, `logLik()` y `model.frame()` según el contrato de `R/local.R`.
- Probar Gamma y Beta como raíces, hijas y padres numéricos, incluida una arista entre ambas. Recorrer `learn_network()`, `score_network()`, `fit_network()`, `conditional_parameters()` y el gráfico. Comprobar que el score total coincide con la suma de los scores locales. Mantener la regla existente que exige un nodo Poisson cuando otro nodo aporta el número de ensayos binomiales.
- Cubrir padres categóricos, una columna llamada `.`, cero filas de predicción, datos fuera de soporte y diseños de rango deficiente. Comprobar que los rechazos estadísticos dejan diagnóstico y que un error inesperado del código se propaga.

**Criterio de cierre.** Ejecutar la suite de v0.4.0 junto con las regresiones nuevas y reproducir los resultados estructurales de los escenarios A–G. Revisar también que la representación gráfica identifique las nuevas familias.

**Resultado.** En dos conjuntos fijos de 320 observaciones, la búsqueda sin restricciones seleccionó Gamma → Beta y Beta → Gamma, respectivamente. En ambos grafos, la suma de las puntuaciones locales coincidió con la puntuación total para BIC, AIC y log-verosimilitud. Las pruebas también ejercitan un factor llamado `.`, el binomial con ensayos aportados por un nodo Poisson, las predicciones con cero filas, los rechazos por falta de estimabilidad y la propagación de errores de configuración. El gráfico del DAG aprendido recupera las familias guardadas por la búsqueda y muestra las presentes en la red. [Pruebas de integración](../../tests/testthat/test-gamma-beta-networks.R)

Se repitieron las 63 búsquedas de A–G con los tamaños 200, 1.000 y 5.000, las semillas 11, 29 y 47, y dos reinicios. Para cada grafo se cotejó cada par ordenado de nodos con la versión publicada. Coincidieron las 738 celdas de las matrices aprendidas y de referencia. También se reprodujeron los 63 resúmenes y las nueve evaluaciones binomiales fuera de muestra con tolerancia numérica de 1e-10. [Matrices de referencia en v0.4.0](https://github.com/gcalvobayarri/mixedbn/blob/v0.4.0/results/adjacency.csv)

Las 541 comprobaciones de la suite, incluidas las 70 de integración de esta fase, pasaron en Windows con R 4.5.1 y R 4.6.0. El paquete fuente pasó `R CMD check --no-manual` con R 4.5.1.

## Fase 5. Evaluar qué aprende la red y documentar su uso

Extender `R/experiments.R` con un escenario Gamma, uno Beta y una red mixta que contenga ambas, una causa conocida y un nodo independiente. Simular a partir de parámetros publicados. Usar los tamaños actuales de entrenamiento (200, 1.000 y 5.000) y reservar datos de prueba independientes. Fijar antes de ejecutar las semillas, el número de réplicas y las métricas. Las tres semillas históricas sirven para comparar con A–G. Para estimar una tasa de recuperación, ampliar las réplicas e informar su incertidumbre.

En el grafo verdadero, medir por separado el error de los coeficientes y el de la forma o precisión. En el grafo aprendido, medir recuperación del esqueleto, orientación, arcos espurios y frecuencia de rechazos. En datos de prueba, comparar por familia la log-densidad media y el error de la media predicha con un modelo de solo intercepto ajustado en entrenamiento. Incluir un escenario de sensibilidad en el que la forma o la precisión varíe con un predictor para mostrar cómo cambia el resultado al incumplir el supuesto de dispersión constante.

**Criterio de cierre.** Entregar resultados reproducibles por réplica, un ejemplo ejecutable por familia y documentación que explique la elección entre proporción continua y éxitos con ensayos conocidos. Ejecutar `R CMD check` en la matriz del proyecto. Informar los resultados observados aunque la orientación sea ambigua o el modelo de solo intercepto prediga mejor.

## Cómo retomar el trabajo

Se ejecutaron los cuatro escenarios del [protocolo](../../results/gamma-beta/PROTOCOL.md), con 20 réplicas por tamaño y 240 búsquedas en total. En la red mixta se recuperó la estructura dirigida en 8, 19 y 20 réplicas a tamaños de 200, 1.000 y 5.000. Al variar la precisión Beta, con 1.000 observaciones hubo cinco inversiones del arco frente a cero bajo precisión constante. El [informe](../../results/gamma-beta/REPORT.md) recoge los intervalos, la estimación en el grafo verdadero, las predicciones fuera de muestra y los resultados por réplica. Los [ejemplos Gamma](../../inst/examples/gamma.R) y [Beta](../../inst/examples/beta.R) utilizan la interfaz pública.

La siguiente decisión de desarrollo es valorar la binomial negativa con un caso de conteos sobredispersos y datos de prueba reservados. La rama de pruebas permite revisar los cambios antes de decidir una publicación.
