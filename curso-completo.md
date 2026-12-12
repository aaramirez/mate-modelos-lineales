# Modelos lineales

> La regresión vista como una proyección: mínimos cuadrados, el teorema de Gauss-Markov, el teorema de Cochran, la hipótesis lineal general, comparaciones múltiples, diagnóstico, selección de variables, regresión logística y modelos lineales generalizados, efectos aleatorios y el modelo lineal multivariante.

Autor: Alexander A. Ramírez M.. Licencia: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es). Sitio: https://aaramirez.github.io/mate-modelos-lineales/

---

# Tabla de contenido

*Los 14 capítulos con sus secciones y sus laboratorios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/temario.html.

El material de Matemática está en proceso de curado: puede tener errores.

## Parte 1 · La geometría de los mínimos cuadrados

Ajustar un modelo lineal es proyectar ortogonalmente, y la normal en Rⁿ dice cómo se reparte el error.

### 01. El modelo de regresión lineal simple

La recta de mínimos cuadrados, su relación con la correlación y la inferencia sobre sus coeficientes.

- De Galton a hoy: la regresión hacia la media
- El método de mínimos cuadrados y las ecuaciones normales
- Pendiente, correlación y el coeficiente de determinación
- Estimación de la varianza del error
- Intervalos y pruebas para la pendiente y el intercepto
- Banda de confianza para la recta y banda de predicción para una vivienda nueva
- Inferencia sobre el coeficiente de correlación: la transformación z de Fisher
- Los residuos: la primera mirada a los supuestos

**Laboratorios**

- Arrastra los puntos del gráfico precio contra área y mira la recta, los residuos al cuadrado y la suma que se minimiza
- La banda de confianza y la de predicción: mueve el área de una vivienda nueva y mira por qué la segunda nunca se angosta del todo
- La regresión hacia la media de Galton: mueve la correlación entre la estatura de padres e hijos y mira cómo los hijos de padres extremos caen más cerca del promedio
- Predice la recta: arrastra tu propia recta sobre la nube de precio contra área, y luego revela la de mínimos cuadrados y compara las dos sumas de cuadrados
- La z de Fisher: mueve ρ y n y mira cómo la distribución de r se tuerce cerca de ±1 y cómo la transformación la vuelve simétrica

**Prácticas**

- Ajusta la recta con `numpy.polyfit`, con `statsmodels.OLS` y con `lm` en R sobre los mismos datos. Qué observar: que los coeficientes coinciden y que solo `statsmodels` y R dan los errores estándar y las pruebas

**La idea clave:** La recta de mínimos cuadrados pasa por el centro de los datos y su pendiente es la correlación escalada.

### 02. El modelo lineal general como proyección ortogonal

Con muchas variables, ajustar es proyectar el vector de respuestas sobre el espacio columna de la matriz de diseño.

- La matriz de diseño y el modelo Y = Xβ + ε
- Mínimos cuadrados como proyección: las ecuaciones normales y la matriz sombrero
- El modelo con término constante y la descomposición de la suma de cuadrados
- R² y R² ajustado: qué miden y cómo se engañan
- Correlación múltiple y correlaciones parciales
- El teorema de Frisch-Waugh-Lovell: qué significa «manteniendo lo demás constante»
- La regresión multilineal desde el operador de covarianza

**Laboratorios**

- El vector de precios, el plano de dos variables y la proyección en 3D: gira la escena y mira el residuo perpendicular al plano
- Agrega variables una a una y mira cómo R² sube siempre y R² ajustado no
- Frisch-Waugh-Lovell paso a paso: quita el efecto de las habitaciones al precio y al área, regresa residuo contra residuo y mira aparecer el mismo coeficiente del modelo completo
- La matriz sombrero por dentro: elige una vivienda y mira su fila de H como pesos sobre los demás precios; comprueba que H² = H y que su traza es el número de parámetros

**Prácticas**

- Calcula la matriz sombrero H = X(XᵀX)⁻¹Xᵀ con NumPy y comprueba que es simétrica, idempotente y de traza igual al número de columnas. Qué observar: que Hy da los valores ajustados de `statsmodels` y que (I − H)y es ortogonal a cada columna de X

**La idea clave:** Ajustar un modelo lineal es proyectar: los ajustados son la sombra de los datos y los residuos, lo perpendicular.

### 03. La distribución normal en Rⁿ y el teorema de Cochran

Proyectar un vector normal isótropo da partes independientes con distribuciones χ²: el origen de toda prueba F.

- La normal isótropa: la misma en todas las direcciones
- La norma al cuadrado, la dirección y las proyecciones sobre subespacios
- El teorema de Cochran, demostrado con bases ortonormales
- El ángulo con un subespacio y su distribución
- Normales singulares: cuando la covarianza no es invertible
- Por qué la F es un cociente de proyecciones

**Laboratorios**

- Una nube normal isótropa en 3D: proyéctala sobre un plano y una recta perpendiculares y mira dos sumas de cuadrados independientes
- Mueve la dimensión de un subespacio y mira cómo la χ² de la proyección cambia de forma
- La demostración de Cochran animada: rota la base ortonormal hasta alinearla con los subespacios y mira cómo las coordenadas se reparten en bloques independientes
- Normal singular: haz que la matriz de covarianzas pierda rango y mira cómo la nube en 3D se aplana sobre un plano o una recta

**Prácticas**

- Simula vectores normales en R¹⁰, proyéctalos sobre un subespacio de dimensión 3 y su complemento, y compara las normas al cuadrado con `scipy.stats.chi2`. Qué observar: que siguen χ²₃ y χ²₇ y que su correlación muestral es casi cero

**La idea clave:** Proyecciones ortogonales de una normal isótropa son independientes, y sus normas al cuadrado son χ².

## Parte 2 · Inferencia en el modelo lineal

Qué tan buenos son los estimadores, cómo se prueban hipótesis lineales y cómo se comparan muchos efectos a la vez.

### 04. Los supuestos de Gauss-Markov y de Laplace-Gauss

Sin suponer normalidad, mínimos cuadrados es el mejor estimador lineal insesgado; con normalidad, todo tiene distribución exacta.

- Las hipótesis de Gauss-Markov: media cero, varianza constante, sin correlación
- El teorema de Gauss-Markov, demostrado
- Agregar normalidad: el modelo de Laplace-Gauss
- Mínimos cuadrados y máxima verosimilitud coinciden
- Leyes de los estimadores: β̂ normal, la varianza residual con χ² y su independencia
- Intervalos para cada coeficiente y regiones de confianza elípticas

**Laboratorios**

- Simula mil conjuntos de viviendas y mira la nube de (β̂₁, β̂₂) con su elipse de confianza; correlaciona las variables y mira cómo se estira
- Compara mínimos cuadrados con otro estimador lineal insesgado y mira su varianza siempre mayor
- Un contraejemplo: rompe la varianza constante o la falta de correlación y mira cómo otro estimador lineal insesgado le gana a mínimos cuadrados
- Mínimos cuadrados y máxima verosimilitud lado a lado: mueve β y mira la superficie de la suma de cuadrados y la de la log-verosimilitud normal con su óptimo en el mismo punto

**Prácticas**

- Con `statsmodels`, extrae `cov_params()` y dibuja la elipse de confianza conjunta de dos coeficientes junto a los dos intervalos individuales. Qué observar: que hay puntos dentro de los dos intervalos y fuera de la elipse

**La idea clave:** Mínimos cuadrados es el mejor estimador lineal insesgado sin necesidad de suponer normalidad.

### 05. La hipótesis lineal general y el análisis de la varianza

Toda pregunta lineal sobre los coeficientes se contrasta comparando el modelo completo con el reducido.

- Hipótesis de la forma Cβ = d
- El modelo reducido y la prueba F por diferencia de sumas de cuadrados
- Es la razón de verosimilitudes, y por eso es la prueba natural
- La tabla de análisis de la varianza
- Sumas de cuadrados secuenciales y parciales
- Predicción: el intervalo para la media y para una observación nueva

**Laboratorios**

- Modelo completo contra reducido en 3D: mira las dos proyecciones y la distancia entre ellas que mide la F
- Arma tu propia hipótesis (por ejemplo, que dos barrios valen lo mismo) y mira la F, sus grados de libertad y el valor p
- Secuencial contra parcial: cambia el orden en que entran área, habitaciones y barrio y mira qué sumas de cuadrados cambian y cuáles no
- Predice el rechazo: mira la nube y la hipótesis propuesta, apuesta si la F rechaza al 5 % y compruébalo

**Prácticas**

- Ajusta en R dos modelos anidados con `lm` y compáralos con `anova(m0, m1)`; repite con `statsmodels` y `compare_f_test`. Qué observar: que la F y el valor p son los mismos y salen de las dos sumas de cuadrados residuales

**La idea clave:** Probar una hipótesis lineal es medir cuánto empeora el ajuste al imponerla.

### 06. Contrastes y comparaciones múltiples

Cuando se hacen muchas pruebas a la vez, el error de tipo I se acumula: Bonferroni, Tukey y Scheffé lo controlan.

- Contrastes: combinaciones lineales de efectos que suman cero
- El problema: veinte pruebas al 5 % y una falsa alarma casi segura
- Bonferroni y la tasa de error por familia
- El método de Tukey para todas las diferencias de pares
- El método de Scheffé para todos los contrastes, demostrado desde la región de confianza
- Pruebas múltiples con alternativas simples y la tasa de falsos descubrimientos (Benjamini-Hochberg)
- Ajuste de polinomios: hasta qué grado subir

**Laboratorios**

- Compara seis barrios: activa y desactiva Bonferroni, Tukey y Scheffé y mira qué diferencias siguen siendo significativas
- Simula cien pruebas con H₀ verdadera y mira cuántas rechazas sin corrección y con cada corrección
- Benjamini-Hochberg paso a paso: ordena los valores p de 20 pruebas, traza la recta i·q/m y mira cuál es el último que queda por debajo
- Contrastes a mano: arma coeficientes que sumen cero sobre seis barrios (por ejemplo, centro contra periferia) y mira la estimación, su error estándar y el intervalo de Scheffé que lo cubre

**Prácticas**

- Usa `statsmodels.stats.multicomp.pairwise_tukeyhsd` y `multipletests` con los métodos `bonferroni` y `fdr_bh` sobre los mismos valores p. Qué observar: el orden de exigencia de los tres métodos y cuántos descubrimientos deja cada uno

**La idea clave:** Cuantas más preguntas se hacen a los mismos datos, más exigente debe ser cada respuesta.

## Parte 3 · Cuando los supuestos fallan

Detectar y corregir lo que rompe el modelo: residuos raros, varianza que cambia, errores correlacionados y variables que se pisan.

### 07. Diagnóstico: residuos, puntos atípicos e influyentes

Leer los residuos para encontrar lo que el modelo no explica y los datos que lo dominan.

- Residuos crudos, estandarizados y estudentizados
- Gráficos de residuos y de residuos parciales
- No linealidad y transformaciones: logaritmo y Box-Cox
- No normalidad: el gráfico cuantil-cuantil y sus pruebas
- Puntos atípicos y apalancamiento: la diagonal de la matriz sombrero
- Puntos influyentes: la distancia de Cook y DFFITS
- Omitir una variable relevante: el sesgo que aparece, demostrado

**Laboratorios**

- Arrastra una mansión fuera de la nube y mira cómo cambian la recta, su apalancamiento y su distancia de Cook
- Mueve λ de Box-Cox sobre el precio y mira cómo el gráfico de residuos pasa de embudo a nube
- El sesgo por variable omitida: mueve la correlación entre el área y la variable olvidada y mira cómo el coeficiente del área se corre del valor real
- La galería de residuos: identifica en seis gráficos cuál muestra curvatura, embudo, un atípico o nada; el laboratorio revela el modelo que generó cada uno

**Prácticas**

- Con `statsmodels` usa `get_influence()` y `plot_regress_exog`, o `plot(lm)` en R, sobre los datos de viviendas. Qué observar: qué viviendas tienen apalancamiento alto pero poca influencia y cuáles cambian de verdad la recta

**La idea clave:** El modelo se juzga por sus residuos: lo que queda sin explicar dice qué supuesto falló.

### 08. Heterocedasticidad, autocorrelación y mínimos cuadrados generalizados

Cuando la varianza del error cambia o los errores se correlacionan, se pondera o se transforma.

- Varianza que crece con el precio: consecuencias para los errores estándar
- Pruebas: Goldfeld-Quandt, Breusch-Pagan y White
- Mínimos cuadrados ponderados y generalizados: el teorema de Aitken
- Errores estándar robustos de White
- Errores correlacionados en el tiempo: la prueba de Durbin-Watson
- MCG factibles: estimar la covarianza y volver a ajustar

**Laboratorios**

- El embudo: aumenta la heterocedasticidad y mira cómo los intervalos clásicos dejan de cubrir el 95 % y los robustos no
- Residuos ordenados por fecha de venta: mueve la autocorrelación y mira el estadístico de Durbin-Watson
- Breusch-Pagan paso a paso: regresa los residuos al cuadrado contra el área y mira el R² auxiliar convertirse en el estadístico nR² y su valor p
- Mínimos cuadrados ponderados: mueve el peso de cada vivienda según su varianza y mira cómo la recta deja de seguir a las mansiones

**Prácticas**

- Compara en `statsmodels` los errores estándar de `OLS` clásico, con `cov_type='HC3'` y de `WLS` con pesos conocidos. Qué observar: cuánto cambia el error estándar de la pendiente y cuál intervalo cubre bien en simulación

**La idea clave:** Si los errores no son iguales ni independientes, se transforma el modelo hasta que lo sean.

### 09. Multicolinealidad y la búsqueda de la mejor ecuación

Variables que dicen lo mismo inflan las varianzas, y elegir qué variables entran es otro problema de inferencia.

- Multicolinealidad: el plano mal apoyado
- Factor de inflación de la varianza y tolerancia
- Número de condición y valores propios de XᵀX
- Selección hacia adelante, hacia atrás y paso a paso
- Todas las regresiones posibles, el Cp de Mallows, AIC y BIC
- El precio de elegir con los mismos datos: la inferencia después de seleccionar
- Ridge y lasso como alternativa (a fondo están en Aprendizaje estadístico)

**Laboratorios**

- Acerca dos variables (área y número de habitaciones) hasta casi alinearlas y mira cómo la elipse de los coeficientes se vuelve una aguja
- Selección paso a paso en vivo: mira qué variable entra o sale en cada paso y cómo cambia el Cp de Mallows
- FIV y número de condición en vivo: mueve la correlación entre tres variables y mira los valores propios de XᵀX, el FIV de cada una y el número de condición
- El precio de elegir: simula con semilla fija datos sin ninguna variable relevante, quédate con las dos mejores y mira cuántas veces sus pruebas t salen significativas

**Prácticas**

- Calcula el VIF con `statsmodels.stats.outliers_influence.variance_inflation_factor` y corre `step` en R sobre las mismas variables. Qué observar: que las variables con VIF alto son las que la selección descarta o cambia de signo

**La idea clave:** Cuando dos variables cuentan la misma historia, los datos no pueden decir a cuál atribuirla.

## Parte 4 · Más allá del modelo clásico

El mismo marco con variables cualitativas, respuestas que no son normales, efectos aleatorios, superficies y varias respuestas a la vez.

### 10. Regresión con variables explicativas cualitativas

Barrios y categorías como variables indicadoras, interacciones y la prueba de Chow.

- Variables indicadoras y la trampa de las indicadoras
- Codificaciones: tratamiento, suma y Helmert
- Interacciones: pendientes distintas por grupo
- El análisis de la covarianza
- La prueba de Chow: ¿la misma ecuación para dos grupos?

**Laboratorios**

- Rectas paralelas o que se cruzan: activa la interacción barrio × área y mira cómo cambian las rectas de cada barrio
- Cambia la categoría de referencia y mira qué coeficientes cambian y cuáles predicciones no
- La trampa de las indicadoras: agrega una indicadora por barrio junto con el intercepto y mira cómo XᵀX pierde rango y los coeficientes dejan de ser únicos
- La prueba de Chow: separa las ventas antes y después de una fecha, ajusta una recta por grupo y una común, y mira la F que compara las dos situaciones

**Prácticas**

- Ajusta en `statsmodels` la fórmula `precio ~ area * C(barrio)` y compárala con el modelo sin interacción mediante `anova_lm`. Qué observar: que la prueba de la interacción es una prueba F de la hipótesis lineal general

**La idea clave:** Una categoría entra al modelo como un conjunto de indicadoras, y su efecto se prueba en bloque.

### 11. Regresión logística y modelos lineales generalizados

Cuando la respuesta es sí o no, o un conteo, el modelo lineal se aplica a una transformación de la media.

- Riesgo, riesgo relativo, ventaja y razón de ventajas
- El modelo logístico: la probabilidad de vender en tres meses
- Estimación por máxima verosimilitud y el algoritmo de mínimos cuadrados reponderados (IRLS)
- Pruebas de Wald y de razón de verosimilitudes
- La familia exponencial, la función de enlace y el modelo lineal generalizado de Nelder y Wedderburn
- Regresión de Poisson para conteos y la devianza
- Sobredispersión y separación perfecta

**Laboratorios**

- La curva logística: mueve β₀ y β₁ y mira cómo se desplaza y se empina sobre los puntos de 0 y 1
- IRLS paso a paso: mira cómo cada iteración repondera los datos y se acerca al máximo de la verosimilitud
- Separación perfecta: arrastra los puntos hasta que una recta los separe y mira cómo β₁ crece sin límite en cada iteración
- Riesgo relativo contra razón de ventajas: mueve las dos probabilidades de venta y mira cuándo los dos números se parecen y cuándo se alejan
- Sobredispersión: simula conteos de visitas con varianza mayor que la media y mira cómo la Poisson subestima los errores estándar frente a la cuasi-Poisson

**Prácticas**

- Ajusta la misma logística con `statsmodels.Logit`, con `glm(family = binomial)` en R y con tu propio IRLS de diez líneas en NumPy. Qué observar: que los tres coinciden y en cuántas iteraciones converge el tuyo

**La idea clave:** Un GLM es un modelo lineal para una transformación de la media, ajustado por máxima verosimilitud.

### 12. Modelos de efectos aleatorios y componentes de la varianza

Cuando los grupos son una muestra de muchos posibles, su efecto es una variable aleatoria con su propia varianza.

- Efectos fijos frente a aleatorios: barrios elegidos o barrios al azar
- El modelo de un factor aleatorio y la correlación intraclase
- Estimar componentes de la varianza: el método del análisis de la varianza
- Máxima verosimilitud y máxima verosimilitud restringida (REML)
- Modelos mixtos: efectos fijos y aleatorios juntos
- El estimador que se encoge hacia la media: los BLUP

**Laboratorios**

- Mueve la varianza entre barrios y dentro de ellos y mira cómo los efectos estimados se encogen hacia la media general
- Barrios con pocas ventas y con muchas: mira cuál se encoge más y por qué
- La correlación intraclase: mueve la proporción de varianza entre barrios y mira cómo la nube de pares de viviendas del mismo barrio se aprieta sobre la diagonal
- Un contraejemplo del método del análisis de la varianza: con poca varianza entre barrios, mira la componente estimada salir negativa en muchas simulaciones y cómo REML la deja en cero

**Prácticas**

- Ajusta un modelo con intercepto aleatorio por barrio con `statsmodels.MixedLM` o `lme4::lmer` en R. Qué observar: los dos componentes de la varianza, la correlación intraclase y cuánto se encogen los barrios con pocas viviendas

**La idea clave:** Un efecto aleatorio presta información entre grupos: los grupos con pocos datos se acercan a la media de todos.

### 13. Estimación paramétrica de superficies de regresión

Polinomios en dos variables para ajustar superficies curvas en R³, sin salir del modelo lineal.

- Lineal en los parámetros, no en las variables
- Superficies de primer y segundo orden en R³
- Formas cuadráticas y la naturaleza del punto estacionario: máximo, mínimo o silla
- Bases ortogonales y por qué conviene centrar
- Cuándo subir el grado y cuándo es sobreajuste

**Laboratorios**

- Una superficie cuadrática sobre la nube de puntos en 3D: mueve los coeficientes y mira cómo pasa de cuenco a silla
- Sube el grado del polinomio y mira el error en los datos de ajuste y en datos nuevos
- Análisis canónico paso a paso: diagonaliza la matriz de la forma cuadrática ajustada y mira los ejes de las curvas de nivel y el signo de cada valor propio
- Centrar o no centrar: ajusta el área y el área al cuadrado sin centrar y centradas, y mira la correlación entre las dos columnas y los errores estándar

**Prácticas**

- Con `numpy.polynomial` o `PolynomialFeatures` y `OLS`, ajusta una superficie cuadrática al precio en función del área y la edad y clasifica su punto estacionario con los valores propios de la matriz de segundo orden. Qué observar: que el signo de los valores propios dice el tipo de superficie

**La idea clave:** Una superficie curva es un modelo lineal en una base de polinomios, y su forma la decide una forma cuadrática.

### 14. El modelo lineal multivariante

Varias respuestas a la vez: la distribución de Wishart, la T² de Hotelling y las pruebas MANOVA.

- Una matriz de respuestas: precio de venta y precio de alquiler a la vez
- Estimación de los parámetros y de la matriz de covarianzas
- La distribución de Wishart
- La T² de Hotelling para una y dos medias vectoriales
- Pruebas de hipótesis: Wilks, Pillai, Hotelling-Lawley y Roy
- Por qué no basta con hacer una regresión por cada respuesta

**Laboratorios**

- Dos respuestas correlacionadas: mira cómo la región de confianza conjunta es una elipse y no el rectángulo de las dos pruebas separadas
- Muestra matrices de Wishart y mira la distribución de sus valores propios al cambiar n
- Wilks, Pillai, Hotelling-Lawley y Roy lado a lado: mueve los valores propios de E⁻¹H y mira cuándo coinciden las cuatro pruebas y cuándo la de Roy se adelanta
- La T² de Hotelling paso a paso: la diferencia de los vectores de medias de dos barrios, la covarianza combinada, la forma cuadrática y su conversión a una F

**Prácticas**

- Ajusta un MANOVA con `statsmodels.multivariate.manova.MANOVA` y con `manova` en R para dos respuestas y un factor. Qué observar: que las cuatro estadísticas suelen coincidir en la decisión y cuándo la de Roy se separa

**La idea clave:** Con varias respuestas correlacionadas, la incertidumbre es una elipse: probar cada una por separado ignora su forma.
