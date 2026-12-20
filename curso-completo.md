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

---

# El modelo de regresión lineal simple

*¿Cuánto sube el precio de una vivienda por cada metro cuadrado? Con 30 ventas de La Colina, la respuesta es una recta: la que hace mínima la suma de los cuadrados de los errores verticales. Este capítulo la deduce con las **ecuaciones normales**, muestra que su pendiente es la **correlación** escalada y que su **R²** es el cuadrado de esa correlación, estima la varianza del error, construye intervalos y pruebas $t$ para los coeficientes, las **bandas** de confianza y de predicción, la inferencia sobre la correlación con la **z de Fisher** y la primera mirada a los **residuos**. Empieza por la pregunta de Galton: por qué los hijos de padres muy altos son, en promedio, menos altos que sus padres.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este curso usa la máxima verosimilitud, los intervalos y las pruebas de [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/temario.html), y las distribuciones $\chi^2$, $t$ y $F$ de [Probabilidad](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html). Este primer capítulo trabaja con una sola variable explicativa y con sumas: todo lo que aquí se hace a mano, el [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) lo hace con matrices y lo lee como una proyección.

## De Galton a hoy: la regresión hacia la media

> **Imagínalo así.** Un jugador de baloncesto anota 40 puntos en un partido, muy por encima de su promedio de 22. En el siguiente partido lo más probable es que anote menos de 40, sin que haya empeorado: el 40 tenía una parte de talento y otra de suerte, y la suerte no se repite. La predicción razonable para el siguiente partido queda entre 22 y 40, más cerca de 22 cuanto más pese la suerte. Esa es toda la idea de la regresión hacia la media.

Francis Galton midió en 1886 la estatura de 928 hijos adultos y la de sus padres (el promedio del padre y la madre). Encontró que los hijos de padres muy altos eran altos, pero menos que sus padres, y que los hijos de padres muy bajos eran bajos, pero menos que sus padres. Lo llamó *regression towards mediocrity*, «regresión hacia la mediocridad», en el sentido de «hacia el promedio». El nombre se quedó para todo el método: hoy **regresión** (*regression*) es cualquier modelo de la media de una variable en función de otras, aunque nada regrese.

La explicación no es biológica, es estadística. Si las estaturas del padre $X$ y del hijo $Y$ tienen las dos media $\mu$, la misma desviación $\sigma$ y correlación $\rho$, y son normales bivariadas, la media del hijo dado el padre es ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html))

$$
E(Y\mid X=x)=\mu+\rho\,(x-\mu).\tag{1.1}
$$

Un padre a dos desviaciones sobre la media tiene hijos, en promedio, a $2\rho$ desviaciones. Con $\mu=170$ cm, $\sigma=7$ cm y $\rho=0{,}5$, un padre de 184 cm tiene hijos de 177 cm en promedio: la mitad del camino de vuelta. Y la dispersión de los hijos no se achica: sigue siendo 7 cm, porque a los hijos que regresan se suman otros que se alejan por su propia cuenta.

*Diagrama: **La elipse de Galton y sus dos rectas.** Las curvas de nivel de la normal bivariada de las estaturas (media 170 cm, desviación 7, $\rho=0{,}5$) son elipses inclinadas a lo largo de la diagonal punteada «hijo = padre». La recta de regresión del hijo sobre el padre (naranja) pasa por los puntos de tangencia verticales y tiene pendiente $\rho=0{,}5$, más plana que la diagonal; la del padre sobre el hijo (verde), más empinada. Un padre de 184 cm tiene hijos de 177 cm en promedio.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-1))

> **Laboratorio interactivo: La regresión hacia la media de Galton: mueve la correlación entre la estatura de padres e hijos y mira cómo los hijos de padres extremos caen más cerca del promedio**
>
> Mueve $\rho$ entre 0 y 1 y el umbral desde el que un padre es «alto». Con semilla 2026 se simulan 1000 pares de estaturas (media 170 cm, desviación 7 cm en las dos generaciones). La lectura da la estatura media de los padres seleccionados, la de sus hijos y la que predice [(1.1)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-galton). Marca «Mirar al revés» y comprueba que los padres de los hijos altos también regresan hacia el promedio.
>
> Los datos son simulados con semilla: una normal bivariada con las dos estaturas de media 170 cm y desviación 7 cm, la misma en las dos generaciones. Nadie se encoge: la dispersión de los hijos es igual a la de los padres.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-lab-3

La regresión hacia la media aparece donde hay selección por un valor extremo: los pacientes que entran a un ensayo porque su presión estaba alta ese día; las tiendas que se premian por un trimestre excepcional; las viviendas que se tasan justo después de una venta récord. Olvidarla lleva a atribuir a un tratamiento la mejora que habría ocurrido sola.

**Definición 1.1** (modelo de regresión lineal simple). Se observan pares $(x_i,Y_i)$, $i=1,\dots,n$, con los $x_i$ fijos (no todos iguales) y

$$
Y_i=\beta_0+\beta_1x_i+\varepsilon_i,\tag{1.2}
$$

donde los errores cumplen $E\varepsilon_i=0$, $\operatorname{Var}\varepsilon_i=\sigma^2$ y $\operatorname{Cov}(\varepsilon_i,\varepsilon_j)=0$ para $i\ne j$. El **intercepto** (*intercept*) $\beta_0$, la **pendiente** (*slope*) $\beta_1$ y la **varianza del error** $\sigma^2$ son desconocidos. Para los intervalos y las pruebas se agrega que los $\varepsilon_i$ son normales: $\varepsilon_i\sim N(0,\sigma^2)$ independientes.

Los $x_i$ se tratan como fijos aunque en las viviendas sean tan aleatorios como los precios: todo el análisis es **condicional** a las áreas observadas. Si $(X,Y)$ es normal bivariada, el modelo condicional es exactamente [(1.2)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-modelo) con $\beta_1=\rho\,\sigma_Y/\sigma_X$, como en Galton.

**Observación 1.2** (Las viviendas). El curso entero usa los mismos datos, ficticios: las 1000 ventas que registró una inmobiliaria entre el 1 de enero de 2023 y el 31 de diciembre de 2024 en una ciudad con seis barrios (Centro, El Parque, La Colina, Los Pinos, San Rafael y El Puerto), con la fecha, el área en m², las habitaciones, la edad, el precio en **miles de dólares**, el alquiler de una vivienda comparable, si se vendió en tres meses y sus visitas del primer mes. Los genera con semilla fija el programa `viviendas.py` de la práctica de este capítulo. Aquí se usan 30 ventas de La Colina: área media 100,1 m² (desviación 35,63) y precio medio 128,19 mil (desviación 45,13).

## El método de mínimos cuadrados y las ecuaciones normales

¿Qué recta describe mejor los 30 puntos? Hay muchas respuestas razonables: la que minimiza la suma de las distancias verticales en valor absoluto, la de las distancias perpendiculares, la que pasa por las medianas de dos grupos. Adrien-Marie Legendre publicó en 1805 la que se impuso, y Carl Friedrich Gauss, en 1809, la justificó con la distribución normal: minimizar la suma de los **cuadrados** de los errores verticales. Hoy se llama **mínimos cuadrados ordinarios** (*ordinary least squares*, OLS; en español también MCO).

**Definición 1.3** (estimador de mínimos cuadrados). Los **estimadores de mínimos cuadrados** (*least squares estimators*) $\hat\beta_0,\hat\beta_1$ son los valores $(a,b)$ que minimizan

$$
Q(a,b)=\sum_{i=1}^n\bigl(y_i-a-bx_i\bigr)^2 .
$$

Con ellos, el **valor ajustado** (*fitted value*) es $\hat y_i=\hat\beta_0+\hat\beta_1x_i$ y el **residuo** (*residual*) es $e_i=y_i-\hat y_i$. La **suma de cuadrados de los errores** (*error sum of squares*, SCE) es $\text{SCE}=\sum e_i^2=Q(\hat\beta_0,\hat\beta_1)$.

Con $\bar x$, $\bar y$ las medias, se escriben $S_{xx}=\sum(x_i-\bar x)^2$, $S_{xy}=\sum(x_i-\bar x)(y_i-\bar y)$ y $S_{yy}=\sum(y_i-\bar y)^2$.

**Teorema 1.4** (ecuaciones normales). Si $S_{xx}>0$, el mínimo de $Q$ es único y se alcanza en

$$
\hat\beta_1=\frac{S_{xy}}{S_{xx}},\qquad \hat\beta_0=\bar y-\hat\beta_1\bar x,\tag{1.3}
$$

la única solución de las **ecuaciones normales** (*normal equations*) $\sum e_i=0$ y $\sum x_ie_i=0$.

Las derivadas parciales de $Q$ igualadas a cero dan las dos ecuaciones; para ver que el punto crítico es el mínimo global, sin segundas derivadas, se completa el cuadrado.

**Demostración · [Teorema 1.4](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-normales).** **Ecuaciones.** $\partial Q/\partial a=-2\sum(y_i-a-bx_i)$ y $\partial Q/\partial b=-2\sum x_i(y_i-a-bx_i)$. Igualarlas a cero es pedir $\sum e_i=0$ y $\sum x_ie_i=0$. La primera da $a=\bar y-b\bar x$; al restarle a la segunda $\bar x$ veces la primera, $\sum(x_i-\bar x)(y_i-a-bx_i)=0$, y con $a=\bar y-b\bar x$ queda $\sum(x_i-\bar x)\bigl((y_i-\bar y)-b(x_i-\bar x)\bigr)=S_{xy}-bS_{xx}=0$. Como $S_{xx}>0$, la solución es única y es [(1.3)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-mc).

**Mínimo global.** Para cualquier $(a,b)$, escribe $y_i-a-bx_i=e_i-c-(b-\hat\beta_1)(x_i-\bar x)$, con $c=a+b\bar x-\bar y$ (se comprueba sumando: $\hat y_i=\bar y+\hat\beta_1(x_i-\bar x)$). Al elevar al cuadrado y sumar, los productos cruzados son $-2c\sum e_i$, $-2(b-\hat\beta_1)\sum(x_i-\bar x)e_i$ y $2c(b-\hat\beta_1)\sum(x_i-\bar x)$, y los tres valen cero por las ecuaciones normales y porque $\sum(x_i-\bar x)=0$. Queda

$$
Q(a,b)=\text{SCE}+n\,c^2+S_{xx}\,(b-\hat\beta_1)^2,\tag{1.4}
$$

que es mayor que SCE salvo si $c=0$ y $b=\hat\beta_1$, es decir, salvo en $(\hat\beta_0,\hat\beta_1)$. $\blacksquare$

∎

La identidad [(1.4)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-exceso) dice más que el teorema: cualquier otra recta paga dos multas, una por no pasar por el centro $(\bar x,\bar y)$ y otra por tener la pendiente equivocada. Y que la recta pase por el centro es la primera ecuación normal.

**Ejemplo 1.5** (la recta de La Colina). Con las 30 viviendas, $\bar x=100{,}1$, $\bar y=128{,}19$, $S_{xx}=36\,816{,}7$ y $S_{xy}=36\,835{,}84$. Entonces $\hat\beta_1=36\,835{,}84/36\,816{,}7=1{,}0005$ y $\hat\beta_0=128{,}19-1{,}0005\cdot100{,}1=28{,}035$:

$$
\widehat{\text{precio}}=28{,}035+1{,}0005\cdot\text{área}.
$$

Cada metro cuadrado más se asocia con unos 1000 dólares más de precio. El intercepto, 28 mil dólares por una vivienda de 0 m², no tiene sentido físico: ninguna vivienda tiene menos de 57 m², y la recta solo describe el rango observado. La suma de cuadrados mínima es $\text{SCE}=22\,210{,}7$.

*Diagrama: **La recta y lo que se minimiza.** Las 30 viviendas de La Colina con la recta $\hat y=28{,}035+1{,}0005\,x$. Cada vivienda tiene un segmento vertical hasta la recta, su residuo: naranja si está por encima, azul si está por debajo. La recta pasa por la cruz $(\bar x,\bar y)=(100{,}1;\,128{,}19)$. La suma de los cuadrados de esos segmentos, 22 210,7, es la menor posible.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-2))

*Diagrama: **El cálculo, paso a paso.** De arriba abajo: los 30 pares; las medias; las sumas centradas $S_{xx}$ y $S_{xy}$; la pendiente como su cociente; el intercepto con la media; los residuos. A la derecha, la comprobación de las ecuaciones normales ($\sum e_i=0$, $\sum x_ie_i=0$); a la izquierda, la otra ruta para la pendiente, con la correlación, y la varianza residual.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-3))

> **Laboratorio interactivo: Arrastra los puntos del gráfico precio contra área y mira la recta, los residuos al cuadrado y la suma que se minimiza**
>
> Las 30 viviendas de La Colina con su recta de mínimos cuadrados y un cuadrado por vivienda cuyo lado es su residuo. Arrastra cualquier punto y mira cómo se recalculan la recta, la suma SCE y la correlación. La lectura comprueba en vivo las dos ecuaciones normales. Lleva la vivienda de 188 m² a 60 mil y compara con mover la misma distancia una de 100 m².
>
> Arrastra cualquier punto (con el ratón o el dedo). La recta se recalcula sola: es la que hace mínima la suma de las áreas de los cuadrados. Prueba mover un punto del centro y uno del extremo derecho la misma distancia.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-lab-1

> **Laboratorio interactivo: Predice la recta: arrastra tu propia recta sobre la nube de precio contra área, y luego revela la de mínimos cuadrados y compara las dos sumas de cuadrados**
>
> Mueve las dos manijas de tu recta hasta donde creas que va la mejor. Solo al pulsar «Revelar» aparecen la recta de mínimos cuadrados, las dos sumas de cuadrados y la descomposición [(1.4)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-exceso) de tu exceso en las dos multas: no pasar por el centro y tener otra pendiente.
>
> Arrastra las dos manijas (a 60 m² y a 180 m²) hasta donde creas que pasa la mejor recta. Cuando estés conforme, pulsa «Revelar»: aparecen la recta de mínimos cuadrados y las dos sumas de cuadrados. Después puedes seguir moviendo la tuya y ver su suma en vivo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-lab-4

## Pendiente, correlación y el coeficiente de determinación

La pendiente $S_{xy}/S_{xx}$ depende de las unidades: en dólares por m² vale 1000; en miles de dólares por pie cuadrado, otra cosa. La correlación no.

**Proposición 1.6** (la pendiente es la correlación escalada). Con $r=S_{xy}/\sqrt{S_{xx}S_{yy}}$ el coeficiente de correlación de Pearson y $s_x,s_y$ las desviaciones típicas muestrales,

$$
\hat\beta_1=r\,\frac{s_y}{s_x},\qquad\text{y}\qquad \frac{\hat y-\bar y}{s_y}=r\,\frac{x-\bar x}{s_x}.\tag{1.5}
$$

En unidades estándar, la recta tiene pendiente $r$.

**Demostración · [Proposición 1.6](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-pendiente-r).** $s_x=\sqrt{S_{xx}/(n-1)}$ y $s_y=\sqrt{S_{yy}/(n-1)}$, así que $r\,s_y/s_x=\dfrac{S_{xy}}{\sqrt{S_{xx}S_{yy}}}\sqrt{\dfrac{S_{yy}}{S_{xx}}}=\dfrac{S_{xy}}{S_{xx}}=\hat\beta_1$. La segunda fórmula es $\hat y=\bar y+\hat\beta_1(x-\bar x)$ dividida por $s_y$. $\blacksquare$

∎

Como $|r|\le1$, en unidades estándar la recta es más plana que la diagonal: una vivienda a una desviación de área sobre la media se predice a $r=0{,}79$ desviaciones de precio sobre la media. Es la regresión de Galton, con viviendas. Y no es simétrica: la regresión del área sobre el precio tiene pendiente $r\,s_x/s_y$, y despejada como precio contra área queda más empinada que la recta de las desviaciones ($s_y/s_x=1{,}267$), que a su vez es más empinada que la del precio sobre el área. Las tres pasan por el centro.

*Diagrama: **Tres rectas por el mismo centro.** Las 30 viviendas con la regresión del precio sobre el área (pendiente 1,0005, naranja), la recta de las desviaciones ($s_y/s_x=1{,}2666$, gris a trazos) y la regresión del área sobre el precio, $\hat x=20{,}16+0{,}6236\,y$, que despejada tiene pendiente 1,6035 (verde). La correlación 0,79 achica la primera y agranda la tercera respecto de la del medio.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-4))

¿Cuánto de la variación del precio «explica» el área? La respuesta sale de partir cada desviación en dos.

**Proposición 1.7** (descomposición de la suma de cuadrados y R² = r²). Con la **suma de cuadrados total** (*total sum of squares*, SCT) $\text{SCT}=S_{yy}=\sum(y_i-\bar y)^2$ y la **de la regresión** (*regression sum of squares*, SCR) $\text{SCR}=\sum(\hat y_i-\bar y)^2$,

$$
\text{SCT}=\text{SCR}+\text{SCE},\qquad R^2=\frac{\text{SCR}}{\text{SCT}}=1-\frac{\text{SCE}}{\text{SCT}}=r^2 .\tag{1.6}
$$

**Demostración · [Proposición 1.7](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-descomp).** $y_i-\bar y=(\hat y_i-\bar y)+e_i$. Al elevar y sumar, el término cruzado es $2\sum(\hat y_i-\bar y)e_i=2\hat\beta_1\sum(x_i-\bar x)e_i=2\hat\beta_1\bigl(\sum x_ie_i-\bar x\sum e_i\bigr)=0$ por las ecuaciones normales. Además $\hat y_i-\bar y=\hat\beta_1(x_i-\bar x)$, así que $\text{SCR}=\hat\beta_1^2S_{xx}=S_{xy}^2/S_{xx}$ y $\text{SCR}/\text{SCT}=S_{xy}^2/(S_{xx}S_{yy})=r^2$. $\blacksquare$

∎

El **coeficiente de determinación** (*coefficient of determination*) $R^2$ es la fracción de la suma de cuadrados total que recoge la recta. Con La Colina, $r=0{,}7899$, $\text{SCT}=59\,065{,}7$, $\text{SCR}=36\,855{,}0$ y $R^2=0{,}624$: el área da cuenta del 62 % de la variación del precio en esas 30 ventas. Con las 1000 viviendas la recta es $\hat y=3{,}70+1{,}2968\,x$ con $R^2=0{,}642$. El [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) lee [(1.6)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-sct) como el teorema de Pitágoras y muestra cómo se engaña el $R^2$ cuando se agregan variables.

*Diagrama: **Una desviación partida en dos.** La vivienda de 146 m² y 218,6 mil está 90,41 por encima de la media $\bar y=128{,}19$ (verde). La recta explica 45,92 de esa distancia ($\hat y_i-\bar y$, azul) y quedan 44,49 de residuo (naranja). A la derecha, las mismas partes sumadas al cuadrado sobre las 30 viviendas: $59\,065{,}7=36\,855{,}0+22\,210{,}7$, y $R^2=0{,}624$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-5))

## Estimación de la varianza del error

Hasta aquí todo fue geometría de 30 puntos. Para decir cuánto se equivocaría la recta con otras 30 ventas hace falta el modelo [(1.2)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-modelo): los $Y_i$ son aleatorios y los estimadores también.

**Proposición 1.8** (media y varianza de los estimadores). Bajo [(1.2)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-modelo), $\hat\beta_0$ y $\hat\beta_1$ son insesgados y

$$
\operatorname{Var}\hat\beta_1=\frac{\sigma^2}{S_{xx}},\qquad \operatorname{Var}\hat\beta_0=\sigma^2\Bigl(\frac1n+\frac{\bar x^2}{S_{xx}}\Bigr),\qquad \operatorname{Cov}(\hat\beta_0,\hat\beta_1)=-\frac{\bar x\,\sigma^2}{S_{xx}}.\tag{1.7}
$$

**Demostración · [Proposición 1.8](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-momentos).** Como $\sum(x_i-\bar x)\bar Y=0$, $\hat\beta_1=\sum c_iY_i$ con $c_i=(x_i-\bar x)/S_{xx}$, y los pesos cumplen $\sum c_i=0$, $\sum c_ix_i=1$ y $\sum c_i^2=1/S_{xx}$. Entonces $E\hat\beta_1=\sum c_i(\beta_0+\beta_1x_i)=\beta_1$ y, por la falta de correlación de los errores, $\operatorname{Var}\hat\beta_1=\sigma^2\sum c_i^2=\sigma^2/S_{xx}$. También $\operatorname{Cov}(\bar Y,\hat\beta_1)=\sigma^2\sum\frac1nc_i=0$. Luego $E\hat\beta_0=E\bar Y-\bar xE\hat\beta_1=\beta_0+\beta_1\bar x-\bar x\beta_1=\beta_0$, $\operatorname{Var}\hat\beta_0=\operatorname{Var}\bar Y+\bar x^2\operatorname{Var}\hat\beta_1=\sigma^2/n+\bar x^2\sigma^2/S_{xx}$ y $\operatorname{Cov}(\hat\beta_0,\hat\beta_1)=\operatorname{Cov}(\bar Y,\hat\beta_1)-\bar x\operatorname{Var}\hat\beta_1=-\bar x\sigma^2/S_{xx}$. $\blacksquare$

∎

La varianza de la pendiente baja con $S_{xx}$: áreas muy dispersas fijan mejor la pendiente, como una tabla apoyada en dos puntos lejanos se tambalea menos. Falta estimar $\sigma^2$. La idea natural, el promedio de los $e_i^2$, se queda corta: los residuos son más chicos que los errores porque la recta se acomodó a los datos, y se acomodó con dos parámetros.

**Teorema 1.9** (la varianza residual es insesgada). Bajo [(1.2)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-modelo), $E\,\text{SCE}=(n-2)\sigma^2$; por lo tanto $s^2=\text{SCE}/(n-2)$ es un estimador insesgado de $\sigma^2$.

**Demostración · [Teorema 1.9](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-sce).** Por [(1.6)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-sct) y la demostración de [Proposición 1.7](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-descomp), $\text{SCE}=S_{YY}-\hat\beta_1^2S_{xx}$. Para el primer término, $Y_i-\bar Y=\beta_1(x_i-\bar x)+(\varepsilon_i-\bar\varepsilon)$, así que $E\,S_{YY}=\beta_1^2S_{xx}+E\sum(\varepsilon_i-\bar\varepsilon)^2=\beta_1^2S_{xx}+(n-1)\sigma^2$ (el término cruzado tiene media 0 y $\sum(\varepsilon_i-\bar\varepsilon)^2$ tiene media $(n-1)\sigma^2$, como la varianza muestral). Para el segundo, $E\hat\beta_1^2=\operatorname{Var}\hat\beta_1+\beta_1^2=\sigma^2/S_{xx}+\beta_1^2$. Restando, $E\,\text{SCE}=(n-1)\sigma^2-\sigma^2=(n-2)\sigma^2$. $\blacksquare$

∎

Con La Colina, $s^2=22\,210{,}7/28=793{,}2$ y $s=28{,}165$ mil dólares: la recta se equivoca típicamente en unos 28 mil dólares por vivienda. Los **errores estándar** (*standard errors*, EE) salen de [(1.7)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-var) con $s$ en lugar de $\sigma$: $\text{EE}(\hat\beta_1)=s/\sqrt{S_{xx}}=28{,}165/191{,}9=0{,}147$ y $\text{EE}(\hat\beta_0)=s\sqrt{1/30+100{,}1^2/36\,816{,}7}=15{,}567$. El [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) hace lo mismo en forma matricial para cualquier número de variables.

## Intervalos y pruebas para la pendiente y el intercepto

Para pasar de errores estándar a intervalos hace falta la distribución, y ahí entra la normalidad de los errores.

**Teorema 1.10** (las t de los coeficientes). Si los $\varepsilon_i$ son $N(0,\sigma^2)$ independientes, $\text{SCE}/\sigma^2\sim\chi^2_{n-2}$, es independiente de $(\hat\beta_0,\hat\beta_1)$, y

$$
T_j=\frac{\hat\beta_j-\beta_j}{\text{EE}(\hat\beta_j)}\sim t_{n-2},\qquad j=0,1 .\tag{1.8}
$$

La idea: $\hat\beta_j$ es una combinación lineal de normales, luego normal, con la media y la varianza de [Proposición 1.8](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-momentos); el vector de residuos es la proyección del error sobre un subespacio de dimensión $n-2$ perpendicular al que contiene la información de $\hat\beta$, y proyecciones de una normal sobre subespacios perpendiculares son independientes, con la norma al cuadrado $\sigma^2\chi^2$. La demostración completa, para cualquier número de variables, es el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) y las leyes de $\hat\beta$ y $s^2$ del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html); aquí se usa el resultado. Con él, $T_j$ es una normal estándar dividida por la raíz de una $\chi^2_{n-2}$ independiente sobre sus grados de libertad: una $t_{n-2}$ ([Probabilidad, cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)).

Invertir [(1.8)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-t) da los intervalos $\hat\beta_j\pm t_{n-2;\alpha/2}\,\text{EE}(\hat\beta_j)$, y la prueba de $H_0:\beta_1=0$ («el área no se asocia con el precio») rechaza si $|T_1|>t_{n-2;\alpha/2}$.

**Ejemplo 1.11** (la pendiente de La Colina). Con 28 grados de libertad, $t_{28;0{,}025}=2{,}048$. La pendiente tiene $t=1{,}0005/0{,}147=6{,}816$, valor p $2{,}1\cdot10^{-7}$, e intervalo al 95 % $(0{,}700;\,1{,}301)$: cada m² vale entre 700 y 1300 dólares. El intercepto tiene $t=28{,}035/15{,}567=1{,}801$, valor p $0{,}082$, e intervalo $(-3{,}85;\,59{,}92)$, que contiene el cero: los datos no descartan una recta por el origen, pero eso habla de una zona sin datos.

*Diagrama: **Dónde caen las dos t.** La densidad $t_{28}$ con las colas más allá de $\pm2{,}048$ sombreadas (área 0,05). El estadístico de la pendiente, 6,816, cae lejísimos; el del intercepto, 1,801, dentro de la zona de no rechazo.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-6))

En la regresión simple, la prueba $F$ de la tabla de análisis de la varianza, $F=\text{SCR}/(\text{SCE}/(n-2))$, no es otra prueba: como $\text{SCR}=\hat\beta_1^2S_{xx}$ y $s^2=\text{SCE}/(n-2)$, $F=\hat\beta_1^2S_{xx}/s^2=T_1^2$. Con La Colina, $F=46{,}46=6{,}816^2$. La $F$ de muchas restricciones es del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html).

### Práctica (en la terminal): La misma recta con NumPy, con statsmodels y con R

Vas a crear la carpeta de prácticas del curso, `modelos-lineales`, con su entorno virtual y el programa que genera las 1000 viviendas, y a ajustar la recta de La Colina de tres maneras. Necesitas Python 3.10 o más reciente. Todas las prácticas del curso usan esta carpeta; estos comandos la crean e instalan NumPy, SciPy, pandas, statsmodels y Matplotlib.

```
# Windows
mkdir $HOME\modelos-lineales
cd $HOME\modelos-lineales
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas statsmodels matplotlib

# macOS y Linux
mkdir -p ~/modelos-lineales
cd ~/modelos-lineales
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas statsmodels matplotlib
```

1. Guarda este programa como `viviendas.py` dentro de `modelos-lineales`. Es el que generó los datos del curso; los demás capítulos lo importan.

```
"""Las 1000 viviendas del curso «Modelos lineales» (datos ficticios, semilla fija 2026).

Uso:  python viviendas.py            -> escribe viviendas.csv junto al script
      from viviendas import cargar   -> DataFrame de pandas con las 1000 viviendas

Columnas:
  fecha       día de la venta, contado desde el 1 de enero de 2023 (0 a 729)
  barrio      Centro, El Parque, La Colina, Los Pinos, San Rafael o El Puerto
  area        metros cuadrados construidos
  habitaciones
  edad        años de construida
  precio      precio de venta, en miles de dólares
  alquiler    alquiler mensual de una vivienda comparable, en dólares
  vendida     1 si se vendió en los primeros tres meses de publicada, 0 si no
  visitas     visitas que recibió en el primer mes
"""
from pathlib import Path

import numpy as np
import pandas as pd

BARRIOS = ["Centro", "El Parque", "La Colina", "Los Pinos", "San Rafael", "El Puerto"]
PESOS = [0.26, 0.22, 0.18, 0.16, 0.12, 0.06]        # cuántas ventas tiene cada barrio
EFECTO = [0.25, 0.15, 0.05, 0.00, -0.10, -0.20]     # efecto del barrio en el log del precio

def cargar(n=1000, semilla=2026):
    rng = np.random.default_rng(semilla)
    fecha = np.sort(rng.integers(0, 730, n))
    b = rng.choice(6, size=n, p=PESOS)
    area = np.clip(np.round(np.exp(rng.normal(4.65, 0.35, n))), 35, 420)
    habitaciones = np.clip(np.round(area / 38 + rng.normal(0, 0.6, n)), 1, 7)
    edad = np.clip(np.round(rng.gamma(2.0, 11.0, n)), 0, 80)
    # El mercado sube 5 % al año y tiene rachas: un componente AR(1) en el orden de las fechas.
    racha = np.zeros(n)
    for i in range(1, n):
        racha[i] = 0.6 * racha[i - 1] + rng.normal(0, 0.06)
    media = (4.05 + 0.0068 * area + 0.03 * habitaciones - 0.0045 * edad
             + np.array(EFECTO)[b] + 0.05 * fecha / 365 + racha)
    error = rng.normal(0, 0.15, n)
    log_precio = media + error
    precio = np.round(np.exp(log_precio), 1)
    # El alquiler sigue al precio, con un error que se correlaciona con el del precio.
    log_alquiler = media + np.log(1000) - 5.35 + 0.6 * error + rng.normal(0, 0.08, n)
    alquiler = np.round(np.exp(log_alquiler), -1)
    eta = 1.2 - 0.012 * precio + 0.010 * area - 0.015 * edad
    vendida = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(int)
    media_visitas = np.exp(2.0 - 0.004 * precio + 0.006 * area)
    visitas = rng.negative_binomial(4, 4 / (4 + media_visitas))   # varianza mayor que la media
    return pd.DataFrame({
        "fecha": fecha, "barrio": np.array(BARRIOS)[b], "area": area.astype(int),
        "habitaciones": habitaciones.astype(int), "edad": edad.astype(int), "precio": precio,
        "alquiler": alquiler.astype(int), "vendida": vendida, "visitas": visitas,
    })

if __name__ == "__main__":
    datos = cargar()
    datos.to_csv(Path(__file__).with_name("viviendas.csv"), index=False)
    print(datos.describe().round(2))
```

2. Ejecútalo una vez: escribe `viviendas.csv` (lo usa R) y muestra un resumen de las columnas.

```
python viviendas.py
```

3. Guarda este programa como `recta_colina.py`.

```
"""La recta del precio contra el área en las 30 viviendas de La Colina, de tres maneras.

Uso: python recta_colina.py   (en la carpeta modelos-lineales, junto a viviendas.py)
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
from viviendas import cargar

d = cargar()
COLINA = [18, 56, 72, 91, 115, 131, 133, 232, 244, 269, 273, 355, 466, 489, 516,
          541, 553, 582, 605, 626, 670, 677, 724, 725, 758, 785, 861, 864, 873, 914]
m = d.iloc[COLINA]
x = m["area"].to_numpy(dtype=float)     # metros cuadrados
y = m["precio"].to_numpy()              # miles de dólares

# 1. NumPy: solo los coeficientes (el de mayor grado primero)
pendiente, intercepto = np.polyfit(x, y, 1)
print(f"numpy.polyfit:  intercepto {intercepto:.4f}   pendiente {pendiente:.4f}")

# 2. Con las fórmulas del capítulo
sxx = np.sum((x - x.mean()) ** 2)
sxy = np.sum((x - x.mean()) * (y - y.mean()))
b1 = sxy / sxx
b0 = y.mean() - b1 * x.mean()
print(f"a mano:         intercepto {b0:.4f}   pendiente {b1:.4f}   (Sxx {sxx:.1f}, Sxy {sxy:.2f})")

# 3. statsmodels: coeficientes, errores estándar, pruebas t e intervalos
X = sm.add_constant(x)                  # la columna de unos para el intercepto
ajuste = sm.OLS(y, X).fit()
print(ajuste.summary(xname=["intercepto", "area"], yname="precio"))
nueva = np.array([[1.0, 100.0], [1.0, 150.0], [1.0, 200.0]])
print(ajuste.get_prediction(nueva).summary_frame(alpha=0.05).round(2))

orden = np.argsort(x)
bandas = ajuste.get_prediction(X[orden]).summary_frame(alpha=0.05)
plt.scatter(x, y, label="30 viviendas de La Colina")
plt.plot(x[orden], ajuste.fittedvalues[orden], color="k", label="recta de mínimos cuadrados")
plt.fill_between(x[orden], bandas["mean_ci_lower"], bandas["mean_ci_upper"], alpha=0.3, label="banda de confianza 95 %")
plt.plot(x[orden], bandas["obs_ci_lower"], "--", color="gray", label="banda de predicción 95 %")
plt.plot(x[orden], bandas["obs_ci_upper"], "--", color="gray")
plt.xlabel("área (m²)")
plt.ylabel("precio (miles de dólares)")
plt.legend()
plt.tight_layout()
plt.savefig("recta_colina.png", dpi=120)
plt.show()
```

4. Ejecútalo:

```
python recta_colina.py
```

5. Ahora en R. Guarda este guion como `recta_colina.R` en la misma carpeta y córrelo con R instalado (`Rscript recta_colina.R`) o, sin instalar nada, en [webR](https://webr.r-wasm.org/latest/): sube `viviendas.csv` con el panel de archivos, pega el guion en el editor y ejecútalo.

```
# La recta del precio contra el área en las 30 viviendas de La Colina, con lm.
d <- read.csv("viviendas.csv")
colina <- c(18, 56, 72, 91, 115, 131, 133, 232, 244, 269, 273, 355, 466, 489, 516,
            541, 553, 582, 605, 626, 670, 677, 724, 725, 758, 785, 861, 864, 873, 914) + 1
m <- d[colina, ]
ajuste <- lm(precio ~ area, data = m)
print(summary(ajuste))
print(confint(ajuste))
nueva <- data.frame(area = c(100, 150, 200))
print(predict(ajuste, nueva, interval = "confidence"))
print(predict(ajuste, nueva, interval = "prediction"))
print(cor.test(m$area, m$precio))
```

**Qué observar:** que los coeficientes coinciden en las tres herramientas: intercepto 28,0346 y pendiente 1,0005 con `numpy.polyfit`, con las fórmulas ($S_{xx}=36\,816{,}7$, $S_{xy}=36\,835{,}84$), con `statsmodels.OLS` y con `lm` (R suma 1 a los índices porque cuenta desde 1). Solo `statsmodels` y R dan los errores estándar (15,567 y 0,147), las $t$ (1,801 y 6,816), los valores p (0,082 y $2{,}1\cdot10^{-7}$), $R^2=0{,}624$ y $F=46{,}46$; `summary_frame` y `predict` dan las bandas a 100 m², (117,55; 138,62) y (69,44; 186,73), y `cor.test` da $r=0{,}7899$ con el intervalo de Fisher (0,6006; 0,8954). `statsmodels` además informa la asimetría de los residuos, 1,458, y Jarque-Bera con valor p 0,00012.

## Banda de confianza para la recta y banda de predicción para una vivienda nueva

Hay dos preguntas distintas en «¿cuánto vale una vivienda de 150 m² en La Colina?». Una es por el **precio medio** de todas las viviendas de 150 m², el punto de la recta $\beta_0+\beta_1x_0$. La otra es por el precio de **una** vivienda concreta, $Y_0=\beta_0+\beta_1x_0+\varepsilon_0$, que trae su propio error.

**Proposición 1.12** (varianzas de la media estimada y del error de predicción). Sea $\hat Y_0=\hat\beta_0+\hat\beta_1x_0$ y $Y_0$ una observación nueva en $x_0$, independiente de las $n$ anteriores. Entonces

$$
\operatorname{Var}\hat Y_0=\sigma^2\Bigl(\frac1n+\frac{(x_0-\bar x)^2}{S_{xx}}\Bigr),\qquad \operatorname{Var}(Y_0-\hat Y_0)=\sigma^2\Bigl(1+\frac1n+\frac{(x_0-\bar x)^2}{S_{xx}}\Bigr).\tag{1.9}
$$

Con errores normales, $\hat Y_0\pm t_{n-2;\alpha/2}\,s\sqrt{1/n+(x_0-\bar x)^2/S_{xx}}$ es un intervalo de confianza para la media en $x_0$, y $\hat Y_0\pm t_{n-2;\alpha/2}\,s\sqrt{1+1/n+(x_0-\bar x)^2/S_{xx}}$ es un **intervalo de predicción** (*prediction interval*) para $Y_0$.

**Demostración · [Proposición 1.12](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-bandas).** $\hat Y_0=\bar Y+\hat\beta_1(x_0-\bar x)$, y en la demostración de [Proposición 1.8](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-momentos) se vio que $\operatorname{Cov}(\bar Y,\hat\beta_1)=0$; luego $\operatorname{Var}\hat Y_0=\sigma^2/n+(x_0-\bar x)^2\sigma^2/S_{xx}$. Como $Y_0$ es independiente de $\hat Y_0$, $\operatorname{Var}(Y_0-\hat Y_0)=\sigma^2+\operatorname{Var}\hat Y_0$. Para los intervalos: $\hat Y_0-E\hat Y_0$ y $Y_0-\hat Y_0$ son normales de media 0 (combinaciones lineales de normales independientes) e independientes de SCE, porque $\hat Y_0$ es función de $(\hat\beta_0,\hat\beta_1)$ y $\varepsilon_0$ es independiente de todo; divididas por su desviación estimada con $s$ son $t_{n-2}$ por [Teorema 1.10](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-t). $\blacksquare$

∎

Al mover $x_0$ se obtienen dos **bandas** (*bands*). La de confianza es más angosta en $\bar x$ y se abre como una hipérbola, porque un error en la pendiente pesa más lejos del centro. La de predicción tiene el sumando 1, que no depende de $n$: con infinitas viviendas, la de confianza se cierra sobre la recta y la de predicción se queda en $\pm z_{\alpha/2}\,\sigma$, porque ningún volumen de datos adivina el error propio de una vivienda.

**Ejemplo 1.13** (tres viviendas nuevas)

| área | $\hat y_0$ | media al 95 % | vivienda nueva al 95 % |
|---|---|---|---|
| 100 m² | 128,09 | (117,55; 138,62) | (69,44; 186,73) |
| 150 m² | 178,11 | (159,78; 196,44) | (117,58; 238,65) |
| 200 m² | 228,14 | (196,31; 259,97) | (162,25; 294,03) |

A 100 m², casi en $\bar x$, la media se conoce con $\pm10{,}5$ mil y una vivienda con $\pm58{,}6$. A 200 m² hay que extrapolar: la mayor de las 30 tiene 188 m², y la banda supone que la recta sigue valiendo.

*Diagrama: **Las dos bandas al 95 %.** Las 30 viviendas con la recta, la banda de confianza sombreada (angosta en $\bar x=100{,}1$ y abierta en los extremos) y la de predicción entre líneas punteadas, casi paralelas a la recta y mucho más anchas. A la derecha, los dos intervalos a 100 y a 200 m².* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-7))

> **Laboratorio interactivo: La banda de confianza y la de predicción: mueve el área de una vivienda nueva y mira por qué la segunda nunca se angosta del todo**
>
> Mueve el área $x_0$ entre 30 y 320 m², el nivel de confianza y un factor que simula tener $k$ veces las 30 viviendas (mismas áreas, misma dispersión). La gráfica dibuja las dos bandas y los dos intervalos en $x_0$; la lectura da sus semianchos y el límite $z\,s$ al que tiende la predicción. Fuera de 57 a 188 m² avisa que estás extrapolando.
>
> Con «veces las 30 viviendas» imagina que repites el mismo estudio con k veces más casas, con las mismas áreas y la misma dispersión s = 28,165. La banda de confianza se angosta hacia la recta; la de predicción se detiene en un ancho mínimo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-lab-2

Las bandas de [(1.9)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-bandas) valen punto por punto: con 95 % de confianza **en cada** $x_0$, no en todos a la vez. Una banda para toda la recta a la vez, la de Working y Hotelling (1929), cambia $t_{n-2;\alpha/2}$ por $\sqrt{2F_{2,n-2;\alpha}}$; es un caso del método de Scheffé del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html).

## Inferencia sobre el coeficiente de correlación: la transformación z de Fisher

A veces la pregunta no es la pendiente sino la fuerza de la asociación: ¿cuán correlacionados están el área y el precio en la población de ventas? Ahora los dos son aleatorios: $(X_i,Y_i)$ son pares normales bivariados con correlación $\rho$, y $r$ es su estimador.

Para $H_0:\rho=0$ no hace falta nada nuevo. Condicionado a los $x_i$, $\rho=0$ equivale a $\beta_1=0$, y la $t$ de la pendiente se escribe con $r$:

$$
T_1=\frac{\hat\beta_1}{\text{EE}(\hat\beta_1)}=\frac{r\sqrt{n-2}}{\sqrt{1-r^2}},\tag{1.10}
$$

porque $T_1^2=F=\dfrac{\text{SCR}}{\text{SCE}/(n-2)}=\dfrac{(n-2)R^2}{1-R^2}$ y $R^2=r^2$. Como su distribución bajo $H_0$ es $t_{n-2}$ condicionada a cualquier valor de los $x_i$, también lo es sin condicionar. Con La Colina, $0{,}7899\sqrt{28}/\sqrt{1-0{,}624}=6{,}816$, la misma $t$.

Para $\rho\ne0$ la distribución de $r$ es incómoda: Ronald Fisher la encontró en 1915 y es asimétrica, con la cola larga hacia el cero, tanto más cuanto más cerca de $\pm1$ esté $\rho$, y su varianza depende de $\rho$. En 1921 propuso transformarla.

**Teorema 1.14** (la z de Fisher). Si $(X_i,Y_i)$ son normales bivariados independientes con correlación $|\rho|<1$, entonces $\sqrt n\,(r-\rho)\xrightarrow{d}N\bigl(0,(1-\rho^2)^2\bigr)$, y la transformación

$$
z=\operatorname{atanh} r=\tfrac12\log\frac{1+r}{1-r}\tag{1.11}
$$

cumple $\sqrt n\,(z-\operatorname{atanh}\rho)\xrightarrow{d}N(0,1)$: su varianza límite ya no depende de $\rho$.

La primera parte se enuncia: es el teorema central del límite aplicado a las medias de $X_iY_i$, $X_i^2$, $Y_i^2$ y el método delta ([Probabilidades avanzadas, cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html)); la cuenta del cuarto momento de la normal bivariada da $(1-\rho^2)^2$. La segunda parte es la búsqueda de una transformación que **estabilice la varianza** (*variance-stabilizing transformation*), y se demuestra.

**Demostración · [Teorema 1.14](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-fisher).** Por el método delta, si $\sqrt n(r-\rho)\xrightarrow{d}N(0,v(\rho))$ y $g$ es derivable en $\rho$, entonces $\sqrt n\bigl(g(r)-g(\rho)\bigr)\xrightarrow{d}N\bigl(0,g'(\rho)^2v(\rho)\bigr)$. Para que la varianza límite sea 1 para todo $\rho$ hace falta $g'(\rho)=1/\sqrt{v(\rho)}=1/(1-\rho^2)$. Integrando con $g(0)=0$, por fracciones simples $\frac1{1-\rho^2}=\frac12\bigl(\frac1{1+\rho}+\frac1{1-\rho}\bigr)$, sale $g(\rho)=\frac12\log\frac{1+\rho}{1-\rho}=\operatorname{atanh}\rho$. $\blacksquare$

∎

En muestras finitas Fisher mostró que $\operatorname{Var}z\approx1/(n-3)$ es mejor que $1/n$, y es lo que se usa. El intervalo para $\rho$ se arma en la escala $z$, donde es simétrico, y se devuelve con $\tanh$:

$$
\Bigl(\tanh\bigl(z-z_{\alpha/2}/\sqrt{n-3}\bigr),\ \tanh\bigl(z+z_{\alpha/2}/\sqrt{n-3}\bigr)\Bigr).
$$

**Ejemplo 1.15** (la correlación en La Colina). $r=0{,}7899$ da $z=1{,}0712$, y $1{,}96/\sqrt{27}=0{,}377$. En la escala $z$, $(0{,}694;\,1{,}448)$; de vuelta, $(0{,}601;\,0{,}895)$. El intervalo es asimétrico alrededor de 0,79: 0,19 hacia abajo y 0,11 hacia arriba, porque $r$ no puede pasar de 1. Para $H_0:\rho=0{,}5$, $(1{,}0712-\operatorname{atanh}0{,}5)\sqrt{27}=(1{,}0712-0{,}5493)\cdot5{,}196=2{,}71$, con valor p bilateral $0{,}0067$: la asociación es más fuerte que 0,5.

*Diagrama: **La z estira lo que r amontona.** La curva $z=\operatorname{atanh}r$ entre $-0{,}99$ y $0{,}99$: casi una recta cerca del cero y vertical cerca de $\pm1$. La correlación 0,790 va a $z=1{,}071$; el intervalo simétrico $(0{,}694;\,1{,}448)$ del eje vertical vuelve por la curva al intervalo asimétrico $(0{,}601;\,0{,}895)$ del eje horizontal.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-8))

> **Laboratorio interactivo: La z de Fisher: mueve ρ y n y mira cómo la distribución de r se tuerce cerca de ±1 y cómo la transformación la vuelve simétrica**
>
> Con semilla 2026 se simulan 20 000 muestras de $n$ pares normales con correlación $\rho$. A la izquierda, el histograma de $r$ con su densidad exacta; a la derecha, el de $z=\operatorname{atanh}r$ con la normal $N(\operatorname{atanh}\rho,\,1/(n-3))$. La lectura compara medias, desviaciones y asimetrías con las fórmulas, y la cobertura del intervalo de Fisher con la del intervalo ingenuo $r\pm1{,}96(1-r^2)/\sqrt n$.
>
> Cada muestra son n pares de una normal bivariada con correlación ρ (semilla en la lectura). Se simulan 20 000 muestras por tandas; las gráficas se completan en un instante.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-lab-5

La $z$ también compara dos correlaciones independientes: $(z_1-z_2)/\sqrt{1/(n_1-3)+1/(n_2-3)}$ es aproximadamente normal estándar si $\rho_1=\rho_2$. Y una advertencia: todo esto supone normalidad bivariada; con colas pesadas la varianza de $r$ cambia y conviene el *bootstrap* de [Inferencia, cap. 12](https://aaramirez.github.io/mate-inferencia/12-remuestreo.html).

## Los residuos: la primera mirada a los supuestos

Las $t$, las bandas y la $z$ se apoyan en supuestos: la media es lineal en $x$, la varianza es constante, los errores no se correlacionan y, para los intervalos exactos, son normales. Los errores no se ven, pero los residuos son su mejor retrato.

**Proposición 1.16** (propiedades de los residuos). Con intercepto, $\sum e_i=0$, $\sum x_ie_i=0$ y $\sum\hat y_ie_i=0$. Bajo [(1.2)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-modelo), $Ee_i=0$ y

$$
\operatorname{Var}e_i=\sigma^2\bigl(1-h_{ii}\bigr),\qquad h_{ii}=\frac1n+\frac{(x_i-\bar x)^2}{S_{xx}},\tag{1.12}
$$

con $\sum_ih_{ii}=2$.

**Demostración · [Proposición 1.16](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#glm01-residuos).** Las dos primeras son las ecuaciones normales, y la tercera sale de ellas porque $\hat y_i=\hat\beta_0+\hat\beta_1x_i$. Para la varianza, $e_i=Y_i-\hat Y_i$ con $\hat Y_i=\bar Y+\hat\beta_1(x_i-\bar x)=\sum_j\bigl(\frac1n+(x_i-\bar x)c_j\bigr)Y_j$, de modo que $\operatorname{Cov}(Y_i,\hat Y_i)=\sigma^2\bigl(\frac1n+(x_i-\bar x)c_i\bigr)=\sigma^2h_{ii}$ y $\operatorname{Var}\hat Y_i=\sigma^2h_{ii}$ por [(1.9)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-bandas) con $x_0=x_i$. Entonces $\operatorname{Var}e_i=\sigma^2-2\sigma^2h_{ii}+\sigma^2h_{ii}=\sigma^2(1-h_{ii})$, y $Ee_i=E Y_i-E\hat Y_i=0$ porque $\hat Y_i$ es insesgado. Por último, $\sum h_{ii}=1+S_{xx}/S_{xx}=2$. $\blacksquare$

∎

Dos consecuencias. Los residuos no son independientes (suman cero) ni tienen la misma varianza: los de viviendas lejos de $\bar x$, con $h_{ii}$ grande, varían **menos**, porque la recta se acerca a ellas. En La Colina la de 188 m² tiene $h_{ii}=0{,}243$, la mayor. Y que $\sum h_{ii}=2$, el número de parámetros, no es casualidad: es la traza de la matriz sombrero del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html). El [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) estandariza los residuos con [(1.12)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-hii) y mide la influencia de cada punto.

El gráfico básico es el de los residuos contra los valores ajustados (o contra $x$): sin patrón si los supuestos valen. Con La Colina no se ve curva ni embudo, pero hay un punto que se sale: la vivienda de 129 m² vendida en 248,9 mil, con residuo 91,8, más de $3s$. Los residuos tienen asimetría 1,46 y la prueba de Shapiro-Wilk da $p=0{,}0035$: no son normales. Sin esa vivienda la pendiente baja a 0,924, $R^2$ sube a 0,698 y la asimetría baja a 0,92. Un solo dato mueve la pendiente un 8 %.

*Diagrama: **Los residuos de La Colina.** Residuos contra área, con el cero y las líneas $\pm2s=\pm56{,}3$. Uno solo se sale, el de la vivienda de 129 m² y 248,9 mil (residuo 91,8). A la derecha, la pendiente y el $R^2$ con y sin esa vivienda, y la prueba de normalidad de los residuos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-9))

¿Qué hacer con esa vivienda? No borrarla por incómoda: puede ser un error de registro (se revisa) o una vivienda que el área sola no describe (una remodelación, una vista, un terreno grande). Con las 1000 viviendas, el [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) agrega habitaciones, edad y barrio, y modela el logaritmo del precio, que vuelve casi simétricos los residuos.

*Diagrama: **Antes de creerle a los intervalos.** Un diagrama de decisión sobre el gráfico de residuos. ¿Curva? Falta un término o una transformación (caps. 7 y 13). ¿Embudo? Varianza no constante: logaritmo o ponderar (cap. 8). ¿Rachas al ordenar por fecha? Errores correlacionados (cap. 8). ¿Un punto aislado? Revisar el dato y medir su influencia (cap. 7). ¿Cuantiles torcidos con $n$ chico? Intervalos aproximados. Si no hay nada de eso, los intervalos y pruebas $t$ del capítulo valen.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#01-diagrama-10))

> **En la práctica.** **La recta en el software y en el mercado.** `numpy.polyfit` y `numpy.linalg.lstsq` dan solo coeficientes; `statsmodels` (`OLS`, `get_prediction`) y R (`lm`, `predict`, `confint`, `cor.test`) dan además errores estándar, pruebas, bandas y el intervalo de Fisher; `scipy.stats.linregress` da pendiente, intercepto, $r$ y el valor p de la pendiente; las hojas de cálculo tienen `PENDIENTE`, `INTERSECCION.EJE` y `ESTIMACION.LINEAL`. Los portales inmobiliarios y los bancos que tasan viviendas usan **modelos de valuación automática** (*automated valuation models*), que empiezan como regresiones del precio contra el área y otras características (modelos **hedónicos**); los índices de precios de vivienda tipo Case-Shiller comparan ventas repetidas de la misma casa para aislar el cambio del mercado. Y la regresión hacia la media es la razón por la que los ensayos clínicos y las pruebas A/B comparan con un grupo de control, en lugar de comparar el antes y el después de los seleccionados por un valor extremo.

## Ejercicios

**Ejercicio 1.1** ★☆☆. Con las 30 viviendas, $r=0{,}7899$, $s_x=35{,}63$ y $s_y=45{,}13$. Calcula la pendiente con [(1.5)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-pendiente-r) y el intercepto con las medias $100{,}1$ y $128{,}19$.

**Pista.** La recta pasa por $(\bar x,\bar y)$.

**Solución.** $\hat\beta_1=0{,}7899\cdot45{,}13/35{,}63=1{,}0005$ y $\hat\beta_0=128{,}19-1{,}0005\cdot100{,}1=28{,}04$.

**Ejercicio 1.2** ★☆☆. Calcula el intervalo al 95 % para el precio medio y el de predicción de una vivienda de 60 m² en La Colina. ¿Por qué el segundo baja de 30 mil?

**Pista.** $\hat y_0=28{,}035+1{,}0005\cdot60$; usa [(1.9)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-bandas) con $s=28{,}165$, $S_{xx}=36\,816{,}7$ y $t_{28;0{,}025}=2{,}048$.

**Solución.** $\hat y_0=88{,}07$; $\text{EE}=28{,}165\sqrt{1/30+40{,}1^2/36\,816{,}7}=7{,}82$; media $(72{,}06;\,104{,}08)$; nueva vivienda $88{,}07\pm2{,}048\cdot28{,}165\sqrt{1+0{,}0770}=(28{,}19;\,147{,}94)$. El intervalo de predicción supone errores normales simétricos con la misma varianza en todo el rango; con precios, que no bajan de cero y se dispersan más cuanto más altos, ese límite inferior es poco creíble. El logaritmo del precio del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) lo corrige.

**Ejercicio 1.3** ★★☆. Ajusta la recta por el origen, $Y_i=\beta x_i+\varepsilon_i$, por mínimos cuadrados. Demuestra que $\hat\beta=\sum x_iy_i/\sum x_i^2$ y muestra con La Colina que sus residuos no suman cero.

**Pista.** Ahora hay una sola ecuación normal, $\sum x_ie_i=0$. Con las 30 viviendas, $\hat\beta=1{,}2500$.

**Solución.** $Q(b)=\sum(y_i-bx_i)^2$ tiene $Q'(b)=-2\sum x_i(y_i-bx_i)=0$ en $\hat\beta=\sum x_iy_i/\sum x_i^2$, y $Q''=2\sum x_i^2>0$. Con La Colina $\hat\beta=1{,}2500$ y $\sum e_i=91{,}77\ne0$: sin intercepto no hay ecuación $\sum e_i=0$, la recta no pasa por $(\bar x,\bar y)$ y la descomposición [(1.6)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-sct) deja de valer (su SCE, 24 783,4, es mayor que 22 210,7).

**Ejercicio 1.4** ★★☆. Demuestra que en la regresión simple $F=T_1^2$ y que $T_1=r\sqrt{n-2}/\sqrt{1-r^2}$.

**Pista.** $\text{SCR}=\hat\beta_1^2S_{xx}$ y $\text{EE}(\hat\beta_1)^2=s^2/S_{xx}$.

**Solución.** $T_1^2=\hat\beta_1^2S_{xx}/s^2=\text{SCR}/(\text{SCE}/(n-2))=F$. Dividiendo arriba y abajo por SCT, $F=(n-2)R^2/(1-R^2)=(n-2)r^2/(1-r^2)$, y $T_1$ tiene el signo de $\hat\beta_1$, que es el de $r$.

**Ejercicio 1.5** ★★☆. Demuestra que la pendiente de la regresión de $x$ sobre $y$ es $r\,s_x/s_y$, que el producto de las dos pendientes es $r^2$ y que las dos rectas coinciden si y solo si $|r|=1$. Compruébalo con La Colina.

**Pista.** Intercambia los papeles de $x$ y $y$ en [(1.5)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-pendiente-r). Para comparar, escribe las dos rectas como $y$ en función de $x$.

**Solución.** Por simetría, la pendiente de $x$ sobre $y$ es $S_{xy}/S_{yy}=r\,s_x/s_y$, y el producto con $r\,s_y/s_x$ es $r^2$. Despejada, la segunda recta tiene pendiente $s_y/(r\,s_x)$ en el plano $(x,y)$; las dos pasan por el centro, así que coinciden si y solo si $r\,s_y/s_x=s_y/(r\,s_x)$, o sea $r^2=1$. Con La Colina, $0{,}6236\cdot1{,}0005=0{,}624=r^2$.

**Ejercicio 1.6** ★★☆. ¿Dónde es más angosto el intervalo de predicción de La Colina y cuánto mide allí? ¿Por qué ni con $S_{xx}$ enorme se baja de $2\cdot2{,}048\cdot s$?

**Pista.** El término $(x_0-\bar x)^2/S_{xx}$ es mínimo en $\bar x$.

**Solución.** En $x_0=\bar x=100{,}1$: semiancho $2{,}048\cdot28{,}165\sqrt{1+1/30}=58{,}65$, ancho 117,3. El sumando 1 de [(1.9)](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html#eq:glm01-bandas) es la varianza del error propio de la vivienda nueva, que no depende de los datos usados para ajustar; los otros dos se pueden hacer chicos con más datos, ese no.

**Ejercicio 1.7** ★★★. La correlación entre área y precio en las 69 ventas de El Puerto es 0,8033. ¿Difiere de la de las 30 de La Colina, 0,7899? Usa la $z$ de Fisher.

**Pista.** $z_1=\operatorname{atanh}0{,}7899$, $z_2=\operatorname{atanh}0{,}8033$ y el error estándar de la diferencia es $\sqrt{1/27+1/66}$.

**Solución.** $z_1=1{,}0712$, $z_2=1{,}1078$, diferencia $-0{,}0366$, error estándar $0{,}2283$, estadístico $-0{,}160$ y valor p $0{,}873$: no hay evidencia de que la fuerza de la asociación difiera entre los dos barrios.

**Ejercicio 1.8** ★★★. Demuestra que, con intercepto, la correlación entre los residuos y los valores ajustados es cero, pero la correlación entre los residuos y los $y_i$ es $\sqrt{1-R^2}$. ¿Qué gráfico de residuos conviene, entonces?

**Pista.** Usa $\sum e_i=0$, $\sum\hat y_ie_i=0$ y $\sum y_ie_i=\sum e_i^2$.

**Solución.** $\sum(\hat y_i-\bar y)e_i=0$ da correlación nula con los ajustados. Con los $y_i$: $\sum(y_i-\bar y)e_i=\sum e_i^2=\text{SCE}$, y la correlación es $\text{SCE}/\sqrt{\text{SCT}\cdot\text{SCE}}=\sqrt{\text{SCE}/\text{SCT}}=\sqrt{1-R^2}$. En La Colina, $0{,}613$. Un gráfico de residuos contra $y_i$ muestra siempre una tendencia creciente aunque el modelo sea perfecto; por eso se grafican contra $\hat y_i$ o contra $x_i$.

**Ejercicio 1.9** ★★★. Demuestra que $\hat\beta_1$ es, entre todos los estimadores lineales insesgados $\sum a_iY_i$ de $\beta_1$, el de menor varianza (la versión simple de Gauss-Markov).

**Pista.** Insesgado para todo $\beta_0,\beta_1$ obliga a $\sum a_i=0$ y $\sum a_ix_i=1$. Escribe $a_i=c_i+d_i$ con $c_i=(x_i-\bar x)/S_{xx}$.

**Solución.** Las condiciones valen para $a$ y para $c$, así que $\sum d_i=0$ y $\sum d_ix_i=0$, y entonces $\sum c_id_i=\sum d_i(x_i-\bar x)/S_{xx}=0$. Luego $\operatorname{Var}\sum a_iY_i=\sigma^2\sum(c_i+d_i)^2=\sigma^2\bigl(\sum c_i^2+\sum d_i^2\bigr)\ge\sigma^2/S_{xx}$, con igualdad solo si todos los $d_i=0$. La versión general es el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html).

## Con la IA

### Prompt para la IA: Otra regresión hacia la media

```
Dame tres situaciones reales en las que alguien atribuyó a una intervención la mejora que explica la regresión hacia la media (por ejemplo, multas de tránsito en las esquinas con más accidentes del año anterior). Para cada una, yo propondré cómo diseñar la comparación con un grupo de control; corrígeme sin darme la respuesta primero.
```

### Prompt para la IA: Revisa mi demostración de E SCE = (n − 2)σ²

```
Te voy a pasar mi demostración de que la suma de cuadrados de los residuos de la regresión simple tiene media $(n-2)\sigma^2$. Señala el primer paso donde uso algo que no está justificado (la falta de correlación de los errores, la identidad $\text{SCE}=S_{YY}-\hat\beta_1^2S_{xx}$ o la varianza de $\hat\beta_1$), sin darme la demostración correcta.
```

## La idea clave

Mínimos cuadrados elige, entre todas las rectas, la que hace mínima la suma de los cuadrados de los errores verticales; las ecuaciones normales dicen que esa recta deja residuos que suman cero y no se correlacionan con $x$. Su pendiente es la correlación en unidades estándar, y por eso los extremos regresan hacia la media; su $R^2$ es el cuadrado de la correlación. Con errores normales, la varianza residual $s^2$ con $n-2$ grados de libertad da las $t$ de los coeficientes, la banda de confianza para la recta, que se cierra con los datos, y la de predicción, que no; la $z$ de Fisher hace simétrica la inferencia sobre $\rho$. Los residuos dicen si todo eso se puede creer. **La recta de mínimos cuadrados pasa por el centro de los datos y su pendiente es la correlación escalada.**

## Pruébate

### Pruébate

- **¿Por qué los hijos de padres muy altos son, en promedio, menos altos que sus padres, si la dispersión de las estaturas no cambia?**
  Respuesta: Porque la correlación es menor que 1: la media del hijo está a $\rho$ veces la distancia del padre a la media, y la dispersión se mantiene con los hijos que se alejan por su cuenta.
- **¿Qué dicen las dos ecuaciones normales sobre los residuos?**
  Respuesta: Que suman cero y que su suma ponderada por $x_i$ es cero: no tienen correlación con $x$.
- **¿Por qué SCE se divide por $n-2$ y no por $n$?**
  Respuesta: Porque la recta se ajustó con dos parámetros y los residuos son más chicos que los errores; $E\,\text{SCE}=(n-2)\sigma^2$.
- **¿Qué diferencia hay entre la banda de confianza y la de predicción?**
  Respuesta: La primera es para la media en $x_0$ y se cierra con más datos; la segunda es para una observación nueva y suma la varianza $\sigma^2$ de su propio error.
- **¿Para qué sirve la $z$ de Fisher?**
  Respuesta: Para que la distribución de la correlación muestral sea casi normal con varianza $1/(n-3)$ que no depende de $\rho$, y armar intervalos y pruebas para $\rho$.
- **¿Por qué no hay que graficar los residuos contra $y_i$?**
  Respuesta: Porque su correlación con $y_i$ es $\sqrt{1-R^2}$ aunque el modelo sea correcto; contra $\hat y_i$ es cero.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la regresión de Deming o de errores en las variables, y qué le pasa a la pendiente de mínimos cuadrados cuando el área se mide con error?
   Pista: busca «regression dilution attenuation bias errors-in-variables».
2. ¿Qué recta da la regresión por mínima desviación absoluta (la mediana en lugar de la media) y por qué es menos sensible a la vivienda de 248,9 mil?
   Pista: busca «least absolute deviations regression robustness».
3. ¿Qué es la recta de Theil-Sen y cómo se calcula con las pendientes de todos los pares de puntos?
   Pista: busca «Theil-Sen estimator breakdown point».
4. ¿Por qué la correlación de Spearman o la tau de Kendall miden asociación sin suponer una recta?
   Pista: busca «Spearman rank correlation monotonic relationship».
5. ¿Qué es la paradoja de Simpson y cómo puede cambiar de signo una pendiente al separar por barrios?
   Pista: busca «Simpson's paradox regression confounding».

## Para saber más

### Para saber más

- [Regression toward the mean](https://en.wikipedia.org/wiki/Regression_toward_the_mean) · la historia de Galton y los ejemplos clásicos, en inglés
- [Galton (1886), Regression towards mediocrity in hereditary stature](https://galton.org/essays/1880-1889/galton-1886-jaigi-regression-stature.pdf) · el artículo original, en inglés
- [Simple linear regression](https://en.wikipedia.org/wiki/Simple_linear_regression) · fórmulas, intervalos y bandas, en inglés
- [Fisher transformation](https://en.wikipedia.org/wiki/Fisher_transformation) · la z de Fisher, su varianza y sus usos, en inglés
- [statsmodels: OLS](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.OLS.html) · la regresión por mínimos cuadrados en Python, en inglés
- [R: lm](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html) · la función de R para modelos lineales, en inglés

---

# El modelo lineal general como proyección ortogonal

*Con una sola variable, la recta de mínimos cuadrados se dibuja en el plano. Con el área, las habitaciones, la edad y el barrio a la vez ya no hay dibujo, pero hay algo mejor: una geometría. Los 1000 precios forman un vector de ℝ¹⁰⁰⁰, las variables generan un subespacio, y ajustar el modelo es **proyectar** ese vector sobre el subespacio. De esa sola idea salen las **ecuaciones normales**, la **matriz sombrero**, la descomposición **SCT = SCR + SCE**, el **R²** y su versión **ajustada**, las **correlaciones parciales** y el teorema de **Frisch-Waugh-Lovell**, que dice qué significa de verdad «manteniendo lo demás constante».*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) ajustó una recta a las 30 viviendas de La Colina. Aquí entran todas las variables a la vez, y el cálculo, que con dos coeficientes se hacía a mano, se vuelve álgebra lineal. Se usan el producto interno y las proyecciones ortogonales de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html) y, para el caso sin rango completo, la pseudoinversa del [cap. 13 de ese curso](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html). Todo este capítulo es geometría y álgebra: no usa ninguna distribución. Las propiedades estadísticas de los estimadores son del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) y las distribuciones de las sumas de cuadrados, del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).

## La matriz de diseño y el modelo Y = Xβ + ε

> **Imagínalo así.** A mediodía, con el sol justo encima, la sombra de un palo inclinado cae sobre el piso. La sombra es el punto del piso más cercano a la punta del palo, y la línea que une la punta con su sombra es vertical: perpendicular al piso. Ajustar un modelo lineal es lo mismo. El palo es el vector de los precios; el piso, todo lo que se puede escribir con las variables; la sombra, los valores ajustados, y la línea vertical, los residuos.

**Observación 2.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias que registró una inmobiliaria de la ciudad entre 2023 y 2024 (las genera `viviendas.py`, del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html)), y a veces las 30 de La Colina del capítulo anterior. El **modelo de referencia** del curso explica el logaritmo del precio con el área, las habitaciones, la edad y el barrio, con Los Pinos como barrio de referencia.

Escribe, para cada vivienda $i=1,\dots,n$, $y_i=\beta_0+\beta_1x_{i1}+\dots+\beta_{p-1}x_{i,p-1}+\varepsilon_i$. Las $n$ ecuaciones juntas son una sola ecuación entre vectores.

**Definición 2.2** (modelo lineal general). El **modelo lineal general** (*general linear model*) es

$$
Y=X\beta+\varepsilon,\tag{2.1}
$$

donde $Y\in\mathbb R^n$ es el vector de respuestas; $X$, la **matriz de diseño** (*design matrix*), es una matriz conocida de $n\times p$ con rango $p$, cuya primera columna es el vector de unos $\mathbf 1$ si el modelo tiene término constante; $\beta=(\beta_0,\dots,\beta_{p-1})^\top$ son los parámetros desconocidos, y el error $\varepsilon$ cumple $E\varepsilon=0$ y $\operatorname{Var}\varepsilon=\sigma^2I_n$. El número $p$ cuenta la columna de unos.

«Lineal» quiere decir lineal en $\beta$, no en las variables. Las columnas de $X$ pueden ser el área, su cuadrado, un logaritmo o una **variable indicadora** (*dummy variable*), que vale 1 si la vivienda está en un barrio y 0 si no. El modelo de referencia tiene $p=9$ columnas: la de unos, área, habitaciones, edad y cinco indicadoras de barrio; Los Pinos no lleva la suya y queda como referencia. Las codificaciones de un factor y sus trampas son del [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html).

*Diagrama: **La matriz de diseño del modelo de referencia.** Cinco de sus 1000 filas: la columna de unos, las tres variables numéricas y las cinco indicadoras, con el 1 de cada vivienda coloreado en la columna de su barrio. La vivienda de Los Pinos tiene las cinco en cero. A la derecha, el vector $y$ de los logaritmos de los precios. Si se agregara la indicadora de Los Pinos, las seis sumarían la columna de unos y $X$ perdería rango.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-1))

**Ejemplo 2.3** (el modelo de referencia). Con $Y=\log(\text{precio})$, el ajuste del modelo de referencia da, entre otros, área $0{,}007162$, edad $-0{,}0046$ y Centro $0{,}2606$. Como $e^{0{,}007162}-1=0{,}0072$, cada metro cuadrado más sube el precio un 0,72 %, **comparando viviendas con las mismas habitaciones, la misma edad y el mismo barrio**. La sección de Frisch-Waugh-Lovell dice qué quiere decir exactamente esa frase.

El rango $p$ es lo que permite separar los efectos: si una columna fuera combinación lineal de otras, dos vectores $\beta$ distintos darían el mismo $X\beta$ y los datos no podrían distinguirlos. Se dice entonces que $\beta$ no es **identificable** (*identifiable*).

## Mínimos cuadrados como proyección: las ecuaciones normales y la matriz sombrero

El **espacio columna** $\operatorname{col}(X)=\{Xb:b\in\mathbb R^p\}$ es un subespacio de $\mathbb R^n$ de dimensión $p$: el «piso» de la analogía. Cada $b$ da unos valores ajustados $Xb$, un punto del piso.

**Definición 2.4** (estimador de mínimos cuadrados). El **estimador de mínimos cuadrados ordinarios** (*ordinary least squares*, MCO u OLS) es el $\hat\beta$ que minimiza $S(b)=\|y-Xb\|^2=\sum_i(y_i-x_i^\top b)^2$. Los **valores ajustados** son $\hat y=X\hat\beta$ y los **residuos**, $e=y-\hat y$.

Buscar el $b$ que minimiza $\|y-Xb\|$ es buscar el punto de $\operatorname{col}(X)$ más cercano a $y$. El teorema de la proyección de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html) dice que ese punto existe, es único y es el único punto $\hat y$ del subespacio con $y-\hat y$ perpendicular al subespacio. Aquí se demuestra de nuevo con matrices, porque la cuenta da la fórmula.

**Teorema 2.5** (ecuaciones normales). Si $X$ tiene rango $p$, la matriz $X^\top X$ es invertible y el único minimizador de $S$ es

$$
\hat\beta=(X^\top X)^{-1}X^\top y,\tag{2.2}
$$

la única solución de las **ecuaciones normales** (*normal equations*) $X^\top X\hat\beta=X^\top y$, que equivalen a $X^\top e=0$. Además, $\hat y=X\hat\beta$ es la proyección ortogonal de $y$ sobre $\operatorname{col}(X)$.

La idea: si los residuos son perpendiculares al piso, moverse dentro del piso solo agrega un cateto y alarga la hipotenusa.

**Demostración · [Teorema 2.5](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-normales).** **$X^\top X$ es invertible.** Si $X^\top Xv=0$, entonces $0=v^\top X^\top Xv=\|Xv\|^2$, así que $Xv=0$, y como las columnas de $X$ son linealmente independientes (rango $p$), $v=0$.

**Mínimo.** Sea $\hat\beta$ la solución de $X^\top X\hat\beta=X^\top y$, de modo que $X^\top(y-X\hat\beta)=0$. Para cualquier $b$,

$$
y-Xb=(y-X\hat\beta)+X(\hat\beta-b),
$$

y el producto cruzado vale $2(\hat\beta-b)^\top X^\top(y-X\hat\beta)=0$. Por eso

$$
S(b)=S(\hat\beta)+\|X(\hat\beta-b)\|^2\ \ge\ S(\hat\beta),\tag{2.3}
$$

con igualdad si y solo si $X(\hat\beta-b)=0$, es decir, $b=\hat\beta$ por el rango.

**Proyección.** $\hat y=X\hat\beta\in\operatorname{col}(X)$, y $X^\top e=0$ dice que $e$ es ortogonal a cada columna de $X$, luego a todo $\operatorname{col}(X)$. Un punto del subespacio cuyo residuo es ortogonal al subespacio es, por definición, la proyección ortogonal. $\blacksquare$

∎

Las ecuaciones normales también salen de derivar: $\nabla S(b)=-2X^\top(y-Xb)$ se anula en $\hat\beta$, y la matriz de segundas derivadas, $2X^\top X$, es definida positiva. La demostración de arriba es mejor porque da el mínimo global sin cálculo y muestra el triángulo rectángulo.

*Diagrama: **La sombra de $y$.** El plano $\operatorname{col}(X)$ generado por $\mathbf 1$ y el vector de áreas; el vector $y$ de precios sale del plano; su proyección $\hat y=Hy$ cae en el plano, y el residuo $e=(I-H)y$ une las dos puntas con un ángulo recto. Es el caso $n=3$, $p=2$; con $n$ viviendas el dibujo es el mismo en $\mathbb R^n$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-2))

> **Laboratorio interactivo: El vector de precios, el plano de dos variables y la proyección en 3D: gira la escena y mira el residuo perpendicular al plano**
>
> Con 1000 viviendas, $y$ vive en $\mathbb R^{1000}$ y no se puede dibujar. Aquí se eligen 3 de las 30 viviendas de La Colina: su vector de precios $y\in\mathbb R^3$ (en cientos de miles de dólares) y el plano $\operatorname{col}(X)$ que generan $\mathbf 1$ y las áreas (en cientos de m²). Cambia las viviendas o mueve sus precios, y gira la vista con el dedo, el ratón o el deslizador. La lectura da la recta de las tres, $\hat y$, $e$, los productos $\mathbf 1^\top e$ y $(\text{área})^\top e$, que siempre valen cero, y el Pitágoras $\|y\|^2=\|\hat y\|^2+\|e\|^2$.
>
> Cada eje es una vivienda: la coordenada x es la primera, la y la segunda y la z la tercera. Precios en cientos de miles de dólares y áreas en cientos de m², para que todo quepa en la misma escala. Arrastra en el dibujo para girarlo y busca la posición en que el plano se ve de canto: el residuo queda como un segmento que sale derecho del plano.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-1

Sustituyendo [(2.2)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-beta), los ajustados son $\hat y=Hy$ con una matriz que solo depende de $X$.

**Definición 2.6** (matriz sombrero). La **matriz sombrero** (*hat matrix*) es $H=X(X^\top X)^{-1}X^\top$, de $n\times n$. Se llama así porque le pone el sombrero a $y$: $\hat y=Hy$. Su diagonal, $h_{ii}$, es el **apalancamiento** (*leverage*) de la vivienda $i$.

**Proposición 2.7** (propiedades de H). $H$ es simétrica e idempotente ($H^2=H$), cumple $HX=X$, tiene traza y rango $p$, y $0\le h_{ii}\le1$. La matriz $I-H$ también es simétrica e idempotente, con traza $n-p$, y $H(I-H)=0$.

**Demostración · [Proposición 2.7](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-h-prop).** $H^\top=X\bigl((X^\top X)^{-1}\bigr)^\top X^\top=H$, porque $X^\top X$ es simétrica y su inversa también. $H^2=X(X^\top X)^{-1}X^\top X(X^\top X)^{-1}X^\top=X(X^\top X)^{-1}X^\top=H$, y $HX=X(X^\top X)^{-1}X^\top X=X$. Por la propiedad cíclica de la traza, $\operatorname{tr}H=\operatorname{tr}\bigl((X^\top X)^{-1}X^\top X\bigr)=\operatorname{tr}I_p=p$. Una matriz idempotente tiene valores propios 0 o 1 (si $Hv=\lambda v$, entonces $\lambda v=H^2v=\lambda^2v$), y la simétrica se diagonaliza, así que su rango es el número de unos, que es su traza: $p$. Por simetría e idempotencia, $h_{ii}=(H^2)_{ii}=\sum_jh_{ij}^2\ge h_{ii}^2$, de donde $0\le h_{ii}\le1$. Para $I-H$: $(I-H)^2=I-2H+H^2=I-H$, su traza es $n-p$ y $H(I-H)=H-H^2=0$. $\blacksquare$

∎

Así, $y=Hy+(I-H)y=\hat y+e$ parte cada vector de $\mathbb R^n$ en dos piezas ortogonales, una en $\operatorname{col}(X)$, de dimensión $p$, y otra en su complemento, de dimensión $n-p$. Esas dimensiones serán los grados de libertad del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).

*Diagrama: **Los dos proyectores.** El vector $y$ entra a $H$ y sale $\hat y\in\operatorname{col}(X)$, de dimensión $p=9$; entra a $I-H$ y sale $e$, en el complemento ortogonal, de dimensión $n-p=991$. Debajo, las propiedades de cada uno: simétrico, idempotente, traza $p$ o $n-p$, y $H(I-H)=0$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-4))

**Ejemplo 2.8** (la matriz sombrero de las viviendas). En el modelo de referencia, $H$ es de $1000\times1000$, su traza es 9 y la media de los $h_{ii}$ es $p/n=0{,}009$. El menor es $0{,}0042$ y el mayor, $0{,}0334$, el de la vivienda de 306 m² de Los Pinos, la más grande de todas: su precio pesa casi cuatro veces el promedio en su propio ajustado. Con la recta de las 30 de La Colina, el mayor es el de la vivienda de 188 m², $h=0{,}2432$, frente a una media de $2/30=0{,}067$.

Cada ajustado es un promedio ponderado de todos los precios: $\hat y_i=\sum_jh_{ij}y_j$. Si el modelo tiene término constante, $H\mathbf 1=\mathbf 1$ y los pesos de cada fila suman 1, aunque algunos sean negativos.

> **Laboratorio interactivo: La matriz sombrero por dentro: elige una vivienda y mira su fila de H como pesos sobre los demás precios; comprueba que H² = H y que su traza es el número de parámetros**
>
> Con las 30 viviendas de La Colina, elige el modelo (recta, recta con habitaciones o parábola en el área) y una vivienda, o toca su barra. La gráfica dibuja la fila de $H$ de esa vivienda: el peso $h_{ij}$ de cada precio en su ajustado, sobre el área de cada vivienda. La lectura da $\hat y_i=\sum_jh_{ij}y_j$, la suma de la fila, la traza, $\max|H-H^\top|$, $\max|H^2-H|$ y la vivienda de mayor apalancamiento.
>
> Toca una barra para elegir esa vivienda. Las viviendas de área parecida a la elegida pesan más; con la recta, las del otro extremo pesan en negativo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-4

### Práctica (en la terminal): La matriz sombrero del modelo de referencia con NumPy

Vas a construir $H$ para las 1000 viviendas y a comprobar sus propiedades. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `sombrero.py` dentro de `modelos-lineales`.

```
"""La matriz sombrero del modelo de referencia: simétrica, idempotente y de traza p.

Uso: python sombrero.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
modelo = smf.ols('np.log(precio) ~ area + habitaciones + edad + C(barrio, Treatment("Los Pinos"))', data=d).fit()
X = modelo.model.exog                  # matriz de diseño: 1000 x 9, con la columna de unos
y = modelo.model.endog                 # log precio
n, p = X.shape

H = X @ np.linalg.inv(X.T @ X) @ X.T   # solo para estudiarla: para ajustar se usa QR o SVD
e = (np.eye(n) - H) @ y

print(f"X es de {n} x {p}")
print(f"simetría   max |H - H.T|  = {np.abs(H - H.T).max():.2e}")
print(f"idempotente max |H@H - H| = {np.abs(H @ H - H).max():.2e}")
print(f"traza de H = {np.trace(H):.6f}   (p = {p})")
print(f"max |Hy - ajustados de statsmodels| = {np.abs(H @ y - modelo.fittedvalues.values).max():.2e}")
print(f"X.T (I - H) y, máximo en valor absoluto = {np.abs(X.T @ e).max():.2e}")
h = np.diag(H)
print(f"h_ii: mínimo {h.min():.5f}, media {h.mean():.5f} (= p/n), máximo {h.max():.5f} en la vivienda {h.argmax()} "
      f"({d.area[h.argmax()]} m2, {d.barrio[h.argmax()]})")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
ejes[0].scatter(d.area, h, s=8, alpha=0.5)
ejes[0].axhline(p / n, color="k", ls="--", lw=1, label="p/n")
ejes[0].set_xlabel("área (m²)")
ejes[0].set_ylabel("h_ii")
ejes[0].legend()
ejes[1].imshow(H[:60, :60], cmap="RdBu_r", vmin=-0.03, vmax=0.03)
ejes[1].set_title("H, primeras 60 filas y columnas")
plt.tight_layout()
plt.savefig("sombrero.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python sombrero.py
```

3. Mira la salida y la figura `sombrero.png`.

**Qué observar:** que $X$ es de $1000\times9$; que $\max|H-H^\top|$ y $\max|H^2-H|$ son del orden de $10^{-16}$, el error de redondeo; que la traza es $9{,}000000$; que $Hy$ coincide con los ajustados de `statsmodels` hasta unos $10^{-13}$, y que $X^\top(I-H)y$ es del orden de $10^{-10}$: el residuo es ortogonal a cada columna. Los $h_{ii}$ van de $0{,}00424$ a $0{,}03338$, con media $0{,}009=p/n$; el máximo es la vivienda 127, de 306 m², en Los Pinos. En la gráfica, el apalancamiento crece con el área lejos de la media, y en el mapa de $H$ la diagonal destaca sobre el resto.

¿Y si $X$ no tiene rango completo? La proyección $\hat y$ sigue siendo única, porque depende solo del subespacio $\operatorname{col}(X)$, pero $\hat\beta$ no: hay infinitas soluciones de las ecuaciones normales. La de menor norma es $X^+y$, con la pseudoinversa ([Álgebra lineal avanzada, cap. 13](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html)).

**Observación 2.9** (cómo se calcula de verdad). Nadie calcula $(X^\top X)^{-1}$ para ajustar. Formar $X^\top X$ eleva al cuadrado el **número de condición** (*condition number*), que mide cuánto se amplifican los errores de redondeo: en el modelo de referencia, $\operatorname{cond}(X^\top X)\approx5{,}8\cdot10^5$. Los programas factorizan $X$ directamente: con la descomposición **QR**, $X=QR$ con $Q$ de columnas ortonormales y $R$ triangular, y entonces $R\hat\beta=Q^\top y$ se resuelve hacia atrás; o con los valores singulares. El [curso de Análisis numérico](https://aaramirez.github.io/mate-analisis-numerico/temario.html) estudia su estabilidad.

*Diagrama: **Cómo lo resuelve el software.** De $X$ e $y$ salen dos caminos, sin formar nunca $(X^\top X)^{-1}$. Por QR (Householder), $R\hat\beta=Q^\top y$ por sustitución hacia atrás: es lo que usa `lm` en R, y `statsmodels` con `method="qr"`. Por la descomposición en valores singulares, $\hat\beta=V\Sigma^+U^\top y$: es la rutina `gelsd` de LAPACK que llaman `numpy.linalg.lstsq` y `LinearRegression` de scikit-learn; `statsmodels` usa por omisión la pseudoinversa. Al pie, la razón: $\operatorname{cond}(X^\top X)=\operatorname{cond}(X)^2$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-10))

## El modelo con término constante y la descomposición de la suma de cuadrados

¿Cuánto de la variación de los precios explica el modelo? La variación se mide respecto de la media $\bar y$.

**Definición 2.10** (sumas de cuadrados). La **suma de cuadrados total** es $\text{SCT}=\|y-\bar y\mathbf 1\|^2=\sum_i(y_i-\bar y)^2$; la **de la regresión**, $\text{SCR}=\|\hat y-\bar y\mathbf 1\|^2$, y la **de los errores** o residual, $\text{SCE}=\|e\|^2=\sum_ie_i^2$.

Cuidado con las siglas en inglés, que cambian de un libro a otro: la total es *TSS* (*total sum of squares*), pero *ESS* puede ser la explicada (*explained*) o la de los errores (*error*), y *SSR* es en unos libros la de la regresión y en otros la de los residuos (*sum of squared residuals*, que también se escribe *RSS*). Este curso usa siempre SCT, SCR y SCE.

**Teorema 2.11** (SCT = SCR + SCE). Si $\mathbf 1\in\operatorname{col}(X)$, en particular si el modelo tiene término constante, los residuos suman cero, la media de los ajustados es $\bar y$ y

$$
\text{SCT}=\text{SCR}+\text{SCE}.\tag{2.4}
$$

**Demostración · [Teorema 2.11](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-descomp).** Como $\mathbf 1\in\operatorname{col}(X)$ y $e$ es ortogonal a $\operatorname{col}(X)$, $\mathbf 1^\top e=\sum_ie_i=0$. Entonces $\sum_i\hat y_i=\sum_iy_i-\sum_ie_i=n\bar y$. Ahora

$$
y-\bar y\mathbf 1=(\hat y-\bar y\mathbf 1)+e .
$$

El primer sumando está en $\operatorname{col}(X)$, porque $\hat y$ y $\mathbf 1$ lo están, y el segundo es ortogonal a $\operatorname{col}(X)$. Por Pitágoras, $\|y-\bar y\mathbf 1\|^2=\|\hat y-\bar y\mathbf 1\|^2+\|e\|^2$. $\blacksquare$

∎

*Diagrama: **Pitágoras con las viviendas.** Un triángulo rectángulo con vértices $\bar y\mathbf 1$, $\hat y$ e $y$. La hipotenusa $y-\bar y\mathbf 1$ tiene cuadrado SCT = 143,28; el cateto $\hat y-\bar y\mathbf 1$, SCR = 112,09, y el cateto $e$, SCE = 31,19. El ángulo $\theta$ en $\bar y\mathbf 1$ cumple $\cos^2\theta=R^2=0{,}7823$. Los grados de libertad también se suman: $999=8+991$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-3))

Los grados de libertad siguen la misma cuenta. El vector $\hat y-\bar y\mathbf 1$ vive en $\operatorname{col}(X)\cap\mathbf 1^\perp$, de dimensión $p-1$, y su proyector es $H-\tfrac1n\mathbf 1\mathbf 1^\top$; $e$ vive en un espacio de dimensión $n-p$, y $y-\bar y\mathbf 1$, en $\mathbf 1^\perp$, de dimensión $n-1=(p-1)+(n-p)$.

**Ejemplo 2.12** (la descomposición del modelo de referencia). Con el logaritmo del precio, $\text{SCT}=143{,}281$, $\text{SCR}=112{,}089$ y $\text{SCE}=31{,}192$; en efecto, $112{,}089+31{,}192=143{,}281$. El cuadrado medio de los errores es $s^2=\text{SCE}/(n-p)=31{,}192/991=0{,}03148$.

Sin término constante, el teorema falla. Con $\log(\text{precio})$ contra el área **sin** intercepto, la pendiente es $0{,}04075$, los residuos suman $454{,}8$ en lugar de cero, y $\text{SCR}=2703{,}06$ y $\text{SCE}=1900{,}04$ suman $4603{,}1$, nada que ver con $\text{SCT}=143{,}28$. La recta obligada a pasar por el origen es tan mala que su SCE es trece veces la SCT. Por eso los programas, cuando no hay intercepto, informan un $R^2$ **no centrado**, $\|\hat y\|^2/\|y\|^2$, que aquí vale $0{,}9214$ y no significa lo mismo.

## R² y R² ajustado: qué miden y cómo se engañan

**Definición 2.13** (coeficiente de determinación). En un modelo con término constante, el **coeficiente de determinación** (*coefficient of determination*) es

$$
R^2=\frac{\text{SCR}}{\text{SCT}}=1-\frac{\text{SCE}}{\text{SCT}}\in[0,1],\tag{2.5}
$$

la fracción de la variación de $y$ alrededor de su media que el modelo explica. Geométricamente, $R^2=\cos^2\theta$, con $\theta$ el ángulo entre $y-\bar y\mathbf 1$ y $\hat y-\bar y\mathbf 1$.

En el modelo de referencia, $R^2=112{,}089/143{,}281=0{,}7823$: las variables explican el 78 % de la variación del logaritmo del precio.

**Proposición 2.14** (R² nunca baja al agregar columnas). Si $\operatorname{col}(X_1)\subseteq\operatorname{col}(X_2)$, con $\mathbf 1\in\operatorname{col}(X_1)$, entonces $\text{SCE}_2\le\text{SCE}_1$ y $R^2_2\ge R^2_1$.

**Demostración · [Proposición 2.14](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-r2-sube).** $\text{SCE}_k=\min_{v\in\operatorname{col}(X_k)}\|y-v\|^2$, y el mínimo sobre un conjunto más grande no puede ser mayor. La SCT no depende del modelo. $\blacksquare$

∎

Una columna de puro ruido, sin relación con el precio, sube el $R^2$ casi siempre un poco. Por eso el $R^2$ no sirve para decidir si una variable vale la pena.

**Definición 2.15** (R² ajustado). El **$R^2$ ajustado** (*adjusted R²*) cambia las sumas de cuadrados por sus cuadrados medios:

$$
\bar R^2=1-\frac{\text{SCE}/(n-p)}{\text{SCT}/(n-1)}=1-(1-R^2)\,\frac{n-1}{n-p}.\tag{2.6}
$$

**Proposición 2.16** (cuándo sube el ajustado). Si a un modelo con $p$ columnas se le agregan $q$ columnas nuevas, linealmente independientes de las anteriores, $\bar R^2$ sube si y solo si

$$
F=\frac{(\text{SCE}_1-\text{SCE}_2)/q}{\text{SCE}_2/(n-p-q)}>1 .
$$

Con una sola columna nueva, $F=t^2$, y el ajustado sube si y solo si $|t|>1$.

**Demostración · [Proposición 2.16](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-aj-f).** $\bar R^2$ sube si y solo si baja $s^2$, porque $\text{SCT}/(n-1)$ es fija: $\text{SCE}_2/(n-p-q)<\text{SCE}_1/(n-p)$. Multiplicando, $(n-p)\,\text{SCE}_2<(n-p-q)\,\text{SCE}_1$, es decir, $q\,\text{SCE}_2<(n-p-q)(\text{SCE}_1-\text{SCE}_2)$, que es $F>1$. Que $F=t^2$ con $q=1$ se ve en el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html). $\blacksquare$

∎

El ajustado no es una prueba: $F>1$ es una vara muy baja, y con el valor crítico de una F al 5 % (cerca de 4 para una columna) se pide mucho más. Los criterios para elegir variables, como el criterio de información de Akaike (*Akaike information criterion*, AIC) y el bayesiano (*Bayesian information criterion*, BIC), son del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html).

*Diagrama: **R² y ajustado al ir agregando variables.** A la izquierda, las 1000 viviendas con el logaritmo del precio: área, habitaciones, edad, barrio y fecha llevan el $R^2$ de 0,6260 a 0,6266, 0,6563, 0,7823 y 0,7855, y el ajustado casi igual, de 0,6256 a 0,7835. A la derecha, las 30 de La Colina con el precio: área, habitaciones, edad y fecha dan $R^2$ de 0,6240, 0,6638, 0,7249 y 0,7249, y el ajustado de 0,6105, 0,6389, 0,6932 y **0,6809**: la fecha no mueve el $R^2$ pero baja el ajustado.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-5))

> **Laboratorio interactivo: Agrega variables una a una y mira cómo R² sube siempre y R² ajustado no**
>
> Elige los datos: las 1000 viviendas con el logaritmo del precio o las 30 de La Colina con el precio. Antes de cada paso, apuesta si el ajustado subirá o bajará; luego agrega la variable siguiente (área, habitaciones, edad, barrio, fecha y cinco columnas de ruido normal simuladas con semilla 2026) y mira las barras. La lectura da $R^2$, el ajustado y la $F$ parcial de la variable nueva, para comprobar que el ajustado sube justo cuando $F>1$. Con 30 viviendas, el ruido hace subir el $R^2$ mucho más que con 1000.
>

>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-2

El $R^2$ engaña de varias maneras más:

- **No mide si el modelo es correcto.** Una relación curva ajustada con una recta puede tener $R^2$ alto y residuos con un patrón evidente ([cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html)).
- **Depende del rango de las variables.** Con solo las 431 viviendas de 80 a 120 m², la pendiente del logaritmo del precio contra el área casi no cambia ($0{,}00749$ contra $0{,}00772$), pero el $R^2$ baja de $0{,}626$ a $0{,}124$: la SCT se achica y el ruido no.
- **No compara respuestas distintas.** El $R^2=0{,}7823$ del logaritmo y el $0{,}759$ del precio en niveles miden fracciones de varianzas diferentes.
- **No dice nada de la causa.** Explicar el 78 % de la variación no significa que cambiar el área de una vivienda cambie su precio en 0,72 % por m².

## Correlación múltiple y correlaciones parciales

En el [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), $R^2=r^2$. Con muchas variables, el papel de $r$ lo toma la correlación de $y$ con su propia sombra.

**Definición 2.17** (correlación múltiple). La **correlación múltiple** (*multiple correlation*) de $y$ con las columnas de $X$ es $R=\operatorname{corr}(y,\hat y)$.

**Proposición 2.18** (R² es la correlación múltiple al cuadrado). Si $\mathbf 1\in\operatorname{col}(X)$, entonces $R^2=\operatorname{corr}(y,\hat y)^2$, y $\hat y$ es, entre todas las combinaciones lineales $Xb$ de las columnas, la que tiene mayor correlación con $y$.

**Demostración · [Proposición 2.18](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-rmult-prop).** Sea $V=\operatorname{col}(X)\cap\mathbf 1^\perp$ y $\tilde y=y-\bar y\mathbf 1$. Los vectores centrados de la forma $Xb-\overline{Xb}\,\mathbf 1$ recorren $V$, y la correlación de $y$ con $Xb$ es $\langle\tilde y,z\rangle/(\|\tilde y\|\|z\|)$ con $z\in V$ el centrado de $Xb$. Como $\tilde y=(\hat y-\bar y\mathbf 1)+e$, con $\hat y-\bar y\mathbf 1=P_V\tilde y\in V$ y $e\perp V$, se tiene $\langle\tilde y,z\rangle=\langle P_V\tilde y,z\rangle\le\|P_V\tilde y\|\,\|z\|$ por Cauchy-Schwarz, con igualdad si $z$ es un múltiplo positivo de $P_V\tilde y$, es decir, si $Xb=\hat y$ salvo escala y traslación. El máximo vale $\|P_V\tilde y\|/\|\tilde y\|=\sqrt{\text{SCR}/\text{SCT}}=\sqrt{R^2}$. $\blacksquare$

∎

En el modelo de referencia, $R=\sqrt{0{,}7823}=0{,}8845$, y la correlación entre los 1000 logaritmos de los precios y sus ajustados da exactamente ese número.

La correlación simple entre el logaritmo del precio y las habitaciones es $0{,}670$: más habitaciones, precio más alto. Pero las viviendas con más habitaciones también son más grandes (la correlación entre área y habitaciones es $0{,}829$). ¿Cuánto se relacionan las habitaciones con el precio **entre viviendas de la misma área**?

**Definición 2.19** (correlación parcial). La **correlación parcial** (*partial correlation*) de $y$ y $x$ dadas las columnas $Z$ (que incluyen $\mathbf 1$) es la correlación entre los residuos de $y$ y de $x$ al regresarlas sobre $Z$:

$$
r_{yx\cdot Z}=\operatorname{corr}\bigl((I-P_Z)y,\,(I-P_Z)x\bigr).
$$

**Proposición 2.20** (la parcial sale de la t). Si $t$ es el cociente entre el coeficiente de $x$ y su error estándar en la regresión de $y$ sobre $x$ y $Z$, con $p$ columnas en total, entonces

$$
r^2_{yx\cdot Z}=\frac{t^2}{t^2+(n-p)},\tag{2.7}
$$

y $r_{yx\cdot Z}$ tiene el signo de $t$.

La demostración usa el teorema de Frisch-Waugh-Lovell y está en la sección siguiente, después de él.

*Diagrama: **Correlación simple contra parcial.** Para el área, las habitaciones y la edad, la correlación simple con el logaritmo del precio (0,791; 0,670; −0,209) y la parcial en el modelo de referencia (0,658; 0,086; −0,372). Las habitaciones casi desaparecen al fijar el área; la edad se vuelve más fuerte al comparar dentro de cada barrio.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-8))

**Ejemplo 2.21** (tres correlaciones parciales). En el modelo de referencia, $n-p=991$ y las $t$ del área, las habitaciones y la edad son $27{,}49$, $2{,}70$ y $-12{,}61$. Por [(2.7)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-parcial-t), las parciales son $27{,}49/\sqrt{27{,}49^2+991}=0{,}658$, $0{,}086$ y $-0{,}372$. Con solo el área como $Z$, la parcial de las habitaciones es $0{,}042$: casi nada.

## El teorema de Frisch-Waugh-Lovell: qué significa «manteniendo lo demás constante»

En la regresión de $\log(\text{precio})$ solo contra el área, la pendiente es $0{,}007724$; con el área y las habitaciones, el coeficiente del área baja a $0{,}007353$. Nadie mantuvo nada constante: las 1000 viviendas tienen habitaciones distintas. ¿Qué hace el modelo, entonces? Ragnar Frisch y Frederick Waugh lo respondieron en 1933, y Michael Lovell lo generalizó en 1963.

**Teorema 2.22** (Frisch-Waugh-Lovell). Parte $X=[X_1\ X_2]$ y $\hat\beta=(\hat\beta_1,\hat\beta_2)$ en los mismos bloques, con $X$ de rango completo. Sea $M_2=I-P_{X_2}$ el proyector sobre el complemento ortogonal de $\operatorname{col}(X_2)$. Entonces $\hat\beta_1$ es el estimador de mínimos cuadrados de la regresión de $M_2y$ sobre $M_2X_1$:

$$
\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2y,\tag{2.8}
$$

y los residuos de esa regresión son exactamente los residuos $e$ del modelo completo.

En palabras: para el coeficiente del área, se le quita al precio lo que explican las demás variables, se le quita al área lo que explican las demás variables, y se regresa un residuo contra el otro.

**Demostración · [Teorema 2.22](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl).** Del ajuste completo, $y=X_1\hat\beta_1+X_2\hat\beta_2+e$, con $e$ ortogonal a $\operatorname{col}(X)$, y en particular a $\operatorname{col}(X_2)$. Multiplica por $M_2$: como $M_2X_2=0$ y $M_2e=e-P_{X_2}e=e$,

$$
M_2y=(M_2X_1)\hat\beta_1+e .
$$

El vector $(M_2X_1)\hat\beta_1$ está en $\operatorname{col}(M_2X_1)$, y $e$ es ortogonal a ese espacio: $(M_2X_1)^\top e=X_1^\top M_2e=X_1^\top e=0$. Por la caracterización de la proyección del [Teorema 2.5](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-normales), $(M_2X_1)\hat\beta_1$ es la proyección de $M_2y$ sobre $\operatorname{col}(M_2X_1)$, y $e$ su residuo. Falta ver que $M_2X_1$ tiene rango completo, para que el coeficiente sea único: si $M_2X_1v=0$, entonces $X_1v=P_{X_2}X_1v\in\operatorname{col}(X_2)$, es decir, $X_1v=X_2w$ para algún $w$, y como las columnas de $X$ son independientes, $v=0$. Las ecuaciones normales de esa regresión, con $M_2$ simétrica e idempotente, son $X_1^\top M_2X_1\hat\beta_1=X_1^\top M_2y$, que es [(2.8)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-fwl). $\blacksquare$

∎

*Diagrama: **Frisch-Waugh-Lovell en tres pasos.** Arriba, el modelo completo $y=x\beta_x+Z\gamma+\varepsilon$. Rama 1: regresar $y$ sobre $Z$ y guardar el residuo $\tilde y$. Rama 2: regresar $x$ sobre $Z$ y guardar $\tilde x$. Paso 3: regresar $\tilde y$ sobre $\tilde x$ sin intercepto; la pendiente $\tilde x^\top\tilde y/\tilde x^\top\tilde x$ es el coeficiente del modelo completo y los residuos son los mismos. El error estándar se corrige por los grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-6))

*Diagrama: **La geometría de Frisch-Waugh-Lovell.** Una recta horizontal hace de $\operatorname{col}(Z)$. El vector del área, $x$, se parte en su sombra $P_Zx$ sobre la recta y en $\tilde x$, perpendicular. Lo mismo el precio: $y$ se parte en su sombra y en $\tilde y$. El coeficiente es $\langle\tilde x,\tilde y\rangle/\|\tilde x\|^2$, que es igual a $\langle\tilde x,y\rangle/\|\tilde x\|^2$: solo cuenta la parte del área que $Z$ no explica.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-7))

Como $\tilde x$ es ortogonal a $\operatorname{col}(Z)$, $\langle\tilde x,\tilde y\rangle=\langle\tilde x,y\rangle$: basta purgar el área; purgar también el precio no cambia el coeficiente, pero sí los residuos de la regresión auxiliar.

**Corolario 2.23** (el elemento diagonal de la inversa). Con $X_1=x$ una sola columna y $\tilde x=M_2x$, el elemento de $(X^\top X)^{-1}$ que corresponde a $x$ es $1/\|\tilde x\|^2$.

**Demostración · [Corolario 2.23](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl-var).** $\hat\beta_x$ es una función lineal de $y$ de dos maneras: por [(2.2)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-beta), $\hat\beta_x=c^\top y$ con $c=X(X^\top X)^{-1}u$, donde $u$ es el vector canónico de la columna $x$; por [(2.8)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-fwl), $\hat\beta_x=\tilde x^\top y/\|\tilde x\|^2$. Como valen para todo $y$, $c=\tilde x/\|\tilde x\|^2$. Entonces $\|c\|^2=u^\top(X^\top X)^{-1}X^\top X(X^\top X)^{-1}u=u^\top(X^\top X)^{-1}u$, y también $\|c\|^2=1/\|\tilde x\|^2$. $\blacksquare$

∎

El error estándar que da el software es $s\sqrt{u^\top(X^\top X)^{-1}u}=s/\|\tilde x\|$ (el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dice por qué), con $s^2=\text{SCE}/(n-p)$. La regresión de residuo contra residuo tiene la misma SCE, pero un programa que no sabe de dónde vienen los residuos divide entre $n-1$: su error estándar sale multiplicado por $\sqrt{(n-p)/(n-1)}$ y hay que corregirlo.

Ahora se puede demostrar la [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t).

**Demostración · [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t).** Sea $\tilde y=M_Zy$, $\tilde x=M_Zx$ y $r=r_{yx\cdot Z}=\langle\tilde x,\tilde y\rangle/(\|\tilde x\|\|\tilde y\|)$; los dos residuos tienen media cero porque $\mathbf 1\in\operatorname{col}(Z)$. Por Frisch-Waugh-Lovell, $\hat\beta_x=\langle\tilde x,\tilde y\rangle/\|\tilde x\|^2$ y el residuo completo es $e=\tilde y-\hat\beta_x\tilde x$, así que, por Pitágoras,

$$
\text{SCE}=\|\tilde y\|^2-\frac{\langle\tilde x,\tilde y\rangle^2}{\|\tilde x\|^2}=\|\tilde y\|^2(1-r^2).
$$

Por el [Corolario 2.23](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl-var), $t^2=\hat\beta_x^2\|\tilde x\|^2/s^2=\dfrac{\langle\tilde x,\tilde y\rangle^2}{\|\tilde x\|^2}\cdot\dfrac{n-p}{\text{SCE}}=\dfrac{(n-p)\,r^2}{1-r^2}$. Despejando, $r^2=t^2/(t^2+n-p)$, y $t$ y $r$ tienen el signo de $\langle\tilde x,\tilde y\rangle$. $\blacksquare$

∎

**Ejemplo 2.24** (el área, purgada de las habitaciones). Regresar el área sobre las habitaciones da $\widehat{\text{área}}=29{,}90+27{,}41\cdot\text{habitaciones}$: cada habitación más trae, en promedio, 27 m² más. Regresar el residuo del logaritmo del precio contra el residuo del área da $0{,}007353$, el mismo coeficiente del área en el modelo con área y habitaciones; la correlación de los dos residuos, la parcial, es $0{,}567$. El coeficiente de las habitaciones en ese modelo es $0{,}01483$, y en la regresión simple, $0{,}2164$. La diferencia es justo el camino que pasa por el área: $0{,}01483+0{,}007353\cdot27{,}41=0{,}2164$. En la regresión simple, las habitaciones se llevaban el mérito del área; la fórmula general del sesgo por omitir una variable es del [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html).

Con $Z$ = habitaciones, edad y barrio, el residuo contra residuo da $0{,}007162$, el coeficiente del área en el modelo de referencia. Su error estándar en la regresión auxiliar es $0{,}0002595$; multiplicado por $\sqrt{999/991}$ da $0{,}000261$, el del modelo completo.

> **Laboratorio interactivo: Frisch-Waugh-Lovell paso a paso: quita el efecto de las habitaciones al precio y al área, regresa residuo contra residuo y mira aparecer el mismo coeficiente del modelo completo**
>
> Con las 1000 viviendas, aprieta los botones en orden. El paso 0 es la nube del logaritmo del precio contra el área, con la recta simple. El paso 1 purga las habitaciones del precio; el 2, del área; el 3 dibuja la recta de residuo contra residuo. La lectura compara la pendiente con el coeficiente del modelo completo y los errores estándar con y sin la corrección de grados de libertad. Cambia lo que se mantiene constante a «habitaciones, edad y barrio» para ver aparecer el $0{,}007162$ del modelo de referencia.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-3

«Manteniendo lo demás constante» es, entonces, una forma de hablar. El modelo no compara viviendas idénticas en todo salvo el área, que casi no existen; usa la parte de la variación del área que las otras variables no predicen linealmente. Si esa parte es chica, porque el área casi se deduce de las otras variables, $\|\tilde x\|$ es chica y el coeficiente se estima mal: es la multicolinealidad del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html). Y el coeficiente no es un efecto causal: describe cómo cambia el precio medio entre viviendas que difieren en el área y no en las otras variables del modelo.

> **En la práctica.** **Purgar covariables en la industria.** Los modelos hedónicos de precios de vivienda, base de los modelos de valuación automática que usan portales inmobiliarios y bancos, son modelos lineales como el de referencia: el coeficiente de cada atributo es su «precio implícito» con lo demás fijo, en el sentido de Frisch-Waugh-Lovell. En las pruebas A/B de las plataformas digitales, el método **CUPED** (*Controlled-experiment Using Pre-Experiment Data*), publicado por ingenieros de Microsoft en 2013, resta a la métrica la parte que predice la misma métrica antes del experimento: es una regresión sobre una covariable, que achica la varianza sin sesgar el efecto. En econometría, el estimador de efectos fijos de datos de panel es Frisch-Waugh-Lovell con las indicadoras de cada individuo ([Econometría](https://aaramirez.github.io/mate-econometria/temario.html)). En el software, `statsmodels.OLS` y `lm` de R dan los coeficientes, errores estándar y $R^2$ del modelo completo; `LinearRegression` de scikit-learn da solo coeficientes y $R^2$.

## La regresión multilineal desde el operador de covarianza

Todo lo anterior trató a $X$ como fija. Otra manera de ver la regresión parte de un vector aleatorio $(X,Y)$, con $X\in\mathbb R^k$, y pregunta por el mejor predictor lineal de $Y$. La respuesta usa solo el **operador de covarianza** $\Sigma_{xx}=\operatorname{Var}X$ y la covarianza cruzada $\sigma_{xy}=\operatorname{Cov}(X,Y)$ ([Probabilidad, cap. 12](https://aaramirez.github.io/mate-probabilidad/12-momentos-de-vectores.html)).

**Teorema 2.25** (mejor predictor lineal). Sea $(X,Y)$ con segundos momentos finitos, medias $\mu_x$, $\mu_y$, $\Sigma_{xx}$ invertible y $\sigma_{yy}=\operatorname{Var}Y$. El mínimo de $E(Y-a-b^\top X)^2$ sobre $a\in\mathbb R$ y $b\in\mathbb R^k$ se alcanza solo en

$$
b^*=\Sigma_{xx}^{-1}\sigma_{xy},\qquad a^*=\mu_y-\mu_x^\top b^*,\tag{2.9}
$$

y vale $\sigma_{yy}-\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}$. El error $Y-a^*-b^{*\top}X$ tiene media cero y no está correlacionado con $X$.

**Demostración · [Teorema 2.25](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-mplin).** Como $E(W^2)=\operatorname{Var}W+(EW)^2$ con $W=Y-a-b^\top X$,

$$
E(Y-a-b^\top X)^2=\operatorname{Var}(Y-b^\top X)+(\mu_y-a-b^\top\mu_x)^2 .
$$

El segundo término se anula, y solo así, con $a=\mu_y-b^\top\mu_x$. El primero es $\sigma_{yy}-2b^\top\sigma_{xy}+b^\top\Sigma_{xx}b$; completando el cuadrado con $b^*=\Sigma_{xx}^{-1}\sigma_{xy}$,

$$
\operatorname{Var}(Y-b^\top X)=\sigma_{yy}-\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}+(b-b^*)^\top\Sigma_{xx}(b-b^*),
$$

y el último término es positivo salvo en $b=b^*$, porque $\Sigma_{xx}$ es definida positiva (una matriz de covarianzas semidefinida e invertible). Por último, $\operatorname{Cov}(X,Y-b^{*\top}X)=\sigma_{xy}-\Sigma_{xx}b^*=0$. $\blacksquare$

∎

Las ecuaciones $\Sigma_{xx}b=\sigma_{xy}$ son las ecuaciones normales de la población. Si $(X,Y)$ es normal multivariante, la esperanza condicional $E(Y\mid X)$ es lineal y coincide con este predictor ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)); si no, el predictor lineal sigue siendo el mejor entre los lineales. La fracción de la varianza que explica, $\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}/\sigma_{yy}$, es el $R^2$ de la población.

**Proposición 2.26** (con las covarianzas muestrales salen los MCO). Sean $S_{xx}$ y $s_{xy}$ las covarianzas muestrales de las variables y de la respuesta, con $S_{xx}$ invertible. Las pendientes de mínimos cuadrados del modelo con término constante son $\hat b=S_{xx}^{-1}s_{xy}$ y el intercepto es $\bar y-\bar x^\top\hat b$, se divida entre $n$ o entre $n-1$.

**Demostración · [Proposición 2.26](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-cov-mco).** Aplica el [Teorema 2.25](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-mplin) a la distribución empírica, la que pone masa $1/n$ en cada vivienda $(x_i,y_i)$. Para ella, $E(Y-a-b^\top X)^2=\frac1n\sum_i(y_i-a-b^\top x_i)^2=\frac1nS(a,b)$, así que el mejor predictor lineal es el de mínimos cuadrados. Sus medias son $\bar x$ e $\bar y$ y su operador de covarianza es la covarianza muestral con divisor $n$; cambiar el divisor a $n-1$ multiplica $S_{xx}$ y $s_{xy}$ por el mismo número, que se cancela en $S_{xx}^{-1}s_{xy}$. $\blacksquare$

∎

En la regresión simple, $S_{xx}^{-1}s_{xy}=s_{xy}/s_x^2=r\,s_y/s_x$: la fórmula del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

*Diagrama: **La regresión desde la matriz de covarianzas.** La matriz de covarianzas muestrales de área, habitaciones, edad y logaritmo del precio, de $4\times4$, partida en el bloque $\Sigma_{xx}$ de las tres variables (azul) y la columna $\sigma_{xy}$ (naranja). Abajo, $\Sigma_{xx}^{-1}\sigma_{xy}=(0{,}007219;\ 0{,}01695;\ -0{,}004215)$ y el intercepto $4{,}9026-(109{,}144;\ 2{,}891;\ 22{,}517)\cdot\beta=4{,}1605$: los coeficientes de mínimos cuadrados con esas tres variables.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-9))

**Ejemplo 2.27** (las pendientes sin matriz de diseño). Con las 1000 viviendas, la varianza del área es $1504{,}64$, la de las habitaciones $1{,}3765$ y la de la edad $240{,}06$; las covarianzas con el logaritmo del precio son $11{,}622$, $0{,}2978$ y $-1{,}2270$. Resolver $S_{xx}b=s_{xy}$ da $b=(0{,}007219;\ 0{,}01695;\ -0{,}004215)$, y con las medias, el intercepto $4{,}1605$. Son exactamente los coeficientes de `smf.ols("np.log(precio) ~ area + habitaciones + edad", d)`, cuyo $R^2$ es $0{,}6563$.

Esta mirada explica por qué la regresión es simétrica a medias: el mejor predictor lineal de $Y$ dado $X$ usa $\Sigma_{xx}^{-1}\sigma_{xy}$, y el de una variable de $X$ dadas las demás y $Y$ usa otra parte de la misma matriz. Es la puerta al [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/temario.html) y al modelo con varias respuestas del [cap. 14](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html).

## Ejercicios

**Ejercicio 2.1** ★☆☆. El modelo de referencia tiene $R^2=0{,}7823$, $n=1000$ y $p=9$. Calcula el $R^2$ ajustado.

**Pista.** Usa [(2.6)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-r2aj).

**Solución.** $\bar R^2=1-(1-0{,}7823)\cdot999/991=1-0{,}2177\cdot1{,}00807=0{,}7805$.

**Ejercicio 2.2** ★☆☆. En el modelo de referencia, la $t$ de la edad es $-12{,}61$ con 991 grados de libertad. Calcula la correlación parcial de la edad y el logaritmo del precio, y compárala con la simple, $-0{,}209$.

**Pista.** [(2.7)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-parcial-t), con el signo de $t$.

**Solución.** $r=-12{,}61/\sqrt{12{,}61^2+991}=-12{,}61/33{,}91=-0{,}372$. Es más fuerte que la simple. El área y el barrio explican la mayor parte de la variación del precio; lo que queda es mucho más chico, y en ese resto la edad pesa una fracción mayor. La correlación simple mezcla el efecto de la edad con toda la variación debida al tamaño.

**Ejercicio 2.3** ★★☆. Con las tres primeras viviendas de La Colina (79, 141 y 65 m²; 102,5, 146,2 y 115,6 miles de dólares), resuelve las ecuaciones normales de la recta y comprueba que los residuos son ortogonales a $\mathbf 1$ y al vector de áreas.

**Pista.** $\sum x=285$, $\sum x^2=30\,347$, $\sum y=364{,}3$, $\sum xy=36\,225{,}7$.

**Solución.** El sistema es $3b_0+285b_1=364{,}3$ y $285b_0+30\,347b_1=36\,225{,}7$, con solución $b_1=0{,}4943$ y $b_0=74{,}48$. Los ajustados son $113{,}53$, $144{,}17$ y $106{,}61$, y los residuos $-11{,}03$, $2{,}03$ y $8{,}99$: suman cero, y $79(-11{,}03)+141(2{,}03)+65(8{,}99)\approx0$ (por redondeo). Es el ajuste que muestra el laboratorio 3D si eliges las viviendas n.º 1, 2 y 3.

**Ejercicio 2.4** ★★☆. Demuestra que si $\mathbf 1\in\operatorname{col}(X)$, cada fila de $H$ suma 1 y $1/n\le h_{ii}\le1$.

**Pista.** $H\mathbf 1=\mathbf 1$ porque $\mathbf 1$ está en el espacio sobre el que proyecta $H$. Luego mira $H-\frac1n\mathbf 1\mathbf 1^\top$.

**Solución.** $H$ deja fijos los vectores de $\operatorname{col}(X)$, así que $H\mathbf 1=\mathbf 1$: las filas suman 1. La matriz $G=H-\frac1n\mathbf 1\mathbf 1^\top$ es simétrica e idempotente: $H\mathbf 1\mathbf 1^\top=\mathbf 1\mathbf 1^\top$ y $\mathbf 1\mathbf 1^\top H=\mathbf 1\mathbf 1^\top$, de modo que $G^2=H-\frac2n\mathbf 1\mathbf 1^\top+\frac1n\mathbf 1\mathbf 1^\top=G$. Como en la [Proposición 2.7](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-h-prop), su diagonal es $\ge0$, es decir, $h_{ii}\ge1/n$.

**Ejercicio 2.5** ★★☆. Demuestra que si $\tilde X=XA$ con $A$ de $p\times p$ invertible, la matriz sombrero de $\tilde X$ es la misma que la de $X$. ¿Qué dice esto de medir el área en pies cuadrados en lugar de metros cuadrados?

**Pista.** Sustituye en $\tilde X(\tilde X^\top\tilde X)^{-1}\tilde X^\top$ y usa $(ABC)^{-1}=C^{-1}B^{-1}A^{-1}$; o, sin cuentas, compara los espacios columna.

**Solución.** $\tilde X(A^\top X^\top XA)^{-1}A^\top X^\top=XAA^{-1}(X^\top X)^{-1}(A^\top)^{-1}A^\top X^\top=H$. Sin cuentas: $\operatorname{col}(XA)=\operatorname{col}(X)$ y la proyección depende solo del subespacio. Cambiar de unidades multiplica una columna por una constante: los ajustados, los residuos, el $R^2$ y las $t$ no cambian; el coeficiente del área se divide entre $10{,}764$ (pies cuadrados por metro cuadrado).

**Ejercicio 2.6** ★★☆. Comprueba con las cifras del texto la relación $0{,}2164=0{,}01483+0{,}007353\cdot27{,}41$ entre el coeficiente simple de las habitaciones, su coeficiente con el área y la regresión del área sobre las habitaciones, y demuestra que vale en general para dos variables.

**Pista.** Escribe $y=\hat a+\hat\beta_x x+\hat\beta_hh+e$ y regresa los dos lados sobre $(\mathbf 1,h)$; la regresión es lineal en la respuesta.

**Solución.** $0{,}01483+0{,}20155=0{,}21638$. En general, la pendiente de la regresión de $y$ sobre $(\mathbf 1,h)$ es una función lineal de $y$; aplicada a $\hat a\mathbf 1+\hat\beta_xx+\hat\beta_hh+e$ da $0+\hat\beta_x\,\delta+\hat\beta_h\cdot1+0$, donde $\delta$ es la pendiente del área sobre las habitaciones y el último término es 0 porque $e$ es ortogonal a $\mathbf 1$ y a $h$. Así, pendiente simple $=\hat\beta_h+\hat\beta_x\delta$.

**Ejercicio 2.7** ★★★. Con $\log(\text{precio})$ contra el área **sin** intercepto, $\text{SCE}=1900{,}04$, $\text{SCT}=143{,}28$ y $\|\hat y\|^2/\|y\|^2=0{,}9214$. Calcula $1-\text{SCE}/\text{SCT}$ y demuestra que, sin intercepto, $\|y\|^2=\|\hat y\|^2+\|e\|^2$ sigue valiendo pero $\text{SCT}=\text{SCR}+\text{SCE}$ no tiene por qué.

**Pista.** El Pitágoras sin centrar solo usa que $e\perp\operatorname{col}(X)$; el centrado usa además que $\mathbf 1\in\operatorname{col}(X)$.

**Solución.** $1-1900{,}04/143{,}28=-12{,}26$: negativo. $y=\hat y+e$ con $\hat y\in\operatorname{col}(X)$ y $e\perp\operatorname{col}(X)$ da siempre $\|y\|^2=\|\hat y\|^2+\|e\|^2$. En el centrado, $y-\bar y\mathbf 1=(\hat y-\bar y\mathbf 1)+e$, y el producto cruzado es $2\langle\hat y-\bar y\mathbf 1,e\rangle=-2\bar y\,\mathbf 1^\top e$, que no se anula si $\mathbf 1\notin\operatorname{col}(X)$: aquí $\mathbf 1^\top e=454{,}8$.

**Ejercicio 2.8** ★★★. En la notación del [Teorema 2.22](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl), demuestra que la SCE del modelo completo es la SCE de la regresión de $y$ sobre $X_2$ solo, multiplicada por $1-r^2_{yx\cdot X_2}$ cuando $X_1=x$ es una columna. Úsalo para obtener el $R^2$ del modelo con área y habitaciones, $0{,}6266$, a partir del $R^2$ con solo las habitaciones, $0{,}4493$, y la parcial $0{,}5675$.

**Pista.** En la demostración de la [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t) apareció $\text{SCE}=\|\tilde y\|^2(1-r^2)$, y $\|\tilde y\|^2$ es la SCE de $y$ sobre $X_2$. Divide entre SCT.

**Solución.** $\|\tilde y\|^2=\|M_2y\|^2$ es la SCE de la regresión sobre $X_2$, y la demostración citada da $\text{SCE}=\|\tilde y\|^2(1-r^2)$. Dividiendo entre la SCT: $1-R^2=(1-R^2_2)(1-r^2)$. Con los números, $1-R^2=(1-0{,}4493)(1-0{,}5675^2)=0{,}5507\cdot0{,}6779=0{,}3733$, y $R^2=0{,}6267$, el $0{,}6266$ del texto salvo redondeo. ($0{,}4493=0{,}6703^2$, la correlación simple de las habitaciones al cuadrado.)

## Con la IA

### Prompt para la IA: Revisa mi demostración de Frisch-Waugh-Lovell

```
Te voy a pasar mi demostración del teorema de Frisch-Waugh-Lovell para un modelo $y=X_1\beta_1+X_2\beta_2+\varepsilon$. Revisa si uso que el residuo del modelo completo es ortogonal a $\operatorname{col}(X_2)$, si justifico que $M_2X_1$ tiene rango completo y si distingo el coeficiente (que coincide) del error estándar (que cambia por los grados de libertad). Señala el primer paso flojo sin darme la demostración completa.
```

### Prompt para la IA: ¿Sube o baja el ajustado?

```
Dame seis situaciones de regresión con $n$, $p$, el $R^2$ antes y después de agregar una o varias columnas. Para cada una yo diré si el $R^2$ ajustado sube o baja y cuánto vale la $F$ parcial. Corrígeme y, cuando falle, muéstrame la cuenta con $F>1$.
```

## La idea clave

El modelo lineal escribe las $n$ respuestas como un vector y las variables como las columnas de una matriz de diseño. Mínimos cuadrados busca el punto del espacio columna más cercano a $y$, y ese punto es la proyección ortogonal $\hat y=Hy$, con la matriz sombrero simétrica, idempotente y de traza $p$. Los residuos son perpendiculares a todas las columnas; con término constante, Pitágoras da SCT = SCR + SCE y el $R^2$ es el coseno al cuadrado del ángulo entre los datos centrados y su sombra. Frisch-Waugh-Lovell traduce «lo demás constante» en una proyección más: purgar las otras variables y regresar residuo contra residuo. **Ajustar un modelo lineal es proyectar: los ajustados son la sombra de los datos y los residuos, lo perpendicular.**

## Pruébate

### Pruébate

- **¿Qué condición sobre $X$ garantiza que $X^\top X$ sea invertible?**
  Respuesta: Que tenga rango $p$: columnas linealmente independientes.
- **¿Qué dicen las ecuaciones normales en palabras?**
  Respuesta: Que el residuo es ortogonal a cada columna de $X$: $X^\top e=0$.
- **¿Cuánto vale la traza de la matriz sombrero?**
  Respuesta: El número de columnas $p$, contando la de unos; la de $I-H$ vale $n-p$.
- **¿Por qué hace falta el término constante para que SCT = SCR + SCE?**
  Respuesta: Porque con $\mathbf 1\in\operatorname{col}(X)$ los residuos suman cero y $\hat y-\bar y\mathbf 1$ queda en el espacio columna, ortogonal a $e$.
- **¿Cuándo sube el $R^2$ ajustado al agregar una variable?**
  Respuesta: Cuando su $|t|$ es mayor que 1, o su $F$ parcial mayor que 1 si son varias columnas.
- **¿Qué se regresa contra qué en Frisch-Waugh-Lovell?**
  Respuesta: El residuo de $y$ sobre las demás variables contra el residuo de $x$ sobre las demás variables.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Por qué la ortogonalización de Householder es numéricamente más estable que Gram-Schmidt clásico para calcular la descomposición QR?
   Pista: busca «Householder QR versus classical Gram-Schmidt loss of orthogonality».
2. ¿Qué es la correlación semiparcial y en qué se diferencia de la parcial?
   Pista: busca «semipartial correlation part correlation».
3. ¿Cómo se usa Frisch-Waugh-Lovell para estimar modelos con miles de efectos fijos sin construir la matriz de indicadoras?
   Pista: busca «high-dimensional fixed effects alternating projections».
4. ¿Qué es el $R^2$ fuera de muestra y por qué puede ser negativo aunque el modelo tenga intercepto?
   Pista: busca «out-of-sample R squared negative».
5. ¿Qué es la descomposición de Shapley, o de Lindeman, Merenda y Gold, para repartir el $R^2$ entre variables correlacionadas?
   Pista: busca «Lindeman Merenda Gold relative importance R squared».

## Para saber más

### Para saber más

- [Ordinary least squares](https://en.wikipedia.org/wiki/Ordinary_least_squares) · el modelo lineal, las ecuaciones normales y su geometría, en inglés
- [Projection matrix](https://en.wikipedia.org/wiki/Projection_matrix) · la matriz sombrero y sus propiedades, en inglés
- [Frisch–Waugh–Lovell theorem](https://en.wikipedia.org/wiki/Frisch%E2%80%93Waugh%E2%80%93Lovell_theorem) · el enunciado y su demostración, en inglés
- [Coefficient of determination](https://en.wikipedia.org/wiki/Coefficient_of_determination) · el R², el ajustado y sus trampas, en inglés
- [Partial correlation](https://en.wikipedia.org/wiki/Partial_correlation) · la correlación parcial por residuos y su relación con la t, en inglés
- [statsmodels: OLS](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.OLS.html) · la clase de mínimos cuadrados y sus métodos de ajuste, en inglés
- [numpy.linalg.lstsq](https://numpy.org/doc/stable/reference/generated/numpy.linalg.lstsq.html) · mínimos cuadrados con la descomposición en valores singulares, en inglés

---

# La distribución normal en Rⁿ y el teorema de Cochran

*El [cap. 2](02-modelo-lineal-como-proyeccion.html) partió el vector de los mil precios en dos piezas perpendiculares: los ajustados, en el espacio de las variables, y los residuos, fuera de él. Para decir si una variable importa hace falta saber cómo se reparte el azar entre esas piezas. Si el error es una **normal isótropa**, igual en todas las direcciones, la respuesta es geométrica: las proyecciones sobre subespacios perpendiculares son independientes y sus normas al cuadrado son χ² con tantos grados de libertad como dimensiones. Este capítulo demuestra que la dirección de la normal isótropa es uniforme en la esfera e independiente de su norma, demuestra el **teorema de Cochran** con una base ortonormal, calcula la distribución del ángulo con un subespacio, trata las **normales singulares**, que es como viven los residuos, y muestra que toda prueba F es un cociente de proyecciones.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) mostró que ajustar $Y=X\beta+\varepsilon$ por mínimos cuadrados es proyectar: $\hat Y=HY$ es la proyección ortogonal de $Y$ sobre $\operatorname{col}(X)$ y el residuo $e=(I-H)Y$ es lo perpendicular. Hasta ahí, todo es álgebra y vale para cualquier vector. Para hacer inferencia, para decir si el área o el barrio explican el precio o si su efecto es azar, hay que suponer algo sobre el error $\varepsilon$, y el supuesto clásico es que $\varepsilon\sim N_n(0,\sigma^2I)$. Este capítulo saca todas las consecuencias de ese supuesto, que son geométricas. Usa la normal multivariante de [Probabilidad cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html), las distribuciones χ² y F del [cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html) y las proyecciones ortogonales de [Álgebra lineal avanzada cap. 8](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html). La versión algebraica del teorema de Cochran, con matrices idempotentes, ya está en [Probabilidad cap. 16](https://aaramirez.github.io/mate-probabilidad/16-formas-cuadraticas.html); aquí se demuestra la versión geométrica, con subespacios, que es la que usa el modelo lineal.

## La normal isótropa: la misma en todas las direcciones

> **Imagínalo así.** Deja caer una gota de tinta en un vaso de agua quieta. La mancha crece igual hacia todos lados: no hay una dirección preferida. Si giras el vaso, la mancha no cambia. Si en cambio el agua corre hacia un lado, la mancha se estira y girar el vaso sí cambia lo que ves. El error del modelo lineal clásico es como la gota en agua quieta: un vector en $\mathbb R^n$ que se dispersa igual en todas las direcciones.

**Observación 3.1** (Las viviendas). Este capítulo usa el modelo de referencia del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): el logaritmo del precio de las 1000 viviendas de la ciudad contra el área, las habitaciones, la edad y el barrio (con Los Pinos de referencia), con $n=1000$ y $p=9$ columnas en $X$. Los datos son ficticios: los genera `viviendas.py` con la semilla 2026. De ese modelo importan aquí tres números: la **suma de cuadrados de los errores** (SCE, *residual sum of squares*), $\text{SCE}=31{,}192$; la **suma de cuadrados total** centrada (SCT, *total sum of squares*), $\text{SCT}=143{,}281$, y $R^2=0{,}7823$. La diferencia es la **suma de cuadrados de la regresión** (*regression sum of squares*, SCR), $\text{SCR}=\text{SCT}-\text{SCE}=112{,}089$. Lo demás del capítulo es sobre el error, el vector $\varepsilon\in\mathbb R^{1000}$ que no se observa.

**Definición 3.2** (normal isótropa). Un vector aleatorio $Z\in\mathbb R^n$ tiene **distribución normal isótropa** (*isotropic* o *spherical normal*) con centro $\mu$ y escala $\sigma^2$ si $Z\sim N_n(\mu,\sigma^2I_n)$. Equivalentemente, sus coordenadas $Z_1,\dots,Z_n$ son independientes y $Z_i\sim N(\mu_i,\sigma^2)$. Su densidad

$$
f(z)=(2\pi\sigma^2)^{-n/2}\exp\Bigl(-\frac{\|z-\mu\|^2}{2\sigma^2}\Bigr)\tag{3.1}
$$

depende de $z$ solo a través de la distancia $\|z-\mu\|$: las superficies de igual densidad son esferas con centro $\mu$.

La equivalencia entre las dos descripciones es la de [Probabilidad cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html): en un vector normal, coordenadas no correlacionadas son independientes, y una covarianza $\sigma^2I$ dice justamente que no hay correlación y que todas las varianzas son iguales. El caso $\mu=0$, $\sigma=1$ es la **normal estándar** en $\mathbb R^n$.

La propiedad que hace todo el trabajo es que la normal isótropa no tiene direcciones preferidas: si se gira el sistema de coordenadas, se ve la misma distribución.

**Proposición 3.3** (invarianza por rotaciones). Si $Z\sim N_n(\mu,\sigma^2I)$ y $Q$ es una matriz ortogonal de $n\times n$ ($Q^\top Q=I$), entonces $Q^\top Z\sim N_n(Q^\top\mu,\sigma^2I)$. En particular, si $\mu=0$, $Q^\top Z$ tiene la misma distribución que $Z$.

**Demostración · [Proposición 3.3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-rotacion).** Una transformación lineal de un vector normal es normal, con media y covarianza transformadas ([Probabilidad cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)): $Q^\top Z\sim N_n(Q^\top\mu,\,Q^\top(\sigma^2I)Q)$. Como $Q^\top Q=I$, la covarianza es $\sigma^2I$. $\blacksquare$

∎

Leída en coordenadas, la proposición dice algo concreto: si $q_1,\dots,q_n$ es **cualquier** base ortonormal de $\mathbb R^n$, las coordenadas de $Z$ en esa base, $W_j=q_j^\top Z$, son otra vez normales independientes con varianza $\sigma^2$. Elegir la base adecuada es la idea de todas las demostraciones de este capítulo.

**Ejemplo 3.4** (la media del error en una dirección). Con el error de las viviendas, $\varepsilon\sim N_{1000}(0,\sigma^2I)$, toma $q_1=\mathbf 1/\sqrt{1000}$, el vector de unos normalizado. Su coordenada es $q_1^\top\varepsilon=\sqrt{1000}\,\bar\varepsilon$, y por la proposición es $N(0,\sigma^2)$: el promedio de los mil errores tiene varianza $\sigma^2/1000$. Cualquier otra dirección unitaria da lo mismo: la diferencia entre el error medio de dos barrios, escrita como un vector unitario, también tiene varianza $\sigma^2$ en esa escala.

El supuesto es exigente: pide varianza igual en todas las observaciones y ninguna correlación entre ellas. Dos contraejemplos muestran qué se pierde sin él.

**Ejemplo 3.5** (dos vectores que no son isótropos). (a) Con $Z\sim N_2(0,\operatorname{diag}(1,4))$, las coordenadas son independientes, pero al girar $45°$, con $W_1=(Z_1+Z_2)/\sqrt2$ y $W_2=(Z_2-Z_1)/\sqrt2$, queda $\operatorname{Cov}(W_1,W_2)=(4-1)/2=1{,}5$: girar crea correlación. (b) Con $Z$ uniforme en el cuadrado $[-1,1]^2$, las coordenadas también son independientes, pero la distribución no es invariante por rotaciones: un giro de $45°$ lleva el cuadrado a un rombo. De hecho, la normal es la única distribución con coordenadas independientes que no cambia al girar: es el teorema de Herschel y Maxwell, del siglo XIX.

*Diagrama: **Girar no cambia nada, salvo que la nube esté estirada.** A la izquierda, las curvas de igual densidad de $N_2(0,\sigma^2I)$, círculos concéntricos, con los ejes $e_1,e_2$ y unos ejes $q_1,q_2$ girados $30°$: los dos pares de ejes ven la misma nube, con coordenadas independientes de varianza $\sigma^2$. A la derecha, $N_2(0,\operatorname{diag}(1,4))$, de curvas elípticas: en los ejes $e_1,e_2$ las coordenadas son independientes, pero en los girados se correlacionan.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-1))

## La norma al cuadrado, la dirección y las proyecciones sobre subespacios

Un vector $Z\neq0$ se escribe como su largo por su dirección, $Z=R\,U$ con $R=\|Z\|$ y $U=Z/\|Z\|$ en la esfera unidad $S^{n-1}=\{u\in\mathbb R^n:\|u\|=1\}$. Para la normal estándar los dos pedazos tienen distribuciones simples y no se influyen. Se dice que $U$ es **uniforme en la esfera** si $P(U\in B)=\sigma_{n-1}(B)/\sigma_{n-1}(S^{n-1})$ para todo boreliano $B\subset S^{n-1}$, donde $\sigma_{n-1}$ es la medida de superficie de la esfera: la probabilidad de una región es su área relativa.

**Teorema 3.6** (la norma y la dirección de la normal estándar). Si $Z\sim N_n(0,I)$, con $R=\|Z\|$ y $U=Z/\|Z\|$ (definida con probabilidad 1, porque $P(Z=0)=0$):

1. $R^2\sim\chi^2_n$;
2. $U$ es uniforme en $S^{n-1}$;
3. $R$ y $U$ son independientes.

La idea: la densidad [(3.1)](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#eq:glm03-densidad) no depende de la dirección, así que al pasar a coordenadas polares la densidad conjunta de $(R,U)$ se factoriza en una parte que solo depende de $r$ y una constante en $u$.

**Demostración · [Teorema 3.6](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-polar).** La fórmula de integración en coordenadas polares dice que, para $g\ge0$ medible, $\int_{\mathbb R^n}g(z)\,dz=\int_0^\infty\int_{S^{n-1}}g(ru)\,r^{n-1}\,d\sigma_{n-1}(u)\,dr$. Sean $A\subset(0,\infty)$ y $B\subset S^{n-1}$ borelianos. Con $g(z)=(2\pi)^{-n/2}e^{-\|z\|^2/2}\,\mathbf 1\{\|z\|\in A,\ z/\|z\|\in B\}$, y como $\|ru\|=r$ para $u$ unitario,

$$
P(R\in A,\ U\in B)=\int_A(2\pi)^{-n/2}e^{-r^2/2}r^{n-1}\,dr\cdot\sigma_{n-1}(B)=c\int_Ae^{-r^2/2}r^{n-1}\,dr\cdot\frac{\sigma_{n-1}(B)}{\sigma_{n-1}(S^{n-1})},
$$

con $c=(2\pi)^{-n/2}\sigma_{n-1}(S^{n-1})$. Con $B=S^{n-1}$ sale $P(R\in A)=c\int_Ae^{-r^2/2}r^{n-1}dr$, y con $A=(0,\infty)$, $P(U\in B)=\sigma_{n-1}(B)/\sigma_{n-1}(S^{n-1})$, porque la primera integral vale $1/c$ (es la probabilidad total). Entonces $P(R\in A,U\in B)=P(R\in A)\,P(U\in B)$ para todos los rectángulos medibles, que generan la σ-álgebra producto: $R$ y $U$ son independientes y $U$ es uniforme. Por último, $R^2=Z_1^2+\cdots+Z_n^2$ es suma de $n$ cuadrados de normales estándar independientes, es decir, $\chi^2_n$ ([Probabilidad cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)). $\blacksquare$

∎

*Diagrama: **Largo y dirección, por separado.** Una nube de puntos normales en el plano y la circunferencia unidad. Un punto $Z$ se une al origen: su largo es $R$ y su dirección $U$ es donde el segmento corta la circunferencia. Las direcciones de todos los puntos, marcadas en verde sobre la circunferencia, se reparten parejo. A la derecha, el resumen: $R^2\sim\chi^2_n$, $U$ uniforme, independientes.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-2))

Una consecuencia que se usará al final: si un estadístico depende de $Z$ solo a través de su dirección, como un cociente de dos normas al cuadrado, su distribución no depende de $\sigma$, porque multiplicar $Z$ por $\sigma$ no cambia $U$. Por eso las tablas de la F no llevan $\sigma$.

Para las proyecciones hace falta la χ² con centro desplazado.

**Definición 3.7** (chi cuadrado no central). Si $W_1,\dots,W_k$ son independientes con $W_j\sim N(\delta_j,1)$, la distribución de $W_1^2+\cdots+W_k^2$ depende de los $\delta_j$ solo a través de $\lambda=\sum\delta_j^2$, y se llama **chi cuadrado no central** (*noncentral chi-squared*) con $k$ grados de libertad y parámetro de no centralidad $\lambda$, $\chi^2_k(\lambda)$. Con $\lambda=0$ es la $\chi^2_k$ de siempre. Su media es $k+\lambda$.

Que dependa solo de $\lambda$ sale de la [Proposición 3.3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-rotacion): si dos vectores de medias $\delta$ y $\delta'$ tienen la misma norma, hay una matriz ortogonal que lleva uno al otro, y la norma al cuadrado no cambia al girar. La media es $\sum E W_j^2=\sum(1+\delta_j^2)=k+\lambda$.

**Teorema 3.8** (proyección de una normal isótropa). Sea $Y\sim N_n(\mu,\sigma^2I)$ y $V\subset\mathbb R^n$ un subespacio de dimensión $k$, con $P_V$ la proyección ortogonal sobre $V$. Entonces $P_VY\sim N_n(P_V\mu,\sigma^2P_V)$ y

$$
\frac{\|P_VY\|^2}{\sigma^2}\sim\chi^2_k\Bigl(\frac{\|P_V\mu\|^2}{\sigma^2}\Bigr).\tag{3.2}
$$

En particular, si $\mu\perp V$, $\|P_VY\|^2/\sigma^2\sim\chi^2_k$.

**Demostración · [Teorema 3.8](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-proyeccion).** Por Gram-Schmidt, $V$ tiene una base ortonormal $q_1,\dots,q_k$; sea $Q_k$ la matriz de $n\times k$ con esas columnas, de modo que $Q_k^\top Q_k=I_k$. La matriz $Q_kQ_k^\top$ es simétrica, idempotente ($Q_kQ_k^\top Q_kQ_k^\top=Q_kQ_k^\top$) y su imagen es $V$, así que es la proyección ortogonal: $P_V=Q_kQ_k^\top$ ([Álgebra lineal avanzada cap. 8](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html)). La ley de $P_VY$ sale de la transformación lineal: media $P_V\mu$ y covarianza $P_V\sigma^2IP_V^\top=\sigma^2P_V$. Para la norma,

$$
\|P_VY\|^2=Y^\top Q_kQ_k^\top Q_kQ_k^\top Y=\|Q_k^\top Y\|^2=\sum_{j=1}^k(q_j^\top Y)^2 .
$$

Completa $q_1,\dots,q_k$ a una base ortonormal de $\mathbb R^n$. Por la [Proposición 3.3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-rotacion), las coordenadas $q_j^\top Y$ son independientes y $q_j^\top Y\sim N(q_j^\top\mu,\sigma^2)$. Divididas por $\sigma$ son $N(\delta_j,1)$ con $\delta_j=q_j^\top\mu/\sigma$, y $\sum_{j\le k}\delta_j^2=\|Q_k^\top\mu\|^2/\sigma^2=\|P_V\mu\|^2/\sigma^2$. Por la [Definición 3.7](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-def-nc) queda [(3.2)](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#eq:glm03-proy). Si $\mu\perp V$, $P_V\mu=0$. $\blacksquare$

∎

Los grados de libertad son la dimensión del subespacio. Y la covarianza $\sigma^2P_V$ es singular cuando $k<n$: la proyección vive dentro de $V$ y no tiene varianza en las direcciones perpendiculares. Esa clase de normal se trata más abajo.

**Ejemplo 3.9** (la suma de cuadrados de los errores de las viviendas). En el modelo de referencia, $Y=X\beta+\varepsilon$ y $e=(I-H)Y=P_{V^\perp}Y$ con $V=\operatorname{col}(X)$, de dimensión 9, así que $V^\perp$ tiene dimensión $991$. Como $X\beta\in V$, la media se proyecta a cero, y el teorema da $\text{SCE}/\sigma^2=\|e\|^2/\sigma^2\sim\chi^2_{991}$. De ahí $E\,\text{SCE}=991\,\sigma^2$, que es la razón de dividir por $n-p$ y no por $n$: con $\text{SCE}=31{,}192$, el estimador es $s^2=31{,}192/991=0{,}03148$. El [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) demuestra que $E\,\text{SCE}=(n-p)\sigma^2$ sin suponer normalidad.

*Diagrama: **Una proyección sobre un plano y otra sobre su recta perpendicular.** En perspectiva, un plano $V$ que pasa por el origen y la recta $V^\perp$. El vector $z$ se proyecta sobre el plano ($P_Vz$, en azul) y sobre la recta ($P_{V^\perp}z$, en naranja); las dos proyecciones y $z$ forman un rectángulo. Al costado, Pitágoras, $\|z\|^2=\|P_Vz\|^2+\|P_{V^\perp}z\|^2$, y con $z\sim N(0,I_3)$, $\chi^2_3=\chi^2_2+\chi^2_1$ con las dos partes independientes.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-3))

> **Laboratorio interactivo: Una nube normal isótropa en 3D: proyéctala sobre un plano y una recta perpendiculares y mira dos sumas de cuadrados independientes**
>
> Con $n$ grande no se dibuja $\mathbb R^n$: aquí $n=3$. Con semilla 2026 se simulan 20 000 vectores $z\sim N(0,I_3)$; la vista 3D muestra 400 de ellos, un plano $V$ por el origen y su recta perpendicular, y las dos proyecciones del primer vector. Mueve la inclinación y el giro del plano y gira la vista con el dedo o el ratón. La gráfica de la derecha pone cada vector como el par $(\|P_Vz\|^2,\|P_{V^\perp}z\|^2)$, con líneas en las medianas. La lectura da la correlación de las dos partes, la proporción con las dos sobre su mediana (0,25 si son independientes) y sus medias frente a 2 y 1. Cambia a la nube estirada, $\Sigma=\operatorname{diag}(1;1;4)$, e inclina el plano: la independencia se rompe.
>
> Con n grande no se puede dibujar ℝⁿ: aquí n = 3, cada punto es un vector z ∈ ℝ³, V es un plano (dimensión 2) y V⊥ una recta (dimensión 1). Arrastra la vista para girarla. A la derecha, cada punto es un par (‖Pᵥ z‖², ‖Pᵥ⊥ z‖²).
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-lab-1

Al subir la dimensión, la χ² se corre a la derecha y se vuelve más simétrica: su media es $k$ y su varianza, $2k$.

*Diagrama: **La familia χ²ₖ.** Densidades $\chi^2_k$ para $k=1,2,3,5$ y $10$ entre 0 y 24. Con $k=1$ la densidad baja desde infinito; con $k=2$ es la exponencial que empieza en $\tfrac12$; con $k\ge3$ sube desde cero hasta un máximo en $k-2$ y se ensancha. Un punto sobre cada curva marca su media $k$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-10))

> **Laboratorio interactivo: Mueve la dimensión de un subespacio y mira cómo la χ² de la proyección cambia de forma**
>
> Elige $n$ (de 2 a 30) y $k$ (de 1 a $n-1$). Con semilla 2026 el laboratorio elige un subespacio $V$ al azar (Gram-Schmidt sobre vectores normales) y proyecta 20 000 vectores $N(0,I_n)$, por tandas. El histograma de $\|P_Vz\|^2$, de $\|P_{V^\perp}z\|^2$ o del coseno al cuadrado del ángulo entre $z$ y $V$ sale con su densidad exacta: $\chi^2_k$, $\chi^2_{n-k}$ o $\text{Beta}(k/2,(n-k)/2)$. La lectura compara la media y la varianza simuladas con las exactas, la proporción sobre el cuantil 95 % exacto con 0,05 y la correlación de las dos partes.
>
> El subespacio V se elige al azar (una base ortonormal hecha con Gram-Schmidt a partir de vectores normales, con la misma semilla). Las simulaciones se hacen por tandas, sin trabar la página.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-lab-2

## El teorema de Cochran, demostrado con bases ortonormales

William Cochran publicó en 1934 el teorema que reparte una suma de cuadrados en piezas independientes. La versión geométrica empieza por los subespacios.

**Definición 3.10** (suma directa ortogonal). Los subespacios $V_1,\dots,V_m$ de $\mathbb R^n$ forman una **suma directa ortogonal** (*orthogonal direct sum*), $\mathbb R^n=V_1\oplus\cdots\oplus V_m$, si son ortogonales dos a dos ($v_i^\top v_j=0$ para $v_i\in V_i$, $v_j\in V_j$, $i\neq j$) y todo vector de $\mathbb R^n$ es suma de un vector de cada uno. Entonces $\dim V_1+\cdots+\dim V_m=n$, cada $y$ se escribe $y=P_{V_1}y+\cdots+P_{V_m}y$ y, por Pitágoras, $\|y\|^2=\sum_i\|P_{V_i}y\|^2$.

El ejemplo del modelo lineal es $\mathbb R^n=\operatorname{col}(X)\oplus\operatorname{col}(X)^\perp$, con dimensiones $p$ y $n-p$. Un contraejemplo: dos rectas del plano que se cortan en un ángulo de $60°$ generan $\mathbb R^2$, pero no son ortogonales, y $\|y\|^2$ no es la suma de los cuadrados de las proyecciones sobre ellas.

**Teorema 3.11** (Cochran, versión geométrica). Sea $\mathbb R^n=V_1\oplus\cdots\oplus V_m$ una suma directa ortogonal con $\dim V_i=r_i$, y sea $Y\sim N_n(\mu,\sigma^2I)$. Entonces:

1. las proyecciones $P_{V_1}Y,\dots,P_{V_m}Y$ son independientes;
2. $\|P_{V_i}Y\|^2/\sigma^2\sim\chi^2_{r_i}(\lambda_i)$ con $\lambda_i=\|P_{V_i}\mu\|^2/\sigma^2$, y $\lambda_i=0$ si $\mu\perp V_i$.

La idea: en una base ortonormal hecha con bases de cada $V_i$, las coordenadas de $Y$ son normales independientes, y cada proyección usa solo su propio bloque de coordenadas.

**Demostración · [Teorema 3.11](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-cochran).** **La base adaptada.** Por Gram-Schmidt, cada $V_i$ tiene una base ortonormal; sea $Q_i$ la matriz de $n\times r_i$ con esos vectores en columnas. Como los subespacios son ortogonales entre sí, los vectores de bloques distintos son ortogonales, y juntos son $r_1+\cdots+r_m=n$ vectores ortonormales: una base ortonormal de $\mathbb R^n$. La matriz $Q=[Q_1\,|\,\cdots\,|\,Q_m]$ es ortogonal, y por la demostración de la [Teorema 3.8](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-proyeccion), $P_{V_i}=Q_iQ_i^\top$.

**Las coordenadas.** Sea $W=Q^\top Y$, partido en los bloques $W_{(i)}=Q_i^\top Y\in\mathbb R^{r_i}$. Por la [Proposición 3.3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-rotacion), $W\sim N_n(Q^\top\mu,\sigma^2I)$: sus $n$ coordenadas son independientes, con varianza $\sigma^2$.

**Independencia.** $P_{V_i}Y=Q_iQ_i^\top Y=Q_iW_{(i)}$ es función solo del bloque $W_{(i)}$. Los bloques son conjuntos disjuntos de variables independientes, así que son independientes, y funciones medibles de bloques independientes también lo son.

**Distribución.** $\|P_{V_i}Y\|^2=W_{(i)}^\top Q_i^\top Q_iW_{(i)}=\|W_{(i)}\|^2$ es la suma de los cuadrados de las $r_i$ coordenadas del bloque, cada una $N(q^\top\mu,\sigma^2)$. Por la [Definición 3.7](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-def-nc), $\|W_{(i)}\|^2/\sigma^2\sim\chi^2_{r_i}(\lambda_i)$ con $\lambda_i=\|Q_i^\top\mu\|^2/\sigma^2=\|P_{V_i}\mu\|^2/\sigma^2$. Si $\mu\perp V_i$, $P_{V_i}\mu=0$. $\blacksquare$

∎

*Diagrama: **La demostración de Cochran en cinco pasos.** De arriba abajo: la suma directa ortogonal $\mathbb R^n=V_1\oplus\cdots\oplus V_m$; la base ortonormal adaptada $Q=[Q_1|\cdots|Q_m]$; las coordenadas $W=Q^\top Y$, normales independientes por la invarianza por rotaciones; cada proyección $P_iY=Q_iW_{(i)}$ usa solo su bloque. De ahí dos ramas: bloques disjuntos dan proyecciones independientes, y $\|P_iY\|^2=\|W_{(i)}\|^2$ es una χ² con $r_i$ grados de libertad. Al costado, qué se usa en cada paso.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-4))

La versión algebraica de [Probabilidad cap. 16](https://aaramirez.github.io/mate-probabilidad/16-formas-cuadraticas.html) parte de matrices simétricas $A_1+\cdots+A_m=I$ y dice que, si sus rangos suman $n$, son idempotentes con productos cruzados nulos. Son el mismo teorema visto desde los dos lados: las $A_i=P_{V_i}$ de una suma directa ortogonal cumplen todas esas condiciones, y la demostración algebraica construye, a partir de las $A_i$, justamente la base adaptada. La geométrica tiene una ventaja en el modelo lineal: los subespacios se leen directamente del diseño ($\operatorname{col}(X)$, el de una sola columna de unos, el de las indicadoras de un barrio), y la dimensión de cada uno son sus grados de libertad.

El caso que más se usa tiene subespacios encajados.

**Corolario 3.12** (subespacios encajados). Si $V_0\subset V\subset\mathbb R^n$ y $Y\sim N_n(\mu,\sigma^2I)$, los vectores $P_{V_0}Y$, $P_VY-P_{V_0}Y$ y $Y-P_VY$ son independientes, y $\|P_VY-P_{V_0}Y\|^2/\sigma^2\sim\chi^2_{\dim V-\dim V_0}(\|P_V\mu-P_{V_0}\mu\|^2/\sigma^2)$.

**Demostración · [Corolario 3.12](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-anidados).** Sea $V\ominus V_0=V\cap V_0^\perp$ el complemento de $V_0$ dentro de $V$. Entonces $\mathbb R^n=V_0\oplus(V\ominus V_0)\oplus V^\perp$ es una suma directa ortogonal de dimensiones $\dim V_0$, $\dim V-\dim V_0$ y $n-\dim V$, y $P_{V\ominus V_0}=P_V-P_{V_0}$ (las dos proyecciones conmutan porque $V_0\subset V$, y su diferencia es simétrica, idempotente y con imagen $V\ominus V_0$). Se aplica el [Teorema 3.11](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-cochran) con $m=3$. $\blacksquare$

∎

**Ejemplo 3.13** (las mil viviendas en tres pedazos). Con $V_0=\operatorname{span}(\mathbf 1)$ y $V=\operatorname{col}(X)$ del modelo de referencia, $\mathbb R^{1000}$ se parte en tres subespacios de dimensiones $1$, $8$ y $991$. Las normas al cuadrado del vector de los log precios en cada uno son

$$
\|P_{V_0}Y\|^2=n\bar y^2=24\,035{,}31,\qquad \|P_{V\ominus V_0}Y\|^2=\text{SCR}=112{,}09,\qquad \|P_{V^\perp}Y\|^2=\text{SCE}=31{,}19,
$$

que suman $\sum y_i^2=24\,178{,}59$. Las dos últimas suman $\text{SCT}=143{,}28$, la descomposición SCT = SCR + SCE del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html). Por el corolario, si las ocho pendientes fueran cero (si $\mu=X\beta$ estuviera en $V_0$), $\text{SCR}/\sigma^2\sim\chi^2_8$ y $\text{SCE}/\sigma^2\sim\chi^2_{991}$, independientes.

*Diagrama: **Las mil viviendas en tres subespacios.** Una barra que representa $\mathbb R^{1000}$, partida (sin escala) en $\operatorname{span}(\mathbf 1)$, de dimensión 1; $\operatorname{col}(X)\ominus\operatorname{span}(\mathbf 1)$, de dimensión 8, y $\operatorname{col}(X)^\perp$, de dimensión 991. Debajo de cada tramo, la suma de cuadrados del log del precio que le toca: $24\,035{,}31$, $112{,}09$ y $31{,}19$. Dos llaves: SCR + SCE = SCT = 143,28 y el total, $\|Y\|^2=24\,178{,}59$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-5))

> **Laboratorio interactivo: La demostración de Cochran animada: rota la base ortonormal hasta alinearla con los subespacios y mira cómo las coordenadas se reparten en bloques independientes**
>
> En $\mathbb R^3=V\oplus V^\perp$, con $V$ un plano inclinado, la base empieza en los ejes $x,y,z$. Mueve «Rotar la base» de 0 a 100 % (o pulsa «Animar la rotación»): la base gira hasta quedar con $q_1,q_2$ en el plano y $q_3$ en la recta. El vector $z$ se dibuja como la suma de sus coordenadas por los vectores de la base, y la gráfica de la derecha muestra esas coordenadas. Con semilla 2026 se simulan 20 000 vectores; la lectura da las correlaciones de las tres coordenadas en la base del momento y, al 100 %, comprueba que $\|P_Vz\|^2=w_1^2+w_2^2$ y $\|P_{V^\perp}z\|^2=w_3^2$. Cambia a la nube estirada y mira dónde se rompe la demostración.
>
> Aquí n = 3, V es un plano y V⊥ su recta perpendicular, una suma directa ortogonal ℝ³ = V ⊕ V⊥. Con 0 % la base es la canónica; con 100 % es la base adaptada: q₁, q₂ en V y q₃ en V⊥. Arrastra la vista para girarla.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-lab-3

### Práctica (en la terminal): Cochran en ℝ¹⁰ con diez viviendas de La Colina

Vas a tomar las 10 primeras ventas de La Colina, armar su matriz de diseño con unos, área y edad (un subespacio de dimensión 3 en $\mathbb R^{10}$), proyectar 20 000 vectores $N(0,I_{10})$ sobre ese subespacio y su complemento y comparar las dos normas al cuadrado con la χ². Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `cochran_r10.py` dentro de `modelos-lineales`.

```
"""Cochran en R^10: proyecta vectores normales sobre el espacio de 3 columnas y su complemento.

Uso: python cochran_r10.py
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from viviendas import cargar

d = cargar()
colina = d[d.barrio == "La Colina"].head(10)            # las 10 primeras ventas de La Colina
X = np.column_stack([np.ones(10), colina.area, colina.edad])   # 10 x 3: unos, área y edad
H = X @ np.linalg.inv(X.T @ X) @ X.T                    # proyección sobre col(X), dimensión 3
M = np.eye(10) - H                                      # proyección sobre el complemento, dimensión 7
print("traza de H:", round(np.trace(H), 6), " traza de I - H:", round(np.trace(M), 6))
print("máximo de |H (I - H)|:", np.abs(H @ M).max())

rng = np.random.default_rng(2026)
repeticiones = 20_000
Z = rng.standard_normal((repeticiones, 10))             # cada fila, un vector N(0, I) en R^10
A = np.einsum("ri,ij,rj->r", Z, H, Z)                   # ||H z||^2
B = np.einsum("ri,ij,rj->r", Z, M, Z)                   # ||(I - H) z||^2

for nombre, q, k in [("||H z||^2", A, 3), ("||(I-H) z||^2", B, 7)]:
    ks = stats.kstest(q, stats.chi2(k).cdf)
    print(f"{nombre:15s} media {q.mean():.3f} (teoría {k}), varianza {q.var():.3f} (teoría {2*k}),"
          f" Kolmogorov-Smirnov contra chi2_{k}: p = {ks.pvalue:.3f}")
print("correlación entre las dos partes:", round(np.corrcoef(A, B)[0, 1], 4))
print("proporción con las dos sobre su mediana:", round(np.mean((A > np.median(A)) & (B > np.median(B))), 4), "(independencia: 0,25)")

fig, ejes = plt.subplots(1, 3, figsize=(12, 3.6))
for eje, q, k in zip(ejes[:2], [A, B], [3, 7]):
    eje.hist(q, bins=60, density=True, alpha=0.6)
    x = np.linspace(0, q.max(), 300)
    eje.plot(x, stats.chi2(k).pdf(x), "k")
    eje.set_title(f"chi2 con {k} grados de libertad")
ejes[2].plot(A[:2000], B[:2000], ".", ms=2, alpha=0.5)
ejes[2].set_xlabel("||H z||²"); ejes[2].set_ylabel("||(I − H) z||²")
ejes[2].set_title("las dos partes: sin relación")
plt.tight_layout()
plt.savefig("cochran_r10.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python cochran_r10.py
```

3. Mira la salida y la figura `cochran_r10.png`. Después cambia `colina.edad` por `colina.habitaciones` y vuelve a correrlo.

**Qué observar:** las trazas de $H$ y de $I-H$ son exactamente 3 y 7, y el mayor elemento de $H(I-H)$ es del orden de $10^{-16}$: las dos proyecciones son perpendiculares. Las medias simuladas salen $3{,}000$ y $6{,}972$ y las varianzas $6{,}063$ y $13{,}904$, frente a $3$, $7$, $6$ y $14$; la prueba de Kolmogorov-Smirnov no rechaza ($p=0{,}779$ y $0{,}211$), la correlación entre las dos partes es $0{,}0005$ y la proporción con las dos sobre su mediana, $0{,}2496$. Las áreas y edades concretas no importan: cualquier subespacio de dimensión 3 da lo mismo, porque el ruido es isótropo.

## El ángulo con un subespacio y su distribución

El cociente de dos sumas de cuadrados es un número sin unidades, y tiene una lectura geométrica: el ángulo entre el vector y un subespacio.

**Definición 3.14** (ángulo con un subespacio). El **ángulo** $\theta\in[0,\pi/2]$ entre un vector $y\neq0$ y un subespacio $V$ es el que forma $y$ con su proyección: $\cos\theta=\|P_Vy\|/\|y\|$. Vale $0$ si $y\in V$ y $\pi/2$ si $y\perp V$.

Por Pitágoras, $\cos^2\theta=\|P_Vy\|^2/(\|P_Vy\|^2+\|P_{V^\perp}y\|^2)$: la fracción de la norma al cuadrado que cae en $V$.

**Teorema 3.15** (la distribución del ángulo). Si $Z\sim N_n(0,\sigma^2I)$ y $V$ tiene dimensión $k$, con $0<k<n$, entonces

$$
\cos^2\theta=\frac{\|P_VZ\|^2}{\|Z\|^2}\sim\text{Beta}\Bigl(\frac k2,\frac{n-k}2\Bigr),\tag{3.3}
$$

y $\cos^2\theta$ es independiente de $\|Z\|^2$. Su media es $k/n$.

La idea: el ángulo depende solo de la dirección $U$, que es independiente de la norma; y el cociente de dos χ² independientes sobre su suma es una beta.

**Demostración · [Teorema 3.15](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-angulo).** $\cos^2\theta=\|P_VZ\|^2/\|Z\|^2=\|P_VU\|^2$ con $U=Z/\|Z\|$, una función de la dirección, que por el [Teorema 3.6](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-polar) (aplicado a $Z/\sigma$) es independiente de $\|Z\|$. Para la distribución, sean $A=\|P_VZ\|^2/\sigma^2$ y $B=\|P_{V^\perp}Z\|^2/\sigma^2$: por el [Teorema 3.11](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-cochran) son independientes, $\chi^2_k$ y $\chi^2_{n-k}$, con densidad conjunta proporcional a $a^{k/2-1}b^{(n-k)/2-1}e^{-(a+b)/2}$ en $a,b>0$. Con el cambio $s=a+b$, $t=a/(a+b)$, es decir, $a=st$ y $b=s(1-t)$, el jacobiano es $s$ y la densidad de $(s,t)$ es proporcional a

$$
t^{k/2-1}(1-t)^{(n-k)/2-1}\cdot s^{n/2-1}e^{-s/2},\qquad s>0,\ 0<t<1 .
$$

Se factoriza: $t=\cos^2\theta$ tiene densidad proporcional a $t^{k/2-1}(1-t)^{(n-k)/2-1}$, la de la $\text{Beta}(k/2,(n-k)/2)$, y es independiente de $s=\|Z\|^2/\sigma^2$. La media de la $\text{Beta}(a,b)$ es $a/(a+b)=k/n$. $\blacksquare$

∎

La media $k/n$ dice algo que la intuición de tres dimensiones no prepara: en dimensión alta, un vector al azar es casi perpendicular a cualquier subespacio chico. En $\mathbb R^{1000}$, la fracción esperada de la norma al cuadrado que cae en un subespacio de dimensión 8 es $0{,}008$, y el ángulo típico ronda los $85°$.

**Corolario 3.16** (R² bajo la hipótesis nula). En el modelo $Y=X\beta+\varepsilon$ con término constante, $\varepsilon\sim N_n(0,\sigma^2I)$ y $X$ de rango $p$, si todas las pendientes son cero, entonces $R^2\sim\text{Beta}\bigl((p-1)/2,(n-p)/2\bigr)$.

**Demostración · [Corolario 3.16](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-r2).** Con $V_0=\operatorname{span}(\mathbf 1)$ y $V=\operatorname{col}(X)$, $R^2=\text{SCR}/\text{SCT}=\|P_{V\ominus V_0}Y\|^2/\|P_{V_0^\perp}Y\|^2$. Si las pendientes son cero, $\mu=\beta_0\mathbf 1\in V_0$ y $P_{V_0^\perp}Y=P_{V_0^\perp}\varepsilon$. Toma una base ortonormal adaptada a $V_0^\perp=(V\ominus V_0)\oplus V^\perp$, de dimensiones $p-1$ y $n-p$: en ella, el vector $P_{V_0^\perp}\varepsilon$ tiene $n-1$ coordenadas normales independientes de varianza $\sigma^2$, una normal isótropa en $\mathbb R^{n-1}$, y $R^2$ es el coseno al cuadrado de su ángulo con un subespacio de dimensión $p-1$. Se aplica el [Teorema 3.15](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-angulo) con $n-1$ en lugar de $n$ y $k=p-1$. $\blacksquare$

∎

**Ejemplo 3.17** (el R² de las viviendas frente al azar). Con $p=9$ y $n=1000$, si ninguna variable explicara el precio, $R^2\sim\text{Beta}(4;\,495{,}5)$, con media $8/999=0{,}0080$ y percentil 95 igual a $0{,}0155$. El observado es $R^2=0{,}7823$: el ángulo entre $Y-\bar y\mathbf 1$ y el espacio de las variables mide $\arccos\sqrt{0{,}7823}=27{,}8°$, cuando el azar daría unos $84{,}9°$. Lo inverso también importa: con 991 grados de libertad residuales, un $R^2$ de 0,02 ya sería raro bajo la nula; con $n=12$ y $p=9$, la media nula sería $8/11=0{,}73$, y un $R^2$ alto no probaría nada.

*Diagrama: **Un vector al azar es casi perpendicular a un subespacio chico.** A la izquierda, en $\mathbb R^{10}$, las densidades de $\cos^2\theta$ para subespacios de dimensión $k=1,3,5$: la $\text{Beta}(k/2,(10-k)/2)$, amontonada cerca de 0 con $k=1$ y centrada en $\tfrac12$ con $k=5$. A la derecha, la nula de las viviendas, $\text{Beta}(4;\,495{,}5)$, pegada a cero, con su media $0{,}008$ y su percentil 95, $0{,}0155$; una flecha señala que el $R^2$ observado, $0{,}7823$, queda fuera de la gráfica.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-6))

## Normales singulares: cuando la covarianza no es invertible

El vector de residuos $e=(I-H)Y$ tiene $n$ coordenadas, pero vive en $\operatorname{col}(X)^\perp$, de dimensión $n-p$: su covarianza $\sigma^2(I-H)$ no es invertible y no tiene densidad en $\mathbb R^n$. Hace falta un lenguaje para esas normales.

**Definición 3.18** (normal singular). Un vector $X\in\mathbb R^n$ es **normal** con media $\mu$ y covarianza $\Sigma$, $X\sim N_n(\mu,\Sigma)$, si toda combinación $a^\top X$ es normal (con varianza cero permitida); $\Sigma$ es semidefinida positiva. Si $\operatorname{rango}\Sigma=r<n$, la normal es **singular** o **degenerada** (*singular* o *degenerate normal*).

Es la definición de [Probabilidad cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html), que no pide densidad. Un ejemplo es $X=(Z,Z)$ con $Z\sim N(0,1)$: $\Sigma=\begin{pmatrix}1&1\\1&1\end{pmatrix}$ tiene rango 1 y $X$ cae siempre en la diagonal. Un contraejemplo de algo que parece singular y no lo es: $X=(Z,Z^2)$ también cae en una curva, la parábola, pero no es normal, porque $Z^2$ no lo es.

**Proposición 3.19** (dónde vive una normal singular). Sea $X\sim N_n(\mu,\Sigma)$ con $\operatorname{rango}\Sigma=r$ y descomposición espectral $\Sigma=Q_r\Lambda_rQ_r^\top$, donde $Q_r$ tiene en columnas los $r$ vectores propios unitarios de valor propio positivo y $\Lambda_r$ es diagonal con esos valores. Entonces:

1. $X-\mu\in\operatorname{col}(\Sigma)$ con probabilidad 1;
2. $W=\Lambda_r^{-1/2}Q_r^\top(X-\mu)\sim N_r(0,I_r)$ y $X=\mu+Q_r\Lambda_r^{1/2}W$;
3. si $r<n$, $X$ no tiene densidad en $\mathbb R^n$, pero $W$ tiene densidad en $\mathbb R^r$: la normal vive en el plano afín $\mu+\operatorname{col}(\Sigma)$, de dimensión $r$, y allí es una normal común.

**Demostración · [Proposición 3.19](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-soporte).** (1) Si $a\in\ker\Sigma$, $\operatorname{Var}(a^\top X)=a^\top\Sigma a=0$, así que $a^\top(X-\mu)=0$ con probabilidad 1. Tomando una base finita $a_1,\dots,a_{n-r}$ de $\ker\Sigma$, con probabilidad 1 se cumplen todas a la vez, es decir, $X-\mu\perp\ker\Sigma$. Como $\Sigma$ es simétrica, $(\ker\Sigma)^\perp=\operatorname{col}(\Sigma)$ ([Álgebra lineal avanzada cap. 9](https://aaramirez.github.io/mate-algebra-lineal-avanzada/09-teorema-espectral.html)).

(2) $W$ es una transformación lineal de un vector normal, con media cero y covarianza $\Lambda_r^{-1/2}Q_r^\top\Sigma Q_r\Lambda_r^{-1/2}=\Lambda_r^{-1/2}\Lambda_r\Lambda_r^{-1/2}=I_r$. Además $Q_rQ_r^\top$ es la proyección sobre $\operatorname{col}(\Sigma)$, que deja fijo a $X-\mu$ por (1): $X-\mu=Q_rQ_r^\top(X-\mu)=Q_r\Lambda_r^{1/2}W$.

(3) Si $r<n$, el plano afín $\mu+\operatorname{col}(\Sigma)$ tiene medida de Lebesgue cero en $\mathbb R^n$ y probabilidad 1, así que $X$ no puede tener densidad. $W\sim N_r(0,I_r)$ sí la tiene. $\blacksquare$

∎

La forma cuadrática que en la normal invertible da $\chi^2_n$, $(X-\mu)^\top\Sigma^{-1}(X-\mu)$, se generaliza con la **pseudoinversa de Moore-Penrose** (*Moore-Penrose pseudoinverse*) $\Sigma^+$ de [Álgebra lineal avanzada cap. 13](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html), que para una simétrica es $\Sigma^+=Q_r\Lambda_r^{-1}Q_r^\top$.

**Teorema 3.20** (la forma cuadrática de una normal singular). Si $X\sim N_n(\mu,\Sigma)$ con $\operatorname{rango}\Sigma=r$, entonces $(X-\mu)^\top\Sigma^+(X-\mu)\sim\chi^2_r$.

**Demostración · [Teorema 3.20](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-pseudo).** Por la [Proposición 3.19](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-soporte), $X-\mu=Q_r\Lambda_r^{1/2}W$ con $W\sim N_r(0,I_r)$. Entonces

$$
(X-\mu)^\top\Sigma^+(X-\mu)=W^\top\Lambda_r^{1/2}Q_r^\top Q_r\Lambda_r^{-1}Q_r^\top Q_r\Lambda_r^{1/2}W=W^\top W\sim\chi^2_r,
$$

porque $Q_r^\top Q_r=I_r$. $\blacksquare$

∎

**Ejemplo 3.21** (los residuos de las viviendas son una normal singular). Bajo el modelo, $e=(I-H)\varepsilon\sim N_{1000}(0,\sigma^2(I-H))$, de rango $991$. La matriz $I-H$ es una proyección, sus valores propios no nulos valen 1 y su pseudoinversa es ella misma, así que el teorema da $e^\top(I-H)e/\sigma^2=\|e\|^2/\sigma^2\sim\chi^2_{991}$, lo mismo que el [Ejemplo 3.9](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-ej-sce). Las 9 direcciones sin varianza son las columnas de $X$: $X^\top e=0$. Con la columna de unos y las cinco indicadoras de barrio, eso dice que los residuos suman cero en total y dentro de cada barrio, y con la columna del área, que $\sum\text{área}_i\,e_i=0$. En los datos, las sumas por barrio dan entre $10^{-12}$ y $4\cdot10^{-12}$: ceros de la aritmética de punto flotante. Los mil residuos no son mil datos libres; son 991.

*Diagrama: **Una normal de rango 2 en ℝ³.** En perspectiva, un plano inclinado que pasa por $\mu$, el espacio $\mu+\operatorname{col}(\Sigma)$, con una nube de puntos que caen todos sobre él. Una flecha perpendicular marca la dirección $a\in\ker\Sigma$, en la que la varianza es cero. Al costado: $a^\top(X-\mu)=0$ con probabilidad 1, no hay densidad en $\mathbb R^3$ pero sí dentro del plano, $X=\mu+Q_2\Lambda_2^{1/2}W$ y $(X-\mu)^\top\Sigma^+(X-\mu)\sim\chi^2_2$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-7))

> **Laboratorio interactivo: Normal singular: haz que la matriz de covarianzas pierda rango y mira cómo la nube en 3D se aplana sobre un plano o una recta**
>
> La covarianza es $\Sigma=Q\operatorname{diag}(1;\lambda_2;\lambda_3)Q^\top$ con una rotación $Q$ fija. Con semilla 2026 se simulan 20 000 puntos $X=Q\operatorname{diag}(\sqrt\lambda)Z$ y la vista 3D muestra 500, con los ejes principales. Baja $\lambda_3$ hasta 0 y la nube se aplana sobre el plano $\operatorname{col}(\Sigma)$; baja también $\lambda_2$ y queda una recta. Gira la vista para mirar el plano de canto («Aplanar sobre un plano» ya lo deja así): la nube se vuelve un segmento. La lectura da el rango, el determinante, la mayor distancia de los puntos al plano y la media y la varianza simuladas de $X^\top\Sigma^+X$ frente a las de $\chi^2_r$: fíjate en el salto de $\chi^2_3$ a $\chi^2_2$ justo en $\lambda_3=0$.
>
> Σ = Q diag(1; λ₂; λ₃) Qᵀ con una rotación Q fija. Arrastra la vista para girarla: con λ₃ = 0, mira el plano de canto y la nube se vuelve un segmento.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-lab-4

## Por qué la F es un cociente de proyecciones

Todo lo anterior se junta en la prueba F. Una hipótesis sobre el modelo lineal dice que la media $\mu=X\beta$ no está en cualquier lugar de $V=\operatorname{col}(X)$, sino en un subespacio más chico $V_0\subset V$. «Las ocho pendientes son cero» es $\mu\in\operatorname{span}(\mathbf 1)$; «los seis barrios valen lo mismo» es $\mu$ en el espacio generado por las columnas sin las indicadoras de barrio. El [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) escribe estas hipótesis como $C\beta=d$ y desarrolla la prueba; aquí se ve de dónde sale su distribución.

**Teorema 3.22** (la F como cociente de proyecciones). Sea $Y\sim N_n(\mu,\sigma^2I)$ con $\mu\in V$, $\dim V=p$, y sea $V_0\subset V$ con $\dim V_0=p_0<p$. El estadístico

$$
F=\frac{\|P_VY-P_{V_0}Y\|^2/(p-p_0)}{\|Y-P_VY\|^2/(n-p)}\tag{3.4}
$$

tiene distribución F no central con $p-p_0$ y $n-p$ grados de libertad y no centralidad $\lambda=\|\mu-P_{V_0}\mu\|^2/\sigma^2$. Si $H_0:\mu\in V_0$ es cierta, $F\sim F_{p-p_0,\,n-p}$.

**Demostración · [Teorema 3.22](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-f).** Por el [Corolario 3.12](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-anidados), el numerador y el denominador son independientes, $\|P_VY-P_{V_0}Y\|^2/\sigma^2\sim\chi^2_{p-p_0}(\lambda)$ con $\lambda=\|P_V\mu-P_{V_0}\mu\|^2/\sigma^2=\|\mu-P_{V_0}\mu\|^2/\sigma^2$ (porque $\mu\in V$) y $\|Y-P_VY\|^2/\sigma^2\sim\chi^2_{n-p}$, central porque $P_{V^\perp}\mu=0$. El cociente de una χ² no central y una central independientes, cada una dividida por sus grados de libertad, es por definición una F no central; los $\sigma^2$ se cancelan. Si $\mu\in V_0$, $\lambda=0$ y el cociente de dos χ² centrales independientes divididas por sus grados de libertad es $F_{p-p_0,n-p}$ ([Probabilidad cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)). $\blacksquare$

∎

Hay tres lecturas del mismo número. La primera es la del teorema: un cociente de dos proyecciones del mismo vector sobre subespacios perpendiculares, cada una por dimensión. La segunda, de Pitágoras: $\|Y-P_{V_0}Y\|^2=\|P_VY-P_{V_0}Y\|^2+\|Y-P_VY\|^2$, así que el numerador es la diferencia entre la suma de cuadrados de los errores del modelo chico y la del grande, $\text{SCE}_0-\text{SCE}$: lo que se pierde al imponer la hipótesis. La tercera, angular: si $\varphi$ es el ángulo entre $Y-P_{V_0}Y$ y $V\ominus V_0$,

$$
F=\frac{n-p}{p-p_0}\cot^2\varphi ,\tag{3.5}
$$

y bajo $H_0$ el vector $Y-P_{V_0}Y=P_{V_0^\perp}\varepsilon$ es isótropo dentro de $V_0^\perp$, así que $\varphi$ tiene la distribución del [Teorema 3.15](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-angulo). La F depende solo de una dirección: por eso no lleva $\sigma$ y por eso sigue valiendo si el error tiene cualquier distribución esférica, no solo la normal.

**Ejemplo 3.23** (la F global de las viviendas). Con $V_0=\operatorname{span}(\mathbf 1)$ y $V=\operatorname{col}(X)$, $p-p_0=8$ y $n-p=991$:

$$
F=\frac{\text{SCR}/8}{\text{SCE}/991}=\frac{112{,}089/8}{31{,}192/991}=\frac{14{,}011}{0{,}031475}=445{,}1 .
$$

El ángulo es $\varphi=27{,}8°$, con $\cot^2\varphi=R^2/(1-R^2)=3{,}5935$, y $991/8\cdot3{,}5935=445{,}1$. El valor crítico al 5 % es $F_{8,991;0{,}05}=1{,}948$ y el valor p, del orden de $8\cdot10^{-322}$. Con una sola restricción, $p-p_0=1$, la F es el cuadrado de la $t$ de un coeficiente: el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) da esa $t$ y el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), la F de cualquier hipótesis lineal, como la de los barrios, $F=114{,}75$ con 5 y 991 grados de libertad.

*Diagrama: **La F de las viviendas es un triángulo.** Un triángulo rectángulo con vértices en $\bar y\mathbf 1$, $\hat Y=HY$ y $Y$. La hipotenusa, de $\bar y\mathbf 1$ a $Y$, tiene largo al cuadrado $\text{SCT}=143{,}28$; el cateto horizontal, dentro de $\operatorname{col}(X)\ominus\operatorname{span}(\mathbf 1)$, $\text{SCR}=112{,}09$, en 8 dimensiones; el vertical, perpendicular a $\operatorname{col}(X)$, $\text{SCE}=31{,}19$, en 991 dimensiones. El ángulo en $\bar y\mathbf 1$ mide $27{,}8°$ y su coseno al cuadrado es $R^2=0{,}7823$. Debajo, $F=(\text{SCR}/8)/(\text{SCE}/991)=445{,}1=(991/8)\cot^2\varphi$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-8))

*Diagrama: **¿Qué distribución tiene una suma de cuadrados?** Un diagrama de decisión. ¿La covarianza de $Y$ es $\sigma^2I$? Si no y $\Sigma$ es invertible, se blanquea: $\Sigma^{-1/2}(Y-\mu)$ es isótropo; si es singular, la forma con la pseudoinversa es $\chi^2_r$. Si sí, ¿la matriz de la forma es una proyección ortogonal? Si no, la forma es una suma ponderada de $\chi^2_1$ con pesos en los valores propios. Si sí, es $\sigma^2\chi^2_k(\lambda)$ con $k$ igual a la traza. ¿Hay dos formas? Si sus subespacios son ortogonales, son independientes por Cochran y su cociente por grados de libertad es una F; si no, no hay F exacta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#03-diagrama-9))

> **En la práctica.** **La base adaptada está dentro de cada programa de regresión.** Ni `statsmodels` ni R calculan $(X^\top X)^{-1}$: factorizan $X=QR$ con la **descomposición QR** (*QR decomposition*), que hace LAPACK por dentro de `numpy.linalg.qr` y `numpy.linalg.lstsq`, y las columnas de $Q$ son una base ortonormal de $\operatorname{col}(X)$ construida columna a columna. Completada a una base de $\mathbb R^n$, es la base adaptada de la demostración de Cochran para los subespacios encajados $\operatorname{span}(x_0)\subset\operatorname{span}(x_0,x_1)\subset\cdots$. R la deja ver: `lm(...)$effects` devuelve $Q^\top y$, las coordenadas de la demostración; las primeras $p$ dan las sumas de cuadrados secuenciales de `anova()`, y las $n-p$ restantes son, bajo el modelo, normales independientes de varianza $\sigma^2$ cuya suma de cuadrados es SCE. La prueba F global que imprime `summary()` de `statsmodels` y de R es la [(3.4)](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#eq:glm03-F) con $V_0=\operatorname{span}(\mathbf 1)$. Y para simular direcciones al azar, por ejemplo en métodos de Monte Carlo o en la búsqueda aleatoria de hiperparámetros, se usa el [Teorema 3.6](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-polar): se normaliza un vector normal estándar, que es lo que hace `scipy.stats.uniform_direction`.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Con $R^2=0{,}7823$, $n=1000$ y $p=9$, calcula la F global sin usar las sumas de cuadrados y comprueba que da $445{,}1$.

**Pista.** $\text{SCR}=R^2\,\text{SCT}$ y $\text{SCE}=(1-R^2)\,\text{SCT}$.

**Solución.** $F=\dfrac{R^2/(p-1)}{(1-R^2)/(n-p)}=\dfrac{0{,}7823/8}{0{,}2177/991}=\dfrac{0{,}097788}{0{,}00021968}=445{,}1$, porque SCT se cancela.

**Ejercicio 3.2** ★☆☆. Si $Q_k$ es de $n\times k$ con $Q_k^\top Q_k=I_k$, demuestra que $P=Q_kQ_k^\top$ es simétrica, idempotente y de traza $k$.

**Pista.** Para la traza, usa $\operatorname{tr}(AB)=\operatorname{tr}(BA)$.

**Solución.** $P^\top=(Q_k^\top)^\top Q_k^\top=P$; $P^2=Q_k(Q_k^\top Q_k)Q_k^\top=Q_kQ_k^\top=P$; $\operatorname{tr}P=\operatorname{tr}(Q_k^\top Q_k)=\operatorname{tr}I_k=k$.

**Ejercicio 3.3** ★★☆. Sea $Z\sim N_n(0,I)$ y $u,v$ vectores unitarios. Demuestra que $u^\top Z$ y $v^\top Z$ son independientes si y solo si $u\perp v$, y calcula su correlación en general.

**Pista.** El par $(u^\top Z,v^\top Z)$ es normal bivariante; calcula su covarianza.

**Solución.** $(u^\top Z,v^\top Z)$ es una transformación lineal de $Z$, luego normal, con $\operatorname{Cov}(u^\top Z,v^\top Z)=u^\top Iv=u^\top v$ y varianzas $\|u\|^2=\|v\|^2=1$. Su correlación es $u^\top v=\cos\alpha$, con $\alpha$ el ángulo entre $u$ y $v$. En un vector normal, no correlación equivale a independencia: son independientes si y solo si $u^\top v=0$.

**Ejercicio 3.4** ★★☆. Demuestra que $E\cos^2\theta=k/n$ en el [Teorema 3.15](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-angulo) sin usar la beta, solo con la simetría de la dirección uniforme.

**Pista.** Escribe $\|P_VU\|^2=\sum_{j=1}^k(q_j^\top U)^2$ y muestra que $E(q^\top U)^2$ es la misma para todo $q$ unitario.

**Solución.** Por la invarianza por rotaciones, $U$ y $QU$ tienen la misma ley para toda $Q$ ortogonal, así que $E(q^\top U)^2$ no depende del vector unitario $q$; llámala $c$. Sumando sobre una base ortonormal completa, $\sum_{j=1}^n(q_j^\top U)^2=\|U\|^2=1$, luego $nc=1$ y $c=1/n$. Entonces $E\|P_VU\|^2=kc=k/n$.

**Ejercicio 3.5** ★★☆. Sea $X=(Z_1,\ Z_1+Z_2,\ Z_2)$ con $Z_1,Z_2$ normales estándar independientes. Calcula $\Sigma$, su rango y su núcleo, y comprueba que $X^\top\Sigma^+X\sim\chi^2_2$ en este caso.

**Pista.** $X=AZ$ con $A$ de $3\times2$; la tercera coordenada menos la segunda más la primera vale cero.

**Solución.** $X=AZ$ con $A=\begin{pmatrix}1&0\\1&1\\0&1\end{pmatrix}$, así que $\Sigma=AA^\top=\begin{pmatrix}1&1&0\\1&2&1\\0&1&1\end{pmatrix}$, de rango 2. El núcleo es $\operatorname{span}(1,-1,1)$: $X_1-X_2+X_3=0$ siempre. Como $A$ tiene rango completo de columnas, $\Sigma^+=(A^+)^\top A^+$ con $A^+=(A^\top A)^{-1}A^\top$, y $X^\top\Sigma^+X=Z^\top A^\top(A^+)^\top A^+AZ=Z^\top Z\sim\chi^2_2$, porque $A^+A=I_2$.

**Ejercicio 3.6** ★★☆. En el modelo de referencia, demuestra que los residuos de cada barrio suman cero, y explica por qué los residuos de las 1000 viviendas solo tienen 991 grados de libertad.

**Pista.** Las ecuaciones normales dicen $X^\top e=0$. ¿Qué combinación de columnas de $X$ es la indicadora de Los Pinos?

**Solución.** $X^\top e=0$ dice que $e$ es ortogonal a cada columna de $X$, y por lo tanto a cada vector de $\operatorname{col}(X)$. Las indicadoras de Centro, El Parque, La Colina, San Rafael y El Puerto son columnas; la de Los Pinos es la columna de unos menos las otras cinco. Ortogonal a la indicadora de un barrio significa que la suma de los residuos de ese barrio es cero. El vector $e$ vive en $\operatorname{col}(X)^\perp$, de dimensión $1000-9=991$: hay 9 restricciones lineales sobre los residuos.

**Ejercicio 3.7** ★★★. Sea $Z\sim N_n(0,I)$ y $P_1,P_2$ proyecciones ortogonales sobre subespacios $V_1,V_2$. Usando que $\operatorname{Cov}(Z^\top AZ,Z^\top BZ)=2\operatorname{tr}(AB)$ para $A,B$ simétricas, demuestra que $\|P_1Z\|^2$ y $\|P_2Z\|^2$ son independientes si y solo si $V_1\perp V_2$. Calcula la correlación cuando $V_1$ y $V_2$ son dos rectas de $\mathbb R^2$ con un ángulo $\alpha$.

**Pista.** $\operatorname{tr}(P_1P_2)=\|P_1P_2\|_F^2\ge0$, con igualdad si y solo si $P_1P_2=0$. Para las rectas, $P_i=u_iu_i^\top$.

**Solución.** Si $V_1\perp V_2$, son independientes por Cochran (completa con el complemento de $V_1\oplus V_2$). Si no, existe $v\in V_2$ con $P_1v\neq0$, así que $P_1P_2\neq0$ y $\operatorname{tr}(P_1P_2)=\operatorname{tr}(P_2P_1P_1P_2)=\|P_1P_2\|_F^2>0$: la covarianza es positiva y no son independientes. Con dos rectas, $\operatorname{tr}(u_1u_1^\top u_2u_2^\top)=(u_1^\top u_2)^2=\cos^2\alpha$, la covarianza es $2\cos^2\alpha$ y cada varianza es 2: la correlación es $\cos^2\alpha$.

**Ejercicio 3.8** ★★★. Demuestra [(3.5)](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#eq:glm03-cot) y deduce la ley de la F bajo $H_0$ a partir de la beta: si $T\sim\text{Beta}(a,b)$, entonces $\frac{b}{a}\frac{T}{1-T}\sim F_{2a,2b}$.

**Pista.** Con $A=\|P_{V\ominus V_0}Y\|^2$ y $B=\|P_{V^\perp}Y\|^2$, $\cos^2\varphi=A/(A+B)$ y $\cot^2\varphi=A/B$.

**Solución.** $Y-P_{V_0}Y=P_{V\ominus V_0}Y+P_{V^\perp}Y$ con sumandos perpendiculares, así que $\cos^2\varphi=A/(A+B)$, $\sin^2\varphi=B/(A+B)$ y $\cot^2\varphi=A/B$; luego $F=\frac{A/(p-p_0)}{B/(n-p)}=\frac{n-p}{p-p_0}\cot^2\varphi$. Bajo $H_0$, $T=\cos^2\varphi\sim\text{Beta}((p-p_0)/2,(n-p)/2)$ por el [Teorema 3.15](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html#glm03-angulo) en $V_0^\perp$. Si $T=A/(A+B)$ con $A\sim\chi^2_{2a}$ y $B\sim\chi^2_{2b}$ independientes, $\frac{b}{a}\frac{T}{1-T}=\frac{A/(2a)}{B/(2b)}\sim F_{2a,2b}$; con $2a=p-p_0$ y $2b=n-p$ sale $F_{p-p_0,n-p}$.

**Ejercicio 3.9** ★★★. Calcula $E\|P_VY\|^2$ para $Y\sim N_n(\mu,\sigma^2I)$ y úsalo para estimar la no centralidad de la F global de las viviendas.

**Pista.** La media de $\chi^2_k(\lambda)$ es $k+\lambda$. Estima $\sigma^2$ con $s^2=0{,}031475$.

**Solución.** $E\|P_VY\|^2=\sigma^2(k+\|P_V\mu\|^2/\sigma^2)=k\sigma^2+\|P_V\mu\|^2$. Con $V\ominus V_0$, $E\,\text{SCR}=8\sigma^2+\|\mu-\bar\mu\mathbf 1\|^2$, y un estimador de la no centralidad es $\hat\lambda=\text{SCR}/s^2-8=112{,}089/0{,}031475-8=3553$. Es enorme: la F observada, $445{,}1$, está cerca de su media aproximada bajo la alternativa, $(8+\hat\lambda)/8=445{,}1$.

## Con la IA

### Prompt para la IA: ¿Cuántos grados de libertad y por qué?

```
Dame cinco sumas de cuadrados de modelos lineales (la de los residuos de una recta, la de entre grupos de un análisis de la varianza de un factor con 6 grupos, la de una interacción, la de los residuos de un modelo con 9 columnas y 1000 datos, la de la media general). Para cada una yo diré qué subespacio la define, su dimensión y su distribución bajo la nula. Corrígeme si confundo el subespacio con su complemento o si cuento mal la dimensión.
```

### Prompt para la IA: Revisa mi demostración de Cochran

```
Te voy a pasar mi demostración de la versión geométrica del teorema de Cochran. Revisa dónde uso que la base adaptada es ortonormal, que la normal isótropa no cambia al girar, que funciones de bloques disjuntos de variables independientes son independientes y que la proyección es $Q_iQ_i^\top$. Señala el primer paso equivocado o sin justificar, sin darme la demostración correcta.
```

## La idea clave

El error del modelo lineal clásico es una normal isótropa: la misma en todas las direcciones. Por eso, en cualquier base ortonormal sus coordenadas son normales independientes, su dirección es uniforme en la esfera e independiente de su largo, y al proyectarlo sobre subespacios perpendiculares las piezas son independientes, con normas al cuadrado χ² de tantos grados de libertad como dimensiones. Los residuos son una normal singular que vive en $\operatorname{col}(X)^\perp$, y toda prueba F es el cociente de dos de esas proyecciones, o el ángulo entre los datos y un subespacio. **Proyecciones ortogonales de una normal isótropa son independientes, y sus normas al cuadrado son χ².**

## Pruébate

### Pruébate

- **¿Qué significa que $Z\sim N_n(0,\sigma^2I)$ sea isótropa?**
  Respuesta: Que su distribución no cambia al girar: en cualquier base ortonormal sus coordenadas son normales independientes con varianza $\sigma^2$.
- **¿Qué distribución tiene la dirección $Z/\|Z\|$ de una normal estándar?**
  Respuesta: Uniforme en la esfera unidad, e independiente de la norma $\|Z\|$.
- **Si $V$ tiene dimensión $k$ y $\mu\perp V$, ¿qué ley tiene $\|P_VY\|^2/\sigma^2$?**
  Respuesta: $\chi^2_k$: los grados de libertad son la dimensión del subespacio.
- **¿Qué pide el teorema de Cochran a los subespacios?**
  Respuesta: Que sean ortogonales dos a dos y sumen $\mathbb R^n$ (una suma directa ortogonal); entonces las proyecciones son independientes.
- **¿Por qué los residuos de un modelo con $p$ columnas no tienen densidad en $\mathbb R^n$?**
  Respuesta: Porque viven en $\operatorname{col}(X)^\perp$, de dimensión $n-p$: su covarianza $\sigma^2(I-H)$ es singular.
- **¿Por qué la F no depende de $\sigma$?**
  Respuesta: Porque es una función de la dirección del vector, el cociente de dos proyecciones del mismo vector, y multiplicar por $\sigma$ no cambia la dirección.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué dice el teorema de Herschel y Maxwell, y por qué caracteriza a la normal por la independencia de las coordenadas y la invarianza por rotaciones?
   Pista: busca «Herschel Maxwell derivation normal distribution rotation invariance».
2. ¿Cómo genera una computadora números normales (Box-Muller, el método polar de Marsaglia, Ziggurat) y cuál usa NumPy en `default_rng`?
   Pista: busca «Ziggurat algorithm numpy normal generator».
3. ¿Cómo construye LAPACK la descomposición QR con reflexiones de Householder, y por qué es más estable que invertir $X^\top X$?
   Pista: busca «Householder QR least squares numerical stability».
4. ¿Qué es la concentración de la medida en la esfera de dimensión alta y qué tiene que ver con que un vector al azar sea casi perpendicular a otro?
   Pista: busca «concentration of measure high-dimensional sphere».
5. ¿Cómo se calcula la potencia de una prueba F con la F no central y qué hace la función `ncf` de SciPy?
   Pista: busca «noncentral F distribution power analysis scipy ncf».

## Para saber más

### Para saber más

- [Cochran's theorem](https://en.wikipedia.org/wiki/Cochran%27s_theorem) · el enunciado algebraico, su demostración y el ejemplo de la media y la varianza muestrales, en inglés
- [Multivariate normal distribution](https://en.wikipedia.org/wiki/Multivariate_normal_distribution) · la normal en Rⁿ, con el caso degenerado y la pseudoinversa, en inglés
- [Noncentral chi-squared distribution](https://en.wikipedia.org/wiki/Noncentral_chi-squared_distribution) · la χ² no central, su media y su uso en la potencia, en inglés
- [Beta distribution](https://en.wikipedia.org/wiki/Beta_distribution) · la beta como cociente de gammas y su relación con la F, en inglés
- [R: Extract model effects](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/effects.html) · las coordenadas Qᵀy de lm en la base de la descomposición QR, en inglés
- [scipy.stats.uniform_direction](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.uniform_direction.html) · direcciones uniformes en la esfera, a partir de vectores normales normalizados, en inglés

---

# Los supuestos de Gauss-Markov y de Laplace-Gauss

*La recta de La Colina dice que cada metro cuadrado vale unos 1000 dólares. Hay otras maneras de sacar una pendiente de esas 30 viviendas: unir la más chica con la más grande, o comparar las 15 más grandes con las 15 más chicas. Las tres aciertan en promedio. ¿Cuál se equivoca menos? Este capítulo responde con el **teorema de Gauss-Markov**: si los errores tienen media cero, varianza constante y no se correlacionan, mínimos cuadrados es el mejor estimador lineal insesgado, sin suponer normalidad. Después agrega la normalidad, el modelo de **Laplace-Gauss**, y obtiene todo lo demás: mínimos cuadrados es máxima verosimilitud, $\hat\beta$ es normal, la varianza residual es χ² e independiente de $\hat\beta$, y de ahí salen los intervalos t de cada coeficiente y las **regiones de confianza elípticas**.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) definió el estimador de mínimos cuadrados $\hat\beta=(X^\top X)^{-1}X^\top Y$ como la solución de un problema geométrico, y el [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) estudió cómo se reparte un error normal isótropo entre subespacios perpendiculares. Este capítulo pregunta qué tan bueno es $\hat\beta$ como estimador: si acierta en promedio, cuánto varía, si hay otro mejor y qué distribución tiene. Las respuestas dependen de lo que se suponga del error, y conviene separar los supuestos en dos pisos: los de Gauss y Markov, que solo hablan de medias y covarianzas, y la normalidad, que agrega el modelo de Laplace y Gauss. Se usan los momentos de vectores de [Probabilidad cap. 12](https://aaramirez.github.io/mate-probabilidad/12-momentos-de-vectores.html), la máxima verosimilitud de [Inferencia cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html) y los intervalos de [Inferencia cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html).

## Las hipótesis de Gauss-Markov: media cero, varianza constante, sin correlación

> **Imagínalo así.** Una balanza de cocina buena cumple tres cosas. No tiene sesgo: si pesas lo mismo muchas veces, el promedio da el peso verdadero. Es igual de precisa con medio kilo que con cinco. Y no tiene memoria: el error de una pesada no dice nada del de la siguiente. Los supuestos de Gauss y Markov piden eso a los errores del modelo, y nada más: ni que sean normales ni que sean independientes.

**Observación 4.1** (Las viviendas). Este capítulo usa dos modelos de las 1000 viviendas ficticias que genera `viviendas.py` con la semilla 2026. Uno es la recta de las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html): precio en miles de dólares contra área en m², con $\hat y=28{,}035+1{,}0005\,x$, $s=28{,}165$ y $S_{xx}=\sum(x_i-\bar x)^2=36\,816{,}7$. El otro es el modelo de referencia del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): el logaritmo del precio contra área, habitaciones, edad y barrio, con Los Pinos de referencia, $n=1000$, $p=9$ y una **suma de cuadrados de los errores** (*residual sum of squares*, SCE) igual a $31{,}192$.

**Definición 4.2** (modelo de Gauss-Markov). El **modelo lineal de Gauss-Markov** es $Y=X\beta+\varepsilon$ con $X$ una matriz fija de $n\times p$ y:

1. **rango completo**: $\operatorname{rango}X=p$, de modo que $X^\top X$ es invertible;
2. **media cero**: $E\varepsilon=0$, es decir, $EY=X\beta$;
3. **varianza constante** u **homocedasticidad** (*homoscedasticity*): $\operatorname{Var}\varepsilon_i=\sigma^2$ para todo $i$;
4. **sin correlación**: $\operatorname{Cov}(\varepsilon_i,\varepsilon_j)=0$ para $i\neq j$.

Los supuestos 3 y 4 juntos se escriben $\operatorname{Var}\varepsilon=\sigma^2I_n$.

Cada supuesto tiene su versión rota, y los capítulos siguientes las tratan. Si $X$ no tiene rango completo, hay columnas redundantes, como las seis indicadoras de barrio junto con la columna de unos: es la trampa de las indicadoras del [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html). Si $E\varepsilon\neq0$ porque falta una variable que importa, los coeficientes se sesgan: es la variable omitida del [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html). Si la varianza cambia, el error tiene **heterocedasticidad** (*heteroscedasticity*): en el modelo en niveles de las viviendas, las caras varían más que las baratas (Breusch-Pagan da $LM=110{,}6$), y el logaritmo lo corrige ($LM=8{,}71$, valor p $0{,}368$), como muestra el [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html). Si los errores se correlacionan, como los de ventas cercanas en el tiempo, hay **autocorrelación** (*autocorrelation*): el estadístico de Durbin-Watson del modelo de referencia, ordenado por fecha, es $1{,}693$, también del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html).

*Diagrama: **Tres matrices de covarianza de seis errores.** Tres cuadrículas de $6\times6$ con el tono de cada celda según su valor. A la izquierda, $\sigma^2I$: la diagonal pareja y ceros fuera, lo que piden Gauss y Markov. En el centro, una diagonal que crece: heterocedasticidad. A la derecha, bandas fuera de la diagonal que decrecen: correlación entre errores vecinos, como en ventas seguidas.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-1))

Con los dos primeros supuestos ya se sabe que $\hat\beta$ acierta en promedio; con los cuatro, cuánto varía.

**Teorema 4.3** (media y covarianza de los estimadores). En el modelo lineal con $\operatorname{rango}X=p$:

1. si $E\varepsilon=0$, $E\hat\beta=\beta$;
2. si además $\operatorname{Var}\varepsilon=\sigma^2I$, $\operatorname{Var}\hat\beta=\sigma^2(X^\top X)^{-1}$ y $E\,\text{SCE}=(n-p)\sigma^2$, de modo que $s^2=\text{SCE}/(n-p)$ es insesgado para $\sigma^2$.

**Demostración · [Teorema 4.3](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-momentos).** Sea $A=(X^\top X)^{-1}X^\top$, una matriz fija con $AX=I_p$. Entonces $\hat\beta=AY=A(X\beta+\varepsilon)=\beta+A\varepsilon$.

(1) Por linealidad de la esperanza, $E\hat\beta=\beta+A\,E\varepsilon=\beta$.

(2) $\operatorname{Var}\hat\beta=\operatorname{Var}(A\varepsilon)=A\,\sigma^2I\,A^\top=\sigma^2(X^\top X)^{-1}X^\top X(X^\top X)^{-1}=\sigma^2(X^\top X)^{-1}$. Para la suma de cuadrados, $e=(I-H)Y=(I-H)\varepsilon$, porque $(I-H)X=0$. Como $I-H$ es simétrica e idempotente ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\text{SCE}=e^\top e=\varepsilon^\top(I-H)\varepsilon$. Un número es su propia traza, y la traza es invariante por permutaciones cíclicas:

$$
E\,\text{SCE}=E\operatorname{tr}\bigl((I-H)\varepsilon\varepsilon^\top\bigr)=\operatorname{tr}\bigl((I-H)\,E\varepsilon\varepsilon^\top\bigr)=\sigma^2\operatorname{tr}(I-H)=\sigma^2(n-p),
$$

porque $E\varepsilon\varepsilon^\top=\operatorname{Var}\varepsilon=\sigma^2I$ y $\operatorname{tr}H=p$. $\blacksquare$

∎

La demostración no usó normalidad ni independencia: solo medias y covarianzas. El **error estándar** (*standard error*, EE) de cada coeficiente es la raíz de su varianza con $s^2$ en lugar de $\sigma^2$: $\text{EE}(\hat\beta_j)=s\sqrt{v_{jj}}$, con $v_{jj}$ el elemento $j$ de la diagonal de $(X^\top X)^{-1}$.

**Ejemplo 4.4** (los errores estándar de las viviendas). En la recta, $(X^\top X)^{-1}$ tiene en la posición de la pendiente $1/S_{xx}$ (se calcula en los ejercicios), así que $\operatorname{Var}\hat\beta_1=\sigma^2/S_{xx}$ y $\text{EE}(\hat\beta_1)=28{,}165/\sqrt{36\,816{,}7}=0{,}147$. En el modelo de referencia, $s^2=31{,}192/991=0{,}031475$, y los errores estándar del área y de las habitaciones son $0{,}000261$ y $0{,}00858$. Los dos estimadores tienen correlación $-0{,}828$: el área y las habitaciones se mueven juntas (su correlación parcial, descontando la edad y el barrio, es $0{,}828$), y cuando los datos empujan un coeficiente hacia arriba, el otro baja para compensar.

> **Laboratorio interactivo: Simula mil conjuntos de viviendas y mira la nube de (β̂₁, β̂₂) con su elipse de confianza; correlaciona las variables y mira cómo se estira**
>
> Las áreas son las de las 30 viviendas de La Colina. La segunda variable es el número de habitaciones real (correlación $0{,}847$ con el área) o una variable simulada con la correlación $\rho$ que elijas. Con semilla 2026 se simulan 1000 conjuntos de precios con la recta de La Colina con área y habitaciones, $32{,}5+0{,}598\,x_1+12{,}8\,x_2+\sigma\varepsilon$, y en cada uno se estiman los dos coeficientes. La gráfica, con ejes fijos, muestra la nube de los mil pares y la elipse de $\sigma^2(X^\top X)^{-1}$ que contiene el 95 %. La lectura compara la proporción dentro de la elipse con el 95 %, la correlación simulada de los estimadores con la teórica y sus desviaciones con $\sigma\sqrt{v_{jj}}$. Lleva $\rho$ a $0{,}95$ y a $-0{,}95$.
>
> Las 30 viviendas de La Colina fijan las áreas. Cada conjunto simulado toma precio = 32,5 + 0,598 · área + 12,8 · x₂ + σ ε con ε normal: los coeficientes que dio La Colina con área y habitaciones. Los ejes no cambian: así se ve cuánto se estira la nube.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-lab-1

## El teorema de Gauss-Markov, demostrado

Un estimador de $c^\top\beta$ (un coeficiente, una diferencia de coeficientes, una predicción) es **lineal** si es de la forma $a^\top Y$ con $a\in\mathbb R^n$ fijo, y es **insesgado** si $E\,a^\top Y=c^\top\beta$ para todo $\beta$. Como $E\,a^\top Y=a^\top X\beta$, insesgado significa $a^\top X\beta=c^\top\beta$ para todo $\beta$, es decir,

$$
X^\top a=c .\tag{4.1}
$$

**Ejemplo 4.5** (tres pendientes para La Colina). Con $c=(0,1)^\top$, la [(4.1)](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#eq:glm04-insesgado) pide $\sum a_i=0$ y $\sum a_ix_i=1$. Mínimos cuadrados usa $a_i=(x_i-\bar x)/S_{xx}$. El estimador de **grupos**, que Abraham Wald propuso en 1940, ordena por área, toma las 15 viviendas más chicas y las 15 más grandes y divide la diferencia de sus precios medios por la diferencia de sus áreas medias: $a_i=\pm\frac1{15}/(\bar x_{\text{grandes}}-\bar x_{\text{chicas}})$. El de **extremos** une la vivienda más chica (57 m²) con la más grande (188 m²): $a_i=\pm1/131$ en esas dos y 0 en las demás. Los tres cumplen las dos condiciones y son insesgados. Con los datos dan $1{,}0005$, $1{,}197$ y $0{,}934$, y sus varianzas son $\sigma^2\|a\|^2$: con $s$ en lugar de $\sigma$, errores estándar $0{,}147$, $0{,}183$ y $0{,}304$. Mínimos cuadrados gana, y no por suerte.

**Teorema 4.6** (Gauss-Markov). En el modelo de Gauss-Markov, $\hat\beta$ es el **mejor estimador lineal insesgado** (*best linear unbiased estimator*, MELI, o BLUE por su sigla en inglés) de $\beta$: para todo estimador lineal insesgado $\tilde\beta=CY$ (con $C$ fija de $p\times n$),

$$
\operatorname{Var}\tilde\beta-\operatorname{Var}\hat\beta\ \text{es semidefinida positiva},
$$

y en particular $\operatorname{Var}(c^\top\tilde\beta)\ge\operatorname{Var}(c^\top\hat\beta)$ para todo $c\in\mathbb R^p$. La igualdad para todo $c$ ocurre solo si $\tilde\beta=\hat\beta$.

La idea: todo estimador lineal insesgado es mínimos cuadrados más un trozo que no ve la media; ese trozo no está correlacionado con mínimos cuadrados, así que solo puede sumar varianza.

**Demostración · [Teorema 4.6](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-gm).** Sea $\tilde\beta=CY$ insesgado: $E\tilde\beta=CX\beta=\beta$ para todo $\beta$, es decir, $CX=I_p$. Escribe $C=A+D$ con $A=(X^\top X)^{-1}X^\top$ y $D=C-A$. Como $AX=I_p$, queda $DX=CX-AX=0$. Con $\operatorname{Var}Y=\sigma^2I$,

$$
\operatorname{Var}\tilde\beta=\sigma^2CC^\top=\sigma^2\bigl(AA^\top+AD^\top+DA^\top+DD^\top\bigr).
$$

Los términos cruzados se anulan: $DA^\top=DX(X^\top X)^{-1}=0$ y $AD^\top=(DA^\top)^\top=0$. Además $AA^\top=(X^\top X)^{-1}$. Entonces

$$
\operatorname{Var}\tilde\beta=\sigma^2(X^\top X)^{-1}+\sigma^2DD^\top=\operatorname{Var}\hat\beta+\sigma^2DD^\top .\tag{4.2}
$$

Para todo $c$, $c^\top DD^\top c=\|D^\top c\|^2\ge0$: la diferencia es semidefinida positiva. Si $\operatorname{Var}(c^\top\tilde\beta)=\operatorname{Var}(c^\top\hat\beta)$ para todo $c$, entonces $D^\top c=0$ para todo $c$, luego $D=0$ y $\tilde\beta=\hat\beta$. $\blacksquare$

∎

*Diagrama: **Gauss-Markov por diferencia de covarianzas.** De arriba abajo: un estimador lineal $\tilde\beta=CY$; insesgado para todo $\beta$ equivale a $CX=I$; se escribe $C=(X^\top X)^{-1}X^\top+D$ y entonces $DX=0$; al desarrollar $\operatorname{Var}\tilde\beta=\sigma^2CC^\top$ los términos cruzados llevan $DX=0$ y se anulan; queda $\operatorname{Var}\hat\beta+\sigma^2DD^\top$, y la diferencia es semidefinida positiva, con igualdad solo si $D=0$. Al costado, qué supuesto usa cada paso: la media cero, el rango completo, $\operatorname{Var}\varepsilon=\sigma^2I$, y ninguno usa normalidad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-2))

Hay una segunda demostración, geométrica, para un solo $c^\top\beta$. Los vectores de pesos insesgados forman el conjunto $\{a:X^\top a=c\}$, un plano afín paralelo a $\operatorname{col}(X)^\perp$, porque dos soluciones difieren en un vector del núcleo de $X^\top$. La varianza de $a^\top Y$ es $\sigma^2\|a\|^2$, así que el mejor estimador es el punto de ese plano más cercano al origen. Ese punto es el único del plano que está en $\operatorname{col}(X)$, $a^*=X(X^\top X)^{-1}c$, porque es perpendicular a la dirección del plano. Para cualquier otro $a$ del plano, $a-a^*\in\operatorname{col}(X)^\perp$ y, por Pitágoras, $\|a\|^2=\|a^*\|^2+\|a-a^*\|^2$. Y $a^{*\top}Y=c^\top(X^\top X)^{-1}X^\top Y=c^\top\hat\beta$. Los pesos de mínimos cuadrados de la pendiente, $(x_i-\bar x)/S_{xx}$, son una recta en $x$: una combinación de la columna de unos y la del área, un vector de $\operatorname{col}(X)$.

*Diagrama: **El estimador de menor varianza es el de menor norma.** En el espacio de los vectores de pesos $a$, la recta naranja $\{a:X^\top a=c\}$ de los pesos insesgados, paralela a $\operatorname{col}(X)^\perp$, y la recta azul $\operatorname{col}(X)$ por el origen. Se cortan en $a^*=X(X^\top X)^{-1}c$, el punto de la recta naranja más cercano al origen, con un ángulo recto. Otro vector $a$ de la recta está más lejos: $\|a\|^2=\|a^*\|^2+\|a-a^*\|^2$, y su varianza $\sigma^2\|a\|^2$ es mayor.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-3))

*Diagrama: **Tres pendientes insesgadas para La Colina.** Para mínimos cuadrados, grupos y extremos, la estimación con una barra de dos errores estándar: $1{,}0005$ (EE $0{,}147$), $1{,}197$ (EE $0{,}183$) y $0{,}934$ (EE $0{,}304$). Al costado, la eficiencia frente a mínimos cuadrados, el cociente de varianzas: 100 %, 64 % y 23 %. Las tres barras cubren el 1; la de extremos es dos veces más ancha.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-10))

> **Laboratorio interactivo: Compara mínimos cuadrados con otro estimador lineal insesgado y mira su varianza siempre mayor**
>
> Elige el otro estimador de la pendiente de La Colina: el de grupos, el de extremos o la mezcla $a_{\text{MCO}}+t\,d$, con $d$ un vector fijo (semilla 2026) que cumple $X^\top d=0$. Con semilla 2026 se simulan 4000 conjuntos de precios con la recta de La Colina y se dibujan los histogramas de las dos pendientes. La gráfica de la derecha pone los pesos $a_i$ de cada estimador contra el área: los de mínimos cuadrados forman una recta. La lectura comprueba que el otro es insesgado ($\sum a_i=0$, $\sum a_ix_i=1$), da las dos varianzas exactas y simuladas, la eficiencia y la descomposición $\|a\|^2=\|a_{\text{MCO}}\|^2+\|a-a_{\text{MCO}}\|^2$. Con la mezcla, mueve $t$ y busca el mínimo.
>
> Cada estimador lineal de la pendiente es una suma Σ aᵢ yᵢ de los 30 precios con pesos fijos aᵢ. Es insesgado si Σ aᵢ = 0 y Σ aᵢ xᵢ = 1. Los precios se simulan con la recta de La Colina, precio = 28,0 + 1,0 · área + 28,165 · ε.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-lab-2

Tres advertencias sobre lo que el teorema no dice. Compara solo estimadores **lineales** e **insesgados**: un estimador sesgado puede tener menor error cuadrático medio, como la regresión ridge de [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html), que acepta un sesgo a cambio de menos varianza ([sesgo y varianza](https://aaramirez.github.io/aprendizaje-estadistico/06-sesgo-y-varianza.html)). Un estimador no lineal, como la mediana de las pendientes entre pares de puntos, puede ganarle a mínimos cuadrados cuando los errores tienen colas pesadas. Y todo depende de $\operatorname{Var}\varepsilon=\sigma^2I$: si se rompe, el ganador cambia.

**Ejemplo 4.7** (un contraejemplo con heterocedasticidad). Supón que en La Colina la varianza del error crece con el cuadrado del área, $\operatorname{Var}\varepsilon_i=\sigma^2w_i$ con $w_i\propto x_i^2$. El estimador $(X^\top W^{-1}X)^{-1}X^\top W^{-1}Y$, con $W=\operatorname{diag}(w_i)$, que pesa menos las viviendas grandes y ruidosas, también es lineal e insesgado, y su varianza para la pendiente es el 71,0 % de la de mínimos cuadrados. Peor: el error estándar que informa mínimos cuadrados, calculado como si la varianza fuera constante, subestima su desviación real en un 23 %. Es el estimador de **mínimos cuadrados generalizados** (*generalized least squares*) de Alexander Aitken (1935), que el [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) demuestra que es el MELI cuando $\operatorname{Var}\varepsilon=\sigma^2W$.

> **Laboratorio interactivo: Un contraejemplo: rompe la varianza constante o la falta de correlación y mira cómo otro estimador lineal insesgado le gana a mínimos cuadrados**
>
> Elige qué supuesto romper: la varianza constante, con $\operatorname{Var}\varepsilon_i\propto\text{área}_i^\gamma$ en las 30 viviendas de La Colina, o la falta de correlación, con errores AR(1) $\varepsilon_i=\rho\,\varepsilon_{i-1}+\text{ruido}$ en una regresión contra el orden de la venta. Mueve $\gamma$ o $\rho$. Con semilla 2026 se simulan 4000 conjuntos y se dibujan los histogramas de la pendiente de mínimos cuadrados ordinarios y de la de mínimos cuadrados generalizados, que conoce la forma de la covarianza. La lectura da las varianzas exactas y simuladas, la eficiencia de mínimos cuadrados y el error estándar que mínimos cuadrados informaría frente a su desviación real. Con $\gamma=0$ o $\rho=0$ los dos coinciden.
>
> Con heterocedasticidad la regresión es precio contra área de las 30 viviendas de La Colina; con correlación, precio contra el orden de la venta (1 a 30), con errores AR(1): εᵢ = ρ εᵢ₋₁ + ruido. Los errores se escalan para que su varianza promedio sea la misma en todos los casos. El otro estimador es el de mínimos cuadrados generalizados, (XᵀΩ⁻¹X)⁻¹XᵀΩ⁻¹Y, lineal e insesgado.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-lab-3

## Agregar normalidad: el modelo de Laplace-Gauss

La historia de los dos pisos es la de los nombres. Carl Friedrich Gauss justificó mínimos cuadrados en 1809, en su libro sobre las órbitas de los planetas, suponiendo errores normales: con esa ley, la solución más probable es la que minimiza la suma de cuadrados. Pierre-Simon Laplace dio entre 1810 y 1812 la otra justificación, la del teorema central del límite: un error que es suma de muchas perturbaciones chicas es aproximadamente normal. En 1821 a 1823, en su *Theoria combinationis observationum*, Gauss demostró que mínimos cuadrados tiene la menor varianza entre los estimadores lineales insesgados sin suponer ninguna ley para los errores. Andréi Markov lo expuso en su libro de probabilidades de 1900, y la atribución a Markov se popularizó con un trabajo de Jerzy Neyman de 1934; de ahí el nombre doble.

**Definición 4.8** (modelo de Laplace-Gauss). El **modelo lineal normal** o **de Laplace-Gauss** es el modelo de Gauss-Markov con errores normales: $Y=X\beta+\varepsilon$, $\operatorname{rango}X=p$ y $\varepsilon\sim N_n(0,\sigma^2I)$; es decir, $Y\sim N_n(X\beta,\sigma^2I)$.

En una normal, no correlación es independencia, así que en este modelo los errores son independientes e idénticamente distribuidos. Un contraejemplo de lo que la normalidad agrega: con errores $\varepsilon_i=\sigma(T_i^2-1)/\sqrt2$, con $T_i$ normales estándar independientes, valen los cuatro supuestos de Gauss y Markov, pero los errores son asimétricos y $\hat\beta$ no es normal con $n$ chico; el teorema de Gauss y Markov sigue valiendo, las tablas de la $t$ no.

*Diagrama: **Lo que da cada piso de supuestos.** Tres recuadros anidados. Afuera, el modelo lineal con $EY=X\beta$ y rango completo: da $E\hat\beta=\beta$. Dentro, Gauss-Markov, con $\operatorname{Var}\varepsilon=\sigma^2I$: da $\operatorname{Var}\hat\beta=\sigma^2(X^\top X)^{-1}$, $Es^2=\sigma^2$ y que $\hat\beta$ es el MELI. En el centro, Laplace-Gauss, con errores normales: leyes exactas normal, χ², t y F; mínimos cuadrados igual a máxima verosimilitud, y $\hat\beta$ mejor entre todos los insesgados, no solo los lineales.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-4))

La última frase del diagrama merece su justificación. Con normalidad, la información de Fisher de $\beta$ es $X^\top X/\sigma^2$, y la cota de Cramér-Rao de [Inferencia cap. 5](https://aaramirez.github.io/mate-inferencia/05-estimadores-optimos.html) para estimadores insesgados de $c^\top\beta$ es $\sigma^2c^\top(X^\top X)^{-1}c$, que es exactamente la varianza de $c^\top\hat\beta$: mínimos cuadrados alcanza la cota y es el mejor entre **todos** los estimadores insesgados. Para $s^2$, que no alcanza su cota $2\sigma^4/n$ (su varianza es $2\sigma^4/(n-p)$), el resultado es el mismo por otra vía: $(\hat\beta,\text{SCE})$ es un estadístico suficiente y completo, y por el teorema de Lehmann y Scheffé, $\hat\beta$ y $s^2$ son los insesgados de varianza mínima.

## Mínimos cuadrados y máxima verosimilitud coinciden

El **estimador de máxima verosimilitud** (*maximum likelihood estimator*, EMV; el subíndice MV abrevia «máxima verosimilitud») es el valor del parámetro que hace más probable lo observado ([Inferencia cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)).

**Teorema 4.9** (mínimos cuadrados es máxima verosimilitud). En el modelo de Laplace-Gauss, los estimadores de máxima verosimilitud son

$$
\hat\beta_{\text{MV}}=\hat\beta=(X^\top X)^{-1}X^\top Y,\qquad \hat\sigma^2_{\text{MV}}=\frac{\text{SCE}}n ,\tag{4.3}
$$

y la log-verosimilitud máxima es $\hat\ell=-\frac n2\bigl(\log(2\pi\,\text{SCE}/n)+1\bigr)$.

La idea: en la densidad normal, $\beta$ solo aparece en la suma de cuadrados, con signo menos; maximizar en $\beta$ es minimizar esa suma, sea cual sea $\sigma$.

**Demostración · [Teorema 4.9](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-mv).** La densidad de $Y\sim N_n(X\beta,\sigma^2I)$ da la log-verosimilitud

$$
\ell(\beta,\sigma^2)=-\frac n2\log(2\pi\sigma^2)-\frac{\|Y-X\beta\|^2}{2\sigma^2}.\tag{4.4}
$$

**Paso 1.** Para cada $\sigma^2>0$ fijo, $\ell$ es una constante menos $\|Y-X\beta\|^2/(2\sigma^2)$, y se maximiza en $\beta$ exactamente donde $\|Y-X\beta\|^2$ es mínima: en $\hat\beta$, único porque $X$ tiene rango completo ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)). El maximizador no depende de $\sigma^2$.

**Paso 2.** Queda $g(\sigma^2)=\ell(\hat\beta,\sigma^2)=-\frac n2\log(2\pi\sigma^2)-\frac{\text{SCE}}{2\sigma^2}$. Su derivada es $g'(\sigma^2)=-\frac n{2\sigma^2}+\frac{\text{SCE}}{2\sigma^4}=\frac{\text{SCE}-n\sigma^2}{2\sigma^4}$, positiva para $\sigma^2<\text{SCE}/n$ y negativa después (si $\text{SCE}>0$, lo que ocurre con probabilidad 1 cuando $n>p$). Entonces $g$ tiene su máximo global en $\sigma^2=\text{SCE}/n$.

**Paso 3.** Como $\ell(\beta,\sigma^2)\le\ell(\hat\beta,\sigma^2)\le\ell(\hat\beta,\text{SCE}/n)$ para todo $(\beta,\sigma^2)$, el par [(4.3)](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#eq:glm04-mv) es el máximo global, y al sustituir, $\hat\ell=-\frac n2\log(2\pi\,\text{SCE}/n)-\frac n2$. $\blacksquare$

∎

El EMV de la varianza divide por $n$ y es sesgado: $E\hat\sigma^2_{\text{MV}}=\frac{n-p}n\sigma^2$. En La Colina, $\hat\sigma^2_{\text{MV}}=22\,210{,}7/30=740{,}36$ frente a $s^2=793{,}24$, un 7 % menos; en el modelo de referencia, $0{,}031192$ frente a $0{,}031475$, menos del 1 %. La log-verosimilitud máxima del modelo de referencia es $-500\bigl(\log(2\pi\cdot0{,}031192)+1\bigr)=314{,}86$, el número que usan los criterios de información de Akaike (*Akaike information criterion*, AIC) y bayesiano (*Bayesian information criterion*, BIC) del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html); la de La Colina, $-141{,}68$.

La coincidencia es una propiedad de la normal. Con errores de Laplace, de densidad proporcional a $e^{-|u|/b}$, la verosimilitud se maximiza minimizando $\sum|y_i-x_i^\top\beta|$: la regresión de mínima desviación absoluta, que estima la mediana condicional. Con errores $t$ de Student, el EMV pesa menos los residuos grandes. Mínimos cuadrados es el EMV solo de la normal; es el MELI con cualquier error que cumpla Gauss y Markov.

*Diagrama: **El mismo óptimo, visto de dos maneras.** Con las 30 viviendas de La Colina y el intercepto ya optimizado, dos curvas contra la pendiente $\beta_1$. A la izquierda, la suma de cuadrados perfilada, una parábola con mínimo $22\,210{,}7$ en $\beta_1=1{,}0005$. A la derecha, la log-verosimilitud normal perfilada, con máximo $-141{,}68$ en el mismo punto. Una línea punteada une los dos óptimos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-5))

> **Laboratorio interactivo: Mínimos cuadrados y máxima verosimilitud lado a lado: mueve β y mira la superficie de la suma de cuadrados y la de la log-verosimilitud normal con su óptimo en el mismo punto**
>
> Dos mapas del plano $(\beta_0,\beta_1)$ para las 30 viviendas de La Colina: a la izquierda, la suma de cuadrados $\text{SC}(\beta)$, con sus curvas de nivel; a la derecha, la verosimilitud normal relativa a su máximo, con $\sigma$ fijo o perfilado. Mueve $\beta$ con los deslizadores o arrastrando en cualquier mapa, y mueve $\sigma$. La lectura da $\text{SC}(\beta)$ y $\ell(\beta,\sigma)$, la identidad que las une y el óptimo de los dos mapas, $\hat\beta=(28{,}035;\,1{,}0005)$, que no se mueve con $\sigma$, junto con $\hat\sigma_{\text{MV}}=27{,}21$ y $s=28{,}165$.
>
> Mueve β con los deslizadores o haz clic o arrastra en cualquiera de los dos mapas. A la izquierda, más oscuro es menor suma de cuadrados; a la derecha, el tono es la verosimilitud relativa L(β, σ)/L(óptimo, σ): más oscuro es más verosímil. Cambia σ: con σ chico la verosimilitud se concentra y con σ grande se reparte, pero su máximo no se mueve.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-lab-4

## Leyes de los estimadores: β̂ normal, la varianza residual con χ² y su independencia

Con normalidad, las piezas del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) dan las distribuciones exactas.

**Teorema 4.10** (leyes de los estimadores). En el modelo de Laplace-Gauss, con $v_{jj}=[(X^\top X)^{-1}]_{jj}$:

1. $\hat\beta\sim N_p\bigl(\beta,\sigma^2(X^\top X)^{-1}\bigr)$;
2. $\text{SCE}/\sigma^2=(n-p)s^2/\sigma^2\sim\chi^2_{n-p}$;
3. $\hat\beta$ y $\text{SCE}$ son independientes;
4. para cada $j$, $T_j=\dfrac{\hat\beta_j-\beta_j}{s\sqrt{v_{jj}}}\sim t_{n-p}$;
5. $\dfrac{(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta)}{p\,s^2}\sim F_{p,\,n-p}$.

La idea: $\hat\beta$ es función de la proyección de $Y$ sobre $\operatorname{col}(X)$ y SCE de la proyección sobre su complemento, y por Cochran esas dos proyecciones son independientes.

**Demostración · [Teorema 4.10](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-leyes).** (1) $\hat\beta=AY$ es una transformación lineal de un vector normal: es normal, con la media y la covarianza del [Teorema 4.3](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-momentos).

(2) y (3). Sea $V=\operatorname{col}(X)$. Como $X^\top(I-H)=0$, $X^\top Y=X^\top HY$, así que $\hat\beta=(X^\top X)^{-1}X^\top(HY)$ es función de $P_VY=HY$. Por otro lado, $\text{SCE}=\|(I-H)Y\|^2=\|P_{V^\perp}Y\|^2$. Con $\mathbb R^n=V\oplus V^\perp$, el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) dice que $P_VY$ y $P_{V^\perp}Y$ son independientes, y entonces también lo son $\hat\beta$ y SCE, funciones de cada una. Además $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$, central porque $P_{V^\perp}X\beta=0$.

(4) $Z_j=(\hat\beta_j-\beta_j)/(\sigma\sqrt{v_{jj}})\sim N(0,1)$ por (1), es independiente de $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$ por (3), y

$$
T_j=\frac{Z_j}{\sqrt{\dfrac{\text{SCE}/\sigma^2}{n-p}}},
$$

que es por definición una $t_{n-p}$ ([Probabilidad cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)).

(5) $X(\hat\beta-\beta)=HY-X\beta=H(Y-X\beta)=P_V\varepsilon$, así que $(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta)=\|P_V\varepsilon\|^2\sim\sigma^2\chi^2_p$ por la proyección de una normal isótropa ([cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html)), independiente de SCE. El cociente de las dos χ² divididas por sus grados de libertad es $F_{p,n-p}$. $\blacksquare$

∎

*Diagrama: **De dónde sale cada ley.** $Y\sim N_n(X\beta,\sigma^2I)$ se parte en dos proyecciones perpendiculares: $HY$, sobre $\operatorname{col}(X)$, de dimensión $p$, y $(I-H)Y$, sobre su complemento, de dimensión $n-p$. De la primera sale $\hat\beta\sim N_p(\beta,\sigma^2(X^\top X)^{-1})$; de la segunda, $\text{SCE}\sim\sigma^2\chi^2_{n-p}$. Cochran las une: son independientes. Juntas dan la $t_{n-p}$ de cada coeficiente y la $F_{p,n-p}$ de la región conjunta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-6))

Sin normalidad, los puntos 1 a 5 valen de manera aproximada cuando $n$ es grande: si los errores son independientes con varianza $\sigma^2$ y ninguna fila de $X$ domina (las $h_{ii}$ tienden a cero), una versión del teorema central del límite de [Probabilidades avanzadas cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html) da que $\hat\beta$ es asintóticamente normal; se enuncia sin demostrar. Con 991 grados de libertad, y residuos casi normales (asimetría $-0{,}065$, curtosis $3{,}12$, Jarque-Bera $p=0{,}51$), el modelo de referencia está del lado seguro.

## Intervalos para cada coeficiente y regiones de confianza elípticas

Del punto 4 sale el intervalo de cada coeficiente, como en [Inferencia cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html).

**Corolario 4.11** (intervalo t de un coeficiente). En el modelo de Laplace-Gauss, $\hat\beta_j\pm t_{n-p;\alpha/2}\,s\sqrt{v_{jj}}$ es un intervalo de confianza exacto de nivel $1-\alpha$ para $\beta_j$. Más en general, $c^\top\hat\beta\pm t_{n-p;\alpha/2}\,s\sqrt{c^\top(X^\top X)^{-1}c}$ lo es para $c^\top\beta$.

**Demostración · [Corolario 4.11](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-ic).** $P\bigl(|T_j|\le t_{n-p;\alpha/2}\bigr)=1-\alpha$ por el [Teorema 4.10](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-leyes), y la desigualdad $|\hat\beta_j-\beta_j|\le t_{n-p;\alpha/2}\,s\sqrt{v_{jj}}$ es la misma. Para $c^\top\beta$, $c^\top\hat\beta\sim N(c^\top\beta,\sigma^2c^\top(X^\top X)^{-1}c)$ es función de $\hat\beta$, independiente de SCE, y el mismo argumento da una $t_{n-p}$. $\blacksquare$

∎

**Ejemplo 4.12** (los intervalos del modelo de referencia). Con $t_{991;0{,}025}=1{,}9624$, el coeficiente del área, $0{,}007162$ con EE $0{,}000261$, tiene intervalo $(0{,}00665;\,0{,}00767)$. Como la respuesta es el logaritmo del precio, un metro cuadrado más multiplica el precio por $e^{0{,}007162}$: sube un $0{,}72$ %, con intervalo $(0{,}67\,\%;\,0{,}77\,\%)$, a igualdad de habitaciones, edad y barrio. Las habitaciones, $0{,}0232$ con intervalo $(0{,}0064;\,0{,}0400)$: entre $0{,}6$ % y $4{,}1$ % por habitación, a igual área. La edad, $(-0{,}00529;\,-0{,}00387)$. Centro, $(0{,}226;\,0{,}295)$ frente a Los Pinos: entre un 25 % y un 34 % más caro a igualdad de lo demás. Ningún intervalo contiene el cero.

*Diagrama: **Los ocho intervalos del modelo de referencia.** Cada coeficiente con su intervalo t al 95 % sobre un eje común en log del precio, de $-0{,}25$ a $0{,}35$; el área por 10 m² y la edad por 10 años para que se vean. De arriba abajo: área (por 10 m²) $0{,}072$, habitaciones $0{,}023$, edad (por 10 años) $-0{,}046$, Centro $0{,}261$, El Parque $0{,}161$, La Colina $0{,}056$, San Rafael $-0{,}095$, El Puerto $-0{,}153$. Ninguno cruza la línea del cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-8))

Dos intervalos al 95 % no forman una región conjunta al 95 %. Para varios coeficientes a la vez se usa el punto 5 sobre un subconjunto.

**Teorema 4.13** (región de confianza elíptica). Sea $S$ un conjunto de $q$ índices, $\hat\beta_S$ y $\beta_S$ los subvectores correspondientes y $V_{S}$ el bloque de $(X^\top X)^{-1}$ en esas filas y columnas. En el modelo de Laplace-Gauss,

$$
\Bigl\{\beta_S:\ (\hat\beta_S-\beta_S)^\top V_{S}^{-1}(\hat\beta_S-\beta_S)\le q\,s^2F_{q,\,n-p;\alpha}\Bigr\}\tag{4.5}
$$

es una región de confianza exacta de nivel $1-\alpha$ para $\beta_S$: un elipsoide centrado en $\hat\beta_S$. Con $S$ todos los índices, $V_{S}^{-1}=X^\top X$ y $q=p$.

**Demostración · [Teorema 4.13](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-region).** Por el punto 1 del [Teorema 4.10](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-leyes), $\hat\beta_S\sim N_q(\beta_S,\sigma^2V_{S})$, con $V_{S}$ invertible por ser un bloque principal de una matriz definida positiva. Con $V_{S}=LL^\top$ (Cholesky), $L^{-1}(\hat\beta_S-\beta_S)/\sigma\sim N_q(0,I)$, así que $(\hat\beta_S-\beta_S)^\top V_{S}^{-1}(\hat\beta_S-\beta_S)/\sigma^2\sim\chi^2_q$. Es función de $\hat\beta$, independiente de $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$, y el cociente

$$
\frac{(\hat\beta_S-\beta_S)^\top V_{S}^{-1}(\hat\beta_S-\beta_S)/q}{s^2}\sim F_{q,n-p}.
$$

La probabilidad de que sea $\le F_{q,n-p;\alpha}$ es $1-\alpha$, y ese suceso es que $\beta_S$ esté en [(4.5)](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#eq:glm04-elipse). Como $V_{S}^{-1}$ es definida positiva, el conjunto es un elipsoide, con ejes en los vectores propios de $V_{S}$. $\blacksquare$

∎

**Ejemplo 4.14** (el área y las habitaciones a la vez). Con $q=2$ y $F_{2,991;0{,}05}=3{,}005$, la región para $(\beta_{\text{área}},\beta_{\text{hab}})$ es una elipse inclinada hacia abajo, porque sus estimadores tienen correlación $-0{,}828$. El rectángulo de los dos intervalos individuales no coincide con ella. La esquina $(0{,}00767;\,0{,}0400)$, con los dos coeficientes en el borde de arriba, está dentro del rectángulo pero da $F=22{,}42$: muy fuera de la elipse. Es una combinación incompatible con los datos, porque si el área valiera más, las habitaciones tendrían que valer menos. La esquina $(0{,}00767;\,0{,}0064)$ da $F=2{,}11$: dentro. Y la elipse se sale del rectángulo por esas esquinas: su sombra sobre el eje del área va de $0{,}00652$ a $0{,}00780$. El rectángulo cubre a los dos coeficientes a la vez con probabilidad $92{,}4$ %, no 95 %: el [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html) trata cómo corregir eso (Bonferroni, Scheffé).

*Diagrama: **La elipse contra el rectángulo.** La región conjunta al 95 % de los coeficientes del área y de las habitaciones, una elipse inclinada hacia abajo con centro en $(0{,}00716;\,0{,}0232)$, y encima, punteado, el rectángulo de los dos intervalos t individuales. Las esquinas de arriba a la derecha y de abajo a la izquierda, en rojo, quedan dentro del rectángulo y fuera de la elipse ($F=22{,}4$); las otras dos, en verde, dentro de la elipse ($F=2{,}1$). Al costado: el valor crítico 3,005, la correlación $-0{,}83$ y la cobertura conjunta del rectángulo, 92,4 %.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-7))

### Práctica (en la terminal): La elipse de confianza contra los dos intervalos

Vas a ajustar el modelo de referencia con `statsmodels`, extraer la covarianza estimada de los coeficientes del área y de las habitaciones con `cov_params()` y dibujar su elipse de confianza junto al rectángulo de los dos intervalos. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `elipse_confianza.py` dentro de `modelos-lineales`.

```
"""Elipse de confianza conjunta de dos coeficientes frente a sus dos intervalos individuales.

Uso: python elipse_confianza.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy import stats
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d.precio)
modelo = smf.ols('log_precio ~ area + habitaciones + edad + C(barrio, Treatment("Los Pinos"))', data=d).fit()

par = ["area", "habitaciones"]
b = modelo.params[par].to_numpy()
V = modelo.cov_params().loc[par, par].to_numpy()       # s^2 por el bloque de (X'X)^-1
ic = modelo.conf_int(alpha=0.05).loc[par].to_numpy()   # intervalos t individuales al 95 %
gl = modelo.df_resid                                   # n - p = 991
q = 2
f_crit = stats.f.isf(0.05, q, gl)
print("coeficientes:", b)
print("errores estándar:", np.sqrt(np.diag(V)))
print("correlación entre los dos estimadores:", round(V[0, 1] / np.sqrt(V[0, 0] * V[1, 1]), 4))
print("intervalos al 95 %:\n", ic)
print("F crítico con", q, "y", int(gl), "gl:", round(f_crit, 4))

# Elipse: { beta : (beta - b)' V^-1 (beta - b) <= q F }
valores, vectores = np.linalg.eigh(V)
t = np.linspace(0, 2 * np.pi, 400)
circulo = np.vstack([np.cos(t), np.sin(t)])
elipse = b[:, None] + vectores @ (np.sqrt(q * f_crit * valores)[:, None] * circulo)

Vi = np.linalg.inv(V)
def f_de(punto):
    dlt = np.asarray(punto) - b
    return dlt @ Vi @ dlt / q
for esquina in [(ic[0, 1], ic[1, 1]), (ic[0, 1], ic[1, 0]), (ic[0, 0], ic[1, 0]), (ic[0, 0], ic[1, 1])]:
    dentro = "dentro" if f_de(esquina) <= f_crit else "FUERA"
    print(f"esquina ({esquina[0]:.5f}; {esquina[1]:.5f}): F = {f_de(esquina):.3f} -> {dentro} de la elipse")

plt.figure(figsize=(6, 5))
plt.plot(elipse[0], elipse[1], label="región conjunta al 95 %")
plt.gca().add_patch(plt.Rectangle((ic[0, 0], ic[1, 0]), ic[0, 1] - ic[0, 0], ic[1, 1] - ic[1, 0],
                                  fill=False, ls="--", color="k", label="dos intervalos al 95 %"))
plt.plot(*b, "o", label="estimación")
plt.xlabel("coeficiente del área (log precio por m²)")
plt.ylabel("coeficiente de las habitaciones")
plt.legend()
plt.tight_layout()
plt.savefig("elipse_confianza.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python elipse_confianza.py
```

3. Mira la salida y la figura `elipse_confianza.png`. Cambia `par` por `["area", "edad"]` y vuelve a correrlo.

**Qué observar:** los coeficientes son $0{,}007162$ y $0{,}023187$, con errores estándar $0{,}000261$ y $0{,}00858$ y correlación $-0{,}8283$; los intervalos son $(0{,}00665;\,0{,}00767)$ y $(0{,}00635;\,0{,}04002)$, y el F crítico, $3{,}0048$. Dos esquinas del rectángulo dan $F=22{,}424$ y quedan **fuera** de la elipse: hay puntos dentro de los dos intervalos y fuera de la región conjunta. Las otras dos dan $F=2{,}106$ y quedan dentro. Con el área y la edad, casi sin correlación entre sí, la elipse casi no se inclina y el rectángulo la aproxima mejor.

*Diagrama: **¿Qué hacer si falla un supuesto?** Un diagrama de decisión con cinco preguntas en fila. ¿El rango de $X$ es $p$? Si no, hay variables redundantes: quitar una indicadora o revisar la multicolinealidad (caps. 9 y 10). ¿$E\varepsilon=0$? Si no, falta una variable y $\hat\beta$ está sesgado (cap. 7). ¿Varianza constante? Si no, $\hat\beta$ sigue insesgado pero no es el MELI: errores estándar robustos o mínimos cuadrados ponderados (cap. 8). ¿Sin correlación? Si no, lo mismo: mínimos cuadrados generalizados y Durbin-Watson (cap. 8). ¿Errores normales? Si no, con $n$ grande las $t$ y $F$ son aproximadas; con $n$ chico, transformar o remuestrear. Si todo se cumple, la inferencia exacta de este capítulo.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#04-diagrama-9))

> **En la práctica.** **Errores estándar, covarianzas y elipses en el software.** En `statsmodels`, `OLS(...).fit()` devuelve `params` ($\hat\beta$), `bse` (los errores estándar $s\sqrt{v_{jj}}$), `cov_params()` ($s^2(X^\top X)^{-1}$), `conf_int()` (los intervalos t), `scale` ($s^2$) y `llf` (la log-verosimilitud máxima del [Teorema 4.9](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-mv)); con `fit(cov_type="HC3")` cambia los errores estándar por los robustos a la heterocedasticidad del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html). En R, `coef`, `vcov`, `confint` y `logLik` sobre un `lm`, y `car::confidenceEllipse` dibuja la elipse. `LinearRegression` de scikit-learn da los mismos $\hat\beta$ pero no errores estándar: está hecho para predecir, no para inferir. El razonamiento de Gauss y Markov vive en las plataformas de pruebas A/B: la técnica de ajuste por datos previos al experimento (*Controlled-experiment Using Pre-Experiment Data*, CUPED), publicada por un equipo de Microsoft en 2013, ajusta la diferencia entre grupos por una covariable medida antes del experimento; es una regresión, sigue insesgada y tiene menos varianza, así que el mismo experimento detecta efectos más chicos. Y los modelos de valuación automática de viviendas, los modelos hedónicos, informan sus coeficientes con intervalos como los de este capítulo.

## Ejercicios

**Ejercicio 4.1** ★☆☆. Con las 30 viviendas de La Colina, calcula el error estándar de la pendiente y su intervalo al 95 %, sabiendo que $t_{28;0{,}025}=2{,}048$.

**Pista.** $\text{EE}(\hat\beta_1)=s/\sqrt{S_{xx}}$.

**Solución.** $\text{EE}=28{,}165/\sqrt{36\,816{,}7}=28{,}165/191{,}88=0{,}1468$, y el intervalo es $1{,}0005\pm2{,}048\cdot0{,}1468=(0{,}700;\,1{,}301)$: entre 700 y 1300 dólares por m².

**Ejercicio 4.2** ★☆☆. En el modelo de referencia, traduce a porcentaje el coeficiente de El Puerto, $-0{,}1528$, y explica qué compara.

**Pista.** Con la respuesta en logaritmo, un coeficiente $b$ de una indicadora multiplica el precio por $e^b$.

**Solución.** $e^{-0{,}1528}-1=-0{,}142$: una vivienda en El Puerto vale un 14,2 % menos que una de Los Pinos, la referencia, con la misma área, habitaciones y edad.

**Ejercicio 4.3** ★★☆. Demuestra que $E\,\text{SCE}=(n-p)\sigma^2$ cuando $\operatorname{Var}\varepsilon=\sigma^2I$ sin usar la traza: con una base ortonormal de $\operatorname{col}(X)^\perp$.

**Pista.** Si $q_1,\dots,q_{n-p}$ es una base ortonormal de $\operatorname{col}(X)^\perp$, $\text{SCE}=\sum_j(q_j^\top\varepsilon)^2$.

**Solución.** $e=(I-H)\varepsilon=P_{V^\perp}\varepsilon$ y $\|P_{V^\perp}\varepsilon\|^2=\sum_{j=1}^{n-p}(q_j^\top\varepsilon)^2$. Cada término tiene esperanza $\operatorname{Var}(q_j^\top\varepsilon)=q_j^\top\sigma^2Iq_j=\sigma^2$, porque $Eq_j^\top\varepsilon=0$. Sumando, $E\,\text{SCE}=(n-p)\sigma^2$. No hace falta independencia ni normalidad.

**Ejercicio 4.4** ★★☆. Demuestra que el estimador de grupos de La Colina es insesgado y que su varianza es $\sigma^2\cdot\frac{2/15}{(\bar x_g-\bar x_c)^2}$. Con $\bar x_g-\bar x_c=56{,}2$ (las áreas medias de las 15 grandes y las 15 chicas), calcula su eficiencia frente a mínimos cuadrados.

**Pista.** Sus pesos son $1/(15\Delta)$ en las grandes y $-1/(15\Delta)$ en las chicas, con $\Delta=\bar x_g-\bar x_c$.

**Solución.** $\sum a_i=15/(15\Delta)-15/(15\Delta)=0$ y $\sum a_ix_i=(15\bar x_g-15\bar x_c)/(15\Delta)=1$: insesgado. $\|a\|^2=30/(15\Delta)^2=(2/15)/\Delta^2$. La eficiencia es $\frac{1/S_{xx}}{(2/15)/\Delta^2}=\frac{\Delta^2}{(2/15)S_{xx}}=\frac{56{,}2^2}{0{,}1333\cdot36\,816{,}7}=0{,}643$: el 64 %.

**Ejercicio 4.5** ★★☆. En la regresión simple con $X=[\mathbf 1\ x]$, calcula $(X^\top X)^{-1}$ y deduce $\operatorname{Var}\hat\beta_1=\sigma^2/S_{xx}$, $\operatorname{Var}\hat\beta_0=\sigma^2\sum x_i^2/(nS_{xx})$ y $\operatorname{Corr}(\hat\beta_0,\hat\beta_1)=-\bar x/\sqrt{\sum x_i^2/n}$.

**Pista.** $X^\top X=\begin{pmatrix}n&\sum x_i\\\sum x_i&\sum x_i^2\end{pmatrix}$ y su determinante es $nS_{xx}$.

**Solución.** $(X^\top X)^{-1}=\frac1{nS_{xx}}\begin{pmatrix}\sum x_i^2&-\sum x_i\\-\sum x_i&n\end{pmatrix}$, porque $n\sum x_i^2-(\sum x_i)^2=nS_{xx}$. La diagonal da las dos varianzas, y la correlación es $\frac{-\sum x_i}{\sqrt{n\sum x_i^2}}=-\bar x/\sqrt{\sum x_i^2/n}$. Con las áreas de La Colina, $\bar x=100{,}1$, la correlación es cercana a $-0{,}94$: por eso las curvas de nivel del laboratorio de mínimos cuadrados y máxima verosimilitud son elipses tan alargadas.

**Ejercicio 4.6** ★★☆. Calcula la log-verosimilitud máxima del modelo de referencia a partir de $\text{SCE}=31{,}192$ y $n=1000$, y el sesgo relativo de $\hat\sigma^2_{\text{MV}}$.

**Pista.** Usa el [Teorema 4.9](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#glm04-mv); el sesgo relativo es $E\hat\sigma^2_{\text{MV}}/\sigma^2-1$.

**Solución.** $\hat\ell=-500\bigl(\log(2\pi\cdot0{,}031192)+1\bigr)=-500(-1{,}6297+1)=314{,}86$. El sesgo relativo es $(n-p)/n-1=-p/n=-0{,}009$: el EMV subestima $\sigma^2$ en un 0,9 %.

**Ejercicio 4.7** ★★★. Demuestra el teorema de Gauss-Markov para un solo $c^\top\beta$ con el argumento geométrico: los pesos insesgados forman el plano afín $\{a:X^\top a=c\}$ y el de menor norma es $a^*=X(X^\top X)^{-1}c$.

**Pista.** Muestra que $a^*$ cumple $X^\top a^*=c$, que $a-a^*\in\ker X^\top=\operatorname{col}(X)^\perp$ para todo $a$ del plano y usa Pitágoras.

**Solución.** $X^\top a^*=X^\top X(X^\top X)^{-1}c=c$. Si $X^\top a=c$, entonces $X^\top(a-a^*)=0$: $a-a^*\perp\operatorname{col}(X)$, mientras que $a^*\in\operatorname{col}(X)$. Por Pitágoras, $\|a\|^2=\|a^*\|^2+\|a-a^*\|^2\ge\|a^*\|^2$, con igualdad solo si $a=a^*$. Como $\operatorname{Var}(a^\top Y)=\sigma^2\|a\|^2$, el mínimo es $a^*$, y $a^{*\top}Y=c^\top(X^\top X)^{-1}X^\top Y=c^\top\hat\beta$.

**Ejercicio 4.8** ★★★. Demuestra que en un modelo con intercepto y dos variables $x_1,x_2$ la correlación entre $\hat\beta_1$ y $\hat\beta_2$ es el opuesto de la correlación muestral entre $x_1$ y $x_2$. Explica por qué en el modelo de referencia la correlación $-0{,}828$ coincide con la correlación parcial entre área y habitaciones, $0{,}828$, y no con la simple, $0{,}829$.

**Pista.** Por Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), el bloque de $(X^\top X)^{-1}$ de $(\beta_1,\beta_2)$ es la inversa de $\tilde X^\top\tilde X$, con $\tilde X$ las dos columnas purgadas de las demás.

**Solución.** Con intercepto, purgar es centrar: el bloque es $\begin{pmatrix}S_{11}&S_{12}\\S_{12}&S_{22}\end{pmatrix}^{-1}=\frac1{S_{11}S_{22}-S_{12}^2}\begin{pmatrix}S_{22}&-S_{12}\\-S_{12}&S_{11}\end{pmatrix}$, y la correlación es $-S_{12}/\sqrt{S_{11}S_{22}}=-r_{12}$. En el modelo de referencia hay además edad y barrio, y las columnas se purgan de ellas: la correlación de los estimadores es menos la correlación entre los residuos del área y de las habitaciones contra edad y barrio, que es la correlación parcial, $0{,}828$.

**Ejercicio 4.9** ★★★. Demuestra que la sombra de la elipse [(4.5)](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html#eq:glm04-elipse) sobre el eje de $\beta_j$ es el intervalo $\hat\beta_j\pm\sqrt{qF_{q,n-p;\alpha}}\,s\sqrt{v_{jj}}$, y calcúlala para el área con $q=2$. ¿Por qué es más ancha que el intervalo t?

**Pista.** Maximiza $\beta_j$ sobre la elipse con Cauchy-Schwarz en el producto interno $\langle u,w\rangle=u^\top V_{S}^{-1}w$.

**Solución.** Sea $\delta=\beta_S-\hat\beta_S$ con $\delta^\top V_{S}^{-1}\delta\le k^2$, $k^2=qs^2F$. Con $e_j$ el vector canónico, $\delta_j=e_j^\top\delta=(V_{S}e_j)^\top V_{S}^{-1}\delta\le\sqrt{e_j^\top V_{S}e_j}\sqrt{\delta^\top V_{S}^{-1}\delta}\le\sqrt{v_{jj}}\,k$, con igualdad para $\delta$ proporcional a $V_{S}e_j$. Para el área, $\sqrt{2\cdot3{,}0048}=2{,}4515$ y la sombra es $0{,}007162\pm2{,}4515\cdot0{,}000261=(0{,}00652;\,0{,}00780)$, más ancha que el intervalo t porque $2{,}4515>1{,}9624$: la elipse protege a todas las combinaciones a la vez. Es la idea de Scheffé del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html).

## Con la IA

### Prompt para la IA: ¿Qué supuesto uso aquí?

```
Dame ocho afirmaciones sobre mínimos cuadrados (que $\hat\beta$ es insesgado, que $s^2$ es insesgado, que $\hat\beta$ es el MELI, que $\hat\beta$ es normal, que el intervalo t es exacto, que $\hat\beta$ es el EMV, que $\hat\beta$ y $s^2$ son independientes, que $\hat\beta$ es asintóticamente normal). Para cada una yo diré qué supuestos necesita: rango completo, media cero, varianza constante, sin correlación, normalidad o $n$ grande. Corrígeme cuando pida de más o de menos.
```

### Prompt para la IA: Revisa mi demostración de Gauss-Markov

```
Te voy a pasar mi demostración del teorema de Gauss-Markov. Revisa dónde uso que el estimador es insesgado para todo $\beta$ (y no solo para un valor), por qué se anulan los términos cruzados, qué supuesto de covarianza uso y si la conclusión de semidefinida positiva está bien justificada. Señala el primer paso equivocado sin darme la demostración correcta.
```

## La idea clave

Si los errores tienen media cero, varianza constante y no se correlacionan, todo estimador lineal insesgado es mínimos cuadrados más un trozo perpendicular a $\operatorname{col}(X)$, que solo suma varianza: mínimos cuadrados es el MELI, sin suponer normalidad. Si se rompe la varianza constante o la falta de correlación, otro estimador lineal insesgado le gana. Agregar normalidad da todo lo demás: mínimos cuadrados es máxima verosimilitud, $\hat\beta$ es normal, SCE es $\sigma^2\chi^2_{n-p}$ e independiente de $\hat\beta$ por Cochran, y de ahí salen los intervalos t de cada coeficiente y las regiones elípticas para varios a la vez, que no son el rectángulo de los intervalos. **Mínimos cuadrados es el mejor estimador lineal insesgado sin necesidad de suponer normalidad.**

## Pruébate

### Pruébate

- **¿Qué supuestos necesita $E\hat\beta=\beta$?**
  Respuesta: Solo rango completo y $E\varepsilon=0$; no hace falta nada sobre la varianza.
- **¿Por qué $s^2$ divide por $n-p$ y no por $n$?**
  Respuesta: Porque $E\,\text{SCE}=(n-p)\sigma^2$: los residuos viven en un subespacio de dimensión $n-p$.
- **¿Qué significa MELI?**
  Respuesta: Mejor estimador lineal insesgado: entre los estimadores $CY$ con $E\,CY=\beta$, el de menor covarianza en el orden semidefinido.
- **¿Le puede ganar a mínimos cuadrados un estimador sesgado?**
  Respuesta: Sí, en error cuadrático medio; Gauss-Markov solo compara insesgados, por ejemplo ridge puede tener menor error.
- **¿Qué agrega la normalidad?**
  Respuesta: Las leyes exactas (normal, χ², t, F), que mínimos cuadrados sea máxima verosimilitud y que $\hat\beta$ sea el mejor entre todos los insesgados.
- **¿Por qué un punto puede estar dentro de los dos intervalos y fuera de la elipse?**
  Respuesta: Porque los estimadores están correlacionados: la elipse descarta combinaciones que los datos no apoyan a la vez, como los dos coeficientes en su extremo alto cuando su correlación es negativa.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el estimador de James-Stein y por qué tiene menor error cuadrático total que la media (o que $\hat\beta$) cuando se estiman tres o más parámetros a la vez?
   Pista: busca «James-Stein estimator Stein paradox inadmissibility».
2. ¿Qué estiman los errores estándar de Eicker-Huber-White (*heteroskedasticity-consistent*, HC0 a HC3) y por qué HC3 se recomienda con muestras chicas?
   Pista: busca «heteroskedasticity consistent standard errors HC3 Long Ervin».
3. ¿Cuál es la eficiencia relativa de la regresión de mínima desviación absoluta frente a mínimos cuadrados cuando los errores son normales, y cuándo le gana?
   Pista: busca «least absolute deviations asymptotic relative efficiency 2/pi».
4. ¿Qué discutió R. L. Plackett en 1949 sobre la historia de mínimos cuadrados y la atribución del teorema a Gauss y a Markov?
   Pista: busca «Plackett 1949 historical note method of least squares Biometrika».
5. ¿Qué es la estimación con el estimador de Theil-Sen (la mediana de las pendientes entre pares) y por qué es robusto?
   Pista: busca «Theil-Sen estimator breakdown point».

## Para saber más

### Para saber más

- [Gauss–Markov theorem](https://en.wikipedia.org/wiki/Gauss%E2%80%93Markov_theorem) · el enunciado, la demostración y la historia del nombre, en inglés
- [Ordinary least squares](https://en.wikipedia.org/wiki/Ordinary_least_squares) · propiedades de mínimos cuadrados con y sin normalidad, en inglés
- [Confidence region](https://en.wikipedia.org/wiki/Confidence_region) · regiones de confianza elípticas en la regresión, en inglés
- [statsmodels: RegressionResults](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.html) · params, bse, cov_params, conf_int y llf, en inglés
- [R: confint](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/confint.html) · los intervalos de confianza de los coeficientes en R, en inglés
- [Improving the Sensitivity of Online Controlled Experiments (CUPED)](https://exp-platform.com/Documents/2013-02-CUPED-ImprovingSensitivityOfControlledExperiments.pdf) · el ajuste por covariables en pruebas A/B, en inglés

---

# La hipótesis lineal general y el análisis de la varianza

*¿Valen lo mismo los seis barrios, a igual área, habitaciones y edad? ¿Sobran a la vez las habitaciones y la edad? ¿Es el efecto del área el 0,68 % por metro cuadrado que daba una tasación anterior? Las tres preguntas tienen la misma forma, $C\beta=d$, y una sola prueba las responde: ajustar el modelo con la restricción y sin ella, y medir cuánto empeora el ajuste. Este capítulo demuestra que esa diferencia de sumas de cuadrados, bien escalada, tiene distribución **F**, que la prueba es la **razón de verosimilitudes**, arma la **tabla de análisis de la varianza**, separa las sumas de cuadrados **secuenciales** de las **parciales** y cierra con los **intervalos de predicción** del modelo múltiple, que fijan el precio de una vivienda nueva en La Colina.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dio la ley de $\hat\beta$ y de $s^2$ bajo normalidad, y con ellas una prueba $t$ para cada coeficiente y una región de confianza elíptica para todos. Pero muchas preguntas no son sobre un coeficiente: «los barrios no importan» son cinco igualdades a la vez, y «un metro cuadrado vale lo que media habitación» compara dos coeficientes. Este capítulo trata todas esas preguntas con una sola herramienta. Usa la proyección y la matriz sombrero del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) y las distribuciones χ², $t$ y $F$ de [Probabilidad](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html).

## Hipótesis de la forma Cβ = d

> **Imagínalo así.** Un tasador te dice: «en esta ciudad el barrio no cambia el precio, solo el tamaño y la edad». Para comprobarlo no basta con mirar los coeficientes de los barrios uno por uno. Le pides que tase las mil viviendas con su regla (todos los barrios iguales) y tú las tasas con la tuya (cada barrio con su efecto). Tu tasación siempre se equivoca menos, porque tiene más libertad. La pregunta es si se equivoca *mucho* menos: si su regla obliga a errores grandes, la regla es falsa.

**Observación 5.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (2023 y 2024, seis barrios) y el **modelo de referencia** del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\log(\text{precio})$ contra área, habitaciones, edad y barrio, con Los Pinos como barrio de referencia, $p=9$ parámetros y $n-p=991$ grados de libertad del error. Sus coeficientes son: intercepto $4{,}0750$; área $0{,}007162$; habitaciones $0{,}0232$; edad $-0{,}0046$; Centro $0{,}2606$, El Parque $0{,}1611$, La Colina $0{,}0560$, San Rafael $-0{,}0955$ y El Puerto $-0{,}1528$. Su suma de cuadrados residual, SCE (suma de cuadrados del error), vale $31{,}192$ y $s^2=0{,}03148$.

**Definición 5.2** (hipótesis lineal general). En el modelo $Y=X\beta+\varepsilon$, con $X$ de $n\times p$ y rango $p$, una **hipótesis lineal general** (*general linear hypothesis*) es

$$
H_0:\ C\beta=d,\tag{5.1}
$$

donde $C$ es una matriz conocida de $q\times p$ con **rango $q$** (filas linealmente independientes) y $d\in\mathbb R^q$ es un vector conocido. Cada fila de $C$ es una restricción; $q$ es el número de restricciones.

El rango completo de $C$ no es un capricho: si una fila es combinación de las otras, esa restricción ya está implícita y contarla dos veces daría grados de libertad de más. Con los coeficientes en el orden del modelo de referencia (intercepto; Centro (Cen), El Parque (Par), La Colina (Col), San Rafael (SR) y El Puerto (Pue) contra Los Pinos; área, habitaciones y edad),

$$
\begin{aligned}\beta=(&\beta_0,\beta_{\text{Cen}},\beta_{\text{Par}},\beta_{\text{Col}},\beta_{\text{SR}},\\&\beta_{\text{Pue}},\beta_{\text{área}},\beta_{\text{hab}},\beta_{\text{edad}})^\top,\end{aligned}
$$

cuatro preguntas de la inmobiliaria se escriben así:

**Ejemplo 5.3** (cuatro preguntas, una forma). 1. **Los seis barrios valen lo mismo** a igual área, habitaciones y edad: los cinco efectos son cero. $C$ tiene cinco filas, cada una con un 1 en la columna de un barrio, y $d=0$; $q=5$.
2. **Sobran las habitaciones y la edad**: $\beta_{\text{hab}}=\beta_{\text{edad}}=0$, con $q=2$.
3. **Centro y El Parque valen lo mismo**: $\beta_{\text{Cen}}-\beta_{\text{Par}}=0$, una fila $(0,1,-1,0,0,0,0,0,0)$, $q=1$.
4. **El área vale 0,68 % por m²**, como decía una tasación anterior: $\beta_{\text{área}}=0{,}0068$, una fila con un 1 en la columna del área y $d=0{,}0068\neq0$.

*Diagrama: **La matriz C de «los seis barrios valen lo mismo».** Una cuadrícula de 5 filas por 9 columnas, con las columnas rotuladas como los coeficientes del modelo de referencia (intercepto, Centro, El Parque, La Colina, San Rafael, El Puerto, área, habitaciones, edad). Cada fila tiene un único 1, en la columna de un barrio, coloreado como esa indicadora; el resto son ceros grises. A la derecha, el vector $d$ de cinco ceros. Debajo, en otra cuadrícula, las filas de las preguntas 3 y 4: $(0,1,-1,0,\dots,0)$ con $d=0$, y $(0,\dots,0,1,0,0)$ con $d=0{,}0068$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-1))

Una hipótesis que no tiene esa forma no se prueba con este capítulo: «el efecto del área es el doble del de la edad *en valor absoluto*» no es lineal, y «el efecto del área es positivo» es una desigualdad. Para $q=1$, la prueba $t$ del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) ya responde. Lo nuevo aparece con $q\ge2$, cuando hay que juntar varias restricciones en una sola decisión.

## El modelo reducido y la prueba F por diferencia de sumas de cuadrados

Imponer $C\beta=d$ es ajustar un modelo más chico, el **modelo reducido** (*reduced model*): se minimiza $\|Y-X\beta\|^2$ solo entre los $\beta$ que cumplen la restricción. Su mínimo es $\text{SCE}_0\ge\text{SCE}$, porque se busca en un conjunto más chico. Para la pregunta de los barrios el reducido es fácil de escribir, porque es el modelo sin barrios: $\text{SCE}_0=49{,}251$, frente a $\text{SCE}=31{,}192$ del completo.

**Teorema 5.4** (la prueba F de la hipótesis lineal general). Sea $Y\sim N_n(X\beta,\sigma^2I)$ con $X$ de rango $p$, sea $C$ de $q\times p$ con rango $q$ y sea $M=C(X^\top X)^{-1}C^\top$. Entonces:

1. El estimador restringido, que minimiza $\|Y-X\beta\|^2$ sujeto a $C\beta=d$, es único y vale

$$
\hat\beta_0=\hat\beta-(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d).\tag{5.2}
$$

2. La diferencia de sumas de cuadrados residuales es

$$
\text{SCE}_0-\text{SCE}=\|X\hat\beta-X\hat\beta_0\|^2=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d).\tag{5.3}
$$

3. Si $H_0:C\beta=d$ es cierta,

$$
F=\frac{(\text{SCE}_0-\text{SCE})/q}{\text{SCE}/(n-p)}\sim F_{q,\,n-p}.\tag{5.4}
$$

La idea: el residuo del completo es perpendicular a todo lo que $X$ genera, así que el costo de la restricción se suma por Pitágoras; ese costo depende solo de $C\hat\beta-d$, que es normal, y se mide con la inversa de su covarianza.

**Demostración · [Teorema 5.4](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-f).** **La matriz $M$ es invertible.** $(X^\top X)^{-1}$ es definida positiva y $C^\top a\neq0$ si $a\neq0$ (las filas de $C$ son independientes), así que $a^\top Ma=(C^\top a)^\top(X^\top X)^{-1}(C^\top a)>0$.

**Pitágoras con el residuo.** Para cualquier $\beta$, $Y-X\beta=(Y-X\hat\beta)+X(\hat\beta-\beta)$, y las ecuaciones normales dicen $X^\top(Y-X\hat\beta)=0$; el término cruzado se anula y

$$
\|Y-X\beta\|^2=\text{SCE}+(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta).
$$

Minimizar $\|Y-X\beta\|^2$ con $C\beta=d$ es entonces minimizar $Q(\beta)=(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta)$ con esa restricción.

**El mínimo restringido.** El $\hat\beta_0$ de [(5.2)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-b0) cumple la restricción: $C\hat\beta_0=C\hat\beta-MM^{-1}(C\hat\beta-d)=d$. Sea $\beta$ otro vector con $C\beta=d$. Escribe $\hat\beta-\beta=(\hat\beta-\hat\beta_0)+(\hat\beta_0-\beta)$. El término cruzado es

$$
(\hat\beta_0-\beta)^\top X^\top X(\hat\beta-\hat\beta_0)=(\hat\beta_0-\beta)^\top C^\top M^{-1}(C\hat\beta-d)=\bigl(C\hat\beta_0-C\beta\bigr)^\top M^{-1}(C\hat\beta-d)=0,
$$

porque $C\hat\beta_0=C\beta=d$. Luego $Q(\beta)=Q(\hat\beta_0)+(\hat\beta_0-\beta)^\top X^\top X(\hat\beta_0-\beta)\ge Q(\hat\beta_0)$, con igualdad solo si $X(\hat\beta_0-\beta)=0$, es decir, $\beta=\hat\beta_0$, porque $X$ tiene rango $p$.

**La diferencia.** $\text{SCE}_0-\text{SCE}=Q(\hat\beta_0)=\|X(\hat\beta-\hat\beta_0)\|^2$, y con $\hat\beta-\hat\beta_0=(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d)$,

$$
Q(\hat\beta_0)=(C\hat\beta-d)^\top M^{-1}C(X^\top X)^{-1}X^\top X(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d)=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d).
$$

**La distribución.** Por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), $\hat\beta\sim N_p(\beta,\sigma^2(X^\top X)^{-1})$, así que $C\hat\beta-d\sim N_q(C\beta-d,\sigma^2M)$; bajo $H_0$ su media es cero. Con $M^{-1/2}$ la raíz simétrica de $M^{-1}$, el vector $Z=M^{-1/2}(C\hat\beta-d)/\sigma$ es $N_q(0,I)$ y $(\text{SCE}_0-\text{SCE})/\sigma^2=\|Z\|^2\sim\chi^2_q$. También por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$ es independiente de $\hat\beta$, y por tanto de $Z$. El cociente de dos χ² independientes divididas por sus grados de libertad es $F_{q,n-p}$ ([Probabilidad cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)); la $\sigma^2$ se cancela. $\blacksquare$

∎

El reducido también es una proyección. Si $d=0$, el conjunto $V_0=\{X\beta:C\beta=0\}$ es un subespacio de $V=\operatorname{col}(X)$ de dimensión $p-q$, porque el núcleo de $C$ tiene dimensión $p-q$ y $X$ es inyectiva. Entonces $\hat Y_0=X\hat\beta_0=P_{V_0}Y$, y $\mathbb R^n$ se parte en tres piezas perpendiculares: $V_0$, de dimensión $p-q$; $W=V\ominus V_0$, lo que $V$ agrega a $V_0$, de dimensión $q$, y $V^\perp$, de dimensión $n-p$. El costo de la restricción es $\|P_WY\|^2$ y el error es $\|P_{V^\perp}Y\|^2$. Bajo $H_0$, $X\beta\in V_0$, así que las dos proyecciones solo ven el error, $P_W\varepsilon$ y $P_{V^\perp}\varepsilon$, y el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) da directamente dos χ² independientes con $q$ y $n-p$ grados de libertad. Si $d\neq0$, se elige un $\beta^*$ con $C\beta^*=d$ y se trabaja con $Y-X\beta^*$: el reducido es una proyección sobre un plano que no pasa por el origen.

*Diagrama: **Completo contra reducido.** El vector $Y$ sale del origen; el plano gris es $V=\operatorname{col}(X)$ y, dentro de él, una recta azul es $V_0$. $\hat Y$ es el pie de la perpendicular desde $Y$ al plano; $\hat Y_0$, el pie de la perpendicular desde $Y$ a la recta. Tres segmentos forman un triángulo rectángulo con el ángulo recto en $\hat Y$: el residuo del completo, $Y-\hat Y$ (rojo, longitud al cuadrado SCE), el del reducido, $Y-\hat Y_0$ (la hipotenusa, $\text{SCE}_0$), y el cateto $\hat Y-\hat Y_0$ dentro del plano (verde, $\text{SCE}_0-\text{SCE}$). La F compara el cateto verde con el rojo, cada uno por sus grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-2))

*Diagrama: **La F como cociente de proyecciones.** Un flujo de izquierda a derecha. A la izquierda, $\mathbb R^n=V_0\oplus W\oplus V^\perp$ con dimensiones $p-q$, $q$ y $n-p$, en tres franjas de color. Bajo $H_0$, la media $X\beta$ vive en $V_0$: la franja de $V_0$ se queda con la señal y las otras dos solo ven ruido. Cochran (cap. 3): $\|P_W\varepsilon\|^2/\sigma^2\sim\chi^2_q$ y $\|P_{V^\perp}\varepsilon\|^2/\sigma^2\sim\chi^2_{n-p}$, independientes. Cociente de las dos divididas por sus grados de libertad: $F_{q,n-p}$, sin $\sigma^2$. Bajo la alternativa, la señal se filtra a $W$ y el numerador crece.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-3))

> **Laboratorio interactivo: Modelo completo contra reducido en 3D: mira las dos proyecciones y la distancia entre ellas que mide la F**
>
> Con $n$ grande no se puede dibujar $\mathbb R^n$: el laboratorio toma **tres** viviendas de La Colina, así que el vector de precios vive en $\mathbb R^3$, y el modelo $\text{precio}=\beta_0+\beta_1\,\text{área}$ proyecta sobre el plano generado por $\mathbf 1$ y el vector de áreas. Elige el trío y la hipótesis ($\beta_1=0$, la recta de los múltiplos de $\mathbf 1$; o $\beta_1=1$, mil dólares por m², una recta paralela que no pasa por el origen). Mueve los tres precios y gira la escena. La lectura da SCE, $\text{SCE}_0$, el cateto $\|\hat Y-\hat Y_0\|^2$, la comprobación de Pitágoras y la F con 1 y 1 grados de libertad.
>
> Con tres viviendas, el vector de precios vive en ℝ³. «Desde el origen» muestra los ejes x, y, z (precios de las viviendas 1, 2 y 3, en cientos de miles de dólares): los tres vectores casi se tapan. «De cerca» centra la escena en Ŷ y la amplía para que se vea el triángulo. Arrastra en la escena para girarla. Mira el triángulo rectángulo entre Y, Ŷ y Ŷ₀: su cateto verde es lo que mide la F.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-1

Con las viviendas, las cuatro preguntas dan:

**Ejemplo 5.5** (las cuatro preguntas, respondidas). 1. **Barrios.** $F=\dfrac{(49{,}251-31{,}192)/5}{31{,}192/991}=\dfrac{3{,}612}{0{,}03148}=114{,}75$ con 5 y 991 grados de libertad; el valor crítico al 5 % es $F_{5,991;0{,}05}=2{,}223$ y el valor p, del orden de $10^{-95}$. Los barrios importan.
2. **Habitaciones y edad.** El reducido (área y barrio) tiene $\text{SCE}_0=36{,}383$, y $F=\frac{(36{,}383-31{,}192)/2}{0{,}03148}=82{,}45$ con 2 y 991 grados de libertad.
3. **Centro contra El Parque.** $C\hat\beta=0{,}2606-0{,}1611=0{,}0995$ con error estándar $0{,}0170$: $t=5{,}86$ y $F=t^2=34{,}35$. A igual área, habitaciones y edad, Centro es $e^{0{,}0995}-1=10{,}5\,\%$ más caro que El Parque.
4. **Área igual a 0,0068.** $t=(0{,}007162-0{,}0068)/0{,}00026=1{,}39$, $F=1{,}93$ con 1 y 991 grados de libertad, valor p $0{,}165$: los datos no contradicen la tasación anterior.

Con $q=1$ la F es el cuadrado de la $t$ del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), porque $M$ es el número $c^\top(X^\top X)^{-1}c$ y [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif) queda $(c^\top\hat\beta-d)^2/(c^\top(X^\top X)^{-1}c)$; dividir entre $s^2$ da $t^2$, y $F_{1,k}$ es la ley de $T^2$ con $T\sim t_k$.

*Diagrama: **El valor p de la tasación anterior.** La densidad $F_{1,991}$ entre 0 y 6, que baja desde el infinito en el cero. Una línea vertical en el valor observado $F=1{,}93$ y su cola derecha sombreada, de área $0{,}165$; otra en el valor crítico $3{,}85$, con su cola de área $0{,}05$ rayada. Al costado, en una caja, la equivalencia: $t=1{,}39$ con 991 grados de libertad, bilateral, da el mismo valor p.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-10))

Si $H_0$ es falsa, $\text{SCE}_0-\text{SCE}$ sigue siendo una forma cuadrática de un vector normal, pero de media $C\beta-d\neq0$, y la F tiene una distribución **F no central** (*noncentral F*) con parámetro $\lambda=(C\beta-d)^\top M^{-1}(C\beta-d)/\sigma^2=\|P_WX\beta\|^2/\sigma^2$: la potencia crece con la distancia de la media verdadera a $V_0$, medida en unidades de $\sigma$. La potencia como función de ese parámetro es tema de [Inferencia cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html).

> **Laboratorio interactivo: Arma tu propia hipótesis (por ejemplo, que dos barrios valen lo mismo) y mira la F, sus grados de libertad y el valor p**
>
> El laboratorio ajusta el modelo de referencia con las 1000 viviendas. Agrega restricciones de dos tipos: «un coeficiente vale un número» y «dos barrios valen lo mismo» (Los Pinos vale 0, por ser la referencia). La lectura muestra la matriz $C$ y el vector $d$, el rango (si una fila repite lo que dicen las otras, se descarta y se avisa), $\text{SCE}_0-\text{SCE}$, la F, sus grados de libertad y el valor p, y la gráfica dibuja la densidad $F_{q,991}$ con el valor crítico y la F observada. Prueba los botones de las cuatro preguntas y luego arma «Centro = El Parque, El Parque = La Colina, Centro = La Colina» para ver una fila redundante.
>
> El modelo de referencia: log del precio contra área, habitaciones, edad y barrio (Los Pinos de referencia), con las 1000 viviendas. Los Pinos no tiene coeficiente: «La Colina = Los Pinos» es «el coeficiente de La Colina vale 0».
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-2

### Práctica (en la terminal): Dos modelos anidados en R y en Python

Vas a ajustar el modelo sin barrios y el modelo con barrios, y a compararlos con `anova(m0, m1)` en R y con `compare_f_test` en `statsmodels`. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `modelos_anidados.py` dentro de `modelos-lineales`.

```
"""Dos modelos anidados para el log del precio: ¿los seis barrios valen lo mismo?

Uso: python modelos_anidados.py   (en la carpeta modelos-lineales, junto a viviendas.py)
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.anova import anova_lm
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])
barrio = 'C(barrio, Treatment("Los Pinos"))'

m0 = smf.ols("log_precio ~ area + habitaciones + edad", data=d).fit()               # reducido
m1 = smf.ols(f"log_precio ~ area + habitaciones + edad + {barrio}", data=d).fit()   # completo

print(anova_lm(m0, m1).round(4))                    # la misma tabla que anova(m0, m1) en R
F, p, q = m1.compare_f_test(m0)
print(f"compare_f_test: F = {F:.2f} con {q:.0f} y {m1.df_resid:.0f} gl, p = {p:.3g}")

# La misma F a mano, con las dos sumas de cuadrados residuales
sce0, sce1 = m0.ssr, m1.ssr
F_mano = ((sce0 - sce1) / 5) / (sce1 / m1.df_resid)
print(f"SCE reducido = {sce0:.3f}, SCE completo = {sce1:.3f}, F a mano = {F_mano:.2f}")

# La misma hipótesis escrita como C beta = 0, con las cinco indicadoras
nombres = [n for n in m1.params.index if n.startswith("C(barrio")]
print(m1.f_test(", ".join(f"{n} = 0" for n in nombres)))

# La razón de verosimilitudes es una función creciente de F
n = len(d)
print(f"-2 log Lambda = n log(SCE0/SCE) = {n * np.log(sce0 / sce1):.2f}")

x = np.linspace(0.01, 6, 400)
plt.plot(x, stats.f.pdf(x, 5, m1.df_resid), label="densidad F(5, 991)")
plt.axvline(stats.f.ppf(0.95, 5, m1.df_resid), ls="--", color="k", label="valor crítico al 5 %")
plt.title(f"F observada = {F:.1f}: muy fuera de la gráfica")
plt.legend()
plt.savefig("modelos_anidados.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python modelos_anidados.py
```

3. Ahora en R. Si no tienes R instalado, abre webR en el navegador (https://webr.r-wasm.org/latest/), sube `viviendas.csv` con el panel de archivos y pega el guion en la consola. Con R instalado, guárdalo como `modelos_anidados.R` en la misma carpeta y córrelo con `Rscript modelos_anidados.R`.

```
d <- read.csv("viviendas.csv")
d$barrio <- relevel(factor(d$barrio), "Los Pinos")
m0 <- lm(log(precio) ~ area + habitaciones + edad, data = d)
m1 <- lm(log(precio) ~ area + habitaciones + edad + barrio, data = d)
anova(m0, m1)
sce0 <- deviance(m0); sce1 <- deviance(m1)
F <- ((sce0 - sce1) / 5) / (sce1 / df.residual(m1))
cat("SCE reducido =", round(sce0, 3), " SCE completo =", round(sce1, 3), " F =", round(F, 2), "\n")
nuevo <- data.frame(area = 120, habitaciones = 3, edad = 10, barrio = "La Colina")
exp(predict(m1, nuevo, interval = "confidence"))
exp(predict(m1, nuevo, interval = "prediction"))
```

**Qué observar:** las dos tablas dicen lo mismo: el reducido tiene 996 grados de libertad y suma de cuadrados residual $49{,}251$; el completo, 991 y $31{,}192$; la diferencia, $18{,}059$ con 5 grados de libertad, y $F=114{,}75$. `compare_f_test`, `f_test` con las cinco indicadoras y la cuenta a mano dan la misma F, y el valor p es $9{,}5\cdot10^{-96}$ (R escribe `< 2.2e-16`). $-2\log\Lambda=456{,}77$. Las dos últimas líneas de R dan la predicción de la vivienda nueva de la última sección: $150{,}5$ mil dólares, con intervalos $(146{,}4;\,154{,}8)$ y $(106{,}2;\,213{,}5)$.

## Es la razón de verosimilitudes, y por eso es la prueba natural

La F no salió de la nada. Es la **razón de verosimilitudes generalizada** (*generalized likelihood ratio*) de [Inferencia cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), que compara el mejor ajuste bajo $H_0$ con el mejor ajuste libre, y en el modelo lineal normal la cuenta sale exacta, sin aproximaciones asintóticas.

**Proposición 5.6** (la F es la razón de verosimilitudes). Con $Y\sim N_n(X\beta,\sigma^2I)$ y $\beta$ y $\sigma^2$ desconocidos, la razón de verosimilitudes generalizada de $H_0:C\beta=d$ es

$$
\Lambda=\Bigl(\frac{\text{SCE}}{\text{SCE}_0}\Bigr)^{n/2}=\Bigl(1+\frac{q}{n-p}F\Bigr)^{-n/2},\tag{5.5}
$$

una función decreciente de $F$. La prueba de razón de verosimilitudes de nivel $\alpha$ es la prueba F.

**Demostración · [Proposición 5.6](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-rv).** La log-verosimilitud es $\ell(\beta,\sigma^2)=-\frac n2\log(2\pi\sigma^2)-\|Y-X\beta\|^2/(2\sigma^2)$. Para $\beta$ fijo, el máximo en $\sigma^2$ está en $\|Y-X\beta\|^2/n$ y vale $-\frac n2\log(2\pi\|Y-X\beta\|^2/n)-\frac n2$, una función decreciente de $\|Y-X\beta\|^2$. Por eso maximizar la verosimilitud en $\beta$ es minimizar la suma de cuadrados: sin restricción el máximo usa $\text{SCE}$, y con $C\beta=d$, $\text{SCE}_0$. Restando,

$$
\log\Lambda=-\frac n2\log\frac{\text{SCE}_0}{\text{SCE}},\qquad \frac{\text{SCE}_0}{\text{SCE}}=1+\frac{\text{SCE}_0-\text{SCE}}{\text{SCE}}=1+\frac{q}{n-p}F.
$$

Como $u\mapsto(1+u)^{-n/2}$ es decreciente, $\Lambda\le c$ equivale a $F\ge c'$ para un $c'$, y la ley exacta de $F$ bajo $H_0$ fija $c'=F_{q,n-p;\alpha}$. $\blacksquare$

∎

Con los barrios, $-2\log\Lambda=1000\log(49{,}251/31{,}192)=456{,}77$. El teorema de Wilks lo compararía con una $\chi^2_5$, cuyo valor p es $1{,}7\cdot10^{-96}$, del mismo orden que el exacto de la F: con 991 grados de libertad del error, la aproximación asintótica y la cuenta exacta casi coinciden. Con pocos datos no: la F es exacta para todo $n$, y la χ² no.

Las otras dos pruebas clásicas también tienen fórmula cerrada aquí. Con $x=(\text{SCE}_0-\text{SCE})/\text{SCE}$ y la varianza estimada por máxima verosimilitud, la de **Wald** (*Wald test*) vale $W=nx$, la de razón de verosimilitudes $-2\log\Lambda=n\log(1+x)$ y la del **score** (*score test*, de los multiplicadores de Lagrange) $LM=nx/(1+x)$. Como $x\ge\log(1+x)\ge x/(1+x)$ para $x\ge0$, siempre se cumple $W\ge-2\log\Lambda\ge LM$. Con los barrios, $x=0{,}579$ y las tres valen $578{,}96$, $456{,}77$ y $366{,}67$: muy distintas en número, pero las tres son funciones crecientes de la F, así que con sus distribuciones exactas darían la misma prueba. Los programas econométricos que informan la «prueba de Wald» de varias restricciones informan, en el fondo, $qF$ escalado.

*Diagrama: **Tres estadísticos, una misma F.** Eje horizontal: $x=(\text{SCE}_0-\text{SCE})/\text{SCE}$, de 0 a 1. Tres curvas crecientes, divididas por $n$: Wald $x$ (recta, azul), razón de verosimilitudes $\log(1+x)$ (verde) y *score* $x/(1+x)$ (roja), que nacen juntas en el origen con pendiente 1 y se separan. Una vertical punteada en $x=0{,}579$, el valor de los barrios, con los tres puntos $0{,}579$, $0{,}457$ y $0{,}367$. Rótulo: «el orden $W\ge RV\ge LM$ vale siempre; las tres son funciones monótonas de F».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-4))

¿Por qué llamarla *la* prueba natural? Por tres razones. Es la razón de verosimilitudes, la receta general de la inferencia. No depende de cómo se escriban las restricciones: si se cambia $C$ por $AC$ y $d$ por $Ad$, con $A$ invertible, $V_0$ es el mismo y la F también (ejercicio). Y es óptima en un sentido preciso, que aquí solo se enuncia: entre las pruebas cuya decisión no cambia al rotar los datos dentro de $W$ y de $V^\perp$, ni al cambiar la escala, la F es la uniformemente más potente (Lehmann y Romano, *Testing Statistical Hypotheses*, cap. 7).

## La tabla de análisis de la varianza

El caso más común de la hipótesis lineal general es «ninguna variable sirve»: todos los coeficientes salvo el intercepto son cero, $q=p-1$. El reducido es el modelo de la media, con $\text{SCE}_0$ igual a la suma de cuadrados total, SCT (de *total*), y la diferencia $\text{SCT}-\text{SCE}$ es la suma de cuadrados de la regresión, SCR (de *regresión*) ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)). La F global es

$$
F=\frac{\text{SCR}/(p-1)}{\text{SCE}/(n-p)}=\frac{R^2/(p-1)}{(1-R^2)/(n-p)},\tag{5.6}
$$

donde la segunda forma sale de dividir arriba y abajo entre SCT. Las cuentas se ordenan en la **tabla de análisis de la varianza** (*analysis of variance table*, ANOVA), que Fisher popularizó en los años 1920 para los experimentos agrícolas.

**Ejemplo 5.7** (la tabla del modelo de referencia)

| Fuente | gl | SC | CM | F |
|---|---|---|---|---|
| Regresión | 8 | 112,089 | 14,011 | 445,1 |
| Error | 991 | 31,192 | 0,03148 |  |
| Total | 999 | 143,281 |  |  |

Los CM (cuadrados medios) son las sumas divididas por sus grados de libertad: CMR (el de la regresión) $=112{,}089/8$ y CME (el del error) $=s^2=31{,}192/991$. La F es $\text{CMR}/\text{CME}=445{,}1$, y con [(5.6)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-Fglobal) y $R^2=0{,}7823$ sale lo mismo: $(0{,}7823/8)/(0{,}2177/991)=445{,}1$.

La F global casi siempre rechaza en un modelo razonable, y por eso dice poco. Lo útil es desglosar la fila de la regresión en una fila por término, como hacen `anova` de R y `anova_lm` de `statsmodels`. Ese desglose es el tema de la sección siguiente. El análisis de la varianza de un factor de [Inferencia cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html) es el caso en que las únicas variables son las indicadoras de los grupos: su SC (suma de cuadrados) «entre grupos» es la SCR de ese modelo.

*Diagrama: **La tabla ANOVA como diagrama.** Arriba, una barra horizontal de largo SCT = 143,281 partida en dos tramos: SCR = 112,089 (azul, 78 %) y SCE = 31,192 (rojo, 22 %), con sus grados de libertad, 8 y 991, debajo de cada tramo. Abajo, dos barras más cortas, los cuadrados medios: CMR = 14,011 y CME = 0,0315, en escala logarítmica para que se vean las dos. Una flecha del cociente al número F = 445,1. La lección: las sumas de cuadrados se reparten como Pitágoras, pero la F compara promedios por grado de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-5))

> **Laboratorio interactivo: Predice el rechazo: mira la nube y la hipótesis propuesta, apuesta si la F rechaza al 5 % y compruébalo**
>
> Cada nube es una situación simulada con semilla: dos barrios con rectas paralelas de log precio contra área, con un número de viviendas, una dispersión y una diferencia verdadera que cambian de una nube a otra. Elige la hipótesis («los dos barrios valen lo mismo a igual área» o «el área no influye») y apuesta con los botones «Rechaza» o «No rechaza» antes de ver nada más. «Comprobar» dibuja las rectas del modelo completo y del reducido, y la lectura da $\text{SCE}_0$, SCE, la F, el valor p y tu marcador de aciertos. Fíjate en lo que engaña al ojo: con muchas viviendas, una diferencia pequeña ya rechaza; con pocas y mucha dispersión, una diferencia que se ve grande no alcanza.
>
> Apuesta primero con «Rechaza» o «No rechaza»; después pulsa «Comprobar». Cada nube se simula con su semilla, que aparece en la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-4

## Sumas de cuadrados secuenciales y parciales

Hay dos maneras de repartir la SCR entre los términos, y responden preguntas distintas.

**Definición 5.8** (sumas de cuadrados secuenciales y parciales). Sean $T_1,\dots,T_K$ los términos del modelo (un término puede tener varias columnas, como las cinco del barrio) y $V_0=\operatorname{span}(\mathbf 1)\subset V_1\subset\dots\subset V_K=\operatorname{col}(X)$ los espacios que generan el intercepto y los primeros $j$ términos. La **suma de cuadrados secuencial** (*sequential sum of squares*, o de tipo I) del término $j$ es

$$
\text{SC}(T_j\mid T_1,\dots,T_{j-1})=\text{SCE}(V_{j-1})-\text{SCE}(V_j)=\|P_{V_j}Y-P_{V_{j-1}}Y\|^2.
$$

La **suma de cuadrados parcial** (*partial sum of squares*, o de tipo II cuando no hay interacciones) es lo que el término agrega cuando entra último: $\text{SC}(T_j\mid\text{todos los demás})=\text{SCE}(\text{sin }T_j)-\text{SCE}$.

La secuencial depende del orden; la parcial, no. La parcial de un término es su numerador de la F de [(5.4)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-F) con la hipótesis «este término sobra», y por eso es la que se usa para decidir si un término se queda.

**Proposición 5.9** (las secuenciales reparten la SCR). 1. Las sumas secuenciales suman la SCR: $\sum_{j=1}^K\text{SC}(T_j\mid T_1,\dots,T_{j-1})=\text{SCR}$.
2. Si $X\beta\in V_{j-1}$ (los términos $j,\dots,K$ no aportan), las sumas secuenciales de $T_j,\dots,T_K$ divididas por $\sigma^2$ son χ² independientes con tantos grados de libertad como columnas nuevas aporta cada término, e independientes de SCE.

**Demostración · [Proposición 5.9](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-secuenciales).** **Suma.** Cada $\text{SCE}(V_j)=\|Y-P_{V_j}Y\|^2$, y la suma telescópica da $\text{SCE}(V_0)-\text{SCE}(V_K)=\text{SCT}-\text{SCE}=\text{SCR}$. La segunda forma de la definición sale de Pitágoras: como $V_{j-1}\subset V_j$, $Y-P_{V_{j-1}}Y=(Y-P_{V_j}Y)+(P_{V_j}Y-P_{V_{j-1}}Y)$ con el primer sumando en $V_j^\perp$ y el segundo en $V_j$, perpendiculares.

**Distribución.** Sea $W_j=V_j\ominus V_{j-1}$, de dimensión igual al número de columnas que $T_j$ agrega (las que no están ya en $V_{j-1}$). Los subespacios $V_0,W_1,\dots,W_K,V_K^\perp$ son perpendiculares dos a dos y suman $\mathbb R^n$, y $P_{V_j}-P_{V_{j-1}}=P_{W_j}$. Si $X\beta\in V_{j-1}$, para $i\ge j$ se tiene $P_{W_i}X\beta=0$, así que $P_{W_i}Y=P_{W_i}\varepsilon$, y también $P_{V_K^\perp}Y=P_{V_K^\perp}\varepsilon$. El teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html), aplicado a la suma directa ortogonal, dice que $\|P_{W_j}\varepsilon\|^2,\dots,\|P_{W_K}\varepsilon\|^2,\|P_{V_K^\perp}\varepsilon\|^2$, divididas por $\sigma^2$, son χ² independientes con las dimensiones como grados de libertad. $\blacksquare$

∎

*Diagrama: **La cadena de subespacios.** Cinco cajas anidadas de izquierda a derecha: $V_0=\operatorname{span}(\mathbf 1)$ (dimensión 1), $V_1$ = + barrio (6), $V_2$ = + área (7), $V_3$ = + habitaciones (8), $V_4$ = + edad (9). Entre cada par, una flecha con la suma secuencial de ese paso: 16,284 (5 gl), 90,614 (1), 0,187 (1), 5,004 (1). Abajo, la suma: 112,089 = SCR. Al costado, el residuo que queda fuera de todo: SCE = 31,192 con 991 gl.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-6))

**Ejemplo 5.10** (el orden importa). Con las viviendas, en tres órdenes distintos (sumas de cuadrados del log precio):

| término | barrio, área, hab., edad | área, hab., barrio, edad | hab., área, barrio, edad | parcial |
|---|---|---|---|---|
| barrio | 16,284 | 17,304 | 17,304 | 18,059 |
| área | 90,614 | 89,687 | 25,409 | 23,787 |
| habitaciones | 0,187 | 0,095 | 64,372 | 0,230 |
| edad | 5,004 | 5,004 | 5,004 | 5,004 |

Cada columna secuencial suma $112{,}089$; las parciales suman $47{,}08$. Las habitaciones explican mucho si entran primero ($64{,}372$) y casi nada después del área ($0{,}095$), porque área y habitaciones tienen correlación $0{,}829$: lo que mide una, ya lo midió la otra. La parcial de habitaciones, $0{,}230$, da $F=0{,}230/0{,}03148=7{,}31$ y $p=0{,}007$: aporta algo, aunque poco, a igual área. La edad, casi incorrelacionada con lo demás, da lo mismo en casi cualquier orden.

*Diagrama: **Secuencial contra parcial.** Tres barras apiladas horizontales del mismo largo total, 112,089, una por orden de entrada (barrio–área–habitaciones–edad; área–habitaciones–barrio–edad; habitaciones–área–barrio–edad), con los tramos coloreados por término: el tramo de habitaciones es casi invisible en las dos primeras y enorme en la tercera; el de área hace lo contrario. Abajo, una cuarta barra con las parciales, que no llega al total (47,08): lo que área y habitaciones comparten no se asigna a ninguna.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-7))

Si las columnas de un término son perpendiculares a las de los demás (después de centrar), su suma secuencial es la misma en cualquier orden e igual a la parcial: es el caso de los diseños experimentales balanceados, donde por eso basta una sola tabla. Con datos observacionales, como las viviendas, nunca pasa del todo. Las de **tipo III** (*type III*), que piden SAS (un programa estadístico comercial) y `car::Anova` en R, coinciden con las parciales en un modelo sin interacciones y difieren cuando las hay; el [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) vuelve sobre eso.

> **Laboratorio interactivo: Secuencial contra parcial: cambia el orden en que entran área, habitaciones y barrio y mira qué sumas de cuadrados cambian y cuáles no**
>
> El laboratorio ajusta, con las 1000 viviendas, los 16 modelos que se forman con área, habitaciones, edad y barrio. Cambia el orden con los botones «Subir» o elige uno de los órdenes guardados. La gráfica muestra, por término, la suma secuencial (barra llena) y la parcial (marca vacía), y una barra apilada con la SCR repartida. La lectura da la tabla con grados de libertad, sumas, F secuenciales y parciales. Busca el orden que más le da a las habitaciones y el que menos, y fíjate en qué término no se mueve.
>
> La suma secuencial de un término es lo que baja la SCE cuando entra, con los anteriores ya en el modelo; la parcial, lo que baja cuando entra último. Las 1000 viviendas, log del precio.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-3

*Diagrama: **Cómo probar una hipótesis lineal.** Un flujo de arriba abajo. Escribir la pregunta como $C\beta=d$ y contar $q$. ¿Las filas de $C$ son independientes? Si no, quitar las redundantes. Ajustar el completo (SCE, $n-p$) y el reducido ($\text{SCE}_0$), o usar directamente $(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d)$. Calcular F y compararla con $F_{q,n-p}$. Si $q=1$, informar además la estimación de $C\beta$ con su intervalo. Al costado, dos advertencias: los supuestos (normalidad, varianza constante, independencia) se revisan en los caps. 7 y 8, y si se prueban muchas hipótesis, el cap. 6.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-9))

## Predicción: el intervalo para la media y para una observación nueva

El [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) dio las bandas de confianza y de predicción de la recta. En el modelo múltiple el razonamiento es el mismo, con $x_0^\top(X^\top X)^{-1}x_0$ en el lugar que allí ocupaba $1/n+(x_0-\bar x)^2/S_{xx}$.

**Teorema 5.11** (intervalos para la media y para una observación nueva). Sea $x_0\in\mathbb R^p$ una fila nueva de la matriz de diseño y $h_0=x_0^\top(X^\top X)^{-1}x_0$. Con las hipótesis del [Teorema 5.4](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-f):

1. El intervalo de confianza $1-\alpha$ para la media $x_0^\top\beta$ es $x_0^\top\hat\beta\pm t_{n-p;\alpha/2}\,s\sqrt{h_0}$.
2. Si $Y_0=x_0^\top\beta+\varepsilon_0$, con $\varepsilon_0\sim N(0,\sigma^2)$ independiente de la muestra, el intervalo de predicción $1-\alpha$ para $Y_0$ es $x_0^\top\hat\beta\pm t_{n-p;\alpha/2}\,s\sqrt{1+h_0}$.

**Demostración · [Teorema 5.11](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-pred).** $x_0^\top\hat\beta$ es una función lineal de $\hat\beta\sim N_p(\beta,\sigma^2(X^\top X)^{-1})$, así que $x_0^\top\hat\beta\sim N(x_0^\top\beta,\sigma^2h_0)$, y es independiente de $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Entonces

$$
\frac{x_0^\top\hat\beta-x_0^\top\beta}{s\sqrt{h_0}}=\frac{(x_0^\top\hat\beta-x_0^\top\beta)/(\sigma\sqrt{h_0})}{\sqrt{\text{SCE}/(\sigma^2(n-p))}}\sim t_{n-p},
$$

y despejar da el primer intervalo. Para el segundo, $Y_0-x_0^\top\hat\beta=\varepsilon_0-(x_0^\top\hat\beta-x_0^\top\beta)$ es la diferencia de dos normales independientes de media cero (una depende de $\varepsilon_0$ y la otra de la muestra), así que $Y_0-x_0^\top\hat\beta\sim N(0,\sigma^2(1+h_0))$; además es independiente de SCE, porque $\varepsilon_0$ lo es y $\hat\beta$ también. El mismo cociente con $\sqrt{1+h_0}$ es $t_{n-p}$. $\blacksquare$

∎

El 1 dentro de la raíz es la variabilidad de una vivienda individual, que no baja con más datos: con $n\to\infty$, $h_0\to0$ y el intervalo para la media se angosta hasta un punto, pero el de predicción se queda con un ancho cercano a $2\,t\,\sigma$.

**Ejemplo 5.12** (la vivienda nueva de La Colina). Una vivienda de 120 m², 3 habitaciones y 10 años en La Colina tiene $x_0=(1,0,0,1,0,0,120,3,10)^\top$ en el orden de los coeficientes del modelo de referencia. Su log precio estimado es

$$
x_0^\top\hat\beta=4{,}0750+0{,}0560+0{,}007162\cdot120+0{,}0232\cdot3-0{,}0046\cdot10=5{,}0141,
$$

con $h_0=0{,}00649$, error estándar de la media $s\sqrt{h_0}=0{,}0143$ y de predicción $s\sqrt{1+h_0}=0{,}1780$. Con $t_{991;0{,}025}=1{,}9624$:

- intervalo para la media del log precio: $(4{,}9861;\,5{,}0422)$;
- intervalo de predicción del log precio: $(4{,}6649;\,5{,}3634)$.

Al volver a la escala del precio con la exponencial, $e^{5{,}0141}=150{,}5$ mil dólares. Como el logaritmo del precio es normal, $e^{x_0^\top\beta}$ es la **mediana** del precio de esas viviendas, no su media: el intervalo $(146{,}4;\,154{,}8)$ es para la mediana. La media de una lognormal es $e^{x_0^\top\beta+\sigma^2/2}$, que se estima en $e^{5{,}0141+0{,}03148/2}=152{,}9$ mil. El intervalo de predicción sí pasa directo, porque la exponencial es creciente y $P(a<\log Y_0<b)=P(e^a<Y_0<e^b)$: la vivienda nueva se venderá, con 95 % de confianza, entre $106{,}2$ y $213{,}5$ mil dólares.

*Diagrama: **Las dos bandas de la vivienda de La Colina.** El precio predicho (en miles, escala logarítmica en el eje vertical) contra el área, de 40 a 300 m², para viviendas de La Colina con 3 habitaciones y 10 años. La curva central es $e^{x_0^\top\hat\beta}$; alrededor, una banda angosta azul (intervalo para la mediana) que se abre en los extremos, y una banda ancha roja (predicción) casi del mismo ancho en todo el rango. Un punto marcado en 120 m²: 150,5, con la barra azul (146,4; 154,8) y la roja (106,2; 213,5). En gris, las viviendas de La Colina con 3 habitaciones.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-8))

El valor $h_0$ dice además si la predicción es una **extrapolación** (*extrapolation*). La media de los $h_{ii}$ de la muestra es $p/n=0{,}009$ y el mayor es $0{,}0334$; la vivienda nueva tiene $h_0=0{,}0065$, por debajo del promedio: está en el centro de la nube. Una vivienda con $h_0$ mayor que el máximo de la muestra estaría fuera de la región que los datos cubren, aunque cada variable por separado esté en su rango (una vivienda de 40 m² con 7 habitaciones, por ejemplo): es la **extrapolación oculta** (*hidden extrapolation*), y el intervalo, aunque se pueda calcular, descansa en que el modelo valga donde no hay datos. El [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) usa los mismos $h_{ii}$ como apalancamiento.

> **En la práctica.** **Hipótesis lineales en el software y en la industria.** En `statsmodels`, `f_test` y `wald_test` reciben la hipótesis como texto («área = 0,0068, habitaciones = edad») o como la matriz $C$; `compare_f_test` y `anova_lm(m0, m1)` comparan modelos anidados, y `get_prediction(...).summary_frame()` da los dos intervalos. En R, `anova(m0, m1)`, `car::linearHypothesis` y `predict(..., interval = "prediction")`. Por dentro, ninguno invierte $X^\top X$: usan la descomposición QR (producto de una ortogonal Q por una triangular R) de LAPACK y calculan las sumas de cuadrados como normas de piezas de $Q^\top Y$, que es la descomposición en subespacios perpendiculares de este capítulo. Los modelos de valuación automática de viviendas, con los que portales inmobiliarios y bancos tasan millones de propiedades, son modelos hedónicos de este tipo (log precio contra atributos y ubicación), y sus intervalos de predicción son los que separan una tasación confiable de una que hay que revisar a mano. En las pruebas A/B, ajustar por una covariable medida antes del experimento (la técnica CUPED, *controlled-experiment using pre-experiment data*) es comparar dos modelos anidados con una F, con menos varianza que la diferencia de medias sola.

## Ejercicios

**Ejercicio 5.1** ★☆☆. Escribe la matriz $C$ y el vector $d$ de la hipótesis «Centro vale lo mismo que El Parque y La Colina vale lo mismo que Los Pinos» en el modelo de referencia. ¿Cuántos grados de libertad tiene el numerador de la F?

**Pista.** Los Pinos es la referencia: «La Colina vale lo mismo que Los Pinos» es $\beta_{\text{Col}}=0$.

**Solución.** Con el orden de los coeficientes de la sección 1, $C=\begin{pmatrix}0&1&-1&0&0&0&0&0&0\\0&0&0&1&0&0&0&0&0\end{pmatrix}$ y $d=(0,0)^\top$. Las filas son independientes, así que $q=2$ y la F tiene 2 y 991 grados de libertad.

**Ejercicio 5.2** ★☆☆. Con $R^2=0{,}7823$, $n=1000$ y $p=9$, calcula la F global del modelo de referencia sin usar sumas de cuadrados.

**Pista.** Usa la segunda forma de [(5.6)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-Fglobal).

**Solución.** $F=\dfrac{0{,}7823/8}{0{,}2177/991}=\dfrac{0{,}09779}{0{,}0002197}=445{,}1$, la misma de la tabla.

**Ejercicio 5.3** ★★☆. Las sumas de cuadrados residuales del log precio son $36{,}383$ con área y barrio, $31{,}422$ con área, barrio y edad, y $31{,}192$ con los cuatro términos. Calcula la F de «habitaciones y edad sobran» y la F parcial de las habitaciones.

**Pista.** El denominador es siempre $s^2=31{,}192/991=0{,}03148$, el del modelo completo.

**Solución.** «Habitaciones y edad sobran»: $F=\frac{(36{,}383-31{,}192)/2}{0{,}03148}=82{,}45$ con 2 y 991 grados de libertad. Parcial de habitaciones: $F=\frac{31{,}422-31{,}192}{0{,}03148}=7{,}31$ con 1 y 991, valor p $0{,}007$.

**Ejercicio 5.4** ★★☆. La misma vivienda nueva (120 m², 3 habitaciones, 10 años), ¿qué mediana de precio tiene en Centro? ¿En qué porcentaje supera a la de La Colina?

**Pista.** Solo cambia la indicadora del barrio: se quita $0{,}0560$ y se suma $0{,}2606$.

**Solución.** El log precio es $5{,}0141-0{,}0560+0{,}2606=5{,}2187$ y la mediana, $e^{5{,}2187}=184{,}7$ mil dólares. El cociente es $e^{0{,}2606-0{,}0560}=e^{0{,}2046}=1{,}227$: un 22,7 % más.

**Ejercicio 5.5** ★★☆. Demuestra que si $q=1$ y $C=c^\top$, la F de [(5.4)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-F) es el cuadrado del estadístico $t=(c^\top\hat\beta-d)/(s\sqrt{c^\top(X^\top X)^{-1}c})$.

**Pista.** Con $q=1$, $M$ es un número.

**Solución.** $M=c^\top(X^\top X)^{-1}c>0$ y, por [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif), $\text{SCE}_0-\text{SCE}=(c^\top\hat\beta-d)^2/M$. Dividido entre $q=1$ y entre $s^2=\text{SCE}/(n-p)$ queda $(c^\top\hat\beta-d)^2/(s^2M)=t^2$.

**Ejercicio 5.6** ★★☆. Demuestra que la F no depende de cómo se escriban las restricciones: si $A$ es una matriz invertible de $q\times q$, la hipótesis $AC\beta=Ad$ da la misma F que $C\beta=d$.

**Pista.** Sustituye en [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif): $M$ cambia a $AMA^\top$.

**Solución.** Con $C'=AC$ y $d'=Ad$, $M'=AC(X^\top X)^{-1}C^\top A^\top=AMA^\top$ y $C'\hat\beta-d'=A(C\hat\beta-d)$. Entonces $(C'\hat\beta-d')^\top M'^{-1}(C'\hat\beta-d')=(C\hat\beta-d)^\top A^\top A^{-\top}M^{-1}A^{-1}A(C\hat\beta-d)=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d)$. Geométricamente: las dos hipótesis definen el mismo conjunto $\{\beta:C\beta=d\}$, y por tanto el mismo reducido.

**Ejercicio 5.7** ★★★. Demuestra que $W\ge-2\log\Lambda\ge LM$, con $W=nx$, $-2\log\Lambda=n\log(1+x)$ y $LM=nx/(1+x)$ para $x\ge0$, y que las tres son funciones crecientes de la F.

**Pista.** Estudia $g(x)=x-\log(1+x)$ y $h(x)=\log(1+x)-x/(1+x)$ en $x=0$ y sus derivadas.

**Solución.** $g(0)=0$ y $g'(x)=1-1/(1+x)=x/(1+x)\ge0$, así que $g\ge0$. $h(0)=0$ y $h'(x)=1/(1+x)-1/(1+x)^2=x/(1+x)^2\ge0$, así que $h\ge0$. Las tres son crecientes en $x$, y $x=qF/(n-p)$ es creciente en $F$.

**Ejercicio 5.8** ★★★. Supón que las columnas de $X$ se parten en dos bloques, $X=[X_1\ X_2]$, con $X_1^\top X_2=0$. Demuestra que la suma secuencial de $X_2$ después de $X_1$ es igual a la de $X_2$ entrando primero, y que la de $X_1$ tampoco depende del orden.

**Pista.** Si los bloques son perpendiculares, $P_{\operatorname{col}(X)}=P_{\operatorname{col}(X_1)}+P_{\operatorname{col}(X_2)}$.

**Solución.** Con $V_1=\operatorname{col}(X_1)\perp V_2=\operatorname{col}(X_2)$, la proyección sobre $V_1\oplus V_2$ es $P_{V_1}+P_{V_2}$. La secuencial de $X_2$ después de $X_1$ es $\|P_{V_1\oplus V_2}Y-P_{V_1}Y\|^2=\|P_{V_2}Y\|^2$, que es la suma de $X_2$ sola (medida desde el origen). Por simetría, la de $X_1$ es $\|P_{V_1}Y\|^2$ en cualquier orden. Con intercepto, el mismo argumento vale con las columnas centradas: se pide que los bloques sean perpendiculares después de restarles su media.

## Con la IA

### Prompt para la IA: Traduce mis preguntas a Cβ = d

```
Te voy a dar preguntas sobre un modelo de log precio de viviendas con área, habitaciones, edad y cinco indicadoras de barrio (Los Pinos de referencia), por ejemplo «El Puerto y San Rafael valen lo mismo» o «diez metros cuadrados valen lo que una habitación». Para cada una, yo escribiré la matriz C, el vector d y q. Corrígeme si las filas no son independientes, si la hipótesis no es lineal o si confundo un efecto con su diferencia respecto de la referencia.
```

### Prompt para la IA: Revisa mi demostración de la prueba F

```
Te voy a pasar mi demostración de que la diferencia de sumas de cuadrados del modelo reducido y el completo, dividida por q y por s², tiene distribución F. Revisa dónde uso que el residuo es perpendicular a col(X), que M es invertible, la independencia entre β̂ y SCE y el teorema de Cochran. Señala el primer paso flojo sin darme la demostración correcta.
```

## La idea clave

Toda pregunta lineal sobre los coeficientes, de una o de muchas restricciones, se escribe $C\beta=d$ y se responde igual: se ajusta el modelo con la restricción y sin ella, y se mide cuánto crece la suma de cuadrados residual. Geométricamente, el modelo reducido es la proyección sobre un subespacio más chico, y la diferencia es el cuadrado del cateto entre las dos proyecciones; el teorema de Cochran la vuelve una χ² con $q$ grados de libertad, independiente del error, y su cociente es una F exacta. Esa F es la razón de verosimilitudes, la tabla ANOVA es su caso más común, las sumas secuenciales reparten la regresión según el orden de entrada y las parciales dicen qué aporta cada término cuando entra último. **Probar una hipótesis lineal es medir cuánto empeora el ajuste al imponerla.**

## Pruébate

### Pruébate

- **¿Por qué $\text{SCE}_0\ge\text{SCE}$?**
  Respuesta: Porque el reducido minimiza la misma suma de cuadrados en un conjunto más chico de coeficientes, los que cumplen $C\beta=d$.
- **¿Cuántos grados de libertad tiene el numerador de la F de los barrios, y por qué?**
  Respuesta: Cinco: son cinco restricciones independientes, las cinco indicadoras iguales a cero.
- **¿Qué relación hay entre la F con una restricción y la $t$ del coeficiente?**
  Respuesta: La F es el cuadrado de la $t$.
- **¿Por qué la prueba F es la de razón de verosimilitudes?**
  Respuesta: Porque la verosimilitud máxima, con o sin restricción, es una función decreciente de la suma de cuadrados residual, y la razón queda $(1+qF/(n-p))^{-n/2}$.
- **¿Las sumas de cuadrados secuenciales dependen del orden? ¿Y las parciales?**
  Respuesta: Las secuenciales sí, salvo que los términos sean perpendiculares; las parciales no, porque cada una se calcula con todos los demás términos presentes.
- **¿Por qué el intervalo de predicción no se angosta del todo con más datos?**
  Respuesta: Porque incluye la varianza $\sigma^2$ de la observación nueva, que no depende de $n$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se calcula la potencia de una prueba F con la distribución F no central, y cómo se usa para decidir cuántas viviendas hacen falta?
   Pista: busca «noncentral F distribution power analysis linear regression».
2. ¿Qué diferencia hay entre las sumas de cuadrados de tipo II y de tipo III cuando hay interacciones, y por qué hay una polémica entre programas?
   Pista: busca «type II vs type III sums of squares Langsrud».
3. ¿Qué es el estimador *smearing* de Duan para volver de la escala logarítmica a la media del precio sin suponer normalidad?
   Pista: busca «Duan smearing estimate retransformation».
4. ¿Cómo se prueba una hipótesis lineal cuando la varianza del error no es constante, con una matriz de covarianza robusta?
   Pista: busca «heteroskedasticity robust Wald test linear restrictions».
5. ¿Qué son los intervalos de predicción conformes y qué suponen en lugar de la normalidad?
   Pista: busca «conformal prediction intervals regression».

## Para saber más

### Para saber más

- [F-test](https://en.wikipedia.org/wiki/F-test) · la prueba F, incluida la comparación de modelos de regresión anidados, en inglés
- [Analysis of variance](https://en.wikipedia.org/wiki/Analysis_of_variance) · la historia y la lógica del análisis de la varianza, en inglés
- [compare_f_test en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.compare_f_test.html) · la F de dos modelos anidados, en inglés
- [anova_lm en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.anova.anova_lm.html) · tablas ANOVA de tipo I, II y III, en inglés
- [anova.lm en R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/anova.lm.html) · la tabla secuencial y la comparación de modelos en R, en inglés
- [Prediction interval](https://en.wikipedia.org/wiki/Prediction_interval) · los intervalos de predicción en regresión, en inglés

---

# Contrastes y comparaciones múltiples

*La F del capítulo anterior dice que los seis barrios no valen lo mismo, pero no dice cuáles difieren. Comparar los seis de a pares son quince pruebas, y si cada una se hace al 5 %, la probabilidad de alguna falsa alarma pasa del 50 %. Este capítulo define los **contrastes**, demuestra la desigualdad de **Bonferroni**, construye los intervalos de **Tukey** para todos los pares y los de **Scheffé** para todos los contrastes a partir de la región de confianza, presenta la **tasa de falsos descubrimientos** de Benjamini y Hochberg con su demostración para pruebas independientes, y cierra con una pregunta que también es de pruebas múltiples: hasta qué grado subir un polinomio.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) probó hipótesis como «los seis barrios valen lo mismo» con una sola F. Cuando se rechaza, la pregunta siguiente es cuáles barrios difieren, y esa pregunta son muchas pruebas a la vez. Este capítulo usa la prueba F y su distribución, la región de confianza elíptica del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) y la idea de error de tipo I de [Inferencia cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html).

## Contrastes: combinaciones lineales de efectos que suman cero

> **Imagínalo así.** Una profesora corrige veinte exámenes de un curso entero y busca a quien copió. Si marca como sospechoso a cualquiera que tenga una respuesta igual a la de su vecino, con veinte alumnos casi seguro marca a alguien que no copió: las coincidencias por azar se acumulan. Para no acusar a inocentes tiene que pedir más evidencia a cada caso cuantos más casos revisa. Las comparaciones múltiples son esa exigencia, hecha con números.

**Observación 6.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria, sobre todo el **modelo de un factor** del log precio por barrio, sin covariables: $\log(\text{precio})_{ij}=\mu_i+\varepsilon_{ij}$, con $i$ el barrio y $j$ la vivienda. Las medias del log precio y los tamaños son: Centro $5{,}0470$ (239), El Parque $5{,}0058$ (203), La Colina $4{,}8524$ (179), Los Pinos $4{,}8384$ (180), San Rafael $4{,}7965$ (130) y El Puerto $4{,}5962$ (69). La varianza combinada es $s^2=0{,}12776$ con $1000-6=994$ grados de libertad, y la F de «los seis valen lo mismo» es $25{,}49$ con 5 y 994 grados de libertad.

Las medias de los grupos, en este modelo, son los coeficientes. Una pregunta como «¿el centro de la ciudad es más caro que la periferia?» compara promedios de medias.

**Definición 6.2** (contraste). En el modelo de $k$ grupos con medias $\mu_1,\dots,\mu_k$, un **contraste** (*contrast*) es una combinación lineal $\psi=\sum_{i=1}^kc_i\mu_i$ con $\sum_ic_i=0$. Su estimador es $\hat\psi=\sum c_i\bar Y_i$, con varianza $\sigma^2\sum c_i^2/n_i$ y error estándar $s\sqrt{\sum c_i^2/n_i}$. Dos contrastes $c$ y $c'$ son **ortogonales** (*orthogonal*) si $\sum c_ic_i'/n_i=0$.

La condición $\sum c_i=0$ hace que el contraste no cambie si se suma la misma constante a todas las medias: mide diferencias, no niveles. Por eso un contraste es estimable aunque el modelo se parametrice con un intercepto y efectos que no lo son por separado. Las comparaciones de pares, $\mu_a-\mu_b$, son los contrastes más simples; $\mu_1$ sola, con coeficientes $(1,0,\dots,0)$, no es un contraste. Dos contrastes ortogonales tienen estimadores independientes, porque $\operatorname{Cov}(\hat\psi,\hat\psi')=\sigma^2\sum c_ic_i'/n_i$ y los dos son normales.

**Ejemplo 6.3** (centro contra periferia). Sea

$$
\psi=\tfrac12(\mu_{\text{Cen}}+\mu_{\text{Par}})-\tfrac12(\mu_{\text{SR}}+\mu_{\text{Pue}}),
$$

con coeficientes $(\tfrac12,\tfrac12,0,0,-\tfrac12,-\tfrac12)$, que suman cero. Su estimación es

$$
\begin{aligned}\hat\psi&=\tfrac12(5{,}0470+5{,}0058)\\&\quad-\tfrac12(4{,}7965+4{,}5962)=0{,}3301,\end{aligned}
$$

con error estándar

$$
\sqrt{0{,}12776\,\Bigl(\tfrac14\bigl(\tfrac1{239}+\tfrac1{203}+\tfrac1{130}+\tfrac1{69}\bigr)\Bigr)}=0{,}0316
$$

y $t=10{,}44$. En la escala del precio, $e^{0{,}3301}=1{,}39$: el promedio geométrico de los dos barrios centrales es 39 % mayor que el de los dos periféricos.

*Diagrama: **Un contraste como balanza.** Seis columnas, una por barrio, con la media del log precio como altura (de 4,5 a 5,1). Debajo de cada una, su coeficiente en el contraste centro contra periferia: $+\tfrac12$ en Centro y El Parque (barras azules), $0$ en La Colina y Los Pinos (grises), $-\tfrac12$ en San Rafael y El Puerto (barras rojas). Una balanza encima: el platillo izquierdo carga el promedio de los dos centrales (5,026), el derecho el de los periféricos (4,696); el fiel marca la diferencia $\hat\psi=0{,}330$. Rótulo: «los coeficientes suman cero: subir todas las medias no mueve la balanza».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-1))

**Observación 6.4** (comparar con covariables). El modelo de un factor compara precios sin tener en cuenta que las viviendas de un barrio pueden ser más grandes o más nuevas. Las mismas comparaciones se pueden hacer en el modelo de referencia del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), donde cada contraste es una fila $c^\top\beta$ y su $t$ sale de la misma fórmula con $c^\top(X^\top X)^{-1}c$. Ahí, por ejemplo, Centro supera a El Parque en $0{,}0995$ con $t=5{,}86$, mientras que sin covariables la diferencia es $0{,}041$ con $t=1{,}21$. Todo lo que sigue vale igual para esas comparaciones; se usa el modelo de un factor porque sus fórmulas se ven mejor.

> **Laboratorio interactivo: Contrastes a mano: arma coeficientes que sumen cero sobre seis barrios (por ejemplo, centro contra periferia) y mira la estimación, su error estándar y el intervalo de Scheffé que lo cubre**
>
> Seis deslizadores dan los coeficientes $c_i$, uno por barrio; si no suman cero, la lectura avisa y el botón «Centrar» les resta su promedio. La gráfica muestra las seis medias del log precio con barras de color según el signo del coeficiente y, debajo, el intervalo $t$ individual y el intervalo de Scheffé del contraste, con el cero marcado. La lectura da $\hat\psi$, su error estándar, $t$, los dos intervalos y la diferencia en porcentaje. Prueba los contrastes guardados y el botón «El contraste más grande», que busca el de mayor $|t|$ y muestra que su $t^2$ es $(k-1)F=127{,}46$.
>
> Modelo de un factor con las 1000 viviendas: log del precio por barrio. Si los coeficientes no suman cero, no es un contraste: «Centrar» les resta su promedio.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-lab-4

## El problema: veinte pruebas al 5 % y una falsa alarma casi segura

Una prueba de nivel $\alpha=0{,}05$ tiene, si su nula es cierta, probabilidad $0{,}05$ de rechazarla. Con $m$ pruebas de nulas ciertas e independientes, la probabilidad de no rechazar ninguna es $0{,}95^m$, y la de **al menos un rechazo falso** es

$$
1-(1-\alpha)^m,\qquad\text{que vale }0{,}537\text{ para }m=15,\quad0{,}642\text{ para }m=20\quad\text{y }0{,}994\text{ para }m=100.\tag{6.1}
$$

El número esperado de rechazos falsos es $m\alpha$: uno de cada veinte. Si se publica solo la prueba que «salió», la falsa alarma parece un descubrimiento. Es el mecanismo detrás de muchos resultados que no se reproducen.

**Definición 6.5** (tasas de error en una familia de pruebas). Se prueban $m$ hipótesis $H_{0,1},\dots,H_{0,m}$, de las que $m_0$ son ciertas. Sean $V$ el número de nulas ciertas rechazadas (descubrimientos falsos) y $R$ el total de rechazos. La **tasa de error por comparación** (*per-comparison error rate*) es la probabilidad de rechazar una nula cierta dada, que es $\alpha$ si cada prueba se hace al nivel $\alpha$. La **tasa de error por familia** (*family-wise error rate*, FWER) es $P(V\ge1)$. Un procedimiento **controla la FWER al nivel $\alpha$** si $P(V\ge1)\le\alpha$ cualesquiera sean las nulas ciertas.

Controlar la FWER es pedir que, con probabilidad al menos $1-\alpha$, *ninguna* afirmación de la familia sea falsa. Es la exigencia natural cuando cada afirmación se va a usar por separado, como en «El Puerto es más barato que San Rafael».

*Diagrama: **La falsa alarma casi segura.** La curva $1-0{,}95^m$ para $m$ de 1 a 100 pruebas independientes con nulas ciertas, que sube desde $0{,}05$ y pasa $0{,}5$ en $m=14$. Tres puntos marcados: $m=15$ (los pares de seis barrios), $0{,}537$; $m=20$, $0{,}642$; $m=100$, $0{,}994$. Debajo, en otro color, la curva con Bonferroni, $1-(1-0{,}05/m)^m$, casi plana entre $0{,}05$ y $0{,}0488$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-2))

> **Laboratorio interactivo: Simula cien pruebas con H₀ verdadera y mira cuántas rechazas sin corrección y con cada corrección**
>
> Elige el número de pruebas $m$ y el nivel $\alpha$. Con semilla 2026, cada experimento genera $m$ estadísticos normales con todas las nulas ciertas y calcula sus valores p; arriba se ven los del primer experimento, con las líneas de cada umbral. Abajo, con miles de experimentos simulados por tandas, la proporción de experimentos con al menos un rechazo falso sin corrección, con Bonferroni, con Holm y con Benjamini-Hochberg, junto al valor exacto $1-(1-\alpha)^m$ y al nivel $\alpha$. La lectura da también el número medio de rechazos de cada método.
>
> Todas las nulas son ciertas: cada rechazo es una falsa alarma. Cada experimento son m pruebas z independientes; arriba, el primero; abajo, la tasa de error por familia con 20 000 experimentos.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-lab-2

## Bonferroni y la tasa de error por familia

La corrección más simple divide el nivel entre el número de pruebas. Lleva el nombre de Carlo Emilio Bonferroni, que publicó en 1936 las desigualdades de probabilidad en que se basa.

**Teorema 6.6** (Bonferroni). Si cada una de las $m$ pruebas se hace al nivel $\alpha/m$ (se rechaza $H_{0,i}$ si $p_i\le\alpha/m$), entonces la FWER es a lo sumo $\alpha$, sin ninguna hipótesis sobre la dependencia entre las pruebas. Del mismo modo, si $I_1,\dots,I_m$ son intervalos de confianza de nivel $1-\alpha/m$ cada uno, la probabilidad de que cubran todos a la vez es al menos $1-\alpha$.

**Demostración · [Teorema 6.6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-bonferroni).** Sea $\mathcal I_0$ el conjunto de los $m_0$ índices de nulas ciertas y $A_i=\{p_i\le\alpha/m\}$. Si $H_{0,i}$ es cierta, el valor p cumple $P(p_i\le u)\le u$ para todo $u$, así que $P(A_i)\le\alpha/m$. Por la **desigualdad de la unión** (*union bound*), $P(\bigcup A_i)\le\sum P(A_i)$, que se demuestra escribiendo la unión como unión disjunta de $A_1$, $A_2\setminus A_1$, $A_3\setminus(A_1\cup A_2)$, …, cada uno contenido en su $A_i$:

$$
P(V\ge1)=P\Bigl(\bigcup_{i\in\mathcal I_0}A_i\Bigr)\le\sum_{i\in\mathcal I_0}P(A_i)\le m_0\frac\alpha m\le\alpha.
$$

Para los intervalos, el suceso «algún intervalo no cubre» es la unión de los $m$ sucesos «$I_i$ no cubre», de probabilidad $\alpha/m$ cada uno, y la misma desigualdad lo acota por $\alpha$. $\blacksquare$

∎

La demostración no usa independencia: es su gran ventaja. El precio es que, si las pruebas están muy correlacionadas, la cota $\sum P(A_i)$ cuenta varias veces el mismo suceso y el método resulta conservador. Con independencia, la FWER exacta de Bonferroni es $1-(1-\alpha/m)^m$, que con $m=15$ vale $0{,}0489$: casi nada de desperdicio. La corrección de **Šidák** (1967) usa $1-(1-\alpha)^{1/m}$ en lugar de $\alpha/m$ y da exactamente $\alpha$ con independencia.

*Diagrama: **La desigualdad de la unión.** Un rectángulo (todo el espacio muestral) con tres óvalos que se solapan, $A_1$, $A_2$ y $A_3$, los sucesos de rechazo falso. A la izquierda, la unión sombreada: $P(V\ge1)$. A la derecha, los tres óvalos separados y alineados, con sus áreas sumadas: $\sum P(A_i)$. Lo que la suma cuenta de más son los solapes. Rótulo: «la suma nunca es menor que la unión; si los $A_i$ casi no se solapan, casi son iguales».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-3))

Hay una mejora que no cuesta nada. El **procedimiento de Holm** (1979) ordena los valores p, $p_{(1)}\le\dots\le p_{(m)}$, y compara el menor con $\alpha/m$, el siguiente con $\alpha/(m-1)$, y así, hasta el primero que no pasa: rechaza todos los anteriores y se detiene. Rechaza siempre al menos lo mismo que Bonferroni y también controla la FWER sin suponer independencia (ejercicio).

**Ejemplo 6.7** (los quince pares de barrios). Para comparar los seis barrios de a pares, $m=15$. Bonferroni pide $p\le0{,}05/15=0{,}00333$, o $|t|>t_{994;\,0{,}05/30}=2{,}942$, en lugar del $1{,}962$ de una prueba aislada. Con las 1000 viviendas da igual: once pares tienen $|t|$ mayor que $3{,}7$ y los otros cuatro (Centro–El Parque, La Colina–Los Pinos, La Colina–San Rafael y Los Pinos–San Rafael) menor que $1{,}4$. Con las primeras 200 ventas, sin corrección rechazan 8 pares y con Bonferroni, 3.

## El método de Tukey para todas las diferencias de pares

Bonferroni trata los quince pares como quince pruebas cualesquiera. Pero no lo son: todas salen de las mismas seis medias, y la peor de ellas es la diferencia entre la mayor y la menor. John Tukey usó esa estructura en 1953.

**Definición 6.8** (rango estudentizado). Si $Z_1,\dots,Z_k$ son $N(0,1)$ independientes y $U\sim\chi^2_\nu$ es independiente de ellas, la variable

$$
Q=\frac{\max_iZ_i-\min_iZ_i}{\sqrt{U/\nu}}
$$

tiene la **distribución del rango estudentizado** (*studentized range distribution*) con parámetros $k$ y $\nu$. Su cuantil superior se escribe $q_{k,\nu;\alpha}$.

**Teorema 6.9** (intervalos de Tukey). En el modelo de un factor con $k$ grupos del mismo tamaño $r$ y $\nu=k(r-1)$, los intervalos

$$
\bar Y_a-\bar Y_b\ \pm\ q_{k,\nu;\alpha}\,\frac{s}{\sqrt r},\qquad 1\le a<b\le k,\tag{6.2}
$$

cubren todas las diferencias $\mu_a-\mu_b$ a la vez con probabilidad exactamente $1-\alpha$.

**Demostración · [Teorema 6.9](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-tukey).** Sea $Z_i=\sqrt r(\bar Y_i-\mu_i)/\sigma$. Los $Z_i$ son $N(0,1)$ independientes, y $U=(k(r-1))s^2/\sigma^2\sim\chi^2_\nu$ es independiente de ellos ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Para cada par,

$$
\frac{(\bar Y_a-\bar Y_b)-(\mu_a-\mu_b)}{s/\sqrt r}=\frac{Z_a-Z_b}{\sqrt{U/\nu}}.
$$

Todos los intervalos cubren si y solo si $|Z_a-Z_b|\le q\sqrt{U/\nu}$ para todo par, y el máximo de $|Z_a-Z_b|$ sobre los pares es $\max Z_i-\min Z_i$. Entonces la cobertura simultánea es $P(Q\le q_{k,\nu;\alpha})=1-\alpha$. $\blacksquare$

∎

Con grupos de tamaños distintos, como los barrios, se usa la versión de **Tukey-Kramer** (Kramer, 1956): $\bar Y_a-\bar Y_b\pm\frac{q_{k,\nu;\alpha}}{\sqrt2}\,s\sqrt{1/n_a+1/n_b}$. Ya no es exacta, pero Hayter demostró en 1984 que es **conservadora**: la cobertura simultánea es al menos $1-\alpha$ (se enuncia; la demostración usa una desigualdad para normales correlacionadas). Es lo que calculan `pairwise_tukeyhsd` de `statsmodels` y `TukeyHSD` de R.

**Ejemplo 6.10** (Tukey con los seis barrios). Con $k=6$ y $\nu=994$, $q_{6,994;0{,}05}=4{,}038$, así que un par es significativo si $|t|>4{,}038/\sqrt2=2{,}855$, un umbral algo menor que el de Bonferroni, $2{,}942$. Con las 1000 viviendas, Tukey no encuentra diferencia entre Centro y El Parque ($0{,}041$, valor p ajustado $0{,}83$), entre La Colina y Los Pinos ($0{,}014$; $0{,}999$), entre La Colina y San Rafael ($0{,}056$; $0{,}75$) ni entre Los Pinos y San Rafael ($0{,}042$; $0{,}91$); las otras once diferencias sí lo son. La ciudad tiene tres escalones de precio: Centro y El Parque arriba; La Colina, Los Pinos y San Rafael en el medio; El Puerto abajo.

*Diagrama: **Los quince intervalos de Tukey.** Un gráfico de bosque: quince filas, una por par de barrios, con la diferencia de medias del log precio como punto y su intervalo de Tukey-Kramer al 95 % simultáneo como segmento horizontal, sobre un eje de −0,1 a 0,6 (cada par se resta en el orden que da una diferencia positiva) con una línea vertical en cero. Los cuatro intervalos que cruzan el cero (Centro–El Parque, La Colina–Los Pinos, La Colina–San Rafael, Los Pinos–San Rafael) en gris; los once que no, en azul. A la derecha, los escalones: {Centro, El Parque} > {La Colina, Los Pinos, San Rafael} > {El Puerto}.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-4))

> **Laboratorio interactivo: Compara seis barrios: activa y desactiva Bonferroni, Tukey y Scheffé y mira qué diferencias siguen siendo significativas**
>
> El deslizador elige cuántas ventas usar (las primeras $n$, por fecha, de 100 a 1000). Para los quince pares de barrios, la gráfica dibuja la diferencia de medias del log precio con un intervalo por cada método activado: sin corrección, Bonferroni, Tukey-Kramer y Scheffé, en colores distintos y con el cero marcado. La lectura da los cuatro valores críticos para $|t|$ (el de Tukey se calcula integrando la distribución del rango estudentizado) y cuántos pares declara distintos cada método. Con todas las ventas los cuatro coinciden; baja a 200 y mira cómo se separan.
>
> Cada fila es un par de barrios (primero menos segundo). Un intervalo que no toca la línea del cero declara distintos a esos dos barrios con ese método. Modelo de un factor: log del precio por barrio, sin covariables.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-lab-1

## El método de Scheffé para todos los contrastes, demostrado desde la región de confianza

Tukey cubre los pares. Pero después de mirar los datos uno se pregunta cosas como «centro contra periferia» o «el barrio más caro contra el promedio de los demás», y esas preguntas no estaban en la lista. Henry Scheffé dio en 1953 intervalos que cubren **todos** los contrastes a la vez, incluidos los que se inventan después de ver los datos. Salen de la región de confianza elíptica con un lema de álgebra.

**Lema 6.11** (el máximo de un cociente). Si $M$ es una matriz definida positiva de $q\times q$ y $v\in\mathbb R^q$,

$$
\sup_{a\neq0}\frac{(a^\top v)^2}{a^\top Ma}=v^\top M^{-1}v,
$$

y el supremo se alcanza en $a=M^{-1}v$.

**Demostración · [Lema 6.11](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-cs).** Sea $M^{1/2}$ la raíz simétrica de $M$, invertible. Con $b=M^{1/2}a$, $a^\top v=b^\top M^{-1/2}v$ y $a^\top Ma=\|b\|^2$. Por Cauchy-Schwarz, $(b^\top M^{-1/2}v)^2\le\|b\|^2\,\|M^{-1/2}v\|^2=\|b\|^2\,v^\top M^{-1}v$, con igualdad si $b$ es múltiplo de $M^{-1/2}v$, es decir, $a$ múltiplo de $M^{-1}v$. $\blacksquare$

∎

**Teorema 6.12** (Scheffé). En el modelo $Y\sim N_n(X\beta,\sigma^2I)$, sea $C$ de $q\times p$ con rango $q$, $\psi=C\beta$, $\hat\psi=C\hat\beta$ y $M=C(X^\top X)^{-1}C^\top$. Con probabilidad $1-\alpha$, para **todo** $a\in\mathbb R^q$ a la vez,

$$
a^\top\psi\in a^\top\hat\psi\pm\sqrt{q\,F_{q,n-p;\alpha}}\;s\sqrt{a^\top Ma}.\tag{6.3}
$$

En el modelo de $k$ grupos, eligiendo como $C\beta$ las $k-1$ diferencias $\mu_i-\mu_k$, las combinaciones $a^\top\psi$ son exactamente los contrastes, y los intervalos de Scheffé son $\hat\psi\pm\sqrt{(k-1)F_{k-1,N-k;\alpha}}\;s\sqrt{\sum c_i^2/n_i}$.

La idea: la región de confianza de $\psi$ es un elipsoide, y un elipsoide está dentro de una franja si y solo si todas sus sombras sobre las rectas caben en ella. Pedir que la sombra sobre cada dirección $a$ cubra el valor verdadero es pedir que el elipsoide lo contenga.

**Demostración · [Teorema 6.12](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-scheffe).** Por el [Teorema 5.4](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-f) del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) aplicado a la hipótesis $C\beta=\psi$ (cierta por definición), $(\hat\psi-\psi)^\top M^{-1}(\hat\psi-\psi)/(q\,s^2)\sim F_{q,n-p}$, así que el suceso

$$
E=\Bigl\{(\hat\psi-\psi)^\top M^{-1}(\hat\psi-\psi)\le q\,s^2F_{q,n-p;\alpha}\Bigr\}
$$

tiene probabilidad $1-\alpha$; es la región elíptica del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html). Por el [Lema 6.11](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-cs) con $v=\hat\psi-\psi$, el lado izquierdo es $\sup_{a\neq0}(a^\top(\hat\psi-\psi))^2/(a^\top Ma)$. Entonces $E$ ocurre si y solo si, para todo $a\neq0$, $(a^\top\hat\psi-a^\top\psi)^2\le q\,s^2F_{q,n-p;\alpha}\,a^\top Ma$, que es [(6.3)](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#eq:glm06-scheffe) (para $a=0$ es trivial). Eso prueba la primera parte.

Para los grupos, $\psi=(\mu_1-\mu_k,\dots,\mu_{k-1}-\mu_k)$, de dimensión $q=k-1$. Todo contraste $\sum c_i\mu_i$ con $\sum c_i=0$ se escribe $\sum_{i<k}c_i(\mu_i-\mu_k)$, porque $c_k=-\sum_{i<k}c_i$, es decir, $a^\top\psi$ con $a=(c_1,\dots,c_{k-1})$; y al revés, cada $a$ da un contraste. Además $a^\top Ma\,\sigma^2=\operatorname{Var}(a^\top\hat\psi)=\operatorname{Var}(\sum c_i\bar Y_i)=\sigma^2\sum c_i^2/n_i$. $\blacksquare$

∎

*Diagrama: **Scheffé desde la elipse.** Un plano con dos contrastes $\psi_1$ y $\psi_2$ en los ejes y la elipse de confianza centrada en $(\hat\psi_1,\hat\psi_2)$. La sombra de la elipse sobre cada eje, en verde, es el intervalo de Scheffé de ese contraste, más largo que el intervalo individual $t$, en gris. En una dirección oblicua $a$, en rojo, dos rectas tangentes a la elipse y perpendiculares a $a$ forman una franja: su ancho es el intervalo de Scheffé del contraste $a^\top\psi$. Rótulo: «el punto verdadero está en la elipse si y solo si está en todas las franjas a la vez».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-5))

**Ejemplo 6.13** (centro contra periferia, con Scheffé). Con $k=6$ y 994 grados de libertad, el factor es $\sqrt{5\,F_{5,994;0{,}05}}=3{,}334$, contra $1{,}962$ de un intervalo individual. Para centro contra periferia, $\hat\psi=0{,}3301$ y $\text{EE}=0{,}0316$: el intervalo individual es $(0{,}268;\,0{,}392)$ y el de Scheffé, $(0{,}225;\,0{,}436)$. Este último vale aunque el contraste se haya elegido mirando las medias. El de mayor $|t|$ posible es el de coeficientes proporcionales a $n_i(\bar Y_i-\bar Y)$, y su $t^2$ es $(k-1)F=5\cdot25{,}49=127{,}46$ (ejercicio): Scheffé declara significativo algún contraste exactamente cuando la F global rechaza.

*Diagrama: **Cuánto exige cada método.** Barras horizontales con el valor crítico para $|t|$ en las comparaciones de los seis barrios con 994 grados de libertad: sin corrección $1{,}962$; Tukey-Kramer $2{,}855$; Bonferroni con 15 pares $2{,}942$; Scheffé $3{,}334$. Al costado de cada barra, qué cubre: un par; todos los pares; una lista fija de 15 comparaciones; todos los contrastes, incluso los elegidos después. Debajo, con 200 ventas y 194 grados de libertad: $1{,}972$; $2{,}878$; $2{,}972$; $3{,}362$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-6))

Scheffé paga por su generalidad: para los pares es más ancho que Tukey, porque cubre infinitos contrastes y no solo quince. Si la familia de preguntas está fija de antemano y es chica, Bonferroni puede ganarle a los dos.

*Diagrama: **¿Qué corrección usar?** Un árbol de decisión. ¿Es una sola pregunta, fijada antes de ver los datos? Prueba individual, sin corrección. ¿Son todas las diferencias de pares? Tukey (Tukey-Kramer si los grupos son desiguales). ¿Todos contra un grupo de control? Dunnett. ¿Contrastes elegidos después de mirar los datos? Scheffé. ¿Una lista corta y fija de comparaciones cualesquiera? Bonferroni o, mejor, Holm. ¿Muchas pruebas exploratorias, donde se tolera una fracción de falsos descubrimientos (genes, métricas de un experimento, variables candidatas)? Benjamini-Hochberg. Al pie: «decide la familia antes de mirar los datos».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-7))

## Pruebas múltiples con alternativas simples y la tasa de falsos descubrimientos (Benjamini-Hochberg)

Controlar la FWER con miles de pruebas, como en genómica, donde se prueba cada gen, o en un experimento con cien métricas, es tan exigente que casi nada se descubre. En 1995, Yoav Benjamini y Yosef Hochberg propusieron controlar otra cosa: no la probabilidad de equivocarse alguna vez, sino la **fracción** de equivocaciones entre los descubrimientos.

**Definición 6.14** (tasa de falsos descubrimientos). Con $V$ y $R$ como antes, la **proporción de falsos descubrimientos** es $V/\max(R,1)$ (cero si no hay rechazos), y la **tasa de falsos descubrimientos** (*false discovery rate*, FDR) es su esperanza, $\text{FDR}=E\bigl[V/\max(R,1)\bigr]$.

Si todas las nulas son ciertas, $V=R$ y la proporción es 1 si hay algún rechazo y 0 si no, así que $\text{FDR}=P(V\ge1)$: con todas las nulas ciertas, controlar la FDR es controlar la FWER. Cuando hay efectos reales, la FDR es menor o igual que la FWER, porque $V/\max(R,1)\le\mathbf 1\{V\ge1\}$, y controlarla es más permisivo.

**Definición 6.15** (procedimiento de Benjamini-Hochberg). Ordena los valores p, $p_{(1)}\le\dots\le p_{(m)}$, y fija $q\in(0,1)$. Sea $k$ el mayor $i$ con $p_{(i)}\le iq/m$. Si existe, rechaza las hipótesis de $p_{(1)},\dots,p_{(k)}$; si no, no rechaces ninguna.

La recta $iq/m$ empieza en el umbral de Bonferroni, $q/m$, y sube hasta $q$. Un valor p puede pasar aunque esté por encima de su recta, si uno mayor que él queda por debajo de la suya: el procedimiento busca desde arriba.

**Teorema 6.16** (Benjamini-Hochberg controla la FDR). Si los valores p de las nulas ciertas son independientes entre sí y de los demás, y cada uno es uniforme en $(0,1)$, el procedimiento de Benjamini-Hochberg cumple $\text{FDR}=\frac{m_0}mq\le q$.

Se da una versión corta de la demostración, la del «valor p puesto en cero», que es más directa que la original de 1995.

**Demostración · [Teorema 6.16](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#glm06-bh-teo).** Sea $R$ el número de rechazos. Para una nula cierta $i$, sea $R^{(i)}$ el número de rechazos que haría el procedimiento si se reemplazara $p_i$ por $0$; depende solo de los otros valores p, así que es independiente de $p_i$.

**Paso 1: si $p_i\le kq/m$, entonces $R=k$ si y solo si $R^{(i)}=k$.** Sean $o_{(1)}\le\dots\le o_{(m-1)}$ los otros valores p ordenados. Con $p_i=0$, el ordenado del lugar $j\ge2$ es $o_{(j-1)}$; con $p_i$ en su lugar verdadero, el del lugar $j$ cumple $p_{(j)}\ge o_{(j-1)}$, porque agregar un valor no puede bajar el $j$-ésimo menor por debajo del $(j-1)$-ésimo de los demás.

Si $R=k$, $p_i$ está entre los $k$ menores: si ocupara un lugar $j>k$, sería $p_{(j)}=p_i\le kq/m\le jq/m$ y $k$ no sería el mayor índice que pasa. Entonces, para $j>k$, el $j$-ésimo menor no cambia al bajar $p_i$ a cero ($o_{(j-1)}=p_{(j)}>jq/m$), y en el lugar $k$, $o_{(k-1)}\le p_{(k)}\le kq/m$: $R^{(i)}=k$. Al revés, si $R^{(i)}=k$, los $k-1$ menores de los otros y $p_i$ son $k$ valores todos $\le kq/m$, así que $p_{(k)}\le kq/m$ y $R\ge k$; y para $j>k$, $p_{(j)}\ge o_{(j-1)}>jq/m$, así que ningún índice mayor pasa. Luego $R=k$.

**Paso 2: la cuenta.** Con $V=\sum_{i\in\mathcal I_0}\mathbf 1\{i\text{ rechazada}\}$ y, en $\{R=k\}$, «$i$ rechazada» equivale a $p_i\le kq/m$:

$$
\text{FDR}=\sum_{i\in\mathcal I_0}\sum_{k=1}^m\frac1k\,P\bigl(p_i\le\tfrac{kq}m,\ R=k\bigr)=\sum_{i\in\mathcal I_0}\sum_{k=1}^m\frac1k\,P\bigl(p_i\le\tfrac{kq}m,\ R^{(i)}=k\bigr).
$$

Por la independencia y la uniformidad de $p_i$, cada término es $\frac1k\cdot\frac{kq}m\,P(R^{(i)}=k)=\frac qm P(R^{(i)}=k)$. Como $R^{(i)}\ge1$ siempre (con $p_i=0$ esa hipótesis se rechaza), $\sum_kP(R^{(i)}=k)=1$ y cada nula cierta aporta $q/m$. Sumando sobre las $m_0$ nulas ciertas, $\text{FDR}=m_0q/m$. $\blacksquare$

∎

Con dependencia, la cota $\text{FDR}\le q$ sigue valiendo para una clase amplia de dependencias positivas (Benjamini y Yekutieli, 2001); con dependencia arbitraria, esos mismos autores muestran que basta dividir $q$ entre $\sum_{i\le m}1/i$.

**Ejemplo 6.17** (Benjamini-Hochberg con las primeras 200 ventas). Con las primeras 200 ventas, los quince valores p ordenados empiezan así: $0{,}00004$; $0{,}00007$; $0{,}0027$; $0{,}0041$; $0{,}0065$; $0{,}0081$; $0{,}0323$; $0{,}0483$… Las rectas $i\cdot0{,}05/15$ valen $0{,}0033$; $0{,}0067$; $0{,}0100$; $0{,}0133$; $0{,}0167$; $0{,}0200$; $0{,}0233$; $0{,}0267$… El sexto, $0{,}0081\le0{,}0200$, pasa; del séptimo en adelante ninguno: $k=6$, y Benjamini-Hochberg declara seis descubrimientos, frente a 8 sin corrección, 4 con Tukey y 3 con Bonferroni.

*Diagrama: **La recta de Benjamini-Hochberg.** Los quince valores p de los pares de barrios con las primeras 200 ventas, ordenados, como puntos sobre el eje horizontal $i=1,\dots,15$ y en escala logarítmica en el vertical. La recta $i\cdot0{,}05/15$ sube de izquierda a derecha; la línea horizontal de Bonferroni, $0{,}0033$, queda abajo. Los seis primeros puntos, por debajo de la recta, en azul (descubrimientos); el último que queda debajo, el sexto, marcado con un anillo; los demás, en gris. Bonferroni solo deja pasar a los tres primeros.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-8))

> **Laboratorio interactivo: Benjamini-Hochberg paso a paso: ordena los valores p de 20 pruebas, traza la recta i·q/m y mira cuál es el último que queda por debajo**
>
> Con semilla 2026 se generan 20 pruebas: el deslizador elige cuántas tienen un efecto real y de qué tamaño. La gráfica ordena los 20 valores p (escala logarítmica) y traza la recta $iq/m$ y el umbral de Bonferroni. «Siguiente paso» recorre los valores p desde el mayor, comparándolos con su recta, hasta encontrar el último que queda por debajo. «Revelar» colorea cuáles eran nulas ciertas. La lectura da $k$, los rechazos de Benjamini-Hochberg y de Bonferroni, los falsos descubrimientos y la proporción de falsos descubrimientos de esa tirada.
>
> El procedimiento mira desde el mayor valor p hacia abajo y se detiene en el primero que queda por debajo de su recta: ese y todos los menores se rechazan, aunque alguno de ellos esté por encima de su propia recta. Como el eje vertical es logarítmico, la recta i·q/m se ve curva.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-lab-3

### Práctica (en la terminal): Tukey, Bonferroni y Benjamini-Hochberg sobre los mismos datos

Vas a comparar los seis barrios con `pairwise_tukeyhsd` y a corregir los mismos quince valores p con `multipletests`, con todas las ventas y con las primeras 200. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `comparar_barrios.py` dentro de `modelos-lineales`.

```
"""Comparaciones múltiples de los seis barrios con el log del precio: Tukey, Bonferroni y Benjamini-Hochberg.

Uso: python comparar_barrios.py   (en la carpeta modelos-lineales, junto a viviendas.py)
"""
from itertools import combinations

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.multitest import multipletests
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])

def comparar(datos, titulo):
    print(f"\n=== {titulo}: {len(datos)} viviendas ===")
    tukey = pairwise_tukeyhsd(datos["log_precio"], datos["barrio"], alpha=0.05)
    print(tukey.summary())
    # Valores p sin corregir de las 15 pruebas t de pares, con la varianza combinada del modelo de un factor
    grupos = datos.groupby("barrio")["log_precio"]
    medias, n = grupos.mean(), grupos.count()
    gl = len(datos) - len(medias)
    s2 = ((datos["log_precio"] - grupos.transform("mean")) ** 2).sum() / gl
    pares, p = [], []
    for a, b in combinations(medias.index, 2):
        t = (medias[a] - medias[b]) / np.sqrt(s2 * (1 / n[a] + 1 / n[b]))
        pares.append(f"{a} - {b}")
        p.append(2 * stats.t.sf(abs(t), gl))
    p = np.array(p)
    rech_bonf = multipletests(p, alpha=0.05, method="bonferroni")[0]
    rech_bh = multipletests(p, alpha=0.05, method="fdr_bh")[0]
    print(f"Descubrimientos: sin corregir {np.sum(p < 0.05)}, Tukey {np.sum(tukey.reject)}, "
          f"Bonferroni {rech_bonf.sum()}, Benjamini-Hochberg {rech_bh.sum()} (de 15)")
    return p

p_todas = comparar(d, "Todas las ventas")
p_200 = comparar(d.iloc[:200], "Las primeras 200 ventas")

orden = np.sort(p_200)
i = np.arange(1, 16)
plt.plot(i, orden, "o", label="valores p ordenados (200 ventas)")
plt.plot(i, 0.05 * i / 15, label="recta de Benjamini-Hochberg i·0,05/15")
plt.axhline(0.05 / 15, ls="--", color="k", label="Bonferroni 0,05/15")
plt.yscale("log")
plt.xlabel("i")
plt.legend()
plt.savefig("comparar_barrios.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python comparar_barrios.py
```

**Qué observar:** con las 1000 ventas, los tres métodos y las pruebas sin corregir declaran los mismos 11 pares de 15; Tukey no separa Centro de El Parque (diferencia $-0{,}0412$, valor p ajustado $0{,}8337$). Con las primeras 200, el orden de exigencia aparece: sin corregir, 8 descubrimientos; Benjamini-Hochberg, 6; Tukey, 4; Bonferroni, 3. En la figura, los seis primeros puntos quedan bajo la recta de Benjamini-Hochberg y solo tres bajo la línea de Bonferroni.

## Ajuste de polinomios: hasta qué grado subir

Una pregunta de modelado también es una familia de pruebas. ¿El precio crece en línea recta con el área, o se curva? Se puede ajustar $\text{precio}=\beta_0+\beta_1x+\dots+\beta_gx^g$ y subir el grado $g$ mientras el término nuevo sea significativo. Cada paso es una hipótesis lineal general con $q=1$ ($\beta_g=0$), y la F secuencial del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) es la herramienta.

**Ejemplo 6.18** (el precio contra el área, en miles de dólares). Con las 1000 viviendas y el precio sin logaritmo, la suma de cuadrados del error, SCE (de cada ajuste), y la F secuencial de cada grado contra el anterior son:

| grado | SCE | F | valor p |
|---|---|---|---|
| 1 | 1 411 969 |  |  |
| 2 | 1 282 738 | 100,44 | $10^{-22}$ |
| 3 | 1 281 402 | 1,04 | 0,31 |
| 4 | 1 280 857 | 0,42 | 0,52 |
| 5 | 1 279 812 | 0,81 | 0,37 |
| 6 | 1 268 962 | 8,49 | 0,004 |

El ajuste cuadrático es $\text{precio}=72{,}85+0{,}0856\,\text{área}+0{,}00470\,\text{área}^2$, con $R^2=0{,}674$ frente a $0{,}642$ de la recta. Subiendo desde abajo, el grado 3 no aporta y el procedimiento se detiene en 2. Pero si se fija de antemano un grado máximo de 6 y se baja desde arriba, el término de grado 6 pasa, aun con Bonferroni para cinco pruebas ($0{,}004<0{,}01$). Ese término lo sostienen cinco viviendas de más de 250 m²: sin ellas, su F es $0{,}01$.

Hay dos procedimientos clásicos. El **ascendente** sube mientras el término nuevo sea significativo y se detiene en el primero que no lo es; es sencillo, pero puede parar antes de tiempo si un término par es pequeño y el siguiente grande. El **descendente** fija un grado máximo $G$ y baja desde $G$ mientras el término más alto no sea significativo; Anderson (1962) lo estudió como un problema de decisión múltiple y mostró cómo elegir el nivel de cada paso. En los dos, cada paso es una prueba, y la probabilidad de terminar en un grado de más es la de una familia de pruebas. Además, el ejemplo muestra que el grado alto puede venir de unos pocos puntos extremos, que se miran con el diagnóstico del [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html).

*Diagrama: **Tres polinomios sobre la misma nube.** El precio contra el área de las 1000 viviendas, en gris, con tres curvas encima: la recta (grado 1, $R^2=0{,}642$), la parábola (grado 2, $0{,}674$) y el polinomio de grado 6, que se parece a la parábola en el centro y se dobla entre 250 y 306 m², donde hay cinco viviendas. A la derecha, una escalera con las F secuenciales de cada grado: 100,4; 1,04; 0,42; 0,81; 8,49. Rótulo: «el grado 6 lo deciden cinco viviendas».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-9))

Hay una lectura más: la curvatura en la escala del precio es casi toda la exponencial. Con el logaritmo del precio, la F del término cuadrático es $1{,}32$ ($p=0{,}25$) y la recta basta, como suponía el modelo de referencia. La escala de la respuesta, más que el grado del polinomio, decide la forma: el [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) estudia esas transformaciones y el [cap. 13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html), los polinomios ortogonales y el sobreajuste con varias variables.

*Diagrama: **Subir de grado como una familia de pruebas.** Dos columnas. A la izquierda, el procedimiento ascendente: grado 1 → ¿el grado 2 es significativo? sí (F = 100,4) → ¿el 3? no (F = 1,04) → se queda en 2. A la derecha, el descendente con máximo 6: ¿el 6 es significativo? sí (F = 8,49, p = 0,004) → se queda en 6. Abajo, al centro: «distintas reglas, distinta respuesta; las dos cometen errores de familia, y el grado 6 depende de cinco viviendas extremas: revisar con el diagnóstico (cap. 7) y con la escala logarítmica».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#06-diagrama-10))

> **En la práctica.** **Pruebas múltiples en el software y en la industria.** `statsmodels` tiene `pairwise_tukeyhsd` y `MultiComparison` para los pares y `multipletests`, con `bonferroni`, `holm`, `sidak`, `fdr_bh` y `fdr_by`, para corregir cualquier lista de valores p; en R, `TukeyHSD`, `p.adjust` y el paquete `multcomp`, que hace comparaciones simultáneas para contrastes de cualquier modelo lineal o lineal generalizado. Benjamini-Hochberg es el método por omisión en el análisis de expresión génica (paquetes como DESeq2 y limma informan valores p «ajustados» con él) y en los estudios de asociación con miles de variables. Las plataformas de experimentos en línea, que miden decenas de métricas por prueba A/B, aplican Bonferroni o Benjamini-Hochberg a las métricas secundarias para no anunciar mejoras falsas. La llamada crisis de reproducibilidad en psicología y medicina tiene una parte de esto: muchas pruebas, se publica la que dio $p<0{,}05$.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Si los quince pares de barrios fueran pruebas independientes con nulas ciertas, ¿cuál sería la probabilidad de al menos un rechazo falso al 5 % sin corrección? ¿Y con Bonferroni?

**Pista.** Usa [(6.1)](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html#eq:glm06-fwer-ind) con $\alpha$ y con $\alpha/15$.

**Solución.** Sin corrección, $1-0{,}95^{15}=0{,}537$. Con Bonferroni, cada prueba al nivel $0{,}05/15=0{,}00333$ y $1-(1-0{,}00333)^{15}=0{,}0489$.

**Ejercicio 6.2** ★☆☆. ¿Es $\psi=\mu_{\text{Cen}}-\tfrac12(\mu_{\text{Par}}+\mu_{\text{Col}})$ un contraste? Estímalo con las medias del log precio y calcula su error estándar y su $t$.

**Pista.** Los coeficientes son $(1,-\tfrac12,-\tfrac12,0,0,0)$. El error estándar es $s\sqrt{\sum c_i^2/n_i}$ con $s^2=0{,}12776$.

**Solución.** Sí: $1-\tfrac12-\tfrac12=0$. $\hat\psi=5{,}0470-\tfrac12(5{,}0058+4{,}8524)=0{,}1179$. $\text{EE}=\sqrt{0{,}12776\,(1/239+0{,}25/203+0{,}25/179)}=\sqrt{0{,}12776\cdot0{,}006812}=0{,}0295$, y $t=3{,}997$.

**Ejercicio 6.3** ★★☆. Aplica a mano Bonferroni, Holm y Benjamini-Hochberg con nivel $0{,}05$ a estos ocho valores p: $0{,}001$; $0{,}008$; $0{,}012$; $0{,}030$; $0{,}041$; $0{,}20$; $0{,}34$; $0{,}70$.

**Pista.** Bonferroni: umbral $0{,}05/8$. Holm: umbrales $0{,}05/8$, $0{,}05/7$, … hasta el primero que falla. Benjamini-Hochberg: rectas $i\cdot0{,}05/8$, y el mayor $i$ que pasa.

**Solución.** Bonferroni: $0{,}05/8=0{,}00625$; solo $0{,}001$ pasa, 1 rechazo. Holm: $0{,}001\le0{,}00625$ sí; $0{,}008\le0{,}05/7=0{,}00714$ no; se detiene, 1 rechazo. Benjamini-Hochberg: las rectas son $0{,}00625$; $0{,}0125$; $0{,}01875$; $0{,}025$; $0{,}03125$; …; pasan $p_{(1)}$, $p_{(2)}$ y $p_{(3)}=0{,}012\le0{,}01875$, y ninguno después ($0{,}030>0{,}025$, $0{,}041>0{,}03125$, y los demás quedan muy arriba): 3 rechazos.

**Ejercicio 6.4** ★★☆. Demuestra que dos contrastes ortogonales, $\sum c_ic_i'/n_i=0$, tienen estimadores independientes en el modelo de un factor con errores normales.

**Pista.** Los dos estimadores son funciones lineales del mismo vector normal de medias $(\bar Y_1,\dots,\bar Y_k)$.

**Solución.** Las $\bar Y_i$ son normales independientes con varianzas $\sigma^2/n_i$, así que $(\hat\psi,\hat\psi')$ es normal bivariante con $\operatorname{Cov}(\hat\psi,\hat\psi')=\sum_ic_ic_i'\operatorname{Var}(\bar Y_i)=\sigma^2\sum c_ic_i'/n_i=0$. Para un vector normal, covarianza cero implica independencia.

**Ejercicio 6.5** ★★☆. Con los tamaños de los barrios y $s^2=0{,}12776$, calcula la mitad del ancho del intervalo de El Parque contra La Colina con Tukey-Kramer ($q=4{,}038$) y con Scheffé (factor $3{,}334$). ¿Qué intervalo es más corto y por qué?

**Pista.** El error estándar del par es $s\sqrt{1/203+1/179}$.

**Solución.** $\text{EE}=\sqrt{0{,}12776\,(1/203+1/179)}=0{,}0366$. Tukey: $\frac{4{,}038}{\sqrt2}\cdot0{,}0366=0{,}1046$. Scheffé: $3{,}334\cdot0{,}0366=0{,}1221$. El de Tukey es más corto porque solo protege los 15 pares; Scheffé protege además todos los contrastes posibles.

**Ejercicio 6.6** ★★☆. Con las sumas de cuadrados de la tabla del polinomio, verifica la F secuencial del grado 2 y explica por qué tiene 1 y 997 grados de libertad.

**Pista.** El denominador usa el error del modelo de grado 2, con $p=3$ parámetros.

**Solución.** $F=\dfrac{1\,411\,969-1\,282\,738}{1\,282\,738/997}=\dfrac{129\,231}{1286{,}6}=100{,}4$. El numerador tiene 1 grado de libertad (una restricción, $\beta_2=0$) y el denominador $n-p=1000-3=997$.

**Ejercicio 6.7** ★★★. En el modelo de un factor, demuestra que el máximo de $t^2=\hat\psi^2/\widehat{\operatorname{Var}}(\hat\psi)$ sobre todos los contrastes es $(k-1)F$, y que se alcanza con $c_i$ proporcional a $n_i(\bar Y_i-\bar Y)$. Comprueba con los barrios que da $127{,}46$.

**Pista.** Escribe $\hat\psi=\sum c_i(\bar Y_i-\bar Y)$, válido para contrastes, y aplica Cauchy-Schwarz a los vectores $(c_i/\sqrt{n_i})$ y $(\sqrt{n_i}(\bar Y_i-\bar Y))$.

**Solución.** Como $\sum c_i=0$, $\hat\psi=\sum c_i\bar Y_i=\sum c_i(\bar Y_i-\bar Y)=\sum\frac{c_i}{\sqrt{n_i}}\sqrt{n_i}(\bar Y_i-\bar Y)$. Por Cauchy-Schwarz, $\hat\psi^2\le\bigl(\sum c_i^2/n_i\bigr)\sum n_i(\bar Y_i-\bar Y)^2$, con igualdad si $c_i/\sqrt{n_i}\propto\sqrt{n_i}(\bar Y_i-\bar Y)$; ese $c$ suma cero porque $\sum n_i(\bar Y_i-\bar Y)=0$. Dividiendo entre $s^2\sum c_i^2/n_i$, $t^2\le\text{SC}_{\text{entre}}/s^2=(k-1)F$. Con los barrios, $5\cdot25{,}491=127{,}46$, y $|t|=11{,}29$.

**Ejercicio 6.8** ★★★. Demuestra que el procedimiento de Holm controla la FWER al nivel $\alpha$ sin suponer independencia.

**Pista.** Sea $i^*$ el índice, en el orden de los valores p, de la primera nula cierta. Antes de llegar a ella hay a lo sumo $m-m_0$ hipótesis.

**Solución.** Si hay algún rechazo falso, Holm tuvo que rechazar la primera nula cierta en el orden, que está en un lugar $i^*\le m-m_0+1$; para rechazarla hace falta $p_{(i^*)}\le\alpha/(m-i^*+1)\le\alpha/m_0$. Entonces $\{V\ge1\}\subset\{\min_{i\in\mathcal I_0}p_i\le\alpha/m_0\}$, y por la desigualdad de la unión su probabilidad es a lo sumo $m_0\cdot\alpha/m_0=\alpha$.

## Con la IA

### Prompt para la IA: ¿Qué familia de pruebas es esta?

```
Descríbeme seis situaciones de análisis de datos (un experimento con varios tratamientos y un control, un estudio con veinte métricas, la comparación de todos los pares de cinco grupos, un contraste que se me ocurrió después de ver los datos, la selección del grado de un polinomio, miles de genes). Para cada una yo diré cuál es la familia de pruebas, si conviene controlar la FWER o la FDR y qué método usaría. Corrígeme y explícame qué pasaría con el error si eligiera otro.
```

### Prompt para la IA: Revisa mi demostración de Scheffé

```
Te voy a pasar mi demostración de que los intervalos de Scheffé cubren todos los contrastes a la vez con probabilidad 1 − α. Revisa dónde uso la región de confianza elíptica, el máximo del cociente por Cauchy-Schwarz y la correspondencia entre contrastes y combinaciones lineales de las diferencias con un grupo. Señala el primer paso flojo sin darme la demostración correcta.
```

## La idea clave

Una prueba al 5 % se equivoca una de cada veinte veces con la nula cierta; veinte pruebas, casi seguro alguna. Los contrastes ponen en una sola forma las comparaciones entre grupos, y la exigencia se ajusta a la familia de preguntas: Bonferroni divide el nivel y vale con cualquier dependencia; Tukey usa el rango de las medias y es exacto para todos los pares; Scheffé usa la región elíptica y cubre todos los contrastes, incluso los que se eligen después de ver los datos; Benjamini-Hochberg cambia la meta y controla la fracción de descubrimientos falsos. Elegir el grado de un polinomio también es una familia de pruebas. **Cuantas más preguntas se hacen a los mismos datos, más exigente debe ser cada respuesta.**

## Pruébate

### Pruébate

- **¿Qué condición tiene que cumplir un contraste, y por qué?**
  Respuesta: Sus coeficientes suman cero, para que no cambie al sumar la misma constante a todas las medias: mide diferencias, no niveles.
- **¿Por qué Bonferroni no necesita independencia?**
  Respuesta: Porque solo usa la desigualdad de la unión, que vale para cualquier colección de sucesos.
- **¿Qué distribución usa Tukey y por qué?**
  Respuesta: La del rango estudentizado, porque la peor de todas las diferencias de pares es la diferencia entre la media mayor y la menor.
- **¿Por qué Scheffé es más ancho que Tukey para los pares?**
  Respuesta: Porque protege todos los contrastes posibles, infinitos, y no solo los pares.
- **¿Qué controla Benjamini-Hochberg y en qué se diferencia de la FWER?**
  Respuesta: La esperanza de la fracción de descubrimientos falsos; la FWER es la probabilidad de al menos uno. Con todas las nulas ciertas son iguales.
- **¿Qué peligro tiene subir el grado de un polinomio mientras el término nuevo sea significativo?**
  Respuesta: Cada paso es una prueba, el error se acumula y un grado alto puede deberse a unos pocos puntos extremos.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de Dunnett y por qué es más potente que Tukey cuando solo interesa comparar cada tratamiento con un control?
   Pista: busca «Dunnett test many-to-one comparisons».
2. ¿Qué es el valor q de Storey y cómo estima la proporción de nulas ciertas para ganar potencia sobre Benjamini-Hochberg?
   Pista: busca «Storey q-value pi0 estimation».
3. ¿Qué es el «jardín de los senderos que se bifurcan» y por qué hay comparaciones múltiples aunque se haga una sola prueba?
   Pista: busca «garden of forking paths Gelman Loken».
4. ¿Cómo funcionan los procedimientos cerrados (*closed testing*) de Marcus, Peritz y Gabriel, de los que Holm es un caso particular?
   Pista: busca «closed testing procedure Marcus Peritz Gabriel».
5. ¿Qué son los valores p «siempre válidos» que usan las plataformas de pruebas A/B para mirar los resultados todos los días sin inflar el error?
   Pista: busca «always valid p-values sequential testing A/B».

## Para saber más

### Para saber más

- [Multiple comparisons problem](https://en.wikipedia.org/wiki/Multiple_comparisons_problem) · el problema de las pruebas múltiples y sus soluciones, en inglés
- [Tukey's range test](https://en.wikipedia.org/wiki/Tukey%27s_range_test) · el método de Tukey y la versión de Tukey-Kramer, en inglés
- [Scheffé's method](https://en.wikipedia.org/wiki/Scheff%C3%A9%27s_method) · los intervalos simultáneos para todos los contrastes, en inglés
- [False discovery rate](https://en.wikipedia.org/wiki/False_discovery_rate) · la FDR, Benjamini-Hochberg y sus variantes, en inglés
- [multipletests en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html) · Bonferroni, Holm, Šidák y Benjamini-Hochberg sobre una lista de valores p, en inglés
- [Significant (xkcd 882)](https://xkcd.com/882/) · veinte colores de caramelos y una falsa alarma, en una historieta, en inglés

---

# Diagnóstico: residuos, puntos atípicos e influyentes

*Un modelo ajustado siempre da números: coeficientes, errores estándar, valores p. Si esos números valen depende de supuestos que el ajuste no revisa. Este capítulo enseña a leer los **residuos** para encontrar lo que el modelo no explica: define los residuos estandarizados y estudentizados y demuestra que estos siguen una t exacta; usa gráficos de residuos y de residuos parciales para ver curvaturas y embudos; elige una transformación con **Box-Cox**; mide el **apalancamiento** con la diagonal de la matriz sombrero y la **influencia** con la distancia de Cook y DFFITS, y demuestra cuánto se sesga un coeficiente cuando se omite una variable relevante.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html.

El material de Matemática está en proceso de curado: puede tener errores.

Los capítulos anteriores supusieron que el modelo $Y=X\beta+\varepsilon$ es correcto: la media es lineal en las variables, los errores tienen la misma varianza, no se correlacionan y, para las pruebas exactas, son normales. Con esos supuestos el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dio las leyes de $\hat\beta$ y $s^2$, y el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), la prueba F. Este capítulo da las herramientas para revisar cada supuesto con los datos. Usa la matriz sombrero $H=X(X^\top X)^{-1}X^\top$ y el teorema de Frisch-Waugh-Lovell del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html).

## Residuos crudos, estandarizados y estudentizados

> **Imagínalo así.** Un médico no mira el termómetro una sola vez: compara cada lectura con lo que espera de ese paciente. Una fiebre de 38 grados alarma en un adulto y no tanto en un niño que acaba de correr. Con los residuos pasa lo mismo: un residuo de 50 mil dólares dice poco hasta saber cuánto se esperaba que variara el residuo de *esa* vivienda.

**Observación 7.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (generadas por `viviendas.py`, semilla 2026): la recta simple del precio en niveles contra el área, $\hat y=3{,}70+1{,}2968\,x$ con $s=37{,}61$; el modelo de referencia, $\log(\text{precio})$ contra área, habitaciones, edad y barrio con Los Pinos de referencia ($p=9$, $R^2=0{,}7823$), y el mismo modelo con el precio en niveles ($R^2=0{,}759$). También las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

El **residuo** (*residual*) es $e=(I-H)Y$, la parte de $Y$ perpendicular a $\operatorname{col}(X)$. Aunque los errores $\varepsilon_i$ tengan todos la misma varianza, los residuos no.

**Proposición 7.2** (momentos de los residuos). Si $E\varepsilon=0$ y $\operatorname{Cov}\varepsilon=\sigma^2I$, entonces $Ee=0$, $\operatorname{Cov}e=\sigma^2(I-H)$ y $\operatorname{Cov}(e,\hat Y)=0$. En particular, $\operatorname{Var}e_i=\sigma^2(1-h_{ii})$.

**Demostración · [Proposición 7.2](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-var-e).** Como $(I-H)X=0$, $e=(I-H)(X\beta+\varepsilon)=(I-H)\varepsilon$, de media cero. Con $I-H$ simétrica e idempotente ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\operatorname{Cov}e=(I-H)\sigma^2I(I-H)^\top=\sigma^2(I-H)$. Además $\hat Y=HY$, y $\operatorname{Cov}(e,\hat Y)=(I-H)\sigma^2I\,H=\sigma^2(H-H^2)=0$. $\blacksquare$

∎

Los puntos con $h_{ii}$ grande, los alejados del centro de las variables, tienen residuos de varianza chica: la recta se les acerca. Para comparar residuos hay que dividirlos por su desviación.

**Definición 7.3** (residuos estandarizados y estudentizados). El **residuo estandarizado** (*standardized residual*, también llamado internamente estudentizado) es $r_i=e_i/\bigl(s\sqrt{1-h_{ii}}\bigr)$. El **residuo estudentizado** (*studentized residual*, o externamente estudentizado) es

$$
t_i=\frac{e_i}{s_{(i)}\sqrt{1-h_{ii}}},\tag{7.1}
$$

donde $s_{(i)}^2$ es el $s^2$ del modelo ajustado **sin** la observación $i$.

*Diagrama: **Tres maneras de medir el mismo residuo.** El residuo crudo $e_i$ está en las unidades del precio y su varianza es $\sigma^2(1-h_{ii})$. El estandarizado $r_i$ lo divide por su desviación estimada con $s$; el estudentizado $t_i$ la estima con $s_{(i)}$, sin la vivienda $i$, y por eso tiene distribución exacta. Abajo, la vivienda $i$ con su residuo como distancia vertical a la recta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-1))

Para calcular $s_{(i)}$ no hace falta reajustar el modelo $n$ veces. Todo sale de una fórmula para invertir una matriz a la que se le quita una fila.

**Lema 7.4** (Sherman-Morrison). Si $A$ es invertible y $1-u^\top A^{-1}u\ne0$, entonces $(A-uu^\top)^{-1}=A^{-1}+\dfrac{A^{-1}uu^\top A^{-1}}{1-u^\top A^{-1}u}$.

**Demostración · [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm).** Con $c=u^\top A^{-1}u$, multiplica: $(A-uu^\top)\bigl(A^{-1}+\frac{A^{-1}uu^\top A^{-1}}{1-c}\bigr)=I+\frac{uu^\top A^{-1}}{1-c}-uu^\top A^{-1}-\frac{u\,c\,u^\top A^{-1}}{1-c}=I+uu^\top A^{-1}\,\frac{1-(1-c)-c}{1-c}=I$. $\blacksquare$

∎

Sea $x_i^\top$ la fila $i$ de $X$, $X_{(i)}$ la matriz sin esa fila y $\hat\beta_{(i)}$ el estimador sin la observación $i$. Se supone $h_{ii}<1$, para que $X_{(i)}$ siga teniendo rango $p$.

**Proposición 7.5** (ajustar sin una observación)

$$
\hat\beta-\hat\beta_{(i)}=\frac{(X^\top X)^{-1}x_i\,e_i}{1-h_{ii}},\qquad y_i-x_i^\top\hat\beta_{(i)}=\frac{e_i}{1-h_{ii}},\qquad \text{SCE}_{(i)}=\text{SCE}-\frac{e_i^2}{1-h_{ii}}.\tag{7.2}
$$

**Demostración · [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i).** Con $A=X^\top X$, $X_{(i)}^\top X_{(i)}=A-x_ix_i^\top$ y $X_{(i)}^\top Y_{(i)}=X^\top Y-x_iy_i$. Como $x_i^\top A^{-1}x_i=h_{ii}$, el [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm) da

$$
\hat\beta_{(i)}=\Bigl(A^{-1}+\frac{A^{-1}x_ix_i^\top A^{-1}}{1-h_{ii}}\Bigr)(X^\top Y-x_iy_i)=\hat\beta-A^{-1}x_iy_i+\frac{A^{-1}x_i(\hat y_i-h_{ii}y_i)}{1-h_{ii}},
$$

y como $-y_i(1-h_{ii})+\hat y_i-h_{ii}y_i=-(y_i-\hat y_i)=-e_i$, queda la primera igualdad. Para la segunda, $y_i-x_i^\top\hat\beta_{(i)}=e_i+x_i^\top(\hat\beta-\hat\beta_{(i)})=e_i+h_{ii}e_i/(1-h_{ii})=e_i/(1-h_{ii})$.

Para la tercera, si $j\ne i$, $y_j-x_j^\top\hat\beta_{(i)}=e_j+h_{ji}e_i/(1-h_{ii})$. Al sumar los cuadrados sobre $j\ne i$ se usan dos hechos: $\sum_jh_{ji}e_j=(He)_i=0$, así que $\sum_{j\ne i}h_{ji}e_j=-h_{ii}e_i$; y $\sum_jh_{ji}^2=(H^2)_{ii}=h_{ii}$, así que $\sum_{j\ne i}h_{ji}^2=h_{ii}-h_{ii}^2$. Entonces

$$
\text{SCE}_{(i)}=(\text{SCE}-e_i^2)-\frac{2h_{ii}e_i^2}{1-h_{ii}}+\frac{e_i^2\,h_{ii}(1-h_{ii})}{(1-h_{ii})^2}=\text{SCE}-e_i^2\Bigl(1+\frac{h_{ii}}{1-h_{ii}}\Bigr)=\text{SCE}-\frac{e_i^2}{1-h_{ii}}.\qquad\blacksquare
$$

∎

El residuo $e_i/(1-h_{ii})$ es el **residuo de predicción** (*PRESS residual*): el error al predecir $y_i$ con un modelo que no la vio. Con él se demuestra la distribución exacta de $t_i$.

**Teorema 7.6** (distribución del residuo estudentizado). Si $\varepsilon\sim N(0,\sigma^2I)$ y $h_{ii}<1$, entonces $t_i\sim t_{n-p-1}$.

**Demostración · [Teorema 7.6](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-ti-t).** Por el [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm), $x_i^\top(X_{(i)}^\top X_{(i)})^{-1}x_i=h_{ii}+h_{ii}^2/(1-h_{ii})=h_{ii}/(1-h_{ii})$. El estimador $\hat\beta_{(i)}$ y $s_{(i)}^2$ se calculan con las otras $n-1$ observaciones, independientes de $y_i$. Por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) aplicado al modelo sin la fila $i$, $\hat\beta_{(i)}\sim N\bigl(\beta,\sigma^2(X_{(i)}^\top X_{(i)})^{-1}\bigr)$, $(n-1-p)s_{(i)}^2/\sigma^2\sim\chi^2_{n-p-1}$ y los dos son independientes. Luego $y_i-x_i^\top\hat\beta_{(i)}$ es normal, de media $0$ y varianza $\sigma^2\bigl(1+h_{ii}/(1-h_{ii})\bigr)=\sigma^2/(1-h_{ii})$, e independiente de $s_{(i)}^2$. Así

$$
\frac{(y_i-x_i^\top\hat\beta_{(i)})\sqrt{1-h_{ii}}/\sigma}{s_{(i)}/\sigma}\sim t_{n-p-1},
$$

y por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i) el numerador es $e_i/\sqrt{1-h_{ii}}$: el cociente es $t_i$. $\blacksquare$

∎

El residuo estandarizado $r_i$ no tiene distribución t: $s$ incluye a $e_i$, y por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i), $r_i^2\le n-p$. Los dos se relacionan por $t_i=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$, una función creciente de $r_i$. Con $n$ grande casi coinciden; con $n$ chico y un residuo grande, $t_i$ es mucho mayor.

**Ejemplo 7.7** (la vivienda que se sale en La Colina). Con las 30 viviendas de La Colina, la de 129 m² y 248,9 mil tiene $e=91{,}80$ y $h=0{,}0560$; con $s=28{,}165$, $r=91{,}80/(28{,}165\sqrt{0{,}944})=3{,}355$. Sin ella, $\text{SCE}_{(i)}=22\,210{,}7-91{,}80^2/0{,}944=13\,284$, $s_{(i)}=22{,}18$ y $t=4{,}260$. Como hay 30 residuos y se mira el mayor, se compara con $t_{27;\,0{,}05/60}=3{,}49$ (Bonferroni, [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html)): es un atípico. Sin ella, la pendiente baja de 1,0005 a 0,924.

## Gráficos de residuos y de residuos parciales

Si el modelo es correcto, los residuos se ven como ruido. Cualquier forma en un gráfico de residuos es información que el modelo dejó pasar. Los gráficos básicos son los residuos contra los valores ajustados $\hat y_i$, contra cada variable, contra el orden de recolección (la fecha) y contra variables que no están en el modelo.

¿Por qué contra $\hat y$ y no contra $y$? Por la [Proposición 7.2](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-var-e), $e$ y $\hat Y$ no se correlacionan, y con intercepto $\sum e_i=0$ y $\sum e_i\hat y_i=0$: la recta de mínimos cuadrados de $e$ contra $\hat y$ es horizontal siempre, y lo que se vea será una forma no lineal. En cambio, $e$ contra $y$ tiene pendiente $1-R^2$ aunque el modelo sea perfecto (ejercicio), y engaña.

*Diagrama: **La galería de los residuos.** Cuatro gráficos de residuos contra ajustados, simulados con semilla 2026. Nube sin forma: el modelo está bien. Una U: falta un término no lineal. Un embudo que se abre: la varianza crece con la media. Un punto solo y lejos: un atípico. La línea punteada es el cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-2))

> **Laboratorio interactivo: La galería de residuos: identifica en seis gráficos cuál muestra curvatura, embudo, un atípico o nada; el laboratorio revela el modelo que generó cada uno**
>
> Cada gráfico sale de ajustar una recta por mínimos cuadrados a 80 puntos simulados con semilla. Elige en cada uno qué patrón ves y pulsa «Comprobar»: el recuadro se pinta de verde o naranja y aparece el modelo verdadero. Con «Otra semilla» la galería cambia; mira cuántas veces una nube sin forma parece tener algo.
>
> Residuos contra valores ajustados; la línea del cero está en el medio de cada gráfico.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-4

Con varias variables, el gráfico contra una $x_j$ mezcla su efecto con el de las demás. El **gráfico de residuos parciales** (*partial residual plot* o *component-plus-residual plot*) separa la parte de $x_j$: dibuja $e_i+\hat\beta_jx_{ij}$ contra $x_{ij}$.

**Proposición 7.8** (la pendiente del gráfico de residuos parciales). Si el modelo tiene intercepto, la recta de mínimos cuadrados de $e+\hat\beta_jx_j$ contra $x_j$ tiene pendiente exactamente $\hat\beta_j$.

**Demostración · [Proposición 7.8](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-parcial).** La pendiente es $\sum(x_{ij}-\bar x_j)(e_i+\hat\beta_jx_{ij})\big/\sum(x_{ij}-\bar x_j)^2$. Como $x_j$ y $\mathbf 1$ están en $\operatorname{col}(X)$ y $e$ es perpendicular a ese espacio, $\sum(x_{ij}-\bar x_j)e_i=0$, y queda $\hat\beta_j\sum(x_{ij}-\bar x_j)x_{ij}/\sum(x_{ij}-\bar x_j)^2=\hat\beta_j$. $\blacksquare$

∎

La recta del gráfico es el coeficiente del modelo, y lo que se aparta de ella es curvatura que el término lineal no captura. El gráfico de **variable agregada** (*added-variable plot*) del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), residuo contra residuo, tiene la misma pendiente por Frisch-Waugh-Lovell y además los mismos residuos $e$; el de residuos parciales conserva la escala de $x_j$ y deja ver mejor la forma.

*Diagrama: **El área entra de forma lineal.** Residuos parciales del área en el modelo de referencia con las mil viviendas: en horizontal el área, en vertical $e_i+0{,}007162\,x_i$. La recta naranja tiene la pendiente del modelo, $0{,}007162$; la curva verde punteada es un suavizado local (*lowess*) que casi coincide con ella. Si hubiera curvatura, la verde se separaría.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-3))

*Diagrama: **Qué hacer ante cada patrón.** Un árbol de decisión que parte del gráfico de residuos. ¿Curvatura? Agregar un término, transformar $x$ o usar polinomios ([cap. 13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html)). ¿Embudo? Transformar $y$, ponderar o usar errores robustos ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). ¿Colas pesadas en el gráfico cuantil-cuantil? Transformar $y$ o revisar los atípicos. ¿Un punto aparte? Verificar el dato, mirar Cook y DFFITS y reportar con y sin él. ¿Rachas en el orden de las fechas? Durbin-Watson y mínimos cuadrados generalizados ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). Si nada, el modelo pasa el diagnóstico.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-8))

## No linealidad y transformaciones: logaritmo y Box-Cox

El precio en niveles contra el área da residuos en embudo: las viviendas caras varían en decenas de miles de dólares y las baratas en miles. Es lo esperable si el área multiplica el precio en lugar de sumarle. Con $\log(\text{precio})=\beta_0+\beta_1\,\text{área}+\dots+\varepsilon$, un metro cuadrado más multiplica el precio por $e^{\beta_1}$: con $\beta_1=0{,}007162$, sube un 0,72 %. Además, si $Y$ tiene coeficiente de variación constante, $\operatorname{Var}(\log Y)\approx\operatorname{Var}(Y)/\mu^2$ es constante: el logaritmo estabiliza la varianza.

¿Por qué el logaritmo y no la raíz u otra potencia? George Box y David Cox propusieron en 1964 dejar que los datos elijan dentro de una familia.

**Definición 7.9** (transformación de Box-Cox). Para $y>0$ y $\lambda\in\mathbb R$, $y^{(\lambda)}=(y^\lambda-1)/\lambda$ si $\lambda\ne0$ y $y^{(0)}=\log y$. El modelo de **Box-Cox** (*Box-Cox transformation*) supone que, para algún $\lambda$, $y_i^{(\lambda)}=x_i^\top\beta+\varepsilon_i$ con $\varepsilon\sim N(0,\sigma^2I)$.

La familia es continua en $\lambda$, porque $(e^{\lambda\log y}-1)/\lambda\to\log y$ cuando $\lambda\to0$, y creciente en $y$ para cada $\lambda$. $\lambda=1$ es no transformar, $\lambda=\tfrac12$ la raíz, $\lambda=-1$ el recíproco.

**Proposición 7.10** (perfil de verosimilitud de Box-Cox). Salvo una constante, el máximo de la log-verosimilitud en $\beta$ y $\sigma^2$ con $\lambda$ fijo es

$$
\ell_p(\lambda)=-\frac n2\log\frac{\text{SCE}(\lambda)}{n}+(\lambda-1)\sum_{i=1}^n\log y_i,\tag{7.3}
$$

donde $\text{SCE}(\lambda)$ es la suma de cuadrados de los residuos al regresar $y^{(\lambda)}$ contra $X$.

**Demostración · [Proposición 7.10](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-perfil).** La densidad de $y_i$ se obtiene de la normal de $y_i^{(\lambda)}$ por cambio de variable, con jacobiano $dy^{(\lambda)}/dy=y^{\lambda-1}$. Entonces

$$
\ell(\beta,\sigma^2,\lambda)=-\frac n2\log(2\pi\sigma^2)-\frac{\|y^{(\lambda)}-X\beta\|^2}{2\sigma^2}+(\lambda-1)\sum\log y_i.
$$

Con $\lambda$ fijo, el máximo en $\beta$ es el de mínimos cuadrados y el máximo en $\sigma^2$ es $\text{SCE}(\lambda)/n$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Al sustituir, el segundo término vale $-n/2$, una constante. $\blacksquare$

∎

Sin el jacobiano, $\text{SCE}(\lambda)$ no se puede comparar entre valores de $\lambda$, porque cambia la escala de la respuesta. El intervalo de confianza para $\lambda$ sale del teorema de Wilks ([Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)): los $\lambda$ con $\ell_p(\lambda)\ge\ell_p(\hat\lambda)-\tfrac12\chi^2_{1;0{,}05}=\ell_p(\hat\lambda)-1{,}92$.

**Ejemplo 7.11** (Box-Cox del precio). Con todas las variables del modelo de referencia, el perfil tiene su máximo en $\hat\lambda=0{,}05$. En una rejilla de 0,05 en 0,05 el intervalo del 95 % va de 0 a 0,1 (con una rejilla fina, de −0,04 a 0,13), y $\lambda=1$ queda 259 unidades de log-verosimilitud por debajo. El logaritmo está dentro del intervalo y se interpreta en porcentajes: se elige $\lambda=0$. Si se aplica Box-Cox al precio solo, sin variables, el máximo está en $-0{,}37$: esa transformación vuelve simétrica la distribución marginal del precio, que es una mezcla de viviendas de todos los tamaños, y no los errores del modelo. Box-Cox se hace siempre con el modelo.

| $\lambda$ | 1 | 0,5 | 0 | −0,5 | −1 |
|---|---|---|---|---|---|
| asimetría de los residuos | 1,486 | 0,338 | −0,065 | −0,417 | −0,866 |
| curtosis | 12,45 | 4,06 | 3,12 | 3,37 | 4,48 |
| Breusch-Pagan (8 gl) | 110,6 | 62,35 | 8,71 | 34,47 | 57,66 |

*Diagrama: **El perfil de Box-Cox del precio.** La curva $\ell_p(\lambda)$ menos su máximo, para $\lambda$ de $-1$ a $1$, con el máximo en $0{,}05$. La recta horizontal naranja, 1,92 por debajo del máximo, corta el intervalo del 95 %, angosto y alrededor de cero. El punto gris es $-0{,}37$, el óptimo del precio sin variables, y el naranja, $\lambda=1$, a 259 unidades.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-4))

> **Laboratorio interactivo: Mueve λ de Box-Cox sobre el precio y mira cómo el gráfico de residuos pasa de embudo a nube**
>
> Mueve $\lambda$ de $-1$ a $1$. A la izquierda, los residuos contra los ajustados del modelo de referencia con la respuesta transformada, para las mil viviendas, con una banda de dos desviaciones calculada por tramos. A la derecha, el perfil $\ell_p(\lambda)$ con un punto en tu $\lambda$. La lectura da la asimetría, la curtosis y la prueba de Breusch-Pagan de los residuos. Mira cómo el embudo se cierra cerca de 0 y se invierte si bajas a $-1$.
>
> El modelo es el de referencia (área, habitaciones, edad y barrio, con Los Pinos de referencia) con la respuesta (precio^λ − 1)/λ, y log(precio) si λ = 0. Las mil viviendas.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-2

Una advertencia: con la respuesta en logaritmo, $\exp(\hat y)$ estima la **mediana** del precio, no la media; si los errores son normales, la media es $\exp(\hat y+\sigma^2/2)$.

## No normalidad: el gráfico cuantil-cuantil y sus pruebas

La normalidad importa para las distribuciones exactas de $t$, $F$ y $t_i$, y sobre todo para los intervalos de predicción, que dependen de la forma de las colas del error. Para los coeficientes importa menos: $\hat\beta$ es una combinación lineal de muchos errores, y por el teorema central del límite ([Probabilidades avanzadas, cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html)) es casi normal con $n$ grande aunque los errores no lo sean.

El **gráfico cuantil-cuantil** (*quantile-quantile plot*, QQ) ordena los residuos estandarizados, $r_{(1)}\le\dots\le r_{(n)}$, y los dibuja contra los cuantiles normales $\Phi^{-1}\bigl((i-\tfrac12)/n\bigr)$. Con errores normales, los puntos siguen la diagonal. Una curva convexa indica asimetría a la derecha; una S, colas pesadas.

Dos pruebas formales. La de **Shapiro-Wilk** (1965) compara la varianza estimada con una combinación lineal óptima de los datos ordenados y la usual; su estadístico $W$ vale 1 con normalidad perfecta. La de **Jarque-Bera** (1980) usa la asimetría $S$ y la curtosis $K$ de los residuos: $JB=\frac n6\bigl(S^2+\tfrac14(K-3)^2\bigr)$, aproximadamente $\chi^2_2$ con $n$ grande.

**Ejemplo 7.12** (niveles contra logaritmo). En el modelo con el precio en niveles, los residuos tienen asimetría 1,49 y curtosis 12,5; $JB=4093$ y Shapiro-Wilk $W=0{,}925$, con valores p prácticamente cero. En el modelo de referencia, con el logaritmo, la asimetría es $-0{,}065$, la curtosis 3,12, $JB=1{,}34$ con $p=0{,}51$ y $W=0{,}9989$ con $p=0{,}80$: nada contra la normalidad.

*Diagrama: **Dos gráficos cuantil-cuantil.** Residuos estandarizados de las mil viviendas contra los cuantiles normales. A la izquierda, el precio en niveles: la cola derecha se dispara (la vivienda 204 queda cerca de 9). A la derecha, el logaritmo: los puntos siguen la diagonal punteada de punta a punta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-5))

Los residuos no son independientes ($\operatorname{Cov}e=\sigma^2(I-H)$), así que las pruebas son aproximadas; con $h_{ii}$ chicos la diferencia no importa. Con $n=1000$, además, rechazan desviaciones tan pequeñas que no afectan a nadie: el gráfico dice más que el valor p.

## Puntos atípicos y apalancamiento: la diagonal de la matriz sombrero

Un **atípico** (*outlier*) es una observación con un residuo inusual: su $y$ no sigue al modelo. Un punto con **apalancamiento** (*leverage*) alto es una observación con un $x$ inusual, lejos del centro de las variables. Son cosas distintas: una mansión de 306 m² cuyo precio cae justo en la recta tiene mucho apalancamiento y ningún residuo raro.

**Definición 7.13** (apalancamiento). El **apalancamiento** de la observación $i$ es $h_{ii}=x_i^\top(X^\top X)^{-1}x_i$, el elemento $i$ de la diagonal de $H$. Como $\hat y_i=\sum_jh_{ij}y_j$, $h_{ii}=\partial\hat y_i/\partial y_i$: cuánto se mueve el ajuste de $i$ cuando se mueve su propio $y_i$.

**Proposición 7.14** (propiedades del apalancamiento). (a) $0\le h_{ii}\le1$ y $\sum_ih_{ii}=p$. (b) Si el modelo tiene intercepto, $h_{ii}\ge1/n$. (c) En la regresión simple, $h_{ii}=\dfrac1n+\dfrac{(x_i-\bar x)^2}{S_{xx}}$, con $S_{xx}=\sum(x_j-\bar x)^2$.

**Demostración · [Proposición 7.14](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-h-prop).** (a) $H$ es simétrica e idempotente, así que $h_{ii}=(H^2)_{ii}=\sum_jh_{ij}^2=h_{ii}^2+\sum_{j\ne i}h_{ij}^2\ge h_{ii}^2$, lo que da $0\le h_{ii}\le1$. La suma es la traza, que vale $p$ ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)).

(b) Sea $J=\frac1n\mathbf 1\mathbf 1^\top$, la proyección sobre $\mathbf 1\in\operatorname{col}(X)$. Entonces $HJ=JH=J$ y $H-J$ es simétrica e idempotente: $(H-J)^2=H-J-J+J=H-J$. Su diagonal es no negativa por (a), y $h_{ii}-1/n\ge0$.

(c) Con $X=[\mathbf 1\;x]$, $\operatorname{col}(X)$ tiene la base ortogonal $\mathbf 1$ y $x-\bar x\mathbf 1$, y $H$ es la suma de las proyecciones sobre cada una: $H=J+(x-\bar x\mathbf 1)(x-\bar x\mathbf 1)^\top/S_{xx}$. Su elemento $(i,i)$ es la fórmula. $\blacksquare$

∎

En general, $h_{ii}-1/n$ es la distancia de Mahalanobis de $x_i$ al centro de las variables, dividida por $n-1$. El promedio de los $h_{ii}$ es $p/n$; la regla de Hoaglin y Welsch (1978) llama alto a un apalancamiento mayor que $2p/n$.

**Ejemplo 7.15** (las viviendas más alejadas). En la recta simple con las mil viviendas, $p/n=0{,}002$ y el umbral es $2p/n=0{,}004$. La de mayor apalancamiento es la 127, de 306 m² y 480,5 mil: $h=0{,}0268$, casi siete veces el umbral. Le siguen la 204 (281 m², 668 mil, la más cara) y la 743 (281 m², 525,2 mil), con $h=0{,}0206$ cada una: tienen la misma área.

Para buscar atípicos se usa el residuo estudentizado: por el [Teorema 7.6](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-ti-t), si no hay ninguno, cada $|t_i|$ supera $t_{n-p-1;\alpha/2}$ con probabilidad $\alpha$. Como se miran los $n$ residuos a la vez, se compara el mayor con el valor de Bonferroni $t_{n-p-1;\alpha/(2n)}$. Con $n=1000$ y $\alpha=0{,}05$ es $4{,}07$. En la recta del precio en niveles seis viviendas lo superan, encabezadas por la 204 con $t=8{,}33$; en el modelo de referencia, con el logaritmo, el mayor $|t_i|$ es $3{,}60$ y no hay ninguno. Muchos «atípicos» de los niveles eran solo la cola del embudo.

*Diagrama: **Lejos en el área.** A la izquierda, la nube de precio contra área de las mil viviendas con la recta y las viviendas 204, 743 y 127 resaltadas. A la derecha, $h_{ii}$ como función del área: una parábola con mínimo $1/n$ en el área media, 109,14, que llega a 0,0268 en la 127. La línea naranja marca $2p/n=0{,}004$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-6))

## Puntos influyentes: la distancia de Cook y DFFITS

Un punto es **influyente** (*influential*) si quitarlo cambia mucho el ajuste. Hace falta las dos cosas: estar lejos en las $x$, para tener palanca, y lejos de la recta de los demás, para tirar de ella.

**Definición 7.16** (distancia de Cook). La **distancia de Cook** (*Cook's distance*), propuesta por R. Dennis Cook en 1977, es

$$
D_i=\frac{(\hat\beta-\hat\beta_{(i)})^\top X^\top X(\hat\beta-\hat\beta_{(i)})}{p\,s^2}=\frac{\|\hat Y-\hat Y_{(i)}\|^2}{p\,s^2},
$$

donde $\hat Y_{(i)}=X\hat\beta_{(i)}$ son las predicciones para todas las observaciones con el modelo ajustado sin la $i$.

La métrica es la de la región de confianza elíptica del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html): $D_i$ dice a qué región de confianza llevaría a $\hat\beta$ quitar la observación $i$. Con $D_i=1$, $\hat\beta_{(i)}$ está más o menos en el borde de la región del 50 %, porque la mediana de $F_{p,n-p}$ está cerca de 1.

**Teorema 7.17** (fórmula de Cook)

$$
D_i=\frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}.\tag{7.4}
$$

**Demostración · [Teorema 7.17](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-cook-h).** Por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i), $\hat\beta-\hat\beta_{(i)}=(X^\top X)^{-1}x_ie_i/(1-h_{ii})$. Entonces

$$
(\hat\beta-\hat\beta_{(i)})^\top X^\top X(\hat\beta-\hat\beta_{(i)})=\frac{e_i^2}{(1-h_{ii})^2}\,x_i^\top(X^\top X)^{-1}X^\top X(X^\top X)^{-1}x_i=\frac{e_i^2\,h_{ii}}{(1-h_{ii})^2}.
$$

Al dividir por $p\,s^2$ y usar $r_i^2=e_i^2/\bigl(s^2(1-h_{ii})\bigr)$ queda la fórmula. $\blacksquare$

∎

La influencia es el tamaño del residuo por una función creciente del apalancamiento. Un residuo enorme con $h_{ii}$ chico, o un $h_{ii}$ grande con residuo chico, dan $D_i$ chico.

*Diagrama: **La demostración de Cook en cuatro pasos.** Quitar la fila $i$ es restar $x_ix_i^\top$ a $X^\top X$, y Sherman-Morrison da la inversa; de ahí sale cuánto cambia el coeficiente, $(X^\top X)^{-1}x_ie_i/(1-h_{ii})$; se mide ese cambio con la métrica de $X^\top X$, la de la región de confianza; al sustituir, $D_i$ queda como residuo al cuadrado por apalancamiento. En las cajas, $b$ es $\hat\beta$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-10))

Belsley, Kuh y Welsch (1980) propusieron mirar el cambio en la predicción de la propia observación, estandarizado:

$$
\text{DFFITS}_i=\frac{\hat y_i-x_i^\top\hat\beta_{(i)}}{s_{(i)}\sqrt{h_{ii}}}=t_i\sqrt{\frac{h_{ii}}{1-h_{ii}}},
$$

con la misma estructura que Cook (ejercicio). Umbrales usuales: $D_i>4/n$ merece una mirada y $D_i>1$ es muy influyente; $|\text{DFFITS}_i|>2\sqrt{p/n}$.

**Ejemplo 7.18** (la vivienda más cara). En la recta simple con las mil viviendas, la 204 tiene $r=8{,}056$ y $h=0{,}02065$, así que $D=8{,}056^2\cdot0{,}02065/(2\cdot0{,}97935)=0{,}684$, la mayor de todas, y $\text{DFFITS}=1{,}21$. Sin ella, la pendiente baja de 1,2968 a 1,2618. La 743, de la misma área y residuo menor, tiene $D=0{,}188$. La 127, con el mayor apalancamiento, tiene $r=2{,}16$ y $D=0{,}064$: sin ella, la pendiente pasa a 1,2861. Alto apalancamiento y poca influencia.

*Diagrama: **Residuo contra apalancamiento.** Las mil viviendas de la recta simple: en horizontal $h_{ii}$, en vertical $t_i$, y el área de cada círculo proporcional a $D_i$. Las curvas punteadas son las de Cook constante, 0,1 en verde y 0,5 en naranja. La 204 está arriba a la derecha, más allá de 0,5; la 127, a la derecha pero a media altura; los residuos grandes con $h$ chico quedan a la izquierda, con círculos chicos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-7))

> **Laboratorio interactivo: Arrastra una mansión fuera de la nube y mira cómo cambian la recta, su apalancamiento y su distancia de Cook**
>
> A las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) se suma una mansión que arrastras con el dedo o el ratón (o con los deslizadores). La recta naranja es la de las 31; la gris punteada, la de las 30. La lectura da $h$, $t$, la distancia de Cook y DFFITS de la mansión, con sus umbrales, y cuánto cambió la pendiente. Prueba los tres botones: en la línea y lejos, cara y lejos, cara y en el medio.
>
> Arrastra el punto naranja (o usa los deslizadores). Los 30 puntos azules son las viviendas de La Colina del cap. 1; la mansión es la número 31.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-1

¿Qué hacer con un punto influyente? Primero, verificar el dato: un error de digitación (668 en lugar de 266) se corrige. Si el dato es bueno, no se borra en silencio: se reporta el ajuste con y sin él, se piensa si el modelo es el adecuado (con el logaritmo, la 204 deja de ser influyente: su Cook en el modelo de referencia es menor que 0,002) o se usa un método robusto.

### Práctica (en la terminal): Apalancamiento e influencia con las mil viviendas, en Python y en R

Vas a listar las viviendas con mayor distancia de Cook y mayor apalancamiento en la recta del precio contra el área, y a ver cuánto cambia la pendiente sin ellas. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `diagnostico.py` dentro de `modelos-lineales`.

```
"""Diagnóstico de la recta precio contra área con las 1000 viviendas: apalancamiento, Cook y DFFITS.

Uso: python diagnostico.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
modelo = smf.ols("precio ~ area", data=d).fit()
inf = modelo.get_influence()
n, p = len(d), int(modelo.df_model) + 1

tabla = inf.summary_frame()[["hat_diag", "student_resid", "cooks_d", "dffits"]]
tabla = tabla.join(d[["area", "precio", "barrio"]])
print(f"n = {n}, p = {p}, umbral de apalancamiento 2p/n = {2 * p / n:.3f}")
print("\nLas 5 viviendas con mayor distancia de Cook:")
print(tabla.sort_values("cooks_d", ascending=False).head(5).round(4))
print("\nLas 5 viviendas con mayor apalancamiento:")
print(tabla.sort_values("hat_diag", ascending=False).head(5).round(4))

# ¿Cuánto cambia la recta si se quita cada una de las dos más llamativas?
for i in [204, 127]:
    sin = smf.ols("precio ~ area", data=d.drop(index=i)).fit()
    print(f"Sin la vivienda {i}: pendiente {sin.params['area']:.4f} (con todas: {modelo.params['area']:.4f})")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4.2))
sm.graphics.influence_plot(modelo, ax=ejes[0], criterion="cooks", size=20)
ejes[0].set_title("Residuo estudentizado contra apalancamiento")
ejes[1].scatter(d["area"], d["precio"], s=8, alpha=0.4)
for i in [204, 743, 127]:
    ejes[1].annotate(str(i), (d["area"][i], d["precio"][i]), color="crimson")
x = np.linspace(d["area"].min(), d["area"].max(), 50)
ejes[1].plot(x, modelo.params["Intercept"] + modelo.params["area"] * x, color="k")
ejes[1].set_xlabel("área (m²)")
ejes[1].set_ylabel("precio (miles de dólares)")
plt.tight_layout()
plt.savefig("diagnostico.png", dpi=120)

fig2 = plt.figure(figsize=(10, 7))
sm.graphics.plot_regress_exog(modelo, "area", fig=fig2)
plt.savefig("diagnostico_area.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python diagnostico.py
```

3. En R, con `viviendas.csv` en la misma carpeta (o, sin instalar nada, en [webR](https://webr.r-wasm.org/latest/), subiendo `viviendas.csv` con el panel de archivos), guarda y corre `diagnostico.R`:

```
# Diagnóstico de la recta precio contra área con las 1000 viviendas.
d <- read.csv("viviendas.csv")
m <- lm(precio ~ area, data = d)
h <- hatvalues(m)
cook <- cooks.distance(m)
t <- rstudent(m)
# R numera las filas desde 1: la vivienda 204 de Python es la fila 205.
orden <- order(cook, decreasing = TRUE)[1:5]
print(round(data.frame(fila = orden, area = d$area[orden], precio = d$precio[orden],
                       h = h[orden], t = t[orden], cook = cook[orden]), 4))
cat("Mayor apalancamiento: fila", which.max(h), "con h =", round(max(h), 4), "\n")
par(mfrow = c(2, 2))
plot(m)
```

**Qué observar:** el umbral $2p/n$ es 0,004. La mayor distancia de Cook es la de la vivienda 204 (281 m², 668 mil): $h=0{,}0206$, residuo estudentizado 8,33 y Cook 0,684; le siguen la 743 (0,188) y la 754 (0,114). La de mayor apalancamiento es la 127 (306 m²), con $h=0{,}0268$ pero Cook 0,064 y residuo 2,16: sin ella, la pendiente apenas pasa de 1,2968 a 1,2861; sin la 204, baja a 1,2618. En `diagnostico_area.png`, el panel de residuos contra el área muestra el embudo. R da los mismos números en las filas 205, 744, 755 y 128, y `plot(m)` dibuja los cuatro gráficos clásicos: residuos contra ajustados, QQ, escala-ubicación y residuos contra apalancamiento con las curvas de Cook.

## Omitir una variable relevante: el sesgo que aparece, demostrado

El diagnóstico también busca lo que no está. Supón que el modelo verdadero es $Y=X_1\beta_1+X_2\beta_2+\varepsilon$, con $X_1$ de $n\times p_1$ y $X_2$ de $n\times p_2$, pero se ajusta solo con $X_1$: $b_1=(X_1^\top X_1)^{-1}X_1^\top Y$.

**Teorema 7.19** (sesgo por variable omitida). Sea $\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$, la matriz de coeficientes de regresar cada columna de $X_2$ contra $X_1$. Entonces

$$
E\,b_1=\beta_1+\Delta\beta_2,\qquad \operatorname{Var}b_1=\sigma^2(X_1^\top X_1)^{-1}\preceq\operatorname{Var}\hat\beta_1,\tag{7.5}
$$

donde $\hat\beta_1$ es el estimador del modelo completo. Además $E\,\text{SCE}_1=(n-p_1)\sigma^2+\beta_2^\top X_2^\top(I-H_1)X_2\beta_2$, con $H_1$ la matriz sombrero de $X_1$.

La idea: lo que $X_2$ hace sobre $Y$ no desaparece; la parte de $X_2$ que se parece a $X_1$ se la lleva $b_1$, y el resto va al error y lo infla.

**Demostración · [Teorema 7.19](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-omitida).** $E\,b_1=(X_1^\top X_1)^{-1}X_1^\top(X_1\beta_1+X_2\beta_2)=\beta_1+\Delta\beta_2$. La varianza es la de siempre, porque $b_1$ es lineal en $Y$ con $\operatorname{Cov}Y=\sigma^2I$. En el modelo completo, Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)) da $\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2Y$ con $M_2=I-H_2$, de varianza $\sigma^2(X_1^\top M_2X_1)^{-1}$. Como $X_1^\top X_1-X_1^\top M_2X_1=X_1^\top H_2X_1=(H_2X_1)^\top(H_2X_1)\succeq0$, y la inversión invierte el orden entre matrices definidas positivas, $(X_1^\top X_1)^{-1}\preceq(X_1^\top M_2X_1)^{-1}$.

Para la SCE, $\text{SCE}_1=Y^\top(I-H_1)Y$ y $E\,Y^\top AY=\operatorname{tr}(A\operatorname{Cov}Y)+(EY)^\top A\,EY$. Con $A=I-H_1$, la traza da $\sigma^2(n-p_1)$, y como $(I-H_1)X_1=0$, el término de la media es $\beta_2^\top X_2^\top(I-H_1)X_2\beta_2\ge0$. $\blacksquare$

∎

Omitir una variable tiene entonces tres efectos: sesga el coeficiente de las que se parecen a ella, reduce su varianza y sesga $s^2$ hacia arriba. No hay sesgo si $\beta_2=0$ o si $X_2$ es ortogonal a $X_1$ ($\Delta=0$). El signo del sesgo, con una sola variable omitida, es el de $\beta_2$ por el de su relación con $x_1$.

Con los datos hay una versión exacta, sin esperanzas: si $\hat\beta_1,\hat\beta_2$ son los del modelo completo y $\hat\Delta$ los de la regresión auxiliar, $b_1=\hat\beta_1+\hat\Delta\hat\beta_2$ (ejercicio).

**Ejemplo 7.20** (olvidar las habitaciones). En el modelo de referencia, el área vale $0{,}007162$ y las habitaciones $0{,}0232$. La regresión auxiliar de las habitaciones contra el área, la edad y el barrio da $\hat\delta=0{,}02516$ habitaciones por m². Sin las habitaciones, el área pasa a $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$, un 8 % más: el área se atribuye el efecto de las habitaciones que vienen con cada metro. Si en cambio se olvida el barrio, el área casi no cambia (0,007219): el área se parece poco al barrio. Lo que cambia es el coeficiente de las habitaciones, de 0,0232 a 0,0170.

*Diagrama: **De dónde sale el sesgo.** Dos flechas llegan al logaritmo del precio: desde el área, con $\beta_1=0{,}007162$, y desde las habitaciones, con $\beta_2=0{,}0232$. Una flecha vertical une el área con las habitaciones: $\delta=0{,}02516$ habitaciones por m². Sin las habitaciones, el camino indirecto se suma al directo: $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-9))

> **Laboratorio interactivo: El sesgo por variable omitida: mueve la correlación entre el área y la variable olvidada y mira cómo el coeficiente del área se corre del valor real**
>
> Mueve la correlación $\rho$ entre el área y una variable $z$ que no se mide (la calidad de los acabados, por ejemplo) y el efecto $\beta_2$ de $z$ sobre el precio. Con semilla 2026 se simulan 2000 muestras de 100 viviendas, y se dibujan los histogramas del coeficiente del área con $z$ en el modelo y sin ella, con líneas en el valor real 1 y en $1+\beta_2\rho$. La lectura compara el sesgo simulado con la fórmula. Mira qué pasa con $\rho=0$ y con $\beta_2=0$.
>
> Cada muestra tiene 100 viviendas con área x y una variable z (por ejemplo, la calidad de los acabados), ambas estandarizadas y con correlación ρ; y = 1 + 1·x + β₂·z + ε, con ε normal de desviación 1.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-3

El sesgo por variable omitida es el centro de la diferencia entre asociación y causa. En datos observacionales nunca se miden todas las variables, y la comparación «manteniendo lo demás constante» solo mantiene constante lo que está en el modelo. Los experimentos aleatorizados, como las pruebas A/B, lo resuelven por diseño: si el tratamiento se asigna al azar, es independiente de toda variable omitida y $\Delta=0$. Fuera de los experimentos, las variables instrumentales y los datos de panel son temas de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html).

> **En la práctica.** **El diagnóstico en el software.** En `statsmodels`, `modelo.get_influence()` devuelve un objeto `OLSInfluence` con `hat_matrix_diag`, `resid_studentized_internal` y `resid_studentized_external`, `cooks_distance`, `dffits` y `summary_frame()`; `sm.graphics.influence_plot`, `plot_regress_exog`, `plot_ccpr` (residuos parciales) y `qqplot` dibujan los gráficos; `scipy.stats.boxcox` estima $\lambda$ sin variables y `scipy.stats.shapiro` y `jarque_bera` dan las pruebas. En R, `plot(lm)` dibuja los cuatro gráficos clásicos, `influence.measures` reúne todas las medidas y `MASS::boxcox` dibuja el perfil con el modelo. Los modelos de valuación automática de viviendas (modelos hedónicos de precios) usan el logaritmo del precio por las razones de este capítulo, y los índices de precios de vivienda del tipo Case-Shiller comparan ventas repetidas de la misma vivienda en parte para no depender de las variables omitidas.

## Ejercicios

**Ejercicio 7.1** ★☆☆. Con la vivienda de La Colina de 129 m² ($e=91{,}80$, $h=0{,}0560$, $s=28{,}165$, $n=30$, $p=2$), calcula $r$, $s_{(i)}$ y $t$, y decide si es atípica con Bonferroni al 5 %.

**Pista.** $\text{SCE}=(n-p)s^2$ y $\text{SCE}_{(i)}=\text{SCE}-e^2/(1-h)$, con $n-p-1=27$ grados de libertad.

**Solución.** $r=91{,}80/(28{,}165\cdot0{,}9716)=3{,}355$. $\text{SCE}=28\cdot28{,}165^2=22\,211$ y $\text{SCE}_{(i)}=22\,211-8427{,}2/0{,}944=13\,284$, así que $s_{(i)}=\sqrt{13\,284/27}=22{,}18$ y $t=91{,}80/(22{,}18\cdot0{,}9716)=4{,}26$. Como $4{,}26>t_{27;\,0{,}05/60}=3{,}49$, es atípica.

**Ejercicio 7.2** ★☆☆. Con $r=8{,}056$ y $h=0{,}02065$ para la vivienda 204 en la recta simple ($p=2$), calcula la distancia de Cook con la [(7.4)](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#eq:glm07-cook) y explica por qué la 743, con el mismo $h$, tiene un $D$ casi cuatro veces menor.

**Pista.** $D$ es proporcional a $r^2$ cuando $h$ está fijo. La 743 tiene $r=4{,}220$.

**Solución.** $D=8{,}056^2\cdot0{,}02065/(2\cdot0{,}97935)=0{,}684$. Con el mismo apalancamiento, el cociente es $(8{,}056/4{,}220)^2=3{,}64$, y $0{,}684/3{,}64=0{,}188$.

**Ejercicio 7.3** ★★☆. Demuestra que $\text{DFFITS}_i=t_i\sqrt{h_{ii}/(1-h_{ii})}$.

**Pista.** $\hat y_i-x_i^\top\hat\beta_{(i)}=x_i^\top(\hat\beta-\hat\beta_{(i)})$, y usa la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i).

**Solución.** $x_i^\top(\hat\beta-\hat\beta_{(i)})=h_{ii}e_i/(1-h_{ii})$. Al dividir por $s_{(i)}\sqrt{h_{ii}}$ queda $\sqrt{h_{ii}}\,e_i/\bigl((1-h_{ii})s_{(i)}\bigr)=\dfrac{e_i}{s_{(i)}\sqrt{1-h_{ii}}}\sqrt{\dfrac{h_{ii}}{1-h_{ii}}}=t_i\sqrt{h_{ii}/(1-h_{ii})}$.

**Ejercicio 7.4** ★★☆. Demuestra que $r_i^2\le n-p$ y que $t_i=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$.

**Pista.** Divide $\text{SCE}_{(i)}=\text{SCE}-e_i^2/(1-h_{ii})$ por $s^2$.

**Solución.** $\text{SCE}_{(i)}/s^2=(n-p)-r_i^2\ge0$, de donde $r_i^2\le n-p$. Además $s_{(i)}^2=s^2(n-p-r_i^2)/(n-p-1)$, y $t_i=r_i\,s/s_{(i)}=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$.

**Ejercicio 7.5** ★★☆. Demuestra la identidad muestral $b_1=\hat\beta_1+\hat\Delta\hat\beta_2$, con $\hat\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$, y comprueba con las viviendas que olvidar las habitaciones da $0{,}007745$ para el área.

**Pista.** Escribe $Y=X_1\hat\beta_1+X_2\hat\beta_2+e$ con el ajuste completo y multiplica por $(X_1^\top X_1)^{-1}X_1^\top$; recuerda que $X_1^\top e=0$.

**Solución.** $b_1=(X_1^\top X_1)^{-1}X_1^\top Y=\hat\beta_1+\hat\Delta\hat\beta_2+(X_1^\top X_1)^{-1}X_1^\top e$, y el último término es cero porque $e\perp\operatorname{col}(X)\supset\operatorname{col}(X_1)$. Con las viviendas, la componente del área es $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$.

**Ejercicio 7.6** ★★☆. Con intercepto, demuestra que la recta de mínimos cuadrados de los residuos $e_i$ contra las respuestas $y_i$ tiene pendiente $1-R^2$, y calcúlala para el modelo de referencia.

**Pista.** La pendiente es $\sum e_i(y_i-\bar y)/\text{SCT}$ y $y=\hat y+e$.

**Solución.** $\sum e_i(y_i-\bar y)=\sum e_i\hat y_i+\sum e_i^2-\bar y\sum e_i=\text{SCE}$, porque $\sum e_i\hat y_i=\sum e_i=0$. La pendiente es $\text{SCE}/\text{SCT}=1-R^2$; con el modelo de referencia, $1-0{,}7823=0{,}2177$. Por eso los residuos contra $y$ siempre suben, aunque el modelo sea correcto.

**Ejercicio 7.7** ★★★. Demuestra que $(y^\lambda-1)/\lambda\to\log y$ cuando $\lambda\to0$, y que maximizar la [(7.3)](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#eq:glm07-perfil) es lo mismo que minimizar la SCE de la respuesta normalizada $z=y^{(\lambda)}/\dot y^{\lambda-1}$, con $\dot y$ la media geométrica de los $y_i$.

**Pista.** Para el límite, $y^\lambda=e^{\lambda\log y}=1+\lambda\log y+O(\lambda^2)$. Para lo otro, $\sum\log y_i=n\log\dot y$, y dividir la respuesta por una constante $c$ divide la SCE por $c^2$.

**Solución.** $(y^\lambda-1)/\lambda=\log y+O(\lambda)\to\log y$. Con $c=\dot y^{\lambda-1}$, $\text{SCE}_z=\text{SCE}(\lambda)/c^2$ y $-\frac n2\log\text{SCE}_z=-\frac n2\log\text{SCE}(\lambda)+n(\lambda-1)\log\dot y=-\frac n2\log\text{SCE}(\lambda)+(\lambda-1)\sum\log y_i$, que es $\ell_p(\lambda)$ salvo constantes.

**Ejercicio 7.8** ★★★. Demuestra que si $X_1^\top X_2=0$, omitir $X_2$ no sesga $b_1$ pero sí $s^2$ cuando $X_2\beta_2\ne0$, y que en ese caso $b_1$ coincide con $\hat\beta_1$ del modelo completo.

**Pista.** Usa el [Teorema 7.19](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-omitida) con $\Delta=0$ y la identidad del ejercicio 5.

**Solución.** Con $X_1^\top X_2=0$, $\Delta=0$ y $E\,b_1=\beta_1$; por la identidad muestral, $b_1=\hat\beta_1$. En cambio, $(I-H_1)X_2=X_2$ porque $H_1X_2=X_1(X_1^\top X_1)^{-1}X_1^\top X_2=0$, así que $E\,\text{SCE}_1=(n-p_1)\sigma^2+\|X_2\beta_2\|^2>(n-p_1)\sigma^2$: $s^2$ sobrestima $\sigma^2$, y los intervalos para $\beta_1$ salen más anchos que los del modelo completo.

## Con la IA

### Prompt para la IA: Lee mis gráficos de residuos

```
Te voy a describir, con palabras, cuatro gráficos de residuos de un modelo que ajusté (contra ajustados, QQ, escala-ubicación y residuos contra apalancamiento). Para cada uno dime qué supuesto pone a prueba, qué patrón esperarías si el supuesto falla y qué haría yo a continuación. No me des la respuesta antes de que yo proponga mi lectura.
```

### Prompt para la IA: Revisa mi demostración de la fórmula de Cook

```
Te paso mi demostración de que $D_i=\frac{r_i^2}{p}\frac{h_{ii}}{1-h_{ii}}$. Revisa si uso bien la fórmula de Sherman-Morrison, si justifico que $x_i^\top(X^\top X)^{-1}x_i=h_{ii}$ y si sustituyo bien $r_i$. Señala el primer paso flojo sin escribirme la demostración completa.
```

## La idea clave

Los residuos $e=(I-H)Y$ son la parte de los datos que el modelo no explica, y su varianza $\sigma^2(1-h_{ii})$ cambia de una observación a otra; por eso se estandarizan, y el estudentizado sigue una $t_{n-p-1}$ exacta. Los gráficos de residuos revelan curvaturas, embudos, colas pesadas y rachas; Box-Cox elige la transformación con la verosimilitud, y con las viviendas elige el logaritmo. El apalancamiento $h_{ii}$ mide cuán lejos está un punto en las variables y la distancia de Cook combina ese apalancamiento con el residuo para medir la influencia. Omitir una variable relevante sesga los coeficientes de las que se le parecen en $\Delta\beta_2$. **El modelo se juzga por sus residuos: lo que queda sin explicar dice qué supuesto falló.**

## Pruébate

### Pruébate

- **¿Por qué los residuos no tienen todos la misma varianza aunque los errores sí?**
  Respuesta: Porque $\operatorname{Cov}e=\sigma^2(I-H)$: la varianza de $e_i$ es $\sigma^2(1-h_{ii})$, menor en los puntos de mayor apalancamiento.
- **¿Qué distribución tiene el residuo estudentizado bajo normalidad?**
  Respuesta: Una $t$ con $n-p-1$ grados de libertad, exacta.
- **¿Por qué se grafican los residuos contra $\hat y$ y no contra $y$?**
  Respuesta: Porque $e$ y $\hat y$ no se correlacionan, mientras que $e$ contra $y$ tiene pendiente $1-R^2$ aunque el modelo sea correcto.
- **¿Cuánto suman los $h_{ii}$ y qué umbral se usa para el apalancamiento alto?**
  Respuesta: Suman $p$; se llama alto a $h_{ii}>2p/n$.
- **¿De qué dos factores depende la distancia de Cook?**
  Respuesta: Del residuo estandarizado al cuadrado y de $h_{ii}/(1-h_{ii})$, una función creciente del apalancamiento.
- **¿Cuándo omitir una variable relevante no sesga los demás coeficientes?**
  Respuesta: Cuando es ortogonal a las variables incluidas, o cuando su coeficiente es cero.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el efecto de enmascaramiento (*masking*) cuando hay varios atípicos juntos, y por qué Cook puede no detectarlos uno por uno?
   Pista: busca «masking swamping outliers regression».
2. ¿Qué es la prueba **RESET** (*regression equation specification error test*) de Ramsey y cómo detecta una forma funcional incorrecta?
   Pista: busca «Ramsey RESET test».
3. ¿Qué es la transformación de Yeo-Johnson y en qué se diferencia de Box-Cox con datos que tienen ceros o negativos?
4. ¿Cómo funciona la regresión robusta con la función de Huber (M-estimadores) y cómo pesa a los atípicos?
   Pista: busca «Huber M-estimator iteratively reweighted least squares».
5. ¿Qué es la prueba de Anderson-Darling y por qué da más peso a las colas que la de Kolmogorov-Smirnov?

## Para saber más

### Para saber más

- [Studentized residual](https://en.wikipedia.org/wiki/Studentized_residual) · residuos estandarizados y estudentizados y su distribución, en inglés
- [Leverage (statistics)](https://en.wikipedia.org/wiki/Leverage_%28statistics%29) · el apalancamiento, sus propiedades y su relación con Mahalanobis, en inglés
- [Cook's distance](https://en.wikipedia.org/wiki/Cook%27s_distance) · la distancia de Cook, su fórmula y sus umbrales, en inglés
- [Power transform](https://en.wikipedia.org/wiki/Power_transform) · la familia de Box-Cox y la de Yeo-Johnson, en inglés
- [Omitted-variable bias](https://en.wikipedia.org/wiki/Omitted-variable_bias) · el sesgo por variable omitida con su fórmula, en inglés
- [statsmodels: OLSInfluence](https://www.statsmodels.org/stable/generated/statsmodels.stats.outliers_influence.OLSInfluence.html) · todas las medidas de influencia de un ajuste de mínimos cuadrados, en inglés

---

# Heterocedasticidad, autocorrelación y mínimos cuadrados generalizados

*El teorema de Gauss-Markov supone errores con la misma varianza y sin correlación. Con las viviendas en niveles, el error de una mansión varía mucho más que el de un apartamento, y las ventas cercanas en el tiempo comparten las rachas del mercado. Este capítulo mide cuánto se equivocan entonces los errores estándar clásicos, prueba la **heterocedasticidad** con Goldfeld-Quandt, Breusch-Pagan y White, demuestra el **teorema de Aitken** (mínimos cuadrados generalizados es el mejor estimador lineal insesgado), da los **errores estándar robustos** de White, la prueba de **Durbin-Watson** para la autocorrelación y los **MCG factibles**, que estiman la covarianza y vuelven a ajustar.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) demostró que, si $\operatorname{Cov}\varepsilon=\sigma^2I$, el estimador de **mínimos cuadrados ordinarios** (*ordinary least squares*, MCO) es el mejor entre los lineales insesgados, y que $s^2(X^\top X)^{-1}$ estima bien su varianza. El [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) mostró, con los gráficos de residuos, que con el precio en niveles ese supuesto falla: los residuos forman un embudo. Este capítulo trata el caso general $\operatorname{Cov}\varepsilon=\Sigma$, con dos formas típicas: $\Sigma$ diagonal con varianzas distintas, y $\Sigma$ con correlaciones entre observaciones vecinas en el tiempo.

## Varianza que crece con el precio: consecuencias para los errores estándar

> **Imagínalo así.** Un tasador que estima viviendas de todo tipo se equivoca por unos pocos miles en un apartamento y por decenas de miles en una mansión. Si alguien le pregunta «¿cuánto te equivocas en promedio?», una sola cifra engaña a los dos clientes: al del apartamento le promete menos precisión de la que tiene y al de la mansión, más. Con los errores estándar clásicos pasa lo mismo.

**Observación 8.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (`viviendas.py`, semilla 2026), ya ordenadas por fecha de venta: el modelo en niveles (precio contra área, habitaciones, edad y barrio, con Los Pinos de referencia; área 1,2365), el modelo de referencia con $\log(\text{precio})$ (área 0,007162) y la recta simple del precio contra el área, $\hat y=3{,}70+1{,}2968\,x$.

Se dice que hay **heterocedasticidad** (*heteroscedasticity*) cuando $\operatorname{Var}\varepsilon_i=\sigma_i^2$ cambia con $i$, y **homocedasticidad** (*homoscedasticity*) cuando es constante.

**Proposición 8.2** (MCO con errores de covarianza Σ). Si $E\varepsilon=0$ y $\operatorname{Cov}\varepsilon=\Sigma$, entonces $\hat\beta=(X^\top X)^{-1}X^\top Y$ sigue siendo insesgado, su covarianza es

$$
\operatorname{Var}\hat\beta=(X^\top X)^{-1}X^\top\Sigma X(X^\top X)^{-1},\tag{8.1}
$$

y $E\,s^2=\operatorname{tr}\bigl((I-H)\Sigma\bigr)/(n-p)$. En general, $s^2(X^\top X)^{-1}$ no estima bien la [(8.1)](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#eq:glm08-sandwich).

**Demostración · [Proposición 8.2](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#glm08-consec).** $\hat\beta=\beta+(X^\top X)^{-1}X^\top\varepsilon$, de media $\beta$. Con $A=(X^\top X)^{-1}X^\top$, $\operatorname{Var}\hat\beta=A\Sigma A^\top$, que es la fórmula. Para $s^2$, $\text{SCE}=\varepsilon^\top(I-H)\varepsilon$ y $E\,\varepsilon^\top M\varepsilon=\operatorname{tr}(M\Sigma)$ para cualquier $M$ fija. $\blacksquare$

∎

La fórmula se llama **sándwich** (*sandwich*): dos panes $(X^\top X)^{-1}$ y un relleno $X^\top\Sigma X$. Si $\Sigma=\sigma^2I$, el relleno es $\sigma^2X^\top X$, se cancela con un pan y queda la fórmula clásica.

En la regresión simple se ve cuándo falla la clásica. La pendiente es $\hat\beta_1=\sum(x_i-\bar x)y_i/S_{xx}$, con varianza $\sum(x_i-\bar x)^2\sigma_i^2/S_{xx}^2$: un promedio de las $\sigma_i^2$ **pesado** por $(x_i-\bar x)^2$. La fórmula clásica usa, en cambio, aproximadamente el promedio simple de las $\sigma_i^2$. Si las varianzas grandes están en los extremos de $x$, como las mansiones, la clásica subestima la varianza de la pendiente; si están en el centro, la sobrestima.

*Diagrama: **El embudo y su cura.** Residuos contra ajustados de las mil viviendas. A la izquierda, el precio en niveles: la nube se abre a la derecha (líneas naranjas punteadas), con Breusch-Pagan 110,6. A la derecha, el logaritmo del precio: una banda de ancho parejo, con Breusch-Pagan 8,71 y $p=0{,}368$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-1))

*Diagrama: **El sándwich.** $\operatorname{Var}\hat\beta=(X^\top X)^{-1}\cdot X^\top\Sigma X\cdot(X^\top X)^{-1}$. Si $\Sigma=\sigma^2I$, el relleno cancela un pan y queda $\sigma^2(X^\top X)^{-1}$, la fórmula clásica. Si $\Sigma$ es diagonal y desconocida, White estima el relleno con $\sum e_i^2x_ix_i^\top$: los errores robustos. En las cajas, $b$ es $\hat\beta$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-2))

**Ejemplo 8.3** (el área en niveles). En el modelo en niveles, el coeficiente del área es 1,2365 con error estándar clásico 0,0454. El robusto **HC3** (de *heteroscedasticity-consistent*), que se define más adelante, da 0,0654: 1,44 veces más. El intervalo del 95 % pasa de $(1{,}147;\,1{,}326)$ a $(1{,}108;\,1{,}365)$. En cambio, para la edad el robusto es menor que el clásico (0,0566 contra 0,0634): la heterocedasticidad no siempre agranda los errores estándar.

> **Laboratorio interactivo: El embudo: aumenta la heterocedasticidad y mira cómo los intervalos clásicos dejan de cubrir el 95 % y los robustos no**
>
> Con las áreas de las primeras $n$ ventas, se simula el precio con la recta $4+1{,}3\,x$, con $x$ el área, y un error de desviación $30\,(x/\bar x)^\gamma$. Mueve $\gamma$ y $n$. Con semilla 2026 se simulan 4000 muestras por tandas: a la izquierda, una de ellas con su recta; a la derecha, la cobertura del intervalo del 95 % para la pendiente con el error estándar clásico y con el robusto HC3. Con $\gamma=0$ los dos cubren el 95 %; sube $\gamma$ y mira caer el clásico.
>
> Las áreas son las de las primeras n ventas de las mil viviendas. El precio se simula con la recta 4 + 1,3·área y un error normal de desviación 30·(área/área media)^γ: con γ = 0 la varianza es constante. 4000 muestras por tandas.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-lab-1

## Pruebas: Goldfeld-Quandt, Breusch-Pagan y White

**Goldfeld-Quandt.** Stephen Goldfeld y Richard Quandt (1965) propusieron la prueba más directa. Se ordenan las observaciones por la variable de la que se sospecha que depende la varianza, se descarta un bloque central de $c$ observaciones y se ajusta el modelo por separado en los dos extremos, con $n_1$ y $n_2$ observaciones. Bajo $H_0$ (homocedasticidad y normalidad),

$$
F=\frac{\text{SCE}_2/(n_2-p)}{\text{SCE}_1/(n_1-p)}\sim F_{n_2-p,\,n_1-p},
$$

exactamente, porque los dos grupos son disjuntos y sus SCE son independientes ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Descartar el centro separa más los grupos y gana potencia.

*Diagrama: **Goldfeld-Quandt con las viviendas.** Los residuos del modelo en niveles, con las viviendas ordenadas por área. Se descartan las 200 del medio (franja gris) y se comparan las 400 más chicas con las 400 más grandes: $F=4{,}23$ con 391 y 391 grados de libertad, valor p $1{,}8\cdot10^{-36}$. Con el logaritmo del precio, $F=1{,}06$ y $p=0{,}30$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-4))

**Breusch-Pagan.** Trevor Breusch y Adrian Pagan (1979) suponen que la varianza depende de unas variables $z_i$ (por omisión, las mismas $x_i$): $\sigma_i^2=h(\alpha_0+z_i^\top\alpha)$, con $h$ cualquiera, y prueban $H_0:\alpha=0$. Si $H_0$ es cierta, $e_i^2$ no debería depender de $z_i$.

**Definición 8.4** (prueba de Breusch-Pagan). Se ajusta el modelo por MCO, se regresan los $e_i^2$ contra $1$ y las $k$ variables $z_i$, y se toma el $R^2$ de esa **regresión auxiliar** (*auxiliary regression*). El estadístico es $LM=nR^2$, que bajo $H_0$ es aproximadamente $\chi^2_k$ con $n$ grande.

$LM$ viene de *Lagrange multiplier*: es una prueba del *score*, que solo necesita el ajuste bajo $H_0$ ([Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)). La versión original divide la suma de cuadrados explicada de la auxiliar por $2\hat\sigma^4$ y supone errores normales; la de $nR^2$, propuesta por Roger Koenker en 1981, es válida sin normalidad y es la que da `het_breuschpagan` de `statsmodels` por omisión.

**Ejemplo 8.5** (Breusch-Pagan con las viviendas). En el modelo en niveles, la auxiliar de $e^2$ contra las 8 variables tiene $R^2=0{,}1106$, y $LM=1000\cdot0{,}1106=110{,}6$ con 8 grados de libertad: $p=2{,}9\cdot10^{-20}$. Solo con el área, $LM=102{,}4$ con 1 grado de libertad. En el modelo de referencia, con el logaritmo, $LM=8{,}71$ y $p=0{,}368$: el logaritmo curó el embudo. La versión original, que supone normalidad, da 633,4 en niveles: con curtosis 12,5, exagera.

*Diagrama: **Breusch-Pagan paso a paso.** Seis cajas de arriba abajo: ajustar por MCO y guardar los residuos; elevarlos al cuadrado; regresar $e^2$ contra las $k=8$ variables; tomar el $R^2$ auxiliar, 0,1106; formar $LM=nR^2=110{,}6$; compararlo con la $\chi^2_8$: $p=2{,}9\cdot10^{-20}$. Al costado, el mismo cálculo con el logaritmo: $R^2=0{,}0087$, $LM=8{,}71$, $p=0{,}368$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-3))

**White.** Halbert White (1980) propuso usar en la auxiliar las variables, sus cuadrados y sus productos cruzados, sin suponer una forma para la varianza. Con las viviendas en niveles, la auxiliar tiene 29 columnas además del intercepto (los cuadrados de las indicadoras repiten las indicadoras y los productos de dos barrios son cero) y $LM=325{,}3$; con el logaritmo, $29{,}27$ con $p=0{,}45$. La prueba de White detecta más formas de heterocedasticidad, pero gasta muchos grados de libertad, y un rechazo también puede deberse a una forma funcional mal especificada.

> **Laboratorio interactivo: Breusch-Pagan paso a paso: regresa los residuos al cuadrado contra el área y mira el R² auxiliar convertirse en el estadístico nR² y su valor p**
>
> Elige el modelo (precio en niveles o su logaritmo) y las variables de la regresión auxiliar (solo el área o las 8 del modelo), y avanza con «Siguiente paso». La gráfica muestra los residuos, después $e^2$ contra el área con la regresión auxiliar y al final la densidad $\chi^2_k$ con el estadístico marcado. La lectura da el $R^2$ auxiliar, $LM=nR^2$ y el valor p. Compara niveles con logaritmo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-lab-3

## Mínimos cuadrados ponderados y generalizados: el teorema de Aitken

Si se supiera cuánto varía el error de cada vivienda, lo natural sería darle menos peso a las observaciones ruidosas. Esa idea, llevada a una covarianza cualquiera, es de Alexander Aitken (1935).

**Definición 8.6** (mínimos cuadrados generalizados y ponderados). Sea $\operatorname{Cov}\varepsilon=\sigma^2V$ con $V$ conocida y definida positiva. El estimador de **mínimos cuadrados generalizados** (*generalized least squares*, MCG) es

$$
\hat\beta_{\text{MCG}}=(X^\top V^{-1}X)^{-1}X^\top V^{-1}Y,\tag{8.2}
$$

el que minimiza $(Y-Xb)^\top V^{-1}(Y-Xb)$. Si $V=\operatorname{diag}(1/w_1,\dots,1/w_n)$, minimiza $\sum w_i(y_i-x_i^\top b)^2$ y se llama de **mínimos cuadrados ponderados** (*weighted least squares*, MCP), con pesos $w_i$ inversamente proporcionales a las varianzas.

**Teorema 8.7** (Aitken). Si $E\varepsilon=0$ y $\operatorname{Cov}\varepsilon=\sigma^2V$ con $V$ definida positiva conocida, entonces $\hat\beta_{\text{MCG}}$ es el **mejor estimador lineal insesgado** (*best linear unbiased estimator*, MELI) de $\beta$, con $\operatorname{Var}\hat\beta_{\text{MCG}}=\sigma^2(X^\top V^{-1}X)^{-1}$, y

$$
s^2_{\text{MCG}}=\frac{(Y-X\hat\beta_{\text{MCG}})^\top V^{-1}(Y-X\hat\beta_{\text{MCG}})}{n-p}
$$

es insesgado para $\sigma^2$.

La idea: se transforma el modelo para que el error vuelva a tener covarianza $\sigma^2I$, se aplica Gauss-Markov al modelo transformado y se deshace la transformación.

**Demostración · [Teorema 8.7](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#glm08-aitken).** Como $V$ es definida positiva, tiene una factorización de Cholesky $V=LL^\top$ con $L$ invertible (o se usa $V^{1/2}$, del teorema espectral). Sea $P=L^{-1}$, de modo que $PVP^\top=I$ y $P^\top P=V^{-1}$. Multiplica el modelo por $P$:

$$
\tilde Y=\tilde X\beta+\tilde\varepsilon,\qquad \tilde Y=PY,\ \tilde X=PX,\ \tilde\varepsilon=P\varepsilon,\qquad \operatorname{Cov}\tilde\varepsilon=\sigma^2PVP^\top=\sigma^2I.
$$

$\tilde X$ tiene rango $p$ porque $P$ es invertible. Por Gauss-Markov ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)), el MELI de $\beta$ en el modelo transformado es su MCO,

$$
(\tilde X^\top\tilde X)^{-1}\tilde X^\top\tilde Y=(X^\top P^\top PX)^{-1}X^\top P^\top PY=(X^\top V^{-1}X)^{-1}X^\top V^{-1}Y,
$$

con varianza $\sigma^2(\tilde X^\top\tilde X)^{-1}=\sigma^2(X^\top V^{-1}X)^{-1}$. Falta ver que la clase de estimadores es la misma: un estimador es lineal en $Y$, $CY$, si y solo si es lineal en $\tilde Y$, $CY=(CP^{-1})\tilde Y$, y la condición de insesgadez, $CX=I$, no depende de cómo se escriba. Entonces el MELI entre los lineales en $\tilde Y$ es el MELI entre los lineales en $Y$. Por último, el $s^2$ del modelo transformado es insesgado ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)), y $\|\tilde Y-\tilde X\hat\beta\|^2=(Y-X\hat\beta)^\top P^\top P(Y-X\hat\beta)$, que es el numerador de $s^2_{\text{MCG}}$. $\blacksquare$

∎

Geométricamente, MCG es la proyección ortogonal de $Y$ sobre $\operatorname{col}(X)$ con el producto interno $\langle u,v\rangle=u^\top V^{-1}v$ en lugar del usual ([Álgebra lineal avanzada, cap. 7](https://aaramirez.github.io/mate-algebra-lineal-avanzada/07-producto-interno.html)). Si $V$ es diagonal, $P$ divide cada fila por $\sigma_i$: es MCO con los datos «blanqueados». MCO sigue siendo insesgado, pero ya no es el mejor.

*Diagrama: **Aitken por transformación.** El modelo original, con $\operatorname{Cov}\varepsilon=\sigma^2V$, donde MCO no es el mejor. Se multiplica por $P$, con $P^\top P=V^{-1}$, y el modelo transformado tiene covarianza $\sigma^2I$: Gauss-Markov vale y su MCO es el MELI. Al deshacer $P$ sale $\hat\beta_{\text{MCG}}=(X^\top V^{-1}X)^{-1}X^\top V^{-1}Y$. Abajo, dos casos: $V$ diagonal (ponderados) y $V$ de un proceso AR(1) (cuasi-diferencias de Prais-Winsten).* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-5))

**Ejemplo 8.8** (ponderar las viviendas por su área). Si la desviación del error es proporcional al área, $\sigma_i=\sigma\cdot\text{área}_i$, los pesos son $w_i=1/\text{área}_i^2$. En la recta simple, MCO da pendiente 1,2968; MCP con $w_i=1/\text{área}_i$, 1,1779 (EE 0,0305), y con $w_i=1/\text{área}_i^2$, 1,0731 (EE 0,0311). En el modelo en niveles completo, el área pasa de 1,2365 a 1,0383 (EE 0,0400). Que MCO y MCP difieran tanto es una señal: si el modelo fuera correcto, los dos estimarían el mismo $\beta$ y diferirían solo por azar. Aquí la diferencia dice que la recta en niveles tampoco tiene la forma correcta, porque el efecto del área es multiplicativo. El logaritmo arregla las dos cosas.

*Diagrama: **La recta deja de seguir a las mansiones.** La nube de precio contra área con el tamaño de cada punto proporcional a su peso $1/\text{área}^2$: las viviendas chicas, grandes; las mansiones, casi invisibles. La recta naranja es MCO, con pendiente 1,2968; la verde punteada, MCP, con 1,0731, más baja a la derecha.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-6))

> **Laboratorio interactivo: Mínimos cuadrados ponderados: mueve el peso de cada vivienda según su varianza y mira cómo la recta deja de seguir a las mansiones**
>
> Mueve $\gamma$ en el peso $w_i=1/\text{área}_i^\gamma$, que corresponde a $\operatorname{Var}\varepsilon_i=\sigma^2\text{área}_i^\gamma$. A la izquierda, las mil viviendas con el tamaño de cada punto proporcional a su peso y las rectas de MCO y de MCP; a la derecha, los residuos ponderados $\sqrt{w_i}\,e_i$ contra el área. La lectura da la pendiente, su error estándar, qué parte del peso se llevan las viviendas de 200 m² o más y si la banda de la derecha quedó pareja.
>
> Las mil viviendas, precio en niveles contra área. Si Var εᵢ = σ²·áreaᵢ^γ, el peso óptimo es 1/áreaᵢ^γ. A la derecha, los residuos ponderados √wᵢ·eᵢ: el peso correcto deja una banda pareja.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-lab-4

## Errores estándar robustos de White

Si no se conoce la forma de la varianza, se puede seguir usando MCO, que es insesgado, y corregir solo su error estándar. Basta estimar el relleno del sándwich: con $\Sigma=\operatorname{diag}(\sigma_i^2)$, $X^\top\Sigma X=\sum_i\sigma_i^2x_ix_i^\top$, y cada $\sigma_i^2$ se reemplaza por $e_i^2$.

**Definición 8.9** (errores estándar robustos). El estimador **HC0** de White, **consistente con heterocedasticidad** (*heteroscedasticity-consistent*), es

$$
\widehat{\operatorname{Var}}_{\text{HC0}}\hat\beta=(X^\top X)^{-1}\Bigl(\sum_{i=1}^ne_i^2x_ix_i^\top\Bigr)(X^\top X)^{-1}.\tag{8.3}
$$

Las variantes **HC1**, **HC2** y HC3 cambian $e_i^2$ por $\frac{n}{n-p}e_i^2$, $e_i^2/(1-h_{ii})$ y $e_i^2/(1-h_{ii})^2$, respectivamente.

Un $e_i^2$ no estima bien un $\sigma_i^2$: es una sola observación. Lo que se estima bien es la suma pesada $\frac1n\sum\sigma_i^2x_ix_i^\top$, una matriz de $p\times p$, por la ley de los grandes números.

**Teorema 8.10** (White). Si las observaciones son independientes, $\frac1nX^\top X\to Q$ definida positiva, $\frac1n\sum\sigma_i^2x_ix_i^\top\to\Omega$ y los momentos de orden cuatro de $x_i$ y $\varepsilon_i$ están acotados, entonces $\sqrt n(\hat\beta-\beta)\xrightarrow{d}N(0,Q^{-1}\Omega Q^{-1})$ y $n\,\widehat{\operatorname{Var}}_{\text{HC0}}\hat\beta\xrightarrow{P}Q^{-1}\Omega Q^{-1}$.

Solo se enuncia. La idea: la normalidad asintótica sale del teorema central del límite de Lindeberg aplicado a $\frac1{\sqrt n}\sum x_i\varepsilon_i$; la consistencia, de escribir $e_i=\varepsilon_i-x_i^\top(\hat\beta-\beta)$, notar que los términos con $\hat\beta-\beta$ tienden a cero y aplicar la ley de los grandes números a $\frac1n\sum\varepsilon_i^2x_ix_i^\top$. La demostración completa está en el artículo de White (1980) y en los textos de econometría. Con el teorema, $(\hat\beta_j-\beta_j)/\text{EE}_{\text{HC}}$ es asintóticamente normal y da intervalos y pruebas válidos sin saber la forma de $\Sigma$.

¿Por qué las correcciones? Aun con homocedasticidad, $E\,e_i^2=\sigma^2(1-h_{ii})$ ([cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html)): HC0 subestima justo en los puntos de mayor apalancamiento. HC2 corrige ese sesgo y HC3 corrige de más, acercándose al *jackknife*. James MacKinnon y White (1985), y Scott Long y Laurie Ervin (2000), mostraron en simulaciones que HC3 es el que mejor cubre con muestras chicas; es el que se recomienda por omisión.

| coeficiente del modelo en niveles | clásico | HC0 | HC1 | HC2 | HC3 |
|---|---|---|---|---|---|
| área | 0,0454 | 0,0641 | 0,0644 | 0,0647 | 0,0654 |
| habitaciones | 1,496 | 1,431 | 1,437 | 1,439 | 1,448 |
| edad | 0,0634 | 0,0559 | 0,0561 | 0,0562 | 0,0566 |

*Diagrama: **Quién cubre el 95 %.** Barras de la cobertura simulada del intervalo del 95 % para la pendiente, con 4000 simulaciones de cien viviendas cuyo error tiene desviación proporcional al área (la práctica de esta sección). MCO con el error estándar clásico cubre 0,895; con HC3, 0,941; MCP con peso $1/\text{área}^2$, 0,952. Debajo, el ancho medio: 0,387, 0,463 y 0,384. MCP es el único que cubre bien y además es angosto, porque usa la forma correcta de la varianza.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-10))

### Práctica (en la terminal): Errores estándar clásicos, robustos y ponderados

Vas a comparar los tres errores estándar del área con las mil viviendas y, en simulación, la cobertura de sus intervalos. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `errores_robustos.py` dentro de `modelos-lineales`.

```
"""Errores estándar clásicos, robustos (HC3) y de mínimos cuadrados ponderados, con datos y en simulación.

Uso: python errores_robustos.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
formula = 'precio ~ area + habitaciones + edad + C(barrio, Treatment("Los Pinos"))'

# 1. Con las 1000 viviendas: el modelo en niveles, de tres maneras.
clasico = smf.ols(formula, data=d).fit()
robusto = smf.ols(formula, data=d).fit(cov_type="HC3")
ponderado = smf.wls(formula, data=d, weights=1 / d["area"] ** 2).fit()
print("Coeficiente del área y su error estándar:")
for nombre, m in [("OLS clásico", clasico), ("OLS con HC3", robusto), ("WLS, peso 1/área²", ponderado)]:
    print(f"  {nombre:18s} {m.params['area']:.4f}  EE {m.bse['area']:.4f}")

# 2. Simulación: la recta verdadera es conocida y la desviación del error crece con el área.
rng = np.random.default_rng(2026)
x = d["area"].to_numpy(dtype=float)[:100]           # las áreas de las 100 primeras ventas
X = sm.add_constant(x)
b0, b1 = 4.0, 1.3
sigma = 0.3 * x                                     # desviación proporcional al área
repeticiones = 4000
cubre = {"clásico": 0, "HC3": 0, "WLS": 0}
ancho = {"clásico": [], "HC3": [], "WLS": []}
for r in range(repeticiones):
    y = b0 + b1 * x + rng.normal(0, sigma)
    for nombre, m in [("clásico", sm.OLS(y, X).fit()),
                      ("HC3", sm.OLS(y, X).fit(cov_type="HC3")),
                      ("WLS", sm.WLS(y, X, weights=1 / x**2).fit())]:
        bajo, alto = m.conf_int()[1]
        cubre[nombre] += bajo <= b1 <= alto
        ancho[nombre].append(alto - bajo)

print(f"\nCobertura del intervalo del 95 % para la pendiente en {repeticiones} simulaciones:")
for nombre in cubre:
    print(f"  {nombre:8s} {cubre[nombre] / repeticiones:.3f}   ancho medio {np.mean(ancho[nombre]):.3f}")

fig, eje = plt.subplots(figsize=(7, 4))
eje.bar(list(cubre), [c / repeticiones for c in cubre.values()], color=["tab:red", "tab:blue", "tab:green"])
eje.axhline(0.95, color="k", ls="--", lw=1)
eje.set_ylim(0.8, 1.0)
eje.set_ylabel("cobertura simulada")
eje.set_title("Intervalo del 95 % para la pendiente con errores heterocedásticos")
plt.tight_layout()
plt.savefig("errores_robustos.png", dpi=120)
plt.show()
```

2. Ejecútalo (tarda unos segundos):

```
python errores_robustos.py
```

**Qué observar:** con los datos, el coeficiente del área es 1,2365 con error estándar clásico 0,0454 y HC3 0,0654: el robusto es 1,44 veces mayor. MCP con peso $1/\text{área}^2$ da otro coeficiente, 1,0383 (EE 0,0400), porque el modelo en niveles está mal especificado. En la simulación, donde la recta sí es la verdadera, el intervalo clásico cubre 0,895, el HC3 0,941 y el de MCP 0,952: el clásico es demasiado angosto, el robusto corrige casi todo con un intervalo más ancho (0,463 contra 0,387) y MCP, que conoce la forma de la varianza, cubre bien con el intervalo más angosto (0,384).

Los errores robustos arreglan la inferencia, no la eficiencia: MCO sigue sin ser el mejor estimador. Y no arreglan una forma funcional equivocada.

## Errores correlacionados en el tiempo: la prueba de Durbin-Watson

Las mil ventas ocurrieron entre enero de 2023 y diciembre de 2024, y el mercado tiene rachas: semanas en que todo se vende un poco más caro de lo que dicen el área y el barrio. Las ventas cercanas en el tiempo comparten esa racha, así que sus errores se correlacionan. El modelo más simple de esa dependencia es el **autorregresivo de orden 1** (*first-order autoregressive*, AR(1)):

$$
\varepsilon_t=\rho\,\varepsilon_{t-1}+u_t,\qquad |\rho|<1,\quad u_t\ \text{independientes},\ N(0,\sigma_u^2),
$$

con $\operatorname{Var}\varepsilon_t=\sigma_u^2/(1-\rho^2)$ y $\operatorname{Corr}(\varepsilon_t,\varepsilon_{t+h})=\rho^{|h|}$ (ejercicio). Con $\rho>0$ los residuos vienen en rachas del mismo signo; con $\rho<0$, alternan.

**Definición 8.11** (estadístico de Durbin-Watson). Con los residuos $e_1,\dots,e_n$ en orden temporal, el estadístico de **Durbin-Watson** (*Durbin-Watson statistic*), de James Durbin y Geoffrey Watson (1950 y 1951), es

$$
d=\frac{\sum_{t=2}^n(e_t-e_{t-1})^2}{\sum_{t=1}^ne_t^2}.
$$

**Proposición 8.12** (Durbin-Watson y la autocorrelación de los residuos). Con $r_1=\sum_{t=2}^ne_te_{t-1}\big/\sum_{t=1}^ne_t^2$, la autocorrelación de orden 1 de los residuos,

$$
d=2(1-r_1)-\frac{e_1^2+e_n^2}{\sum_{t=1}^ne_t^2}.
$$

En particular, $d\approx2(1-r_1)$ y $0\le d\le4$ salvo el término de los bordes: $d$ cerca de 2 indica que no hay autocorrelación, cerca de 0, autocorrelación positiva, y cerca de 4, negativa.

**Demostración · [Proposición 8.12](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#glm08-dw-r).** Al desarrollar el cuadrado, $\sum_{t=2}^n(e_t-e_{t-1})^2=\sum_{t=2}^ne_t^2+\sum_{t=1}^{n-1}e_t^2-2\sum_{t=2}^ne_te_{t-1}=\bigl(2\sum_{t=1}^ne_t^2-e_1^2-e_n^2\bigr)-2\sum_{t=2}^ne_te_{t-1}$. Al dividir por $\sum e_t^2$ queda la fórmula. $\blacksquare$

∎

La distribución de $d$ bajo $H_0:\rho=0$ depende de $X$, porque los residuos son $(I-H)\varepsilon$. Durbin y Watson demostraron que, para cada $n$ y cada número de variables, la distribución queda entre las de dos estadísticos que no dependen de $X$, y tabularon sus valores críticos $d_L$ y $d_U$: si $d<d_L$ se rechaza a favor de $\rho>0$, si $d>d_U$ no se rechaza, y en medio la prueba no decide. Se enuncia sin demostración. Hoy se puede calcular la distribución exacta con la $X$ propia o simularla, y con $n$ grande, bajo $H_0$, $d$ es aproximadamente $N(2,\,4/n)$.

**Ejemplo 8.13** (las rachas del mercado). Con el modelo de referencia y las ventas ordenadas por fecha, $d=1{,}693$ y $r_1=0{,}153$. Simulando 20 000 vectores normales con la misma $X$ (semilla 2026), el valor crítico del 5 % es 1,895 y ninguna simulación baja de 1,693; la aproximación normal da $z=(1{,}693-2)/0{,}0632=-4{,}86$. Hay autocorrelación positiva. Una parte es una tendencia: al agregar la fecha como variable, su coeficiente es 0,000102 por día, un 3,8 % al año, y $d$ sube a 1,720. El resto son las rachas: la prueba de Breusch-Godfrey de orden 1 con la fecha incluida da $LM=19{,}6$ y $p=9{,}5\cdot10^{-6}$.

*Diagrama: **La escala de Durbin-Watson.** Una recta de 0 a 4: cerca de 0, autocorrelación positiva y rachas; alrededor de 2, ninguna; cerca de 4, signos que alternan. Una franja gris marca la zona de duda entre $d_L$ y $d_U$. La flecha azul es el valor de las viviendas, 1,693, a la izquierda del valor crítico simulado del 5 %, 1,895. Abajo, $d\approx2(1-r_1)$ y la desviación 0,063 de $d$ bajo $H_0$ con $n=1000$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-7))

*Diagrama: **Los residuos en el orden de las fechas.** Arriba, los residuos del modelo de referencia contra el día de la venta, con una media móvil de 25 ventas en naranja que sube y baja en rachas de semanas. Abajo, cada residuo contra el de la venta anterior: una nube apenas inclinada, con pendiente $r_1=0{,}153$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-8))

> **Laboratorio interactivo: Residuos ordenados por fecha de venta: mueve la autocorrelación y mira el estadístico de Durbin-Watson**
>
> En el modo «Simulados», mueve $\rho$ y mira 200 errores de un AR(1) generados con semilla: con $\rho$ cerca de 1, rachas largas; con $\rho$ negativo, signos que alternan. A la derecha, cada residuo contra el anterior. La lectura da $d$, $r_1$ y $2(1-r_1)$ y los compara con el valor crítico aproximado. En el modo «Las mil viviendas», los residuos reales del modelo de referencia en el orden de las fechas, con $d=1{,}693$.
>
> Simulados: 200 errores de un proceso AR(1), εₜ = ρεₜ₋₁ + uₜ, con semilla. Las mil viviendas: los residuos del modelo de referencia (log del precio contra área, habitaciones, edad y barrio) en el orden de la fecha de venta, con su media móvil de 25 ventas en negro.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-lab-2

La prueba de Durbin-Watson solo mira el orden 1 y no vale si entre las variables está la respuesta del periodo anterior. La de **Breusch-Godfrey**, que regresa los residuos contra $X$ y sus propios rezagos y usa $nR^2$, admite varios órdenes y esos modelos.

Con errores AR(1), MCO es insesgado, pero sus errores estándar clásicos fallan, sobre todo para las variables que también tienen tendencia, como la fecha: su error estándar clásico es $2{,}68\cdot10^{-5}$, y el que tiene en cuenta la autocorrelación (de Newey y West, con 10 rezagos) es $3{,}24\cdot10^{-5}$.

## MCG factibles: estimar la covarianza y volver a ajustar

El teorema de Aitken supone $V$ conocida, y casi nunca lo es. Los **MCG factibles** (*feasible generalized least squares*, MCGF) la estiman en dos pasos: se ajusta por MCO, se usan sus residuos para estimar los pocos parámetros de $V$ y se aplica la [(8.2)](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#eq:glm08-mcg) con $\hat V$. El procedimiento se puede iterar hasta que los coeficientes no cambien.

**Para la heterocedasticidad**, se propone una forma para la varianza, por ejemplo $\sigma_i^2=\exp(z_i^\top\alpha)$, que siempre es positiva. Se regresa $\log e_i^2$ contra $z_i$, se toma $\hat\sigma_i^2=\exp(\text{ajustado}_i)$ y se aplica MCP con pesos $1/\hat\sigma_i^2$. Con las viviendas en niveles y $z_i=x_i$, el área pasa a 1,0305 con EE 0,0394, cerca del MCP con $1/\text{área}^2$.

**Para la autocorrelación AR(1)**, se estima $\rho$ con la autocorrelación de los residuos y se transforma el modelo con cuasi-diferencias: $y_t-\hat\rho y_{t-1}=(x_t-\hat\rho x_{t-1})^\top\beta+u_t$. Es el método de Donald Cochrane y Guy Orcutt (1949), que pierde la primera observación; el de Sigbert Prais y Christopher Winsten (1954) la conserva multiplicada por $\sqrt{1-\hat\rho^2}$, y es exactamente MCG con la $V$ del AR(1). Con las viviendas, el modelo de referencia con la fecha y la versión iterada de `GLSAR` en `statsmodels` da $\hat\rho=0{,}143$; la fecha pasa a $0{,}0000999$ por día con EE $3{,}09\cdot10^{-5}$, y el área, de 0,007192 a 0,007145.

**Proposición 8.14** (MCG factibles, a la larga). Si $\hat V$ depende de un estimador consistente de los parámetros de $V$ y se cumplen condiciones de regularidad, $\sqrt n(\hat\beta_{\text{MCGF}}-\hat\beta_{\text{MCG}})\xrightarrow{P}0$: con $n$ grande, los MCG factibles tienen la eficiencia de los MCG con $V$ conocida.

Se enuncia; la demostración, que controla cómo cambia $(X^\top\hat V^{-1}X)^{-1}X^\top\hat V^{-1}$ cuando $\hat V$ se acerca a $V$, está en los textos de econometría. Con muestras chicas no hay garantía: si la forma de $V$ está mal, MCGF puede ser peor que MCO. Por eso se suele combinar: MCGF para ganar eficiencia y errores robustos para no depender de haber acertado la forma.

*Diagrama: **Qué hacer si los errores no son iid.** Un árbol con dos ramas. Si hay embudo (Goldfeld-Quandt, Breusch-Pagan, White): transformar la respuesta; si la forma de la varianza se conoce, MCP con pesos $1/\sigma_i^2$; si no, MCG factibles; o solo corregir la inferencia con HC3. Si hay rachas (Durbin-Watson, Breusch-Godfrey): agregar la variable o la tendencia que falta; estimar $\rho$; Cochrane-Orcutt o Prais-Winsten; o solo corregir la inferencia con errores de Newey-West.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#08-diagrama-9))

Los errores **ARMA** (*autoregressive moving average*, autorregresivos de media móvil), más generales que el AR(1) son tema de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/temario.html), y los datos de panel, donde cada vivienda se vende varias veces, de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html).

> **En la práctica.** **Varianzas y correlaciones en el software.** En `statsmodels`, `het_breuschpagan`, `het_white` y `het_goldfeldquandt` hacen las pruebas; `durbin_watson` y `acorr_breusch_godfrey`, las de autocorrelación; `fit(cov_type="HC3")` da errores robustos y `cov_type="HAC"` los de Newey-West; `WLS`, `GLS` y `GLSAR` ajustan por mínimos cuadrados ponderados, generalizados y con errores AR. En R, `lmtest::bptest` y `lmtest::dwtest`, `sandwich::vcovHC` y `nlme::gls`. Los errores robustos son la opción por omisión en buena parte de la economía aplicada; en las pruebas A/B con muchos usuarios, los errores agrupados por usuario cumplen el mismo papel cuando un usuario aporta varias observaciones, y los índices de precios de vivienda del tipo Case-Shiller ponderan cada par de ventas repetidas según cuánto tiempo pasó entre ellas, porque la varianza del cambio de precio crece con ese tiempo.

## Ejercicios

**Ejercicio 8.1** ★☆☆. Con el área del modelo en niveles (1,2365; EE clásico 0,0454; HC3 0,0654), calcula los dos estadísticos $t$ y los dos intervalos del 95 % (usa 1,962 como cuantil).

**Pista.** $t=\hat\beta/\text{EE}$ e intervalo $\hat\beta\pm1{,}962\,\text{EE}$.

**Solución.** Clásico: $t=27{,}2$ e intervalo $(1{,}147;\,1{,}326)$. HC3: $t=18{,}9$ e intervalo $(1{,}108;\,1{,}365)$. La conclusión no cambia, pero el intervalo robusto es 44 % más ancho.

**Ejercicio 8.2** ★☆☆. Con $r_1=0{,}153$, aproxima el Durbin-Watson del modelo de referencia, y con $LM=8{,}71$ y $n=1000$, calcula el $R^2$ de la regresión auxiliar de Breusch-Pagan con el logaritmo.

**Pista.** $d\approx2(1-r_1)$ y $LM=nR^2$.

**Solución.** $d\approx2(1-0{,}153)=1{,}694$, frente al 1,693 exacto (la diferencia es el término de los bordes). $R^2=8{,}71/1000=0{,}0087$: las variables explican menos del 1 % de la variación de $e^2$.

**Ejercicio 8.3** ★★☆. En la regresión simple con $\operatorname{Var}\varepsilon_i=\sigma_i^2$, demuestra que $\operatorname{Var}\hat\beta_1=\sum(x_i-\bar x)^2\sigma_i^2/S_{xx}^2$, y que si $\sigma_i^2=\sigma^2$ se recupera $\sigma^2/S_{xx}$.

**Pista.** $\hat\beta_1=\sum c_iy_i$ con $c_i=(x_i-\bar x)/S_{xx}$, y los $y_i$ son independientes.

**Solución.** $\operatorname{Var}\hat\beta_1=\sum c_i^2\sigma_i^2=\sum(x_i-\bar x)^2\sigma_i^2/S_{xx}^2$. Si $\sigma_i^2=\sigma^2$, $\sigma^2\sum(x_i-\bar x)^2/S_{xx}^2=\sigma^2/S_{xx}$. Es la componente $(2,2)$ del sándwich [(8.1)](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#eq:glm08-sandwich).

**Ejercicio 8.4** ★★☆. Demuestra que MCP con pesos $w_i>0$ es MCO aplicado a $\sqrt{w_i}\,y_i$ contra $\sqrt{w_i}\,x_i$, y que su estimador es $(X^\top WX)^{-1}X^\top WY$ con $W=\operatorname{diag}(w_i)$.

**Pista.** $\sum w_i(y_i-x_i^\top b)^2=\sum(\sqrt{w_i}\,y_i-\sqrt{w_i}\,x_i^\top b)^2$.

**Solución.** Con $P=W^{1/2}$, la suma es $\|PY-PXb\|^2$, cuyo mínimo es $((PX)^\top PX)^{-1}(PX)^\top PY=(X^\top WX)^{-1}X^\top WY$. Es la [(8.2)](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html#eq:glm08-mcg) con $V=W^{-1}$, así que por Aitken es el MELI si $\operatorname{Var}\varepsilon_i=\sigma^2/w_i$.

**Ejercicio 8.5** ★★☆. En el AR(1) estacionario, $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$ con $|\rho|<1$, demuestra que $\operatorname{Var}\varepsilon_t=\sigma_u^2/(1-\rho^2)$ y $\operatorname{Cov}(\varepsilon_t,\varepsilon_{t+h})=\rho^{|h|}\sigma_u^2/(1-\rho^2)$.

**Pista.** Si la varianza no depende de $t$, $v=\rho^2v+\sigma_u^2$. Para la covarianza, escribe $\varepsilon_{t+h}=\rho^h\varepsilon_t+\sum_{j=0}^{h-1}\rho^ju_{t+h-j}$.

**Solución.** De $v=\rho^2v+\sigma_u^2$ sale $v=\sigma_u^2/(1-\rho^2)$, usando que $u_t$ es independiente de $\varepsilon_{t-1}$. Como los $u_{t+1},\dots,u_{t+h}$ son independientes de $\varepsilon_t$, $\operatorname{Cov}(\varepsilon_t,\varepsilon_{t+h})=\rho^h v$, y por simetría vale con $|h|$.

**Ejercicio 8.6** ★★☆. Demuestra que $0\le d\le4$ para el estadístico de Durbin-Watson.

**Pista.** $(a-b)^2\le2a^2+2b^2$.

**Solución.** $d\ge0$ porque es un cociente de sumas de cuadrados. Por la pista, $\sum_{t\ge2}(e_t-e_{t-1})^2\le2\sum_{t\ge2}e_t^2+2\sum_{t\ge2}e_{t-1}^2\le4\sum_te_t^2$, así que $d\le4$.

**Ejercicio 8.7** ★★★. Demuestra que si $\operatorname{col}(VX)\subseteq\operatorname{col}(X)$, MCO y MCG coinciden. Da un ejemplo con $V\ne I$.

**Pista.** Si $VX=XA$ con $A$ invertible, entonces $V^{-1}X=XA^{-1}$.

**Solución.** Como $V$ es invertible y $X$ tiene rango $p$, $VX$ también tiene rango $p$, así que $VX=XA$ con $A$ de $p\times p$ invertible, y $V^{-1}X=XA^{-1}$. Por la simetría de $V^{-1}$, $X^\top V^{-1}=(V^{-1}X)^\top=(A^{-1})^\top X^\top$, así que $X^\top V^{-1}X=(A^{-1})^\top X^\top X$ y $\hat\beta_{\text{MCG}}=\bigl((A^{-1})^\top X^\top X\bigr)^{-1}(A^{-1})^\top X^\top Y=(X^\top X)^{-1}X^\top Y$. Ejemplo: errores equicorrelacionados, $V=(1-c)I+c\mathbf 1\mathbf 1^\top$, con $X$ que incluye el intercepto: $VX=(1-c)X+c\mathbf 1(\mathbf 1^\top X)$, y $\mathbf 1\in\operatorname{col}(X)$.

**Ejercicio 8.8** ★★★. Para el AR(1), sea $P$ la matriz de Prais-Winsten: primera fila $(\sqrt{1-\rho^2},0,\dots,0)$ y, para $t\ge2$, la fila con $-\rho$ en la columna $t-1$ y $1$ en la $t$. Demuestra que $P\varepsilon$ tiene covarianza $\sigma_u^2I$.

**Pista.** $(P\varepsilon)_1=\sqrt{1-\rho^2}\,\varepsilon_1$ y $(P\varepsilon)_t=\varepsilon_t-\rho\varepsilon_{t-1}=u_t$ para $t\ge2$.

**Solución.** Para $t\ge2$, $(P\varepsilon)_t=u_t$, independientes con varianza $\sigma_u^2$ y, además, independientes de $\varepsilon_1$, que depende solo de los $u$ anteriores al periodo 2. La primera componente tiene varianza $(1-\rho^2)\sigma_u^2/(1-\rho^2)=\sigma_u^2$. Entonces $\operatorname{Cov}P\varepsilon=\sigma_u^2I$, y con $V=\operatorname{Cov}\varepsilon/\sigma_u^2$, $PVP^\top=I$: es la $P$ de la demostración de Aitken.

## Con la IA

### Prompt para la IA: ¿Qué haría con estos residuos?

```
Te voy a describir el problema: qué datos tengo, en qué orden se recogieron y qué ven mis gráficos de residuos. Dime qué prueba de heterocedasticidad o de autocorrelación corresponde, qué haría si rechaza (transformar, ponderar, MCG factibles o errores robustos) y qué supuestos pide cada opción. Pregúntame lo que falte antes de recomendar.
```

### Prompt para la IA: Revisa mi demostración del teorema de Aitken

```
Te paso mi demostración de que los mínimos cuadrados generalizados son el mejor estimador lineal insesgado. Revisa que defina bien la matriz que transforma el modelo, que justifique que la clase de estimadores lineales insesgados es la misma antes y después de transformar y que use bien Gauss-Markov. Señala el primer paso flojo sin escribirme la demostración.
```

## La idea clave

Con errores de covarianza $\Sigma\ne\sigma^2I$, MCO sigue siendo insesgado, pero su varianza es el sándwich $(X^\top X)^{-1}X^\top\Sigma X(X^\top X)^{-1}$ y los errores estándar clásicos se equivocan. Goldfeld-Quandt, Breusch-Pagan y White detectan la heterocedasticidad, y Durbin-Watson la autocorrelación de orden 1. El teorema de Aitken dice que, con $\Sigma=\sigma^2V$ conocida, el mejor estimador lineal insesgado es el de MCG, que es MCO sobre el modelo transformado por $P$ con $P^\top P=V^{-1}$; los MCG factibles estiman $V$ y los errores robustos de White corrigen la inferencia sin estimarla. **Si los errores no son iguales ni independientes, se transforma el modelo hasta que lo sean.**

## Pruébate

### Pruébate

- **¿MCO sigue siendo insesgado con heterocedasticidad?**
  Respuesta: Sí: la insesgadez solo usa $E\varepsilon=0$. Lo que falla es su varianza y su optimalidad.
- **¿Qué es el estadístico de Breusch-Pagan de Koenker?**
  Respuesta: $n$ por el $R^2$ de regresar los residuos al cuadrado contra las variables, aproximadamente $\chi^2_k$ bajo homocedasticidad.
- **¿Qué pesos usa MCP si la desviación del error es proporcional al área?**
  Respuesta: $w_i=1/\text{área}_i^2$, el inverso de la varianza.
- **¿Por qué HC3 divide $e_i^2$ por $(1-h_{ii})^2$?**
  Respuesta: Porque $E\,e_i^2=\sigma_i^2(1-h_{ii})$ aun con homocedasticidad, y los puntos de mucho apalancamiento tienen residuos chicos; HC3 los agranda y cubre mejor con muestras chicas.
- **¿Qué valor de Durbin-Watson indica que no hay autocorrelación?**
  Respuesta: Alrededor de 2, porque $d\approx2(1-r_1)$.
- **¿En qué se diferencian Cochrane-Orcutt y Prais-Winsten?**
  Respuesta: Los dos usan cuasi-diferencias con $\hat\rho$; Cochrane-Orcutt pierde la primera observación y Prais-Winsten la conserva escalada por $\sqrt{1-\hat\rho^2}$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se elige el número de rezagos (el ancho de banda) en los errores de Newey-West y qué pasa si se eligen muy pocos?
   Pista: busca «Newey-West bandwidth selection Andrews».
2. ¿Qué son los errores estándar agrupados (*cluster-robust*) y cuándo convendría agruparlos por barrio con las viviendas?
3. ¿Qué es el *wild bootstrap* y por qué funciona con heterocedasticidad cuando el *bootstrap* de residuos no?
   Pista: busca «wild bootstrap heteroskedasticity Wu Liu».
4. ¿Qué son los modelos **ARCH** (*autoregressive conditional heteroskedasticity*) y **GARCH** de Engle y Bollerslev, en los que la varianza del error depende de los errores pasados?
5. ¿Cómo se adapta la prueba de Durbin-Watson cuando entre las variables está la respuesta del periodo anterior?
   Pista: busca «Durbin h statistic lagged dependent variable».

## Para saber más

### Para saber más

- [Heteroskedasticity-consistent standard errors](https://en.wikipedia.org/wiki/Heteroskedasticity-consistent_standard_errors) · el estimador de White y las variantes HC0 a HC3, en inglés
- [Breusch-Pagan test](https://en.wikipedia.org/wiki/Breusch%E2%80%93Pagan_test) · la prueba, su versión de Koenker y la de White, en inglés
- [Generalized least squares](https://en.wikipedia.org/wiki/Generalized_least_squares) · MCG, MCP y los MCG factibles, con el teorema de Aitken, en inglés
- [Durbin-Watson statistic](https://en.wikipedia.org/wiki/Durbin%E2%80%93Watson_statistic) · el estadístico, sus cotas y sus limitaciones, en inglés
- [statsmodels: het_breuschpagan](https://www.statsmodels.org/stable/generated/statsmodels.stats.diagnostic.het_breuschpagan.html) · la prueba en Python, con la opción robusta de Koenker, en inglés
- [statsmodels: GLSAR](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.GLSAR.html) · mínimos cuadrados generalizados con errores autorregresivos, en inglés

---

# Multicolinealidad y la búsqueda de la mejor ecuación

*El área y el número de habitaciones tienen correlación 0,829: una vivienda grande suele tener muchas habitaciones. Sola, cada habitación parece subir el precio un 24 %; junto al área, apenas un 1,5 %, y sin significación. ¿Cuál es el efecto de una habitación? Los datos casi no pueden decirlo. Este capítulo mide ese problema con el **factor de inflación de la varianza** y el **número de condición**, lo dibuja como una elipse que se vuelve aguja, y pasa a la pregunta vecina: qué variables dejar en el modelo. Compara la selección **paso a paso** con **todas las regresiones posibles**, el **Cp de Mallows**, **AIC** y **BIC**, muestra cuánto mienten los valores p después de elegir con los mismos datos y presenta **ridge** y **lasso** como alternativa.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este capítulo usa la matriz de covarianzas $\operatorname{Var}\hat\beta=\sigma^2(X^\top X)^{-1}$ y la región de confianza elíptica del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), el teorema de Frisch-Waugh-Lovell y el $R^2$ del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), y la prueba F de modelos anidados del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html). Los valores propios y el teorema espectral son de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/09-teorema-espectral.html).

## Multicolinealidad: el plano mal apoyado

> **Imagínalo así.** Una tabla apoyada en dos caballetes bien separados aguanta un peso en cualquier punto. Si los caballetes están casi juntos, la tabla se balancea: un peso chico en una punta la inclina mucho. En una regresión, las variables son los caballetes y los datos son el peso. Si dos variables apuntan casi en la misma dirección, el plano que generan está bien definido, pero cómo se reparte el efecto entre las dos cambia mucho con un poco de ruido.

**Observación 9.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (2023 y 2024, seis barrios) y el **modelo de referencia** del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\log(\text{precio})$ contra área, habitaciones, edad y barrio, con Los Pinos de referencia, $p=9$ y $s^2=0{,}03148$. Para la selección se agrega una quinta candidata, la fecha de venta. Las correlaciones son área–habitaciones $0{,}829$, área–edad $-0{,}048$ y habitaciones–edad $-0{,}028$.

**Definición 9.2** (multicolinealidad). Hay **multicolinealidad exacta** si las columnas de $X$ son linealmente dependientes: existe $c\ne0$ con $Xc=0$, el rango de $X$ es menor que $p$ y $X^\top X$ no tiene inversa. Hay **multicolinealidad aproximada** (*multicollinearity*, o colinealidad) si existe $c$ con $\|c\|=1$ y $\|Xc\|$ pequeño, una vez escaladas las columnas.

La exacta es un error de especificación que se arregla quitando una columna; el [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) trata la más común, la trampa de las indicadoras. La aproximada no es un error: es una propiedad de los datos. El espacio $\operatorname{col}(X)$ sigue bien determinado, la proyección $\hat Y=HY$ es tan estable como siempre y las predicciones dentro de la nube de datos no sufren. Lo que se vuelve inestable son las **coordenadas** de $\hat Y$ en la base de las columnas, es decir, los coeficientes.

*Diagrama: **El plano bien apoyado y el mal apoyado.** Los dos paneles muestran el plano $\operatorname{col}(X)$ visto de frente, con las columnas $x_1$ (área) y $x_2$ (habitaciones) como flechas. Un círculo amarillo representa las proyecciones $\hat y$ que el ruido hace posibles, y dos puntos de ese círculo se descomponen como $b_1x_1+b_2x_2$ con paralelogramos punteados. A la izquierda, columnas ortogonales: los coeficientes cambian poco. A la derecha, columnas a 12 grados: el mismo círculo lleva $b_1$ de $0{,}39$ a $-0{,}30$ y $b_2$ de $1{,}64$ a $2{,}53$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-1))

**Ejemplo 9.3** (cuánto vale una habitación). Con solo las habitaciones, $\log(\text{precio})=4{,}277+0{,}2164\,\text{habitaciones}$, con error estándar $0{,}0076$: cada habitación sube el precio un $e^{0{,}2164}-1=24\,\%$. Con el área al lado, el coeficiente baja a $0{,}0148$ con error estándar $0{,}0112$ y deja de ser significativo. En el modelo de referencia vale $0{,}0232$ (EE $0{,}0086$). No hay contradicción: sola, la variable habitaciones carga con el efecto del área que la acompaña; con el área en el modelo, el coeficiente mide el efecto de una habitación más **a igual área**, y los datos tienen poca información sobre eso, porque casi no hay viviendas grandes con pocas habitaciones.

La geometría se ve completa con dos variables estandarizadas.

**Proposición 9.4** (dos variables correlacionadas). Sea el modelo $Y=\beta_0\mathbf 1+\beta_1z_1+\beta_2z_2+\varepsilon$, con $z_1$ y $z_2$ de media 0, desviación 1 y correlación muestral $r$, y $\operatorname{Var}\varepsilon=\sigma^2I$. Entonces

$$
\operatorname{Var}\begin{pmatrix}\hat\beta_1\\\hat\beta_2\end{pmatrix}=\frac{\sigma^2}{(n-1)(1-r^2)}\begin{pmatrix}1&-r\\-r&1\end{pmatrix},\tag{9.1}
$$

la correlación entre $\hat\beta_1$ y $\hat\beta_2$ es $-r$, y los ejes de la elipse de confianza siguen las direcciones $(1,1)$ y $(1,-1)$, con varianzas $\sigma^2/[(n-1)(1+r)]$ y $\sigma^2/[(n-1)(1-r)]$.

**Demostración · [Proposición 9.4](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-dos).** Con $X=[\mathbf 1\;Z]$ y $Z=[z_1\;z_2]$, la inversa por bloques de $X^\top X$ da como bloque de las pendientes la inversa del complemento de Schur $Z^\top Z-Z^\top\mathbf 1(\mathbf 1^\top\mathbf 1)^{-1}\mathbf 1^\top Z$. Como las columnas tienen media cero, $Z^\top\mathbf 1=0$ y el complemento es $Z^\top Z=(n-1)\begin{pmatrix}1&r\\r&1\end{pmatrix}$, porque $z_j^\top z_j=(n-1)s_j^2=n-1$ y $z_1^\top z_2=(n-1)r$. Su inversa es la matriz de [(9.1)](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#eq:glm09-dos) dividida por $\sigma^2$, y $\operatorname{Var}\hat\beta=\sigma^2(X^\top X)^{-1}$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). La correlación es $-r/\sqrt{1\cdot1}=-r$. La matriz $\begin{pmatrix}1&-r\\-r&1\end{pmatrix}$ tiene vector propio $(1,1)$ con valor $1-r$ y $(1,-1)$ con valor $1+r$; al dividir por $1-r^2=(1-r)(1+r)$ quedan las dos varianzas del enunciado. $\blacksquare$

∎

Con $r=0{,}829$, la elipse tiene un eje $\sqrt{(1+r)/(1-r)}=3{,}27$ veces más largo que el otro; con $r=0{,}98$, casi 10 veces. La suma $\beta_1+\beta_2$ se estima bien, la diferencia no: los datos saben cuánto sube el precio con «más vivienda», pero no cuánto se debe al área y cuánto a las habitaciones. En el modelo de referencia, la correlación estimada entre $\hat\beta_{\text{área}}$ y $\hat\beta_{\text{habitaciones}}$ es $-0{,}828$, casi exactamente $-r$, aunque el modelo tiene más variables.

*Diagrama: **La elipse aguja.** Regiones de confianza del 95 % para dos coeficientes estandarizados con valor verdadero $(1,1)$, para tres correlaciones entre las variables: con $r=0$ un círculo (verde), con $r=0{,}829$, la de área y habitaciones, una elipse inclinada con ejes en razón 3,27 (azul), y con $r=0{,}98$ una aguja (roja) que cruza los dos ejes: cualquiera de los dos coeficientes puede salir negativo. A la derecha, el factor de inflación de la varianza (*variance inflation factor*, VIF; en español también FIV) y la razón de los ejes de cada caso.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-2))

> **Laboratorio interactivo: Acerca dos variables (área y número de habitaciones) hasta casi alinearlas y mira cómo la elipse de los coeficientes se vuelve una aguja**
>
> Mueve la correlación $r$ entre dos variables estandarizadas y el número de viviendas $n$. Con semilla 2026 se simulan 400 muestras de $y=x_1+x_2+\varepsilon$, con $\sigma=1$, y se dibuja cada par $(\hat\beta_1,\hat\beta_2)$ junto con la elipse del 95 % de [(9.1)](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#eq:glm09-dos). La lectura da el VIF, el error estándar de la fórmula y el simulado, la correlación entre los dos coeficientes, los errores estándar de la suma y de la diferencia, y cuántas muestras dan un coeficiente negativo. Lleva $r$ a 0,98 y mira los signos.
>
> Cada punto es un ajuste: se simulan n viviendas con dos variables estandarizadas de correlación r, la respuesta y = x₁ + x₂ + ε con σ = 1, y se estiman los dos coeficientes. Los puntos fuera del primer cuadrante tienen algún coeficiente con el signo equivocado.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-lab-1

## Factor de inflación de la varianza y tolerancia

Con más de dos variables, la pregunta para cada coeficiente es cuánto de su columna se puede predecir con las demás.

**Teorema 9.5** (la varianza de un coeficiente). En el modelo $Y=X\beta+\varepsilon$ con intercepto y $\operatorname{Var}\varepsilon=\sigma^2I$, sea $x_j$ una columna que no es el intercepto, $s_j^2$ su varianza muestral y $R_j^2$ el coeficiente de determinación de la regresión de $x_j$ contra las demás columnas de $X$. Entonces

$$
\operatorname{Var}\hat\beta_j=\frac{\sigma^2}{(n-1)\,s_j^2\,(1-R_j^2)}.\tag{9.2}
$$

La idea: por Frisch-Waugh-Lovell, $\hat\beta_j$ es la pendiente de una regresión simple contra la parte de $x_j$ que las demás no explican, y esa parte tiene longitud $\sqrt{(1-R_j^2)(n-1)s_j^2}$.

**Demostración · [Teorema 9.5](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-var).** Sea $X_{(j)}$ la matriz sin la columna $j$, $H_{(j)}$ su matriz sombrero y $\tilde x_j=(I-H_{(j)})x_j$ el residuo de $x_j$ contra las demás. Por el teorema de Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\hat\beta_j=\tilde x_j^\top Y/\tilde x_j^\top\tilde x_j$, porque $\tilde x_j^\top(I-H_{(j)})Y=\tilde x_j^\top Y$ por ser $I-H_{(j)}$ simétrica e idempotente. Como $\tilde x_j$ es fijo y $\operatorname{Var}Y=\sigma^2I$,

$$
\operatorname{Var}\hat\beta_j=\frac{\tilde x_j^\top(\sigma^2I)\tilde x_j}{(\tilde x_j^\top\tilde x_j)^2}=\frac{\sigma^2}{\|\tilde x_j\|^2}.
$$

Ahora, $\|\tilde x_j\|^2$ es la suma de cuadrados residual (*residual sum of squares*, SCE) de la regresión auxiliar de $x_j$ contra $X_{(j)}$, que tiene intercepto. Por la definición de $R^2$ del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), $\text{SCE}_j=(1-R_j^2)\,\text{SCT}_j$, con la suma de cuadrados total (*total sum of squares*, SCT), y $\text{SCT}_j=\sum_i(x_{ij}-\bar x_j)^2=(n-1)s_j^2$. $\blacksquare$

∎

**Definición 9.6** (factor de inflación de la varianza). El **factor de inflación de la varianza** (VIF) de la columna $j$ es $\text{VIF}_j=1/(1-R_j^2)$, y su **tolerancia** (*tolerance*) es $1-R_j^2=1/\text{VIF}_j$.

El VIF compara la varianza real de $\hat\beta_j$ con la que tendría si $x_j$ fuera ortogonal a las demás columnas centradas, con la misma dispersión $s_j$. El error estándar se multiplica por $\sqrt{\text{VIF}_j}$. Si las variables explicativas se estandarizan y $R$ es su matriz de correlación, $\text{VIF}_j=(R^{-1})_{jj}$: por la fórmula de la inversa por bloques, $(R^{-1})_{jj}=1/(1-r_j^\top R_{-j}^{-1}r_j)$, donde $r_j$ son las correlaciones de $x_j$ con las otras y $R_{-j}$ la correlación de las otras, y $r_j^\top R_{-j}^{-1}r_j$ es justo el $R_j^2$ de la regresión estandarizada.

**Ejemplo 9.7** (el VIF del área). La regresión del área contra habitaciones, edad y barrio tiene $R_j^2=0{,}6915$, así que $\text{VIF}=1/0{,}3085=3{,}24$. Con $s^2=0{,}03148$, $s_{\text{área}}=38{,}79$ y $n=1000$, [(9.2)](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#eq:glm09-var) da un error estándar de $\sqrt{0{,}03148/(999\cdot38{,}79^2\cdot0{,}3085)}=0{,}000261$, el de la tabla del modelo de referencia. Sin la correlación con las habitaciones sería $\sqrt{3{,}24}=1{,}80$ veces menor. Las habitaciones tienen VIF $3{,}21$, la edad $1{,}006$ y las indicadoras de barrio entre $1{,}29$ y $1{,}78$.

*Diagrama: **Los VIF del modelo de referencia.** Una barra horizontal por columna: área 3,24 y habitaciones 3,21 en azul, edad 1,006, y las cinco indicadoras de barrio con su color, entre 1,29 (El Puerto) y 1,78 (Centro). Líneas punteadas en 5 y 10, los umbrales que se citan por costumbre; ninguna barra los toca. A la derecha, la raíz del VIF: cuánto se multiplica cada error estándar.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-3))

Los umbrales de 5 o de 10 son reglas de costumbre, no teoremas. Un VIF de 3 con $n=1000$ deja errores estándar chicos; un VIF de 2 con $n=20$ puede bastar para que nada sea significativo. Lo que decide es [(9.2)](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#eq:glm09-var) completo: $\sigma^2$, $n$, $s_j$ y $R_j^2$ juntos. Para un factor como el barrio, los VIF de cada indicadora dependen de qué barrio se tomó de referencia; la versión que no depende de esa elección es el VIF generalizado de Fox y Monette.

## Número de condición y valores propios de XᵀX

El VIF mira una variable a la vez. Los valores propios miran todas las direcciones.

Estandariza las columnas explicativas, de modo que $Z^\top Z=(n-1)R$, y escribe la descomposición espectral $R=\sum_k\lambda_kv_kv_k^\top$, con $\lambda_1\le\dots\le\lambda_m$ y $v_k$ ortonormales ([Álgebra lineal avanzada, cap. 9](https://aaramirez.github.io/mate-algebra-lineal-avanzada/09-teorema-espectral.html)).

**Proposición 9.8** (la colinealidad en la base propia). Con los coeficientes $\hat\beta$ de las variables estandarizadas,

$$
\operatorname{Var}\hat\beta=\frac{\sigma^2}{n-1}\sum_k\frac{1}{\lambda_k}v_kv_k^\top,\qquad\operatorname{Var}(v_k^\top\hat\beta)=\frac{\sigma^2}{(n-1)\lambda_k},\qquad\sum_j\text{VIF}_j=\sum_k\frac1{\lambda_k}.\tag{9.3}
$$

Además, $\lambda_1=\min_{\|c\|=1}\|Zc\|^2/(n-1)$: el valor propio más chico es cero si y solo si hay multicolinealidad exacta.

**Demostración · [Proposición 9.8](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-espectral).** Por la [Proposición 9.4](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-dos) generalizada (el mismo complemento de Schur con $m$ columnas centradas), $\operatorname{Var}\hat\beta=\sigma^2[(n-1)R]^{-1}$, y $R^{-1}=\sum_k\lambda_k^{-1}v_kv_k^\top$. Entonces $\operatorname{Var}(v_k^\top\hat\beta)=v_k^\top\operatorname{Var}(\hat\beta)v_k=\sigma^2/[(n-1)\lambda_k]$ por la ortonormalidad. La suma de los VIF es la traza de $R^{-1}$, porque $\text{VIF}_j=(R^{-1})_{jj}$, y la traza es la suma de los valores propios $1/\lambda_k$. Por último, $\|Zc\|^2=(n-1)\,c^\top Rc$ y el mínimo del cociente de Rayleigh $c^\top Rc$ sobre $\|c\|=1$ es $\lambda_1$, alcanzado en $v_1$; es cero si y solo si $Zv_1=0$. $\blacksquare$

∎

Un valor propio chico señala una **combinación** de variables que casi no varía en los datos, y su vector propio dice cuál. La varianza del coeficiente en esa dirección es $1/\lambda_k$ veces la de un diseño ortogonal.

**Definición 9.9** (número de condición). El **número de condición** (*condition number*) de la matriz de variables escaladas es $\kappa=\sqrt{\lambda_{\max}/\lambda_{\min}}$, y los **índices de condición** son $\sqrt{\lambda_{\max}/\lambda_k}$.

Belsley, Kuh y Welsch (1980) proponen escalar las columnas de $X$ a longitud 1, con el intercepto incluido, y tomar los índices mayores que 30 como colinealidad seria. La escala importa: `statsmodels` informa «Cond. No.» con las columnas sin escalar, y para el modelo de referencia da $764{,}6$, un número que mide sobre todo las unidades del área; con la escala de Belsley es $14{,}6$.

**Ejemplo 9.10** (la dirección casi nula de las viviendas). La matriz de correlación de área, habitaciones y edad tiene valores propios $0{,}171$, $0{,}997$ y $1{,}832$, y número de condición $\sqrt{1{,}832/0{,}171}=3{,}28$. El vector propio del más chico es $(-0{,}71;\ 0{,}71;\ -0{,}02)$: la diferencia entre habitaciones y área estandarizadas, «más habitaciones a igual área». En esa dirección la varianza es $1/0{,}171=5{,}9$ veces la de un diseño ortogonal. La suma $5{,}86+1{,}00+0{,}55=7{,}41$ es la suma de los VIF de las tres variables solas: $3{,}204+3{,}200+1{,}003$; con el barrio en el modelo, los VIF son un poco mayores ($3{,}24$ y $3{,}21$).

*Diagrama: **Los valores propios de la correlación.** Tres barras con $\lambda=0{,}171$, $0{,}997$ y $1{,}832$, que suman 3. Debajo de cada barra, su vector propio sobre (área, habitaciones, edad): el más chico es el contraste entre habitaciones y área; el del medio, la edad sola; el más grande, el tamaño. A la derecha, el número de condición $3{,}28$ y la suma de los inversos, $7{,}41$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-4))

> **Laboratorio interactivo: FIV y número de condición en vivo: mueve la correlación entre tres variables y mira los valores propios de XᵀX, el FIV de cada una y el número de condición**
>
> Mueve las tres correlaciones entre área, habitaciones y edad. Las barras de la izquierda son los valores propios de la matriz de correlación, que siempre suman 3; las de la derecha, el VIF de cada variable en escala logarítmica. La lectura da $\kappa$, los VIF, la identidad $\sum\text{VIF}=\sum1/\lambda$, el $R_j^2$ de cada variable y el vector propio de la dirección casi nula. Prueba el botón de una combinación imposible: no toda terna de correlaciones forma una matriz definida positiva.
>
> La matriz de correlación de tres variables tiene que ser definida positiva: no toda terna de correlaciones es posible. Con las variables estandarizadas, XᵀX es (n − 1) veces esta matriz, así que sus valores propios y su número de condición dicen lo mismo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-lab-3

¿Qué hacer? Si el objetivo es predecir dentro de la región de los datos, nada: $\hat Y$ no sufre. Si el objetivo es un coeficiente, hay cuatro caminos honestos: conseguir datos que varíen en la dirección débil (viviendas grandes con pocas habitaciones); reemplazar las variables por una combinación con sentido, como el área por habitación; informar el efecto conjunto, que sí se estima bien (la prueba F de las dos juntas del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)); o aceptar un poco de sesgo a cambio de varianza, que es lo que hace ridge al final del capítulo. Borrar una de las dos variables por tener VIF alto cambia la pregunta: el coeficiente de la que queda deja de ser «a igual valor de la otra».

## Selección hacia adelante, hacia atrás y paso a paso

La pregunta vecina es cuáles de las candidatas deben entrar. Con cinco candidatas (área, habitaciones, edad, barrio y fecha) hay $2^5=32$ modelos posibles. Los métodos automáticos más viejos recorren solo algunos.

**Definición 9.11** (selección por pasos). La **selección hacia adelante** (*forward selection*) empieza con el intercepto y en cada paso agrega la candidata que más mejora un criterio, hasta que ninguna lo mejora. La **eliminación hacia atrás** (*backward elimination*) empieza con todas y en cada paso quita la que menos aporta. La **selección paso a paso** (*stepwise selection*), propuesta por Efroymson en 1960, avanza como la primera pero en cada paso revisa si alguna de las que ya entraron debe salir.

El criterio puede ser el de información de Akaike (*Akaike information criterion*, AIC), el bayesiano (*Bayesian information criterion*, BIC) o $C_p$, que se definen en la próxima sección, o el valor p de la F parcial del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html): entra la candidata con menor valor p si es menor que un umbral, por ejemplo $0{,}05$, y sale la de mayor valor p si es mayor. Un factor como el barrio entra o sale con sus cinco indicadoras juntas.

*Diagrama: **La selección hacia adelante con las mil viviendas.** Seis cajas en escalera: el intercepto solo (AIC 896,9), más el área (−84,4), más el barrio (−461,8), más la edad (−606,4), más la fecha (−619,8) y más las habitaciones (−624,3). Debajo de cada AIC, el BIC del mismo modelo. Con AIC el camino llega al modelo completo; con BIC, agregar las habitaciones sube el criterio de −575,6 a −575,3 y la selección se detiene antes.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-5))

El camino dice algo sobre la colinealidad. Las habitaciones solas explican el 45 % de la variación ($R^2=0{,}449$), más que cualquier candidata salvo el área, pero entran al final, o no entran: lo que tienen de útil ya lo trajo el área. Y los métodos por pasos son **codiciosos**: eligen lo mejor en cada paso, sin garantía de llegar al mejor modelo de su tamaño (el ejercicio 6 construye un ejemplo).

> **Laboratorio interactivo: Selección paso a paso en vivo: mira qué variable entra o sale en cada paso y cómo cambia el Cp de Mallows**
>
> Elige la dirección (hacia adelante, hacia atrás o paso a paso) y el criterio (AIC, BIC, $C_p$ o el valor p de la F parcial con umbral 0,05) y pulsa «Un paso». La gráfica muestra los 32 modelos posibles con las mil viviendas, $C_p$ en escala logarítmica contra el número de parámetros, y el camino que recorre la selección. La tabla de la lectura guarda cada paso con el valor del criterio y el $C_p$. Compara dónde se detienen AIC y BIC.
>
> Las cinco candidatas son las de las mil viviendas: área, habitaciones, edad, barrio (cinco indicadoras que entran o salen juntas) y fecha; la respuesta es log(precio). Cada punto gris es uno de los 32 modelos posibles; el camino en color es el que recorre la selección.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-lab-2

## Todas las regresiones posibles, el Cp de Mallows, AIC y BIC

Con pocas candidatas se pueden ajustar todos los modelos y compararlos con un criterio. Con 30 candidatas serían más de $10^9$; el algoritmo de ramificación y acotamiento (*leaps and bounds*) de Furnival y Wilson (1974) encuentra los mejores de cada tamaño sin ajustarlos todos. El $R^2$ no sirve de criterio, porque nunca baja al agregar una variable ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)). El $R^2$ ajustado sí, y elegir el de mayor $R^2$ ajustado es elegir el de menor $s^2$ (ejercicio 4).

**Definición 9.12** (Cp de Mallows). Para un submodelo con $p$ parámetros y suma de cuadrados residual $\text{SCE}_p$, el **Cp de Mallows** (*Mallows's Cp*), propuesto por Colin Mallows en 1973, es

$$
C_p=\frac{\text{SCE}_p}{s^2}-n+2p,
$$

donde $s^2$ es el estimador de $\sigma^2$ del modelo con todas las candidatas.

**Proposición 9.13** (qué estima Cp). Sea $\mu=E\,Y$ y $H_p$ la matriz sombrero del submodelo. Entonces

$$
E\,\text{SCE}_p=(n-p)\sigma^2+\|(I-H_p)\mu\|^2,\qquad
\Gamma_p:=\frac1{\sigma^2}\sum_{i=1}^nE(\hat Y_i-\mu_i)^2=p+\frac{\|(I-H_p)\mu\|^2}{\sigma^2},\tag{9.4}
$$

así que $\Gamma_p=E\,\text{SCE}_p/\sigma^2-n+2p$, y $C_p$ es su estimador al reemplazar $\sigma^2$ por $s^2$. Un submodelo sin sesgo tiene $\Gamma_p=p$.

**Demostración · [Proposición 9.13](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-cp-sesgo).** Para un vector aleatorio con media $\mu$ y varianza $\sigma^2I$, $E(Y^\top AY)=\sigma^2\operatorname{tr}A+\mu^\top A\mu$ ([Probabilidad, cap. 12](https://aaramirez.github.io/mate-probabilidad/12-momentos-de-vectores.html)). Con $A=I-H_p$, simétrica e idempotente de traza $n-p$, $\text{SCE}_p=Y^\top(I-H_p)Y$ tiene media $(n-p)\sigma^2+\mu^\top(I-H_p)\mu=(n-p)\sigma^2+\|(I-H_p)\mu\|^2$. Para $\Gamma_p$, $\hat Y-\mu=H_pY-\mu=H_p\varepsilon-(I-H_p)\mu$, con $\varepsilon=Y-\mu$. El término cruzado tiene media cero, así que $E\|\hat Y-\mu\|^2=E(\varepsilon^\top H_p\varepsilon)+\|(I-H_p)\mu\|^2=p\sigma^2+\|(I-H_p)\mu\|^2$. Restando, $\Gamma_p-E\,\text{SCE}_p/\sigma^2=p-(n-p)=2p-n$. $\blacksquare$

∎

$\Gamma_p$ es el error cuadrático total de las medias estimadas, en unidades de $\sigma^2$: la parte $p$ es varianza, que crece con cada variable; la otra es sesgo, que baja. $C_p$ busca el equilibrio. Al graficar $C_p$ contra $p$, los modelos sin sesgo apreciable quedan cerca de la recta $C_p=p$; el modelo completo cae siempre justo en ella, porque ahí $\text{SCE}_p/s^2=n-p$.

Los criterios de información generalizan la idea a cualquier modelo con verosimilitud. El **criterio de información de Akaike**, de Hirotugu Akaike (1973), es $-2\hat\ell+2k$, con $\hat\ell$ la log-verosimilitud máxima y $k$ el número de parámetros estimados; el **criterio de información bayesiano**, de Gideon Schwarz (1978), es $-2\hat\ell+k\log n$. En el modelo lineal normal, el estimador de máxima verosimilitud (*maximum likelihood estimator*, EMV) de $\sigma^2$ es $\text{SCE}/n$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)) y al sustituirlo

$$
-2\hat\ell=n\log(2\pi)+n\log\frac{\text{SCE}}{n}+n,\tag{9.5}
$$

así que, salvo constantes, $\text{AIC}=n\log(\text{SCE}/n)+2p$ y $\text{BIC}=n\log(\text{SCE}/n)+p\log n$. El castigo por parámetro es 2 en AIC y $\log1000=6{,}91$ en BIC: BIC prefiere modelos más chicos.

Dos resultados que se enuncian sin demostración: si el modelo verdadero está entre los candidatos y su número es fijo, BIC lo elige con probabilidad que tiende a 1 (es **consistente**), y AIC no; si ninguno es el verdadero, AIC elige el que mejor predice a la larga (es **eficiente**), y en el modelo lineal normal AIC y $C_p$ son asintóticamente equivalentes (Shibata, 1981; Shao, 1997).

**Ejemplo 9.14** (las 32 regresiones de las viviendas). Los cinco mejores modelos por AIC, con $s^2=0{,}031050$ del completo:

| modelo | $p$ | $R^2$ ajust. | $C_p$ | AIC | BIC |
|---|---|---|---|---|---|
| área + habitaciones + edad + barrio + fecha | 10 | 0,7835 | 10,0 | −624,34 | −575,27 |
| área + edad + barrio + fecha | 9 | 0,7823 | 14,5 | −619,78 | −575,61 |
| área + habitaciones + edad + barrio | 9 | 0,7805 | 22,6 | −611,71 | −567,54 |
| área + edad + barrio | 8 | 0,7791 | 28,0 | −606,36 | −567,10 |
| área + habitaciones + barrio + fecha | 9 | 0,7487 | 168,6 | −476,03 | −431,86 |

AIC, $C_p$ y el $R^2$ ajustado eligen el modelo completo; BIC elige el que no tiene habitaciones. La diferencia está en la variable con VIF alto: las habitaciones aportan poco ($F=6{,}5$, $p=0{,}011$, en el modelo completo) y el castigo de BIC, más duro, las deja fuera. El modelo de referencia del curso, sin la fecha, queda tercero: el [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) muestra que la fecha recoge la subida del mercado.

*Diagrama: **El Cp de las 32 regresiones posibles.** $C_p$ en escala logarítmica contra $p$, un punto por modelo, con la recta $C_p=p$ punteada. El completo (verde) cae en la recta; el modelo sin habitaciones (rojo) tiene $C_p=14{,}5$ y el de referencia (violeta) $22{,}6$. Todos los que no tienen el área o el barrio están por encima de 160: el sesgo de dejar fuera una variable importante domina.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-6))

*Diagrama: **Ajuste más castigo.** Para el mejor modelo de cada tamaño, la curva de ajuste $n\log(\text{SCE}/n)$ (punteada) baja rápido hasta $p=8$ y casi se aplana. Al sumarle $2p$ sale el AIC (azul), que sigue bajando hasta $p=10$; al sumarle $p\log n$, el BIC (rojo), con su mínimo en $p=9$. Los círculos marcan cada mínimo.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-7))

### Práctica (en la terminal): VIF y selección en Python y en R

Vas a calcular los VIF del modelo de referencia, a ajustar las 31 regresiones con al menos una candidata y a correr `step` en R con el castigo de AIC y con el de BIC. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `vif_seleccion.py` dentro de `modelos-lineales`.

```
"""VIF de las variables del modelo de referencia y selección por AIC y BIC con las 1000 viviendas.

Uso: python vif_seleccion.py
"""
import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])

# 1. VIF: una regresión de cada columna contra las demás (la constante se incluye, su VIF no se lee)
X = pd.get_dummies(d[["area", "habitaciones", "edad", "barrio"]], columns=["barrio"], dtype=float)
X = X.drop(columns="barrio_Los Pinos")
X.insert(0, "constante", 1.0)
print("VIF")
for j, nombre in enumerate(X.columns[1:], start=1):
    print(f"  {nombre:20s} {variance_inflation_factor(X.values, j):6.3f}")

# 2. Valores propios de la matriz de correlación de las tres variables numéricas
R = d[["area", "habitaciones", "edad"]].corr().values
valores = np.linalg.eigvalsh(R)
print("Valores propios de la correlación:", np.round(valores, 3))
print(f"Número de condición: {np.sqrt(valores.max() / valores.min()):.2f}")

# 3. Habitaciones sola y junto al área
for formula in ["log_precio ~ habitaciones", "log_precio ~ area + habitaciones"]:
    m = smf.ols(formula, d).fit()
    print(f"{formula:35s} coef. habitaciones {m.params['habitaciones']:.4f} (EE {m.bse['habitaciones']:.4f})")

# 4. Todas las regresiones posibles con cinco candidatas
barrio = 'C(barrio, Treatment("Los Pinos"))'
candidatas = {"area": "area", "habitaciones": "habitaciones", "edad": "edad", "barrio": barrio, "fecha": "fecha"}
completo = smf.ols("log_precio ~ " + " + ".join(candidatas.values()), d).fit()
s2 = completo.scale
filas = []
for k in range(1, 6):
    for sub in itertools.combinations(candidatas, k):
        m = smf.ols("log_precio ~ " + " + ".join(candidatas[c] for c in sub), d).fit()
        p = int(m.df_model) + 1
        filas.append({"modelo": " + ".join(sub), "p": p, "R2 ajust.": m.rsquared_adj,
                      "Cp": m.ssr / s2 - len(d) + 2 * p, "AIC": m.aic, "BIC": m.bic})
tabla = pd.DataFrame(filas)
pd.set_option("display.width", 120)
print(tabla.sort_values("AIC").head(5).round(3).to_string(index=False))
print("Mejor por BIC:", tabla.loc[tabla["BIC"].idxmin(), "modelo"])

plt.scatter(tabla["p"], tabla["Cp"])
plt.plot([1, 10], [1, 10], "k--", lw=1, label="Cp = p")
plt.yscale("log")
plt.xlabel("p (parámetros)")
plt.ylabel("Cp de Mallows")
plt.legend()
plt.tight_layout()
plt.savefig("cp_mallows.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python vif_seleccion.py
```

3. Ahora en R. Si no tienes R instalado, abre webR en el navegador (https://webr.r-wasm.org/latest/), sube `viviendas.csv` con el panel de archivos y pega el guion en la consola. Con R instalado, guárdalo como `seleccion.R` en la misma carpeta y córrelo con `Rscript seleccion.R`.

```
d <- read.csv("viviendas.csv")
d$barrio <- relevel(factor(d$barrio), "Los Pinos")
d$log_precio <- log(d$precio)

# VIF a mano: 1 / (1 - R^2) de cada variable contra las demás
for (v in c("area", "habitaciones", "edad")) {
  otras <- setdiff(c("area", "habitaciones", "edad", "barrio"), v)
  r2 <- summary(lm(reformulate(otras, v), data = d))$r.squared
  cat(v, "VIF =", round(1 / (1 - r2), 3), "\n")
}

completo <- lm(log_precio ~ area + habitaciones + edad + barrio + fecha, data = d)
por_aic <- step(completo, direction = "both", trace = 0)
por_bic <- step(completo, direction = "both", k = log(nrow(d)), trace = 0)
print(formula(por_aic))
print(formula(por_bic))
print(round(c(AIC = AIC(por_aic), BIC = BIC(por_bic)), 2))
```

**Qué observar:** los VIF salen área $3{,}241$, habitaciones $3{,}214$, edad $1{,}006$ y barrios entre $1{,}293$ y $1{,}780$, en Python y en R; los valores propios, $0{,}171$, $0{,}997$ y $1{,}832$, con número de condición $3{,}28$. El coeficiente de las habitaciones pasa de $0{,}2164$ (EE $0{,}0076$) a $0{,}0148$ (EE $0{,}0112$) al agregar el área: no cambia de signo, pero se divide por 15 y su error estándar crece. La tabla reproduce la del ejemplo y el mejor por BIC es `area + edad + barrio + fecha`. En R, `step` con el castigo de AIC conserva las cinco candidatas y con `k = log(n)` descarta justo las habitaciones, la variable con VIF alto. R informa $\text{AIC}=-622{,}34$, 2 más que `statsmodels` ($-624{,}34$): R cuenta $\sigma^2$ como parámetro y `statsmodels` no; la diferencia es la misma para todos los modelos y no cambia el orden.

## El precio de elegir con los mismos datos: la inferencia después de seleccionar

Las pruebas t y F de los capítulos anteriores suponen que el modelo se fijó antes de ver los datos. Si los mismos datos eligen las variables y después las prueban, los valores p son demasiado chicos: las elegidas son, por construcción, las que mejor se parecen a la respuesta, a veces por azar. David Freedman lo mostró en 1983 con 50 candidatas de puro ruido: una selección en dos etapas dejaba una ecuación con varias variables «significativas» y una F global muy significativa.

**Proposición 9.15** (el nivel de la mejor de k). Si $z_1,\dots,z_k$ son estadísticos $N(0,1)$ independientes bajo $H_0$ (por ejemplo, las pruebas de $k$ candidatas ortogonales con $\sigma$ conocida) y se prueba solo la de mayor $|z_j|$ al nivel $\alpha$, la probabilidad de rechazar es $1-(1-\alpha)^k$.

**Demostración · [Proposición 9.15](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#glm09-maximo).** Se rechaza si $\max_j|z_j|>z_{\alpha/2}$, y $P(\max_j|z_j|\le z_{\alpha/2})=\prod_jP(|z_j|\le z_{\alpha/2})=(1-\alpha)^k$ por la independencia. $\blacksquare$

∎

Con $k=10$ y $\alpha=0{,}05$, el nivel real es $1-0{,}95^{10}=0{,}401$: ocho veces el nominal. Es el mismo problema de las comparaciones múltiples del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), pero escondido: la multiplicidad está en la elección, que no queda escrita en el informe.

**Ejemplo 9.16** (dos elegidas entre diez de ruido). Con semilla 2026 se simularon 4000 conjuntos de $n=50$ observaciones con 10 candidatas y una respuesta, todas normales independientes. En cada uno se eligieron las dos candidatas más correlacionadas con la respuesta y se ajustó la regresión con esas dos. De las 8000 pruebas t, el $23{,}9\,\%$ dio $p<0{,}05$, y en el $38{,}3\,\%$ de los conjuntos al menos una de las dos fue «significativa». Al elegir con las primeras 25 observaciones y probar con las otras 25, las cifras fueron $5{,}1\,\%$ y $9{,}6\,\%$, las esperadas sin elegir ($5\,\%$ y $1-0{,}95^2=9{,}75\,\%$).

*Diagrama: **Los valores p después de elegir.** Dos histogramas de los valores p de las variables elegidas en las 4000 simulaciones. A la izquierda, elegidas y probadas con los mismos datos: las barras se amontonan cerca de cero y el $23{,}9\,\%$ cae bajo $0{,}05$ (barra roja). A la derecha, elegidas con una mitad y probadas con la otra: el histograma es plano, como la uniforme punteada, con el $5{,}1\,\%$ bajo $0{,}05$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-8))

> **Laboratorio interactivo: El precio de elegir: simula con semilla fija datos sin ninguna variable relevante, quédate con las dos mejores y mira cuántas veces sus pruebas t salen significativas**
>
> Mueve el número de observaciones $n$ y de candidatas $k$, todas de puro ruido, y elige cuántas repeticiones simular (hasta 100 000, por tandas). En cada una se eligen las dos candidatas más correlacionadas con la respuesta y se prueban con la t de la regresión. El histograma muestra los valores p contra la uniforme; la lectura compara el nivel real con el nominal de 5 %. Marca la casilla para elegir con una mitad de los datos y probar con la otra, y sube $k$ a 40.
>
> En cada repetición se simulan k candidatas y una respuesta, todas normales independientes: ninguna candidata explica nada. Se eligen las dos más correlacionadas con la respuesta, se ajusta la regresión con esas dos y se miran sus dos pruebas t. La barra roja es la de los valores p menores que 0,05.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-lab-4

Hay remedios, todos con un costo. **Dividir la muestra** (*sample splitting*): elegir con una parte y probar con la otra; se pierde potencia, pero los valores p vuelven a valer. **Validación cruzada**, si el objetivo es predecir y no probar. **Inferencia selectiva** (*selective inference*): calcular la distribución de los estadísticos condicionada a la elección; Berk, Brown, Buja, Zhang y Zhao (2013) dan intervalos válidos para cualquier método de selección, y Lee, Sun, Sun y Taylor (2016), intervalos exactos después del lasso. Y la más simple: fijar el modelo antes de mirar los datos, como piden los registros previos de los ensayos clínicos. Elegir y probar con los mismos datos es una de las causas de la crisis de reproducibilidad: resultados publicados que no se repiten con datos nuevos.

*Diagrama: **¿Qué método de selección usar?** Un diagrama de decisión. ¿El modelo es para predecir? Validación cruzada, AIC o lasso: importa el error fuera de la muestra. ¿Es para explicar o medir un efecto? Si la teoría o el diseño dicen qué variables van, se especifica el modelo antes y no se selecciona. Si no, con pocas candidatas (hasta unas 20), todas las regresiones posibles con BIC o $C_p$; con muchas, paso a paso o lasso. En los dos casos la inferencia se hace con datos nuevos o con la mitad que no eligió. Al costado: si hay variables muy correlacionadas, la selección elige una casi al azar; conviene combinarlas, usar ridge o informar el efecto conjunto.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-9))

## Ridge y lasso como alternativa (a fondo están en Aprendizaje estadístico)

En lugar de elegir qué variables entran, se pueden encoger todos los coeficientes. Con las columnas estandarizadas y la respuesta centrada, la **regresión ridge** (*ridge regression*) de Hoerl y Kennard (1970) minimiza $\|Y-Z\beta\|^2+\lambda\|\beta\|^2$, y su solución es $\hat\beta_\lambda=(Z^\top Z+\lambda I)^{-1}Z^\top Y$. Siempre existe, aun con multicolinealidad exacta. En la base propia de $Z^\top Z=\sum_k d_kv_kv_k^\top$, con $d_k=(n-1)\lambda_k$,

$$
v_k^\top\hat\beta_\lambda=\frac{d_k}{d_k+\lambda}\,v_k^\top\hat\beta,
$$

porque $Z^\top Z+\lambda I$ tiene los mismos vectores propios con valores $d_k+\lambda$: ridge encoge poco en las direcciones bien medidas y mucho en las débiles, justo donde la varianza era grande. Hoerl y Kennard demostraron que siempre hay un $\lambda>0$ con menor error cuadrático medio (*mean squared error*, ECM) que mínimos cuadrados.

El **lasso** (*least absolute shrinkage and selection operator*), de Robert Tibshirani (1996), usa $\lambda\sum_j|\beta_j|$ en lugar de $\lambda\|\beta\|^2$. Con ese castigo, varios coeficientes valen exactamente cero: encoge y selecciona a la vez. El $\lambda$ se elige con validación cruzada. Los dos dan estimadores sesgados, y sus intervalos de confianza necesitan la inferencia selectiva de la sección anterior. Su teoría, sus algoritmos y la validación están en [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html) y su [cap. 4](https://aaramirez.github.io/aprendizaje-estadistico/04-validacion.html).

*Diagrama: **Los caminos de ridge y del lasso.** Los coeficientes estandarizados del área (azul), las habitaciones (rojo) y la edad (verde) en el logaritmo del precio, sin el barrio, contra $\lambda$ en escala logarítmica. Con ridge todos se encogen sin llegar a cero, y las habitaciones primero suben: al encoger el área, una parte de su efecto pasa a la variable correlacionada. Con el lasso, las habitaciones se anulan primero (hacia $\lambda=0{,}03$), luego la edad y al final el área.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#09-diagrama-10))

> **En la práctica.** **Colinealidad y selección en el software.** En `statsmodels`, `variance_inflation_factor` calcula el VIF y el resumen de `OLS` avisa cuando el «Cond. No.» es grande (sin escalar, así que conviene mirarlo con cuidado). En R, `car::vif` da el VIF generalizado para factores, `step` y `MASS::stepAIC` hacen la selección paso a paso con AIC o BIC, y `leaps::regsubsets` busca los mejores subconjuntos. `scikit-learn` tiene `SequentialFeatureSelector` (por validación cruzada, no por valores p), `RidgeCV` y `LassoCV`. Los modelos de valuación automática de viviendas, que estiman precios con decenas de características (área, habitaciones, baños, estacionamientos), conviven con VIF altos y prefieren la regularización; los índices de precios como el de Case-Shiller esquivan parte del problema con ventas repetidas de la misma vivienda. En las pruebas A/B, el ajuste por covariables se fija antes del experimento, justamente para no elegir con los datos.

## Ejercicios

**Ejercicio 9.1** ★☆☆. La regresión de las habitaciones contra área, edad y barrio tiene $R^2=0{,}6889$. Calcula el VIF y la tolerancia de las habitaciones, y cuántas veces más grande es su error estándar que con un diseño ortogonal.

**Pista.** $\text{VIF}=1/(1-R_j^2)$ y el error estándar se multiplica por su raíz.

**Solución.** Tolerancia $1-0{,}6889=0{,}3111$, $\text{VIF}=3{,}21$ y $\sqrt{3{,}21}=1{,}79$.

**Ejercicio 9.2** ★☆☆. El modelo área + edad + barrio tiene $\text{SCE}=31{,}422$ y $p=8$; el completo, $s^2=0{,}031050$. Calcula su $C_p$ y di si parece tener sesgo.

**Pista.** $C_p=\text{SCE}_p/s^2-n+2p$ con $n=1000$.

**Solución.** $31{,}422/0{,}031050-1000+16=1012{,}0-984=28{,}0$, muy por encima de $p=8$: al quitar las habitaciones y la fecha queda un sesgo de unas $20\,\sigma^2$ en el error cuadrático total.

**Ejercicio 9.3** ★★☆. Con [(9.5)](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html#eq:glm09-loglik), comprueba el AIC del modelo completo ($\text{SCE}=30{,}739$, $p=10$, $n=1000$) y el que da R.

**Pista.** $n(1+\log2\pi)=2837{,}88$.

**Solución.** $1000\log(0{,}030739)+2837{,}88+20=-3482{,}22+2857{,}88=-624{,}34$, el de `statsmodels`. R cuenta también $\sigma^2$, $k=11$, y da $-622{,}34$.

**Ejercicio 9.4** ★★☆. Demuestra que maximizar el $R^2$ ajustado es minimizar $s^2$, y que al agregar una sola variable el $R^2$ ajustado sube si y solo si su $F$ parcial es mayor que 1.

**Pista.** $R^2_{\text{aj}}=1-s^2/[\text{SCT}/(n-1)]$. Escribe $s^2$ del modelo grande en términos del chico y de $F=(\text{SCE}_0-\text{SCE}_1)/s_1^2$.

**Solución.** SCT no depende del modelo, así que $R^2_{\text{aj}}$ es decreciente en $s^2$. Con $\nu=n-p-1$ grados de libertad en el grande, $\text{SCE}_0=\text{SCE}_1+Fs_1^2=s_1^2(\nu+F)$ y $s_0^2=s_1^2(\nu+F)/(\nu+1)$. Entonces $s_1^2<s_0^2$ si y solo si $\nu+1<\nu+F$, es decir, $F>1$.

**Ejercicio 9.5** ★★☆. Demuestra que si la columna $x_j$ centrada es ortogonal a las demás columnas centradas, $\text{VIF}_j=1$ y $\hat\beta_j$ no cambia al quitar cualquiera de las otras variables.

**Pista.** Usa Frisch-Waugh-Lovell: ¿cuánto vale $\tilde x_j$?

**Solución.** La regresión de $x_j$ contra las demás (con intercepto) tiene pendientes cero, así que $R_j^2=0$ y $\tilde x_j=x_j-\bar x_j\mathbf 1$. Entonces $\hat\beta_j=\tilde x_j^\top Y/\|\tilde x_j\|^2$, que no depende de las demás columnas: es la pendiente de la regresión simple, la misma en cualquier submodelo que contenga el intercepto.

**Ejercicio 9.6** ★★★. Construye correlaciones entre tres variables estandarizadas y la respuesta para que la selección hacia adelante elija primero $x_3$, aunque el mejor par sea $\{x_1,x_2\}$ con $R^2=1$.

**Pista.** Toma $y=(x_1-x_2)/c$ con $x_1$ y $x_2$ muy correlacionadas: cada una sola explica poco. Pon $x_3$ con correlación moderada con $y$.

**Solución.** Con $r_{12}=0{,}9$, $y=(x_1-x_2)/\sqrt{0{,}2}$ tiene varianza 1 y correlaciones $r_{y1}=(1-0{,}9)/\sqrt{0{,}2}=0{,}224$ y $r_{y2}=-0{,}224$, de modo que cada una sola da $R^2=0{,}05$. Si $x_3$ tiene $r_{y3}=0{,}5$ (por ejemplo $x_3=0{,}5y+\sqrt{0{,}75}\,u$ con $u$ independiente), entra primero con $R^2=0{,}25$; el par $\{x_1,x_2\}$ da $R^2=1$ y nunca se prueba como par en el primer paso.

**Ejercicio 9.7** ★★★. Demuestra que el error cuadrático medio total de ridge, $E\|\hat\beta_\lambda-\beta\|^2$, tiene derivada negativa en $\lambda=0$, de modo que algún $\lambda>0$ mejora a mínimos cuadrados.

**Pista.** En la base propia, con $\theta_k=v_k^\top\beta$, cada componente tiene sesgo $-\lambda\theta_k/(d_k+\lambda)$ y varianza $\sigma^2d_k/(d_k+\lambda)^2$.

**Solución.** $\text{ECM}(\lambda)=\sum_k\frac{\sigma^2d_k+\lambda^2\theta_k^2}{(d_k+\lambda)^2}$. La derivada de cada sumando es $\frac{2\lambda\theta_k^2(d_k+\lambda)-2(\sigma^2d_k+\lambda^2\theta_k^2)}{(d_k+\lambda)^3}$, que en $\lambda=0$ vale $-2\sigma^2/d_k^2<0$. La suma es negativa, así que el ECM baja al pasar de $\lambda=0$ a un $\lambda$ chico.

## Con la IA

### Prompt para la IA: ¿Colinealidad o variable irrelevante?

```
Dame cinco situaciones de regresión con sus VIF, sus pruebas t individuales y la F conjunta de dos variables. Para cada una yo diré si el problema es colinealidad (F conjunta grande y t chicas) o que las variables no sirven (las dos chicas), y qué haría. Corrígeme si confundo los dos casos.
```

### Prompt para la IA: Revisa mi elección de modelo

```
Te voy a describir cómo elegí las variables de una regresión y qué valores p informé. Señala en qué pasos usé los mismos datos para elegir y para probar, qué tan optimistas pueden ser esos valores p y qué cambiaría (dividir la muestra, fijar el modelo antes, inferencia selectiva) sin rehacer el análisis por mí.
```

## La idea clave

La multicolinealidad no daña el ajuste ni las predicciones dentro de los datos: daña el reparto del efecto entre variables que se mueven juntas. El factor de inflación de la varianza mide cuánto crece la varianza de cada coeficiente, $1/(1-R_j^2)$, y los valores propios de la matriz de correlación dicen en qué combinación de variables los datos casi no varían. Elegir variables es otra fuente de incertidumbre: $C_p$, AIC y BIC equilibran ajuste y tamaño con castigos distintos, y cualquier valor p calculado con los mismos datos que eligieron el modelo es demasiado optimista. **Cuando dos variables cuentan la misma historia, los datos no pueden decir a cuál atribuirla.**

## Pruébate

### Pruébate

- **¿La multicolinealidad aproximada empeora las predicciones?**
  Respuesta: No dentro de la región de los datos: $\hat Y$ es una proyección sobre $\operatorname{col}(X)$, que sigue bien definida. Empeora los coeficientes.
- **¿Qué mide el VIF de una variable?**
  Respuesta: Cuántas veces es mayor la varianza de su coeficiente que si fuera ortogonal a las demás: $1/(1-R_j^2)$.
- **¿Qué dice el vector propio del valor propio más chico de la matriz de correlación?**
  Respuesta: Qué combinación de variables casi no varía en los datos; en las viviendas, más habitaciones a igual área.
- **¿Por qué el $R^2$ no sirve para elegir entre modelos de distinto tamaño?**
  Respuesta: Porque nunca baja al agregar variables.
- **¿Cuál castiga más cada parámetro con $n=1000$, AIC o BIC?**
  Respuesta: BIC, con $\log1000=6{,}91$ contra 2.
- **¿Por qué los valores p del modelo elegido son demasiado chicos?**
  Respuesta: Porque la elección ya favoreció a las variables que, por azar o no, más se parecían a la respuesta en esos mismos datos.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué son las proporciones de descomposición de la varianza de Belsley, Kuh y Welsch, y cómo señalan qué coeficientes están afectados por cada índice de condición?
   Pista: busca «Belsley variance decomposition proportions condition index».
2. ¿Cómo se define el VIF generalizado de Fox y Monette para un factor con varias indicadoras, y por qué se eleva a $1/(2\,\text{gl})$?
   Pista: busca «generalized variance inflation factor Fox Monette 1992».
3. ¿Qué son los *knockoffs* de Barber y Candès y cómo controlan la tasa de falsos descubrimientos al seleccionar variables?
   Pista: busca «model-X knockoffs false discovery rate variable selection».
4. ¿Qué es el promedio bayesiano de modelos y en qué se diferencia de quedarse con el mejor modelo según BIC?
   Pista: busca «Bayesian model averaging BIC approximation Raftery».
5. ¿Por qué la validación cruzada dejando uno fuera es asintóticamente equivalente al AIC (Stone, 1977)?
   Pista: busca «Stone 1977 cross-validation Akaike equivalence».

## Para saber más

### Para saber más

- [Multicollinearity](https://en.wikipedia.org/wiki/Multicollinearity) · causas, consecuencias y diagnósticos, en inglés
- [Variance inflation factor](https://en.wikipedia.org/wiki/Variance_inflation_factor) · definición, cálculo e interpretación del VIF, en inglés
- [Mallows's Cp](https://en.wikipedia.org/wiki/Mallows%27s_Cp) · el criterio y su relación con AIC, en inglés
- [Akaike information criterion](https://en.wikipedia.org/wiki/Akaike_information_criterion) · el AIC y su corrección para muestras chicas, en inglés
- [Freedman's paradox](https://en.wikipedia.org/wiki/Freedman%27s_paradox) · variables de ruido que salen significativas tras elegirlas, en inglés
- [statsmodels: variance_inflation_factor](https://www.statsmodels.org/stable/generated/statsmodels.stats.outliers_influence.variance_inflation_factor.html) · la función de la práctica, en inglés
- [R: step](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/step.html) · selección por AIC en R, con el argumento k para BIC, en inglés

---

# Regresión con variables explicativas cualitativas

*El barrio no es un número: no tiene sentido decir que El Parque vale «dos» y La Colina «tres». Para que entre al modelo se convierte en un conjunto de **variables indicadoras**, que se encienden con un 1 en las viviendas de su barrio. Este capítulo muestra por qué no caben las seis junto al intercepto (la **trampa de las indicadoras**), qué preguntan los coeficientes con las codificaciones de **tratamiento**, **suma** y **Helmert**, cómo las **interacciones** dan una pendiente por barrio, cómo el **análisis de la covarianza** compara barrios a igual área y cómo la **prueba de Chow** decide si las ventas de 2023 y de 2024 siguen la misma ecuación. Todo termina en una prueba F de la hipótesis lineal general.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este capítulo usa el modelo como proyección del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), la prueba F de la hipótesis lineal general $C\beta=d$ del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) y las comparaciones de Tukey del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html). El análisis de la varianza de un factor como prueba de hipótesis está en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html); aquí aparece como un caso del modelo lineal.

## Variables indicadoras y la trampa de las indicadoras

> **Imagínalo así.** Una casa tiene seis cuartos y un interruptor por cuarto, y en cada momento hay exactamente un cuarto con la luz prendida. En el pasillo hay una lámpara que nunca se apaga. Un medidor registra la luz total. Si quieres saber cuánto aporta cada lámpara, tienes un problema: sumar un poco a la del pasillo y restar lo mismo a cada cuarto da exactamente la misma lectura, porque siempre hay un cuarto, y solo uno, encendido. Las diferencias entre cuartos sí se pueden medir; la luz del pasillo por separado, no.

**Observación 10.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria en seis barrios: Centro (239 ventas), El Parque (203), Los Pinos (180), La Colina (179), San Rafael (130) y El Puerto (69), y el **modelo de referencia** del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\log(\text{precio})$ contra área, habitaciones, edad y barrio, con $p=9$ y suma de cuadrados residual (*residual sum of squares*, SCE) igual a $31{,}192$.

**Definición 10.2** (variable indicadora). Si una variable cualitativa (un **factor**, *factor*) toma $K$ niveles, la **indicadora** (*indicator* o *dummy variable*) del nivel $b$ es la columna $D_b$ con $D_b(i)=1$ si la observación $i$ está en el nivel $b$ y $0$ si no.

Con Los Pinos como **nivel de referencia** (*reference level*), el modelo de referencia es

$$
\log y_i=\beta_0+\beta_1\,\text{área}_i+\beta_2\,\text{hab}_i+\beta_3\,\text{edad}_i+\sum_{b\neq\text{Los Pinos}}\delta_b\,D_b(i)+\varepsilon_i,\tag{10.1}
$$

y cada $\delta_b$ es la diferencia en $\log(\text{precio})$ entre el barrio $b$ y Los Pinos, a igual área, habitaciones y edad. Con $\hat\delta_{\text{Centro}}=0{,}2606$, una vivienda del Centro cuesta $e^{0{,}2606}-1=29{,}8\,\%$ más que una igual de Los Pinos; con $\hat\delta_{\text{El Puerto}}=-0{,}1528$, una de El Puerto cuesta $14{,}2\,\%$ menos.

*Diagrama: **La matriz de diseño con las indicadoras.** Siete filas de la matriz $X$ del modelo de referencia: una vivienda de cada barrio y otra del Centro. Las columnas son la de unos, el área, las habitaciones, la edad y cinco indicadoras (Centro, El Parque, La Colina, San Rafael, El Puerto). En cada fila se enciende una sola indicadora, coloreada como su barrio. La vivienda de Los Pinos tiene las cinco en cero: su nivel queda en el intercepto.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-1))

¿Por qué cinco indicadoras y no seis?

**Proposición 10.3** (la trampa de las indicadoras). Sea $X$ la matriz con la columna de unos, las indicadoras de los $K$ niveles de un factor y otras columnas $W$, y supón que la matriz sin la indicadora de un nivel tiene rango completo. Entonces el núcleo de $X$ es la recta generada por $v$, el vector con $1$ en el intercepto, $-1$ en cada indicadora y $0$ en $W$. En particular, el rango de $X$ es $p-1$, $X^\top X$ no tiene inversa, y $\beta$ y $\beta+cv$ dan el mismo $X\beta$ para todo $c$.

**Demostración · [Proposición 10.3](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-trampa).** Cada observación está en exactamente un nivel, así que $\sum_bD_b=\mathbf 1$ y $Xv=\mathbf 1-\sum_bD_b=0$: $v$ está en el núcleo. Sea ahora $c$ con $Xc=0$ y sea $c_K$ su coordenada en la indicadora del nivel $K$. El vector $c'=c+c_Kv$ tiene coordenada $0$ en esa indicadora y cumple $Xc'=0$, así que es un vector del núcleo de la matriz sin esa columna, que tiene rango completo: $c'=0$ y $c=-c_Kv$. El núcleo tiene dimensión 1 y, por el teorema de la dimensión, el rango es $p-1$. Como $X^\top Xu=0$ implica $\|Xu\|^2=0$, el núcleo de $X^\top X$ es el de $X$, y $X^\top X$ es singular. $\blacksquare$

∎

*Diagrama: **Por qué no caben las seis.** Las seis columnas indicadoras, una por barrio, para seis viviendas, una de cada barrio, con un 1 coloreado por fila. Sumadas, fila por fila, dan la columna de unos del intercepto. A la derecha: el rango de $X$ es $p-1$, $X^\top X$ no se invierte y el vector $v=(1,-1,\dots,-1)$ cambia los coeficientes sin cambiar $X\beta$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-2))

Los coeficientes ya no son únicos, pero el ajuste sí: $\hat Y$ es la proyección sobre $\operatorname{col}(X)$, que no depende de la base ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), y la SCE tampoco. Las combinaciones $\lambda^\top\beta$ que no cambian al pasar de $\beta$ a $\beta+cv$, las que cumplen $\lambda^\top v=0$, se llaman **funciones estimables** (*estimable functions*): las diferencias $\delta_b-\delta_{b'}$ lo son; el intercepto solo, no. La pseudoinversa elige la solución de norma mínima ([Álgebra lineal avanzada, cap. 13](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html)), pero lo usual es quitar una dependencia: borrar una indicadora (la referencia), borrar el intercepto o imponer una restricción como $\sum_b\delta_b=0$.

Sin el intercepto y con las seis indicadoras queda el **modelo de medias de celda** (*cell means model*): si no hay otras variables, cada coeficiente es la media de su barrio. Las medias de $\log(\text{precio})$ son Centro $5{,}0470$, El Parque $5{,}0058$, La Colina $4{,}8524$, Los Pinos $4{,}8384$, San Rafael $4{,}7965$ y El Puerto $4{,}5962$. La F de «los seis barrios valen lo mismo» con solo el barrio es $25{,}49$, con 5 y 994 grados de libertad: es el análisis de la varianza de un factor de [Inferencia](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), escrito como regresión.

> **Laboratorio interactivo: La trampa de las indicadoras: agrega una indicadora por barrio junto con el intercepto y mira cómo XᵀX pierde rango y los coeficientes dejan de ser únicos**
>
> Marca o desmarca el intercepto y cada una de las seis indicadoras del modelo $\log(\text{precio})\sim\text{barrio}$ con las mil viviendas. La gráfica muestra $X^\top X$, con los conteos por barrio, y una solución de las ecuaciones normales en barras, con el valor ajustado de cada barrio como punto. Con el intercepto y las seis, mueve $c$: todos los coeficientes cambian y los ajustados no. La lectura da el rango, los coeficientes, los ajustados y la SCE.
>
> El modelo es log(precio) ~ barrio, sin otras variables, para que XᵀX quepa en pantalla. El deslizador c solo actúa cuando las columnas son dependientes: suma c al intercepto y lo resta de las seis indicadoras.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-3

## Codificaciones: tratamiento, suma y Helmert

Borrar una indicadora es una de varias formas de escribir el factor. En general, con $Z$ la matriz $n\times K$ de las $K$ indicadoras y $C$ una **matriz de contrastes** (*contrast matrix*) de $K\times(K-1)$, el factor entra como las $K-1$ columnas de $ZC$.

**Proposición 10.4** (todas las codificaciones ajustan lo mismo). Si la matriz $K\times K$ $[\mathbf 1_K\;C]$ es invertible, entonces $\operatorname{col}([W\;\mathbf 1\;ZC])=\operatorname{col}([W\;Z])$ para cualquier matriz $W$ de otras variables. Por lo tanto, todas esas codificaciones dan los mismos $\hat Y$, la misma SCE, las mismas predicciones y la misma F para el factor.

**Demostración · [Proposición 10.4](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-codificaciones).** Como $Z\mathbf 1_K=\mathbf 1$, se tiene $[\mathbf 1\;ZC]=Z[\mathbf 1_K\;C]$. Si $[\mathbf 1_K\;C]$ es invertible, $Z=[\mathbf 1\;ZC][\mathbf 1_K\;C]^{-1}$, así que cada columna de $Z$ es combinación de las de $[\mathbf 1\;ZC]$ y al revés: los dos espacios columna coinciden, y agregar las mismas columnas $W$ a los dos no cambia la igualdad. La proyección, la SCE y la F del factor (que compara con el modelo sin el factor, el mismo en todos los casos) dependen solo del espacio columna. $\blacksquare$

∎

Lo que cambia es la pregunta que responde cada coeficiente. Sea $\mu_b$ el nivel del barrio $b$ (el $\log$ precio esperado de una vivienda fija en ese barrio). Con $\theta$ los coeficientes del intercepto y del factor, $\mu=[\mathbf 1_K\;C]\,\theta$, así que $\theta=[\mathbf 1_K\;C]^{-1}\mu$:

- **Tratamiento** (*treatment coding*): la fila de la referencia es de ceros y las demás forman la identidad. El intercepto es $\mu_{\text{ref}}$ y cada coeficiente, $\mu_b-\mu_{\text{ref}}$.
- **Suma** (*sum* o *deviation coding*): la identidad en $K-1$ niveles y una fila de $-1$ en el último. El intercepto es el promedio simple $\bar\mu=\frac1K\sum_b\mu_b$ y cada coeficiente, $\mu_b-\bar\mu$; el del último nivel es menos la suma de los demás.
- **Helmert** (*Helmert coding*): la columna $j$ tiene $-1$ en los $j$ primeros niveles, $j$ en el nivel $j+1$ y $0$ después. El intercepto es $\bar\mu$ y el coeficiente $j$ es $\bigl(\mu_{j+1}-\frac1j\sum_{b\le j}\mu_b\bigr)/(j+1)$: el nivel contra el promedio de los anteriores, dividido por $j+1$. Las columnas de $C$ son ortogonales y suman cero.

*Diagrama: **Tres matrices de contrastes.** Para los seis barrios en el orden Los Pinos, Centro, El Parque, La Colina, San Rafael y El Puerto, una cuadrícula de 6 filas por 5 columnas para cada codificación, con los positivos en azul y los negativos en rojo. Tratamiento: Los Pinos en ceros y la identidad debajo. Suma: la identidad arriba y una fila de $-1$ para El Puerto. Helmert: una escalera de $-1$ arriba de la diagonal $1,2,3,4,5$. Las tres generan el mismo espacio columna.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-3))

**Ejemplo 10.5** (los barrios en tres codificaciones). En el orden de la figura, el modelo de referencia da:

| coeficiente | tratamiento (Los Pinos) | suma | Helmert |
|---|---|---|---|
| intercepto | 4,0750 | 4,1132 | 4,1132 |
| Centro | 0,2606 | 0,2224 | 0,1303 |
| El Parque | 0,1611 | 0,1229 | 0,0103 |
| La Colina | 0,0560 | 0,0177 | −0,0211 |
| San Rafael | −0,0955 | −0,1337 | −0,0430 |
| El Puerto | −0,1528 | (−0,1910) | −0,0382 |

En la columna de suma, Los Pinos vale $-0{,}0382$ y El Puerto, entre paréntesis, es menos la suma de los demás. El coeficiente de Helmert del Centro es $(0{,}2606-0)/2=0{,}1303$, y el de El Parque, $(0{,}1611-0{,}1303)/3=0{,}0103$. Las tres dan $\text{SCE}=31{,}192$, los mismos coeficientes de área, habitaciones y edad, y la misma predicción para la vivienda nueva de 120 m², 3 habitaciones y 10 años en La Colina: $e^{5{,}0141}=150{,}5$ mil dólares ([cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)).

*Diagrama: **Qué mide cada coeficiente.** Los efectos de barrio sobre un eje de $\log(\text{precio})$. Arriba, la codificación de tratamiento: flechas desde Los Pinos, en el cero, hasta cada barrio (Centro $0{,}261$, El Puerto $-0{,}153$). Abajo, la de suma: flechas desde el promedio de los seis, $0{,}038$ a la derecha de Los Pinos (Centro $0{,}222$, El Puerto $-0{,}191$). Los puntos son los mismos; solo se mueve el cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-4))

Los programas eligen la referencia por orden alfabético. En R (`contr.treatment`) y en `statsmodels` (`Treatment`), la referencia por omisión sería el Centro, y entonces El Puerto vale $-0{,}4134=-0{,}1528-0{,}2606$; por eso el curso fija Los Pinos con `relevel` y con `Treatment("Los Pinos")`. R ofrece además `contr.sum`, `contr.helmert` y `contr.poly` (polinomios ortogonales, para factores ordenados), y `statsmodels`, `Sum`, `Helmert`, `Diff` y `Poly`.

> **Laboratorio interactivo: Cambia la categoría de referencia y mira qué coeficientes cambian y cuáles predicciones no**
>
> Elige el barrio de referencia y la codificación (tratamiento, suma o Helmert) del modelo de referencia con las mil viviendas. La gráfica sitúa los seis barrios a la altura que el modelo predice para una vivienda de 120 m², 3 habitaciones y 10 años, y dibuja con flechas lo que mide cada coeficiente. La lectura da el intercepto, los cinco coeficientes de barrio, los de área, habitaciones y edad, la SCE y la predicción de la vivienda nueva de La Colina.
>
> El modelo es el de referencia: log(precio) ~ área + habitaciones + edad + barrio, con 9 parámetros. Cambiar la codificación cambia la matriz de diseño, pero no su espacio columna.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-2

## Interacciones: pendientes distintas por grupo

El modelo con indicadoras dice que el barrio sube o baja toda la recta, con la misma pendiente para el área en todos los barrios: rectas paralelas. Para permitir una pendiente por barrio se agregan los productos de cada indicadora por el área:

$$
\log y_i=\beta_0+\gamma\,\text{área}_i+\sum_{b\ne\text{Los Pinos}}\bigl(\delta_b+\eta_b\,\text{área}_i\bigr)D_b(i)+\varepsilon_i .\tag{10.2}
$$

En Los Pinos la pendiente es $\gamma$; en el barrio $b$, $\gamma+\eta_b$. El término $\eta_b\,\text{área}\cdot D_b$ es una **interacción** (*interaction*): el efecto del área depende del barrio, y el del barrio depende del área.

*Diagrama: **Rectas paralelas por barrio.** La nube de $\log(\text{precio})$ contra el área de las mil viviendas, cada punto del color de su barrio, con las seis rectas del modelo sin interacción: la misma pendiente, $0{,}00783$ por m², y alturas que van del Centro ($0{,}254$ sobre Los Pinos) a El Puerto ($-0{,}154$). La distancia vertical entre dos rectas no depende del área.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-5))

«Las pendientes son iguales» es la hipótesis lineal general $H_0:\eta_b=0$ para los cinco barrios, con $q=5$ restricciones. Con las viviendas, solo con área y barrio, la SCE pasa de $36{,}383$ (rectas paralelas, 993 grados de libertad) a $36{,}321$ (una pendiente por barrio, 988), y

$$
F=\frac{(36{,}383-36{,}321)/5}{36{,}321/988}=0{,}334,\qquad p=0{,}893 .
$$

Las pendientes por barrio van de $0{,}00745$ (La Colina) a $0{,}00800$ (San Rafael): las diferencias son del tamaño del ruido.

*Diagrama: **Cuatro situaciones para dos grupos.** Cuatro paneles, de lo más simple a lo más general: una sola recta, $\beta_0+\beta_1x$; rectas paralelas, $\beta_0+\delta_0D+\beta_1x$; mismo intercepto y distinta pendiente, $\beta_0+\beta_1x+\delta_1Dx$; y rectas libres, $\beta_0+\delta_0D+\beta_1x+\delta_1Dx$. Las flechas unen los modelos anidados que compara una prueba F; la prueba de Chow va de la primera a la última, con dos restricciones.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-6))

Dos cuidados. El primero es el **principio de jerarquía** (*hierarchy* o *marginality principle*): si entra la interacción, entran también el área y las indicadoras. El modelo de «mismo intercepto y distinta pendiente» del panel 3 es raro: supone que los barrios son iguales justo en área cero. Con la interacción, $\delta_b$ es la diferencia entre barrios **en área cero**, una vivienda que no existe: en el Centro, $0{,}2745$ en área cero y $0{,}2555$ a 100 m². Por eso conviene centrar el área en un valor típico: el [cap. 13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html) hace lo mismo con las superficies.

El segundo es la **escala**. En dólares, la misma prueba da $F=7{,}06$ con $p=1{,}7\cdot10^{-6}$: hay interacción. No es una contradicción. Si $\log y=\alpha_b+\gamma\,x$, entonces la mediana del precio es $e^{\alpha_b}e^{\gamma x}$ y su derivada respecto del área es $\gamma\,e^{\alpha_b}e^{\gamma x}$: proporcional al nivel del barrio. Un barrio que multiplica el precio por $1{,}30$ multiplica también lo que vale cada metro cuadrado. En dólares, las pendientes por barrio van de $0{,}88$ mil por m² (El Puerto) a $1{,}50$ (El Parque), y las rectas se abren en abanico. «No hay interacción» siempre es «no hay interacción en esta escala».

> **Laboratorio interactivo: Rectas paralelas o que se cruzan: activa la interacción barrio × área y mira cómo cambian las rectas de cada barrio**
>
> Con las mil viviendas, elige la respuesta ($\log(\text{precio})$ o el precio en miles) y los barrios a la vista, y activa o desactiva la interacción. La gráfica dibuja la nube y la recta de cada barrio: paralelas sin la interacción, una pendiente por barrio con ella. La lectura da la F de la interacción con 5 y 988 grados de libertad, las dos SCE, la pendiente común y la de cada barrio. Compara las dos escalas.
>
> Sin la interacción el modelo es respuesta ~ área + barrio (7 parámetros); con ella, respuesta ~ área × barrio (12). La prueba F compara los dos: 5 restricciones, las cinco diferencias de pendiente iguales a cero.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-1

### Práctica (en la terminal): La interacción área × barrio como prueba F

Vas a ajustar el modelo de rectas paralelas y el de una pendiente por barrio, en la escala del logaritmo y en dólares, y a compararlos con `anova_lm`. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `interaccion_barrio.py` dentro de `modelos-lineales`.

```
"""Rectas paralelas o con pendientes distintas por barrio: la prueba F de la interacción área × barrio.

Uso: python interaccion_barrio.py
"""
import matplotlib.pyplot as plt
import numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])
barrio = 'C(barrio, Treatment("Los Pinos"))'

for respuesta in ["log_precio", "precio"]:
    paralelas = smf.ols(f"{respuesta} ~ area + {barrio}", d).fit()
    cruzadas = smf.ols(f"{respuesta} ~ area * {barrio}", d).fit()
    print(f"\n{respuesta}: paralelas contra pendientes distintas")
    print(anova_lm(paralelas, cruzadas).to_string(float_format=lambda v: f"{v:.4g}"))

# La pendiente de cada barrio en el modelo con interacción (escala logarítmica)
cruzadas = smf.ols(f"log_precio ~ area * {barrio}", d).fit()
base = cruzadas.params["area"]
print("\nPendiente del log precio por m² en cada barrio:")
for nombre in ["Los Pinos", "Centro", "El Parque", "La Colina", "San Rafael", "El Puerto"]:
    extra = cruzadas.params.get(f"area:{barrio}[T.{nombre}]", 0.0)
    print(f"  {nombre:11s} {base + extra:.5f}")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4.2))
malla = np.linspace(40, 300, 50)
for eje, formula, titulo in zip(ejes, [f"log_precio ~ area + {barrio}", f"log_precio ~ area * {barrio}"],
                                ["sin interacción", "con interacción"]):
    m = smf.ols(formula, d).fit()
    eje.scatter(d["area"], d["log_precio"], s=4, color="0.75")
    for nombre in d["barrio"].unique():
        nuevo = d.iloc[:50].assign(area=malla, barrio=nombre, habitaciones=3, edad=10)
        eje.plot(malla, m.predict(nuevo), label=nombre)
    eje.set_title(titulo)
    eje.set_xlabel("área (m²)")
ejes[0].set_ylabel("log(precio)")
ejes[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig("interaccion_barrio.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python interaccion_barrio.py
```

3. Mira la tabla y la figura `interaccion_barrio.png`. La fórmula `area * C(barrio)` es una abreviatura de `area + C(barrio) + area:C(barrio)`: el principio de jerarquía viene incluido.

**Qué observar:** en el logaritmo, `anova_lm` da 993 y 988 grados de libertad, SCE $36{,}38$ y $36{,}32$, una diferencia de $0{,}06135$ con 5 grados de libertad, $F=0{,}3338$ y $p=0{,}8927$: es exactamente la F de la hipótesis lineal general $\eta_b=0$ para los cinco barrios. En dólares, $F=7{,}062$ y $p=1{,}69\cdot10^{-6}$: la interacción aparece al cambiar de escala. Las pendientes del logaritmo por barrio van de $0{,}00745$ a $0{,}00800$, y en la figura las rectas de los dos paneles casi no se distinguen.

## El análisis de la covarianza

Los barrios no tienen las mismas viviendas: las de San Rafael miden en promedio $117{,}3$ m² y las de El Puerto, $99{,}7$. Comparar los precios medios de los barrios mezcla el efecto del barrio con el del tamaño. El **análisis de la covarianza** (*analysis of covariance*, ANCOVA), que Ronald Fisher introdujo en 1932, compara los grupos **a igual valor de una covariable** continua. Es el modelo de rectas paralelas:

$$
y_{ij}=\alpha_i+\beta\,x_{ij}+\varepsilon_{ij},\qquad i=1,\dots,K,\quad j=1,\dots,n_i .\tag{10.3}
$$

**Proposición 10.6** (la pendiente común y las medias ajustadas). En [(10.3)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-ancova), con $S_{xx,i}=\sum_j(x_{ij}-\bar x_i)^2$ y $S_{xy,i}=\sum_j(x_{ij}-\bar x_i)(y_{ij}-\bar y_i)$,

$$
\hat\beta=\frac{\sum_iS_{xy,i}}{\sum_iS_{xx,i}},\qquad\hat\alpha_i=\bar y_i-\hat\beta\,\bar x_i,\qquad\hat\alpha_i-\hat\alpha_k=(\bar y_i-\bar y_k)-\hat\beta\,(\bar x_i-\bar x_k).
$$

La **media ajustada** del grupo $i$ en $x_0$ es $\hat\alpha_i+\hat\beta x_0=\bar y_i-\hat\beta(\bar x_i-x_0)$.

La idea: dentro de cada grupo, la pendiente se mide con las desviaciones respecto de la media del grupo, y se combinan los grupos con pesos $S_{xx,i}$.

**Demostración · [Proposición 10.6](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-ancova).** Las columnas del modelo son las $K$ indicadoras y $x$. Por Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\hat\beta$ es la pendiente de la regresión del residuo de $y$ contra el residuo de $x$, ambos respecto de las indicadoras. Proyectar sobre $\operatorname{col}(Z)$ reemplaza cada valor por la media de su grupo, así que los residuos son $x_{ij}-\bar x_i$ y $y_{ij}-\bar y_i$, y la pendiente sin intercepto entre ellos es $\sum_{i,j}(x_{ij}-\bar x_i)(y_{ij}-\bar y_i)/\sum_{i,j}(x_{ij}-\bar x_i)^2$. La ecuación normal de la indicadora del grupo $i$ es $\sum_j(y_{ij}-\hat\alpha_i-\hat\beta x_{ij})=0$, es decir, $\hat\alpha_i=\bar y_i-\hat\beta\bar x_i$. La diferencia y la media ajustada salen de restar y de evaluar. $\blacksquare$

∎

La diferencia ajustada corrige la diferencia cruda por lo que se esperaría solo por la diferencia de tamaños. Con el área como única covariable, $\hat\beta=0{,}00783$; San Rafael tiene un $\log$ precio medio $0{,}0419$ menor que Los Pinos, pero sus viviendas son $6{,}4$ m² más grandes, así que a igual área la diferencia es $-0{,}0419-0{,}00783\cdot6{,}4=-0{,}092$, más del doble.

**Ejemplo 10.7** (las medias ajustadas de los barrios). Con el modelo de referencia, que ajusta por área, habitaciones y edad, las medias ajustadas del $\log(\text{precio})$, evaluadas en la vivienda promedio de la ciudad ($109{,}14$ m², $2{,}891$ habitaciones, $22{,}52$ años), son: Centro $5{,}0811$, El Parque $4{,}9817$, La Colina $4{,}8765$, Los Pinos $4{,}8205$, San Rafael $4{,}7250$ y El Puerto $4{,}6678$. En dólares, la vivienda promedio vale $e^{5{,}0811}=161{,}0$ mil en el Centro y $e^{4{,}6678}=106{,}5$ mil en El Puerto. San Rafael baja (de $4{,}7965$ crudo a $4{,}7250$) porque sus viviendas son grandes; El Puerto sube (de $4{,}5962$ a $4{,}6678$) porque son chicas. La diferencia entre el Centro y El Parque, que sin covariables era $0{,}041$ y no significativa en la comparación de Tukey del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), es $0{,}0995$ a igual vivienda (EE $0{,}017$, $t=5{,}86$): el Centro tiene viviendas más chicas ($105{,}1$ m² contra $112{,}8$) y eso escondía su prima.

*Diagrama: **Medias crudas y ajustadas.** Para cada barrio, con su área media al lado, un círculo hueco en la media cruda del $\log(\text{precio})$ y uno lleno en la media ajustada por el análisis de la covarianza, unidos por una flecha. El Centro y La Colina suben un poco, El Parque y Los Pinos bajan, San Rafael baja de $4{,}797$ a $4{,}725$ y El Puerto sube de $4{,}596$ a $4{,}668$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-7))

Ajustar tiene un segundo efecto: la varianza del error baja. Con solo el barrio, $\text{SCE}=127{,}0$; con el área, $36{,}4$; con el modelo de referencia, $31{,}2$. La F de «los barrios valen lo mismo» pasa de $25{,}5$ (sin covariables) a $94{,}0$ (con el área) y a $114{,}75$ (con las tres): la covariable quita ruido y la comparación gana potencia. Es la idea de **CUPED** (*controlled-experiment using pre-experiment data*), que Deng, Xu, Kohavi y Walker publicaron en 2013 para las pruebas A/B: ajustar la métrica del experimento por la misma métrica medida antes, una covariable que el tratamiento no pudo afectar.

Los supuestos son los del modelo lineal más dos propios: las pendientes son iguales en todos los grupos (la prueba de la interacción de la sección anterior lo revisa) y la covariable no es consecuencia del grupo. Si el tratamiento cambia la covariable, ajustar por ella le quita al tratamiento parte de su efecto. Para comparar pares de medias ajustadas se usan Tukey o Scheffé del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), sobre los contrastes $\alpha_i-\alpha_k$.

## La prueba de Chow: ¿la misma ecuación para dos grupos?

Gregory Chow propuso en 1960 una prueba para la pregunta: ¿los dos grupos siguen la misma ecuación? En las viviendas, ¿cambió la relación entre el precio y el área de 2023 a 2024? Cada grupo tiene su propio modelo con $k$ parámetros, $Y_g=X_g\beta^{(g)}+\varepsilon_g$, con la misma varianza $\sigma^2$, y la nula es $\beta^{(1)}=\beta^{(2)}$.

**Proposición 10.8** (la prueba de Chow es una hipótesis lineal general). Sean $\text{SCE}_c$ la de la recta común ajustada a las $n=n_1+n_2$ observaciones, y $\text{SCE}_1$, $\text{SCE}_2$ las de los ajustes separados. Bajo $H_0$, con errores normales independientes de varianza común,

$$
F=\frac{\bigl(\text{SCE}_c-\text{SCE}_1-\text{SCE}_2\bigr)/k}{(\text{SCE}_1+\text{SCE}_2)/(n-2k)}\sim F_{k,\,n-2k},\tag{10.4}
$$

y $F$ es la prueba de $H_0:\delta=0$ en el modelo $Y=X\beta+(DX)\delta+\varepsilon$, donde $D$ es la indicadora del grupo 2 y $DX$ multiplica cada fila de $X$ por $D$.

**Demostración · [Proposición 10.8](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-chow).** Ordena las filas por grupo. El modelo con $\delta$ tiene matriz $\begin{pmatrix}X_1&0\\X_2&X_2\end{pmatrix}$, que por la transformación invertible $(\beta,\delta)\mapsto(\beta,\beta+\delta)$ genera el mismo espacio columna que $M=\begin{pmatrix}X_1&0\\0&X_2\end{pmatrix}$. Las dos columnas de bloques de $M$ son ortogonales, porque se apoyan en filas distintas, así que la proyección sobre $\operatorname{col}(M)$ es la suma de las proyecciones de cada grupo sobre su propio espacio, y la SCE del modelo completo es $\text{SCE}_1+\text{SCE}_2$, con $n-2k$ grados de libertad. Con $\delta=0$ queda $\operatorname{col}(X)$, la recta común, con $\text{SCE}_c$. La nula $\delta=0$ es $C\theta=0$ con $q=k$ restricciones, y la prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), por diferencia de sumas de cuadrados, es [(10.4)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-chow) con distribución $F_{k,n-2k}$. $\blacksquare$

∎

**Ejemplo 10.9** (2023 contra 2024). Con el día 365 como corte hay 518 ventas en 2023 y 482 en 2024. Para $\log(\text{precio})$ contra el área ($k=2$), las rectas son $4{,}030+0{,}00772\,\text{área}$ en 2023 y $4{,}099+0{,}00766\,\text{área}$ en 2024. Las sumas de cuadrados son $\text{SCE}_c=53{,}594$, $\text{SCE}_1=26{,}405$ y $\text{SCE}_2=26{,}203$, y

$$
F=\frac{(53{,}594-52{,}608)/2}{52{,}608/996}=9{,}33,\qquad p=9{,}6\cdot10^{-5}.
$$

La ecuación cambió. ¿En qué? Las dos pruebas anidadas lo separan: con pendiente común, la diferencia de altura es $0{,}0628$ con $F=18{,}64$ ($p=1{,}7\cdot10^{-5}$); con alturas distintas, la diferencia de pendientes da $F=0{,}023$ ($p=0{,}88$). A igual área, las ventas de 2024 valen un $6{,}5\,\%$ más: el mercado subió y el valor del metro cuadrado, en proporción, se mantuvo.

*Diagrama: **Chow con las ventas de 2023 y 2024.** La nube del logaritmo del precio contra el área, en azul las 518 ventas de 2023 y en rojo las 482 de 2024, con una recta por año y la recta común punteada. Las rectas de los dos años son casi paralelas, la de 2024 unos $0{,}069$ más arriba. A la derecha, las sumas de cuadrados y $F=9{,}33$ con 2 y 996 grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-8))

*Diagrama: **Chow como dos modelos anidados.** Dos barras: la SCE de la recta común, $53{,}594$ con 998 grados de libertad, y la del modelo con una recta por año, apilada como $26{,}405+26{,}203=52{,}608$ con 996. Entre las dos, la diferencia $0{,}986$ con 2 grados de libertad y la cuenta $F=(0{,}986/2)/(52{,}608/996)=9{,}33$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-9))

La prueba tiene dos supuestos que se olvidan. Pide la misma varianza en los dos grupos; si no, la F no tiene su distribución y conviene una versión de Wald con errores robustos ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). Y pide que el corte se haya fijado **antes** de mirar los datos. Si se busca el día con la F más grande, aparece el problema del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html): con las viviendas, el máximo está en el día 404, con $F=15{,}06$, y su valor p ingenuo, $3{,}6\cdot10^{-7}$, es falso, porque es el máximo de cientos de F. Para un corte desconocido, Richard Quandt (1960) propuso usar el máximo de la F, y Donald Andrews (1993) obtuvo su distribución asintótica.

> **Laboratorio interactivo: La prueba de Chow: separa las ventas antes y después de una fecha, ajusta una recta por grupo y una común, y mira la F que compara las dos situaciones**
>
> Mueve el día de corte entre el 60 y el 670. Arriba, la nube de $\log(\text{precio})$ contra el área de las mil viviendas, coloreada por grupo, con la recta de cada grupo y la común. Abajo, la F de Chow para todos los cortes posibles, con el valor crítico al 5 % y el corte elegido marcado. La lectura da las dos rectas, las sumas de cuadrados, la F, el valor p y la separación en altura y pendiente. Prueba el botón del corte con la F más grande y lee la advertencia.
>
> El modelo es log(precio) ~ área. La prueba de Chow compara una recta para todas las ventas (2 parámetros) con una recta por grupo (4): F con 2 y n − 4 grados de libertad, válida si el día de corte se fijó antes de mirar los datos.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-4

*Diagrama: **¿Cómo comparar grupos dentro de una regresión?** Un diagrama de decisión. Si la pregunta es si los grupos difieren a igual covariable, primero la F de la interacción grupo × covariable: con pendientes distintas, se informa una pendiente por grupo y la diferencia depende de $x$; con rectas paralelas, el análisis de la covarianza da la F del grupo ajustada y las medias ajustadas, y Tukey o Scheffé comparan pares. Si la pregunta es si toda la ecuación cambió, ¿el corte se fijó de antemano? Si sí, Chow con $k$ y $n-2k$ grados de libertad, y luego pruebas anidadas para ver si cambió la altura o la pendiente; si no, el máximo de la F con la distribución de Andrews. Todas son F de la hipótesis lineal general.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-10))

> **En la práctica.** **Factores en el software y en los datos.** Las fórmulas de `statsmodels` y de R crean las indicadoras solas: `C(barrio)` o `factor(barrio)`, y `area * C(barrio)` agrega la interacción. En `pandas`, `get_dummies(drop_first=True)` evita la trampa; en `scikit-learn`, `OneHotEncoder` crea las $K$ indicadoras por omisión, cosa que no estorba en sus modelos regularizados pero sí en una regresión sin castigo con intercepto. Con factores de miles de niveles (códigos postales, productos), las indicadoras no alcanzan y se usan efectos aleatorios ([cap. 12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html)) o codificaciones por la media de la respuesta. Los modelos hedónicos de precios de vivienda usan el barrio como indicadoras y prueban con Chow o con interacciones si el valor del metro cuadrado cambió entre períodos. En economía laboral, la descomposición de Oaxaca-Blinder usa las interacciones con un grupo para separar una brecha salarial en una parte explicada por las características y otra no explicada.

## Ejercicios

**Ejercicio 10.1** ★☆☆. Con los coeficientes del modelo de referencia, ¿cuánto más cara es una vivienda del Centro que una igual de El Puerto, en porcentaje? Compara con el coeficiente de El Puerto cuando la referencia es el Centro.

**Pista.** La diferencia de log precio es $\hat\delta_{\text{Centro}}-\hat\delta_{\text{El Puerto}}$.

**Solución.** $0{,}2606-(-0{,}1528)=0{,}4134$, y $e^{0{,}4134}-1=51{,}2\,\%$. Con el Centro de referencia, el coeficiente de El Puerto es $-0{,}4134$: la misma función estimable con el signo cambiado.

**Ejercicio 10.2** ★☆☆. Comprueba la F de Chow de las viviendas a partir de las tres sumas de cuadrados del ejemplo y di cuántos grados de libertad tiene si se usa el modelo de referencia completo ($k=9$) en lugar de la recta.

**Pista.** $n-2k$ en el denominador y $k$ en el numerador.

**Solución.** $(53{,}594-52{,}608)/2=0{,}4930$ y $52{,}608/996=0{,}05282$; $F=9{,}33$. Con $k=9$, la F tendría 9 y $1000-18=982$ grados de libertad.

**Ejercicio 10.3** ★★☆. En el modelo $\log y\sim$ barrio, con intercepto y cinco indicadoras (Los Pinos de referencia) y sin otras variables, demuestra que $\hat\beta_0=\bar y_{\text{Los Pinos}}$ y $\hat\delta_b=\bar y_b-\bar y_{\text{Los Pinos}}$.

**Pista.** $\operatorname{col}(X)=\operatorname{col}(Z)$ por la [Proposición 10.4](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-codificaciones), y la proyección sobre $\operatorname{col}(Z)$ reemplaza cada valor por la media de su grupo.

**Solución.** $\hat Y$ vale $\bar y_b$ en cada vivienda del barrio $b$. En Los Pinos todas las indicadoras valen 0 y $\hat Y=\hat\beta_0$, así que $\hat\beta_0=\bar y_{\text{Los Pinos}}$. En el barrio $b$, $\hat Y=\hat\beta_0+\hat\delta_b=\bar y_b$. Con las viviendas: $\hat\beta_0=4{,}8384$ y $\hat\delta_{\text{Centro}}=5{,}0470-4{,}8384=0{,}2086$.

**Ejercicio 10.4** ★★☆. En el modelo con intercepto y las seis indicadoras, ¿es estimable $\beta_0+\delta_{\text{Centro}}$? ¿Y $\delta_{\text{Centro}}$ sola? Interpreta.

**Pista.** $\lambda^\top\beta$ es estimable si $\lambda^\top v=0$, con $v=(1,-1,\dots,-1)$.

**Solución.** Para $\beta_0+\delta_{\text{Centro}}$, $\lambda^\top v=1-1=0$: es estimable, y es la media del Centro. Para $\delta_{\text{Centro}}$, $\lambda^\top v=-1\neq0$: no lo es, porque su valor depende de cuánto se le asigne al intercepto.

**Ejercicio 10.5** ★★☆. En el modelo de análisis de la covarianza [(10.3)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-ancova), demuestra que $\operatorname{Var}(\hat\alpha_i-\hat\alpha_k)=\sigma^2\Bigl[\frac1{n_i}+\frac1{n_k}+\frac{(\bar x_i-\bar x_k)^2}{\sum_lS_{xx,l}}\Bigr]$.

**Pista.** $\bar y_i-\bar y_k$ y $\hat\beta$ no están correlacionados: $\hat\beta$ es una combinación de desviaciones dentro de los grupos.

**Solución.** $\operatorname{Var}(\bar y_i-\bar y_k)=\sigma^2(1/n_i+1/n_k)$ y $\operatorname{Var}\hat\beta=\sigma^2/\sum_lS_{xx,l}$. La covarianza de $\bar y_i$ con $\sum_jc_{ij}y_{ij}$, donde $c_{ij}=(x_{ij}-\bar x_i)/\sum_lS_{xx,l}$, es $\sigma^2\sum_jc_{ij}/n_i=0$, porque las desviaciones suman cero. Por la proposición, $\hat\alpha_i-\hat\alpha_k=(\bar y_i-\bar y_k)-\hat\beta(\bar x_i-\bar x_k)$, y su varianza es la suma de las dos. El término extra crece con la diferencia de las covariables: comparar grupos con viviendas muy distintas cuesta precisión.

**Ejercicio 10.6** ★★★. Generaliza la [Proposición 10.8](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-chow) a $K$ grupos y demuestra que la prueba de la interacción área × barrio, con $K=6$ y una recta por barrio, compara $\sum_b\text{SCE}_b$ con la SCE de las rectas paralelas. ¿Cuántos grados de libertad tiene?

**Pista.** El modelo $\log y\sim\text{área}\times\text{barrio}$ genera el mismo espacio columna que la matriz diagonal por bloques con $[\mathbf 1\;\text{área}]$ de cada barrio.

**Solución.** Con las indicadoras $D_b$, las columnas $\{D_b,\ D_b\cdot\text{área}\}_{b}$ generan lo mismo que $\{\mathbf 1,\text{área},D_b,D_b\cdot\text{área}\}_{b\neq\text{ref}}$, porque $\sum_bD_b=\mathbf 1$. Los bloques de cada barrio se apoyan en filas distintas, así que la SCE es $\sum_b\text{SCE}_b$ con $n-2K=988$ grados de libertad. El modelo de rectas paralelas impone $K-1=5$ restricciones (pendientes iguales), y la F tiene 5 y 988 grados de libertad: $0{,}334$ con las viviendas.

**Ejercicio 10.7** ★★★. Supón que $\log y=\alpha_b+\gamma x+\varepsilon$ exactamente, con $\varepsilon\sim N(0,\sigma^2)$. Demuestra que en la escala original la media de $y$ tiene, en cada barrio, pendiente local $\gamma\,E(y\mid x,b)$, y calcula la razón entre las pendientes del Centro y de Los Pinos a igual área con $\alpha_{\text{Centro}}-\alpha_{\text{Los Pinos}}=0{,}2536$.

**Pista.** $E(y\mid x,b)=e^{\alpha_b+\gamma x+\sigma^2/2}$, la media de una lognormal.

**Solución.** $\frac{d}{dx}E(y\mid x,b)=\gamma\,e^{\alpha_b+\gamma x+\sigma^2/2}=\gamma\,E(y\mid x,b)$. A igual área, la razón de pendientes es $e^{\alpha_{\text{Centro}}-\alpha_{\text{Los Pinos}}}=e^{0{,}2536}=1{,}29$: en dólares, cada m² del Centro vale un 29 % más, y un modelo lineal en dólares sin interacción no puede representarlo.

## Con la IA

### Prompt para la IA: ¿Qué pregunta este coeficiente?

```
Dame cinco salidas de regresión con un factor de tres o cuatro niveles, cada una con una codificación distinta (tratamiento con distintas referencias, suma, Helmert, con y sin interacción con una variable continua). Para cada coeficiente yo diré qué compara y en qué valor de la variable continua. Corrígeme cuando olvide que con interacción el coeficiente del factor es la diferencia en cero.
```

### Prompt para la IA: Revisa mi prueba de Chow

```
Te voy a contar cómo usé la prueba de Chow con mis datos: cómo elegí la fecha de corte, cuántos parámetros tiene cada ecuación y qué supuse de las varianzas. Señala si la F que informé tiene la distribución que creo y qué cambiaría, sin hacer el análisis por mí.
```

## La idea clave

Una variable cualitativa con $K$ niveles entra al modelo como $K-1$ indicadoras más el intercepto; con las $K$ y el intercepto, las columnas son dependientes y los coeficientes no son únicos, aunque el ajuste sí. Cualquier codificación genera el mismo espacio columna, así que ajusta y predice lo mismo, y solo cambia la pregunta que responde cada coeficiente. Las interacciones dan una pendiente por grupo, el análisis de la covarianza compara grupos a igual covariable, y la prueba de Chow pregunta si dos grupos siguen la misma ecuación: las tres son pruebas F de la hipótesis lineal general. **Una categoría entra al modelo como un conjunto de indicadoras, y su efecto se prueba en bloque.**

## Pruébate

### Pruébate

- **¿Por qué no se pueden poner las seis indicadoras de barrio junto con el intercepto?**
  Respuesta: Porque suman la columna de unos: $X$ pierde rango y $X^\top X$ no tiene inversa.
- **¿Qué no cambia al cambiar el barrio de referencia?**
  Respuesta: El ajuste, la SCE, las predicciones, la F del barrio y los coeficientes de las demás variables.
- **¿Qué mide el coeficiente de un barrio con la codificación de suma?**
  Respuesta: La diferencia entre ese barrio y el promedio simple de los seis.
- **Con interacción área × barrio, ¿qué mide el coeficiente de la indicadora?**
  Respuesta: La diferencia entre el barrio y la referencia en área cero; por eso conviene centrar el área.
- **¿Para qué sirve ajustar por una covariable en el análisis de la covarianza?**
  Respuesta: Para comparar los grupos a igual covariable, sin el sesgo de que tengan viviendas distintas, y para bajar la varianza del error.
- **¿Por qué no vale elegir la fecha de corte de Chow mirando la F más grande?**
  Respuesta: Porque el máximo de muchas F no tiene distribución $F_{k,n-2k}$: su valor p ingenuo es demasiado chico.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se calculan los valores críticos de la prueba sup-F de Quandt y Andrews para un corte desconocido, y qué papel tiene el recorte de los extremos?
   Pista: busca «Andrews 1993 sup Wald test structural change unknown breakpoint».
2. ¿Qué es la prueba de Chow predictiva y cuándo se usa en lugar de la de dos regresiones?
   Pista: busca «Chow predictive failure test n2 smaller than k».
3. ¿Qué son los contrastes polinomiales ortogonales para un factor ordenado y cómo se leen sus coeficientes lineal y cuadrático?
   Pista: busca «orthogonal polynomial contrasts ordered factor contr.poly».
4. ¿Qué es la codificación por la media de la respuesta (*target encoding*) para factores con muchos niveles y por qué puede filtrar información si no se hace con validación cruzada?
   Pista: busca «target encoding leakage high cardinality categorical».
5. ¿Cómo separa la descomposición de Oaxaca-Blinder una brecha entre dos grupos en una parte explicada y otra no explicada?
   Pista: busca «Oaxaca Blinder decomposition explained unexplained».

## Para saber más

### Para saber más

- [Dummy variable (statistics)](https://en.wikipedia.org/wiki/Dummy_variable_%28statistics%29) · indicadoras y la trampa de las indicadoras, en inglés
- [Chow test](https://en.wikipedia.org/wiki/Chow_test) · el estadístico, sus supuestos y su relación con la F, en inglés
- [Analysis of covariance](https://en.wikipedia.org/wiki/Analysis_of_covariance) · el modelo de rectas paralelas, las medias ajustadas y sus supuestos, en inglés
- [statsmodels: Contrast coding systems for categorical variables](https://www.statsmodels.org/stable/examples/notebooks/generated/contrasts.html) · tratamiento, suma, Helmert y polinomios en Python, en inglés
- [R: contrasts](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/contrast.html) · las codificaciones de R, en inglés
- [Interaction (statistics)](https://en.wikipedia.org/wiki/Interaction_%28statistics%29) · qué es una interacción y cómo depende de la escala, en inglés

---

# Regresión logística y modelos lineales generalizados

*¿Se venderá esta vivienda en tres meses? ¿Cuántas visitas tendrá el primer mes? La respuesta ya no es un precio que puede tomar cualquier valor, sino un sí o un no, o un conteo. El modelo lineal no se abandona: se aplica a una transformación de la media. Este capítulo define el **riesgo** y la **razón de ventajas**, ajusta la **regresión logística** de la venta en tres meses, demuestra que el algoritmo **IRLS** es el método de Newton disfrazado de mínimos cuadrados ponderados, junta la logística, la Poisson y la normal en el **modelo lineal generalizado** de Nelder y Wedderburn, mide el ajuste con la **devianza** y muestra dos maneras de equivocarse: la **sobredispersión** y la **separación perfecta**.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí la respuesta fue el logaritmo del precio, una variable continua con errores normales de varianza constante. La inmobiliaria también anotó si cada vivienda se vendió en los primeros tres meses de publicada y cuántas visitas tuvo el primer mes. Una regresión lineal de esas respuestas promete probabilidades negativas y conteos fraccionarios con varianza constante, y las tres cosas son falsas. Este capítulo conserva lo que funciona del modelo lineal, el predictor $x_i^\top\beta$, y cambia lo demás. Usa la máxima verosimilitud y el método de Newton-Raphson de [Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html), la familia exponencial de [Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html) y las pruebas de Wald y de razón de verosimilitudes de [Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html); los mínimos cuadrados ponderados son los del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html).

## Riesgo, riesgo relativo, ventaja y razón de ventajas

> **Imagínalo así.** En las carreras de caballos no se dice «este caballo gana con probabilidad 0,25», sino «paga 3 a 1»: por cada vez que gana, pierde tres. Esa manera de contar, ganadas contra perdidas, es la **ventaja**. Tiene una virtud que la probabilidad no tiene: va de 0 a infinito, y su logaritmo, de menos infinito a infinito. Una recta puede vivir ahí sin salirse de ningún rango.

**Observación 11.1** (Las viviendas). Las 1000 ventas de la inmobiliaria en los seis barrios de la ciudad, entre 2023 y 2024, son ficticias y las genera `viviendas.py` con semilla 2026 ([cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html)). Este capítulo usa dos columnas nuevas: `vendida`, que vale 1 si la vivienda se vendió en los primeros tres meses de publicada (523 de las 1000), y `visitas`, el número de visitas del primer mes (media 8,045 y varianza 26,73). El precio va en miles de dólares y el área en metros cuadrados.

**Definición 11.2** (riesgo, ventaja y sus razones). Si un suceso tiene probabilidad $p$ en un grupo, su **riesgo** (*risk*) es $p$ y su **ventaja** (*odds*) es $p/(1-p)$. Para dos grupos con riesgos $p_1$ y $p_0$, el **riesgo relativo** (*relative risk*, RR) y la **razón de ventajas** (*odds ratio*, OR) son

$$
\mathrm{RR}=\frac{p_1}{p_0},\qquad \mathrm{OR}=\frac{p_1/(1-p_1)}{p_0/(1-p_0)}.\tag{11.1}
$$

Un riesgo de $0{,}5$ es una ventaja de 1 («uno a uno»); un riesgo de $0{,}2$, una ventaja de $0{,}25$; un riesgo de $0{,}99$, una ventaja de 99. Cerca de cero, ventaja y riesgo casi coinciden; cerca de uno, la ventaja se dispara. Un contraejemplo útil: la ventaja no es «la probabilidad expresada de otra manera» que se pueda promediar; el promedio de las ventajas de dos grupos no es la ventaja del grupo unido.

**Ejemplo 11.3** (el Centro contra el resto). En el Centro se vendieron en tres meses 104 de 239 viviendas, un riesgo de $0{,}435$; en los otros cinco barrios, 419 de 761, un riesgo de $0{,}551$. El riesgo relativo es $0{,}435/0{,}551=0{,}790$: en el Centro se vende en tres meses un 21 % menos. Las ventajas son $104/135=0{,}770$ y $419/342=1{,}225$, y la razón de ventajas, $0{,}629$. Los dos números dicen «el Centro vende peor», pero no son el mismo número, y confundirlos es uno de los errores más frecuentes al leer un informe.

*Diagrama: **La tabla de dos por dos del Centro.** Cuatro celdas: vendidas y no vendidas en tres meses, en el Centro (104 y 135) y en el resto (419 y 342), con los totales de cada fila. A la derecha de cada fila, el riesgo y la ventaja; abajo, las dos razones: el riesgo relativo $0{,}790$ divide los riesgos, y la razón de ventajas $0{,}629$ divide las ventajas, que es lo mismo que el producto cruzado $104\cdot342/(135\cdot419)$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-1))

**Proposición 11.4** (la razón de ventajas exagera el riesgo relativo). $\mathrm{OR}=\mathrm{RR}\cdot\dfrac{1-p_0}{1-p_1}$. En consecuencia, si $p_1<p_0$ entonces $\mathrm{OR}<\mathrm{RR}<1$; si $p_1>p_0$, $\mathrm{OR}>\mathrm{RR}>1$; y si $p_0,p_1\to0$ con $\mathrm{RR}$ fijo, $\mathrm{OR}\to\mathrm{RR}$.

**Demostración · [Proposición 11.4](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-or-rr).** La identidad es reordenar [(11.1)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-rr-or): $\mathrm{OR}=\frac{p_1}{p_0}\cdot\frac{1-p_0}{1-p_1}$. Si $p_1<p_0$, entonces $1-p_0<1-p_1$ y el factor $(1-p_0)/(1-p_1)$ es menor que 1, así que $\mathrm{OR}<\mathrm{RR}$, y $\mathrm{RR}<1$ por hipótesis. El caso $p_1>p_0$ es simétrico. Con $\mathrm{RR}$ fijo y $p_0\to0$, también $p_1=\mathrm{RR}\,p_0\to0$, y el factor tiende a $1/1=1$. $\blacksquare$

∎

Con el Centro, $(1-0{,}551)/(1-0{,}435)=0{,}795$ y $0{,}790\cdot0{,}795=0{,}629$. Con sucesos raros, como un incumplimiento de crédito del 2 %, las dos razones casi coinciden; con una venta en tres meses, que le pasa a la mitad de las viviendas, se alejan.

¿Por qué entonces usar la razón de ventajas? Porque es simétrica: la razón de ventajas de «vender» entre «Centro» y «resto» es la misma que la de «estar en el Centro» entre «vendidas» y «no vendidas». En la tabla con celdas $a,b,c,d$ las dos valen $ad/(bc)$. Por eso un estudio que elige las unidades según el resultado, como un estudio de casos y controles en epidemiología, puede estimar la razón de ventajas y no el riesgo relativo. Y porque su logaritmo es justo lo que mide un coeficiente de la regresión logística.

> **Laboratorio interactivo: Riesgo relativo contra razón de ventajas: mueve las dos probabilidades de venta y mira cuándo los dos números se parecen y cuándo se alejan**
>
> Mueve el riesgo $p_1$ del grupo de interés y el $p_0$ del de referencia. La gráfica muestra las dos barras de riesgo con sus ventajas y, a la derecha, cómo cambiaría la razón de ventajas si se movieran los dos riesgos manteniendo el riesgo relativo actual. La lectura da RR, OR y el factor $(1-p_0)/(1-p_1)$. Prueba los botones «el Centro contra el resto» y «un suceso raro».
>
> Abajo, cada punto de la curva es un par (p₀, p₁ = RR·p₀) con el mismo riesgo relativo que elegiste. La curva y la línea se tocan solo cuando los riesgos son muy chicos.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-lab-4

## El modelo logístico: la probabilidad de vender en tres meses

El modelo más simple para una respuesta de 0 y 1 es la regresión lineal de siempre, llamada **modelo lineal de probabilidad** (*linear probability model*). Con el precio solo, mínimos cuadrados da $\hat p=0{,}7605-0{,}001635\cdot\text{precio}$, que es negativa para toda vivienda de más de 465 mil dólares; hay 4 viviendas así, y la más cara recibe $-0{,}33$. Además, $\operatorname{Var}Y_i=p_i(1-p_i)$ depende de la media: el modelo es heterocedástico por construcción.

*Diagrama: **La recta se sale y la curva no.** Las 1000 viviendas como puntos en $y=0$ y $y=1$ contra el precio, de 50 a 670 mil dólares. En negro punteado, la recta de mínimos cuadrados $0{,}7605-0{,}001635\cdot\text{precio}$, que cruza el cero cerca de 465 y llega a $-0{,}33$ en la vivienda más cara. En azul, la curva logística ajustada con el mismo predictor, que baja despacio y nunca sale de $(0,1)$. Una franja sombreada marca la región imposible por debajo de cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-3))

**Definición 11.5** (regresión logística). Con $Y_i\in\{0,1\}$ independientes y $p_i=P(Y_i=1)$, el **modelo de regresión logística** (*logistic regression*) dice que el **logit** (*log-odds*) de $p_i$ es lineal en las variables:

$$
\operatorname{logit}p_i=\log\frac{p_i}{1-p_i}=x_i^\top\beta,\qquad\text{es decir}\qquad p_i=\frac{e^{x_i^\top\beta}}{1+e^{x_i^\top\beta}}=\frac1{1+e^{-x_i^\top\beta}}.\tag{11.2}
$$

La función $\sigma(\eta)=1/(1+e^{-\eta})$ es la **función logística** (*logistic function*) o sigmoide.

Un contraejemplo de lo que el modelo no dice: no dice que $Y_i$ sea una función de $x_i$ con ruido aditivo, ni que la proporción observada en cada grupo esté sobre la curva. Dice que la probabilidad lo está. Una manera equivalente de leerlo es con una **variable latente** (*latent variable*): $Y_i=1$ si $Y_i^*=x_i^\top\beta+\varepsilon_i>0$, con $\varepsilon_i$ de distribución logística. Si $\varepsilon_i$ fuera normal estándar, el modelo sería el **probit**. La logística tiene colas un poco más pesadas que la normal, y los coeficientes probit salen alrededor de 1,6 veces menores.

**Proposición 11.6** (lo que mide un coeficiente). En el modelo [(11.2)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-logit), si $x_j$ aumenta en una unidad y las demás variables quedan fijas, la ventaja se multiplica por $e^{\beta_j}$: $e^{\beta_j}$ es una razón de ventajas. La probabilidad cambia a razón de

$$
\frac{\partial p_i}{\partial x_{ij}}=\beta_j\,p_i(1-p_i),\tag{11.3}
$$

que nunca supera $|\beta_j|/4$ en valor absoluto.

**Demostración · [Proposición 11.6](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-interpretacion).** La ventaja es $p/(1-p)=e^{x^\top\beta}$. Al cambiar $x_j$ por $x_j+1$, el exponente sube $\beta_j$ y la ventaja queda multiplicada por $e^{\beta_j}$, sin importar el valor de las demás variables. Para la derivada, $\sigma'(\eta)=e^{-\eta}/(1+e^{-\eta})^2=\sigma(\eta)\bigl(1-\sigma(\eta)\bigr)$, y por la regla de la cadena $\partial p_i/\partial x_{ij}=\sigma'(\eta_i)\beta_j$. Como $p(1-p)\le\frac14$, con igualdad en $p=\frac12$, la cota sigue. $\blacksquare$

∎

**Ejemplo 11.7** (vendida contra precio, área y edad). Con las 1000 viviendas, el modelo $\operatorname{logit}p=\beta_0+\beta_1\,\text{precio}+\beta_2\,\text{área}+\beta_3\,\text{edad}$ da

| término | coef. | EE | $z$ | razón de ventajas |
|---|---|---|---|---|
| intercepto | 0,9990 | 0,2385 | 4,19 |  |
| precio (mil dólares) | −0,016413 | 0,00212 | −7,75 | 0,9837 |
| área (m²) | 0,015713 | 0,00300 | 5,24 | 1,0158 |
| edad (años) | −0,011146 | 0,00439 | −2,54 | 0,9889 |

Cada mil dólares más de precio, con la misma área y la misma edad, multiplica la ventaja de vender por $0{,}9837$; diez mil dólares, por $e^{-0{,}16413}=0{,}849$. Diez metros cuadrados más, al mismo precio, la multiplican por $1{,}170$: más área por el mismo dinero es una vivienda más barata por metro. Una vivienda de 120 m² y 10 años publicada en 150 mil tiene $\hat\eta=0{,}9990-2{,}4620+1{,}8856-0{,}1115=0{,}3112$ y $\hat p=0{,}577$; en 200 mil, $\hat p=0{,}375$. La regla del cuarto da un efecto máximo de $0{,}0164/4=0{,}0041$: cerca de $p=\frac12$, cada mil dólares le quita a la probabilidad de vender unos 0,4 puntos porcentuales.

Solo con el precio, la pendiente es $-0{,}00739$, menos de la mitad. El precio y el área tienen correlación $0{,}80$: sin el área en el modelo, una vivienda cara suele ser grande, y lo grande se vende mejor. Es el sesgo por variable omitida del [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html), ahora en la escala del logit.

*Diagrama: **La curva logística sobre las proporciones.** Las 1000 viviendas divididas en diez grupos de 100 según su precio. Cada grupo es un punto: el precio medio del grupo y la proporción vendida en tres meses, de $0{,}66$ en el grupo más barato (74 mil de media) a $0{,}31$ en el más caro (283 mil). La curva es el ajuste con el precio solo, $\operatorname{logit}p=1{,}1575-0{,}00739\cdot\text{precio}$. Cada punto lleva una barra de un error estándar binomial, unos $\pm0{,}05$: las proporciones se dispersan alrededor de la curva con el ruido de 100 ensayos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-2))

> **Laboratorio interactivo: La curva logística: mueve β₀ y β₁ y mira cómo se desplaza y se empina sobre los puntos de 0 y 1**
>
> Las 1000 viviendas aparecen como puntos en 0 (no vendida) y 1 (vendida) contra el precio, con una pequeña separación vertical para verlos, y las proporciones de los diez grupos de precio. Mueve el intercepto $\beta_0$ y la pendiente $\beta_1$ de $\operatorname{logit}p=\beta_0+\beta_1\,\text{precio}$. La lectura da la log-verosimilitud de tu curva, la del máximo ($-669{,}66$, en $\hat\beta_0=1{,}1575$ y $\hat\beta_1=-0{,}00739$), el precio donde la curva cruza $\frac12$ y la pendiente máxima $\beta_1/4$. Con el botón «Ajuste de máxima verosimilitud» la curva salta al óptimo.
>
> Los puntos de arriba son las viviendas vendidas en tres meses y los de abajo las no vendidas, separados un poco en vertical para verlos. Los círculos grandes son la proporción vendida en cada décimo de precios.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-lab-1

## Estimación por máxima verosimilitud y el algoritmo de mínimos cuadrados reponderados (IRLS)

No hay mínimos cuadrados que valgan aquí: se maximiza la verosimilitud de $n$ ensayos de Bernoulli independientes. Con $\eta_i=x_i^\top\beta$ y $p_i=\sigma(\eta_i)$, la log-verosimilitud es

$$
\ell(\beta)=\sum_{i=1}^n\bigl[y_i\log p_i+(1-y_i)\log(1-p_i)\bigr]=\sum_{i=1}^n\bigl[y_i\eta_i-\log(1+e^{\eta_i})\bigr],\tag{11.4}
$$

porque $\log p_i-\log(1-p_i)=\eta_i$ y $\log(1-p_i)=-\log(1+e^{\eta_i})$.

**Proposición 11.8** (score e información de la logística). Sea $X$ la matriz de diseño de $n\times p$, $\mu=(p_1,\dots,p_n)^\top$ y $W=\operatorname{diag}\bigl(p_i(1-p_i)\bigr)$. Entonces

$$
U(\beta)=\nabla\ell(\beta)=X^\top(y-\mu),\qquad -\nabla^2\ell(\beta)=X^\top WX.\tag{11.5}
$$

La matriz hessiana no depende de $y$, así que la información observada y la esperada coinciden. Si $X$ tiene rango $p$, $\ell$ es estrictamente cóncava y tiene a lo sumo un máximo.

**Demostración · [Proposición 11.8](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-score).** Por [(11.4)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-loglik), $\partial\ell/\partial\eta_i=y_i-e^{\eta_i}/(1+e^{\eta_i})=y_i-p_i$, y $\partial\eta_i/\partial\beta=x_i$; por la regla de la cadena, $U(\beta)=\sum_i(y_i-p_i)x_i=X^\top(y-\mu)$. Derivando otra vez, $\partial p_i/\partial\beta^\top=p_i(1-p_i)x_i^\top$, así que $\nabla^2\ell=-\sum_ip_i(1-p_i)x_ix_i^\top=-X^\top WX$, que no contiene $y$. Para $v\ne0$, $v^\top X^\top WXv=\sum_ip_i(1-p_i)(x_i^\top v)^2\ge0$; como cada $p_i(1-p_i)>0$, la suma es cero solo si $Xv=0$, imposible con rango $p$. La hessiana es definida negativa en todo punto y $\ell$ es estrictamente cóncava; una función estrictamente cóncava no puede tener dos máximos, porque en el segmento que los une tomaría valores mayores. $\blacksquare$

∎

Igualar el *score* a cero da $X^\top(y-\hat\mu)=0$: las **ecuaciones de verosimilitud** (*likelihood equations*) dicen que los residuos $y_i-\hat p_i$ son ortogonales a cada columna de $X$, como en las ecuaciones normales del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html). Con intercepto, $\sum\hat p_i=\sum y_i$: el modelo predice exactamente las 523 ventas. Pero $\hat\mu$ no es lineal en $\beta$, y las ecuaciones no tienen solución cerrada.

**Teorema 11.9** (Newton-Raphson es mínimos cuadrados ponderados iterados). El paso de Newton-Raphson para maximizar [(11.4)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-loglik) desde $\beta^{(t)}$ es

$$
\beta^{(t+1)}=\bigl(X^\top W_tX\bigr)^{-1}X^\top W_tz^{(t)},\qquad z^{(t)}=\eta^{(t)}+W_t^{-1}\bigl(y-\mu^{(t)}\bigr),\tag{11.6}
$$

la solución de mínimos cuadrados ponderados de la **respuesta de trabajo** (*working response*) $z^{(t)}$ sobre $X$, con pesos $W_t=\operatorname{diag}\bigl(p_i^{(t)}(1-p_i^{(t)})\bigr)$. Como la información observada es la esperada, coincide con el método de *scoring* de Fisher. Repetir el paso es el algoritmo de **mínimos cuadrados reponderados iterativamente** (*iteratively reweighted least squares*, IRLS).

La idea: Newton suma al punto actual la inversa de la curvatura por el gradiente; al meter $\beta^{(t)}$ dentro de la inversa, el paso entero se escribe como un ajuste ponderado.

**Demostración · [Teorema 11.9](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-irls).** Newton-Raphson ([Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)) toma $\beta^{(t+1)}=\beta^{(t)}+\bigl(-\nabla^2\ell\bigr)^{-1}U$, evaluados en $\beta^{(t)}$. Por la [Proposición 11.8](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-score),

$$
\beta^{(t+1)}=\beta^{(t)}+(X^\top W_tX)^{-1}X^\top(y-\mu^{(t)})=(X^\top W_tX)^{-1}\bigl[X^\top W_tX\beta^{(t)}+X^\top W_tW_t^{-1}(y-\mu^{(t)})\bigr],
$$

y como $X\beta^{(t)}=\eta^{(t)}$, el corchete es $X^\top W_t\bigl(\eta^{(t)}+W_t^{-1}(y-\mu^{(t)})\bigr)=X^\top W_tz^{(t)}$. La expresión $(X^\top WX)^{-1}X^\top Wz$ es el estimador de mínimos cuadrados ponderados del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html), que minimiza $\sum_iw_i(z_i-x_i^\top\beta)^2$. El *scoring* de Fisher reemplaza $-\nabla^2\ell$ por su esperanza, que aquí es la misma matriz. $\blacksquare$

∎

La respuesta de trabajo es la linealización de $\operatorname{logit}y_i$ alrededor de $p_i^{(t)}$: $\operatorname{logit}(y)\approx\eta+(y-p)/\bigl(p(1-p)\bigr)$. Los pesos le dan menos importancia a las viviendas con $p_i$ cerca de 0 o de 1, donde un 0 o un 1 informa poco, y más a las de $p_i$ cerca de $\frac12$.

*Diagrama: **El algoritmo IRLS.** Un flujo de arriba abajo con un lazo. Empieza con $\beta^{(0)}=0$ (todas las probabilidades en $\frac12$). Calcula el predictor $\eta=X\beta$ y las medias $\mu=\sigma(\eta)$. Calcula los pesos $w_i=\mu_i(1-\mu_i)$ y la respuesta de trabajo $z_i=\eta_i+(y_i-\mu_i)/w_i$. Resuelve el ajuste ponderado $(X^\top WX)\beta=X^\top Wz$. ¿Cambió $\beta$ menos que una tolerancia, o la log-verosimilitud menos que otra? Si no, vuelve a calcular $\eta$; si sí, $\hat\beta$ y su matriz de covarianza $(X^\top\hat WX)^{-1}$ salen gratis del último paso.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-4))

**Ejemplo 11.10** (cinco iteraciones). Desde $\beta^{(0)}=0$, donde $\ell=1000\log\frac12=-693{,}15$, el IRLS del modelo con precio, área y edad da log-verosimilitudes $-655{,}068$; $-654{,}0903$; $-654{,}08765$; $-654{,}087649$, y el cambio máximo de los coeficientes en cada paso es $0{,}81$; $0{,}17$; $0{,}0098$; $2{,}8\cdot10^{-5}$ y $2{,}4\cdot10^{-10}$. El número de cifras correctas casi se duplica en cada paso: es la convergencia cuadrática de Newton. El último $X^\top\hat WX$ invertido da los errores estándar de la tabla.

*Diagrama: **IRLS en el paisaje de la verosimilitud.** Curvas de nivel de la log-verosimilitud del modelo con el precio solo, en el plano $(\beta_0,\beta_1)$; elipses alargadas e inclinadas, porque el intercepto y la pendiente se compensan. Un camino de puntos numerados sale de $(0,0)$ y llega al máximo $(1{,}1575;\,-0{,}00739)$: el primer paso cae en $(1{,}042;\,-0{,}00654)$ y el segundo ya casi encima. Las curvas cerca del máximo son elipses casi exactas: por eso Newton, que reemplaza $\ell$ por una parábola, converge tan rápido allí.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-5))

> **Laboratorio interactivo: IRLS paso a paso: mira cómo cada iteración repondera los datos y se acerca al máximo de la verosimilitud**
>
> El modelo es $\operatorname{logit}p=\beta_0+\beta_1\,\text{precio}$ con las 1000 viviendas. Arriba, los puntos de 0 y 1 con la curva de la iteración actual; el tamaño de cada punto es su peso $w_i=p_i(1-p_i)$. Abajo, las curvas de nivel de la log-verosimilitud y el camino de las iteraciones. Pulsa «Siguiente iteración» y mira cómo cambian los pesos y el punto; elige un punto de partida lejano para ver un primer paso largo. La lectura da $\beta^{(t)}$, $\ell(\beta^{(t)})$ y el tamaño del paso.
>
> Toca el mapa de abajo para elegir otro punto de partida. Arriba, los puntos grandes pesan más en el próximo ajuste ponderado: son las viviendas con probabilidad cercana a ½ en la iteración actual.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-lab-2

El IRLS no garantiza que $\ell$ suba en cada paso si se arranca muy lejos; los programas acortan el paso cuando baja. Con $\ell$ estrictamente cóncava y un máximo que exista, las iteraciones bien cuidadas llegan a él. Que exista no está garantizado: la última sección muestra cuándo no.

**Teorema 11.11** (normalidad asintótica en un modelo lineal generalizado). Si el modelo es correcto, las $x_i$ quedan en un conjunto acotado y $\frac1nX^\top W(\beta)X$ converge a una matriz definida positiva, entonces con probabilidad que tiende a 1 el estimador de máxima verosimilitud (*maximum likelihood estimator*, EMV) existe, es consistente y $(X^\top\hat WX)^{1/2}(\hat\beta-\beta)\xrightarrow{d}N(0,I_p)$.

Se enuncia sin demostración: es la normalidad asintótica del EMV de [Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html), con observaciones independientes pero no idénticas, que piden un teorema central del límite de Lindeberg. La versión para modelos lineales generalizados es de Ludwig Fahrmeir y Heinz Kaufmann (1985). En la práctica: $\hat\beta\approx N\bigl(\beta,(X^\top\hat WX)^{-1}\bigr)$.

### Práctica (en la terminal): La misma logística de tres maneras: statsmodels, R y tu IRLS

Vas a ajustar $\operatorname{logit}P(\text{vendida})=\beta_0+\beta_1\,\text{precio}+\beta_2\,\text{área}+\beta_3\,\text{edad}$ con `statsmodels`, con `glm(family = binomial)` en R y con un IRLS de diez líneas en NumPy. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `logistica_irls.py` en esa carpeta.

```
"""La probabilidad de vender en tres meses: statsmodels.Logit contra un IRLS propio.

Uso: python logistica_irls.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()

# 1. statsmodels: vendida ~ precio + área + edad
m = smf.logit("vendida ~ precio + area + edad", data=d).fit(disp=0)
print(m.summary().tables[1])
print(f"log-verosimilitud {m.llf:.2f}   nula {m.llnull:.2f}")
print("razones de ventajas:", np.exp(m.params).round(4).to_dict())

# 2. IRLS propio: mínimos cuadrados ponderados repetidos
X = np.column_stack([np.ones(len(d)), d.precio, d.area, d.edad])
y = d.vendida.to_numpy()
b = np.zeros(X.shape[1])
for it in range(1, 26):
    eta = X @ b
    mu = 1 / (1 + np.exp(-eta))
    w = mu * (1 - mu)                      # pesos: la varianza de cada Bernoulli
    z = eta + (y - mu) / w                 # respuesta de trabajo
    b_nuevo = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * z))
    cambio = np.max(np.abs(b_nuevo - b))
    b = b_nuevo
    ll = np.sum(y * (X @ b) - np.log1p(np.exp(X @ b)))
    print(f"iteración {it}: log-verosimilitud {ll:.6f}  cambio máximo {cambio:.2e}")
    if cambio < 1e-8:
        break

ee = np.sqrt(np.diag(np.linalg.inv(X.T @ (w[:, None] * X))))
print("IRLS propio:", b.round(6), " EE:", ee.round(5))
print("diferencia máxima con statsmodels:", np.max(np.abs(b - m.params.to_numpy())))

# 3. La curva: probabilidad de vender una vivienda de 120 m² y 10 años según su precio
precios = np.linspace(50, 400, 200)
prob = 1 / (1 + np.exp(-(b[0] + b[1] * precios + b[2] * 120 + b[3] * 10)))
plt.plot(precios, prob)
plt.xlabel("precio (miles de dólares)")
plt.ylabel("P(vendida en tres meses)")
plt.title("120 m² y 10 años")
plt.savefig("logistica_irls.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python logistica_irls.py
```

3. Ahora en R. Guarda este guion como `logistica.R` y córrelo con R instalado (`Rscript logistica.R`) o, sin instalar nada, en webR (https://webr.r-wasm.org/latest/): sube `viviendas.csv` con el panel de archivos, pega el guion en el editor y ejecútalo.

```
d <- read.csv("viviendas.csv")
m <- glm(vendida ~ precio + area + edad, family = binomial, data = d)
print(summary(m)$coefficients, digits = 4)
cat("iteraciones de Fisher scoring:", m$iter, "\n")
print(logLik(m))
print(round(exp(coef(m)), 4))
m1 <- glm(vendida ~ precio, family = binomial, data = d)
print(anova(m1, m, test = "LRT"))
```

**Qué observar:** los tres dan los mismos coeficientes, $0{,}99902$; $-0{,}016413$; $0{,}015713$; $-0{,}011146$, con errores estándar $0{,}2385$; $0{,}00212$; $0{,}00300$; $0{,}00439$ y log-verosimilitud $-654{,}09$; la diferencia entre tu IRLS y `statsmodels` es del orden de $10^{-15}$. Tu IRLS imprime cinco iteraciones: el cambio máximo baja de $0{,}81$ a $0{,}17$, $0{,}0098$, $2{,}8\cdot10^{-5}$ y $2{,}4\cdot10^{-10}$. R informa 4 iteraciones de *Fisher scoring* (se detiene cuando la devianza deja de cambiar) y 31,146 con 2 grados de libertad para el área y la edad juntas. En la figura, la probabilidad de vender una vivienda de 120 m² y 10 años pasa de $0{,}76$ a 100 mil dólares a $0{,}38$ a 200 mil.

## Pruebas de Wald y de razón de verosimilitudes

Con la normalidad asintótica, la **prueba de Wald** (*Wald test*) de $H_0:\beta_j=0$ usa $z=\hat\beta_j/\operatorname{EE}(\hat\beta_j)$ contra la normal estándar, y el intervalo de Wald es $\hat\beta_j\pm1{,}96\,\operatorname{EE}$. Para la edad, $z=-0{,}011146/0{,}004387=-2{,}54$ y $p=0{,}011$; el intervalo de su razón de ventajas por año es $(0{,}9805;\,0{,}9975)$. Para $q$ restricciones $C\beta=0$, el estadístico de Wald es la forma cuadrática $\hat\beta^\top C^\top\bigl(C(X^\top\hat WX)^{-1}C^\top\bigr)^{-1}C\hat\beta$, aproximadamente $\chi^2_q$: la misma de la prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), sin el $s^2$.

La **prueba de razón de verosimilitudes** (*likelihood ratio test*) compara dos modelos anidados: si el reducido tiene $p_0$ parámetros y el completo $p$,

$$
G^2=2\bigl(\ell(\hat\beta)-\ell(\hat\beta_0)\bigr)\approx\chi^2_{p-p_0}\quad\text{bajo }H_0,\tag{11.7}
$$

por el teorema de Wilks de [Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html).

**Ejemplo 11.12** (¿aportan el área y la edad?). Con el precio solo, $\ell=-669{,}66$; con precio, área y edad, $-654{,}09$. Entonces $G^2=2(669{,}66-654{,}09)=31{,}15$ con 2 grados de libertad, y $p=1{,}7\cdot10^{-7}$. Contra el modelo nulo, que solo tiene intercepto ($\ell=-692{,}09$), $G^2=76{,}00$ con 3 grados de libertad.

Wald solo necesita el modelo completo y la razón de verosimilitudes (*likelihood ratio*, RV) necesita los dos ajustes, pero RV no cambia si se reparametriza y Wald sí; con muestras chicas o coeficientes grandes, RV es más confiable. Por eso `confint` de un `glm` en R da intervalos de **perfil de verosimilitud** (*profile likelihood*), que invierten la RV, y no de Wald. La tercera prueba clásica, la del *score*, solo necesita el modelo reducido.

## La familia exponencial, la función de enlace y el modelo lineal generalizado de Nelder y Wedderburn

La logística tiene tres piezas: una distribución para $Y_i$ (Bernoulli), un predictor lineal $\eta_i=x_i^\top\beta$ y una función que los une ($\operatorname{logit}\mu_i=\eta_i$). John Nelder y Robert Wedderburn mostraron en 1972 que la regresión normal, la logística, la Poisson y otras son casos de un solo modelo, con un solo algoritmo, si la distribución está en una familia exponencial.

**Definición 11.13** (familia exponencial de dispersión). $Y$ pertenece a una **familia exponencial de dispersión** (*exponential dispersion family*) si su densidad o masa es

$$
f(y;\theta,\phi)=\exp\Bigl\{\frac{y\theta-b(\theta)}{\phi}+c(y,\phi)\Bigr\},\tag{11.8}
$$

con $\theta$ el **parámetro canónico** (*canonical parameter*), $\phi>0$ el **parámetro de dispersión** (*dispersion parameter*) y $b$ una función conocida.

La Bernoulli: $p^y(1-p)^{1-y}=\exp\{y\log\frac p{1-p}+\log(1-p)\}$, con $\theta=\operatorname{logit}p$, $b(\theta)=\log(1+e^\theta)$ y $\phi=1$. La normal: $\theta=\mu$, $b(\theta)=\theta^2/2$, $\phi=\sigma^2$. La Poisson: $\theta=\log\mu$, $b(\theta)=e^\theta$, $\phi=1$. Un contraejemplo: la uniforme en $(0,\theta)$ no está en la familia, porque su soporte depende del parámetro; tampoco la $t$ de Student con grados de libertad fijos.

**Proposición 11.14** (media y varianza en la familia exponencial). Si $Y$ tiene la densidad [(11.8)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-familia), entonces $E\,Y=b'(\theta)$ y $\operatorname{Var}Y=\phi\,b''(\theta)$.

**Demostración · [Proposición 11.14](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-momentos).** Se supone que se puede derivar bajo la integral (es así en el interior del espacio de parámetros de una familia exponencial). Derivar $\int f(y;\theta,\phi)\,dy=1$ respecto de $\theta$ da $\int\frac{y-b'(\theta)}{\phi}f\,dy=0$, es decir, $E\,Y=b'(\theta)$. Derivar otra vez da $\int\Bigl[-\frac{b''(\theta)}{\phi}+\frac{(y-b'(\theta))^2}{\phi^2}\Bigr]f\,dy=0$, es decir, $\operatorname{Var}Y=E(Y-b'(\theta))^2=\phi\,b''(\theta)$. Con masas en lugar de densidades, las integrales son sumas. $\blacksquare$

∎

Como $b''>0$, $\mu=b'(\theta)$ es creciente y se puede invertir: la varianza es una función de la media, $\operatorname{Var}Y=\phi\,V(\mu)$, con la **función de varianza** (*variance function*) $V(\mu)=b''\bigl((b')^{-1}(\mu)\bigr)$. Para la normal $V(\mu)=1$; para la Bernoulli $V(\mu)=\mu(1-\mu)$; para la Poisson $V(\mu)=\mu$.

**Definición 11.15** (modelo lineal generalizado). Un **modelo lineal generalizado** (*generalized linear model*, GLM) tiene tres componentes: las $Y_i$ independientes con distribución en una familia [(11.8)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-familia) y media $\mu_i$; un **predictor lineal** (*linear predictor*) $\eta_i=x_i^\top\beta$; y una **función de enlace** (*link function*) $g$, monótona y derivable, con $g(\mu_i)=\eta_i$. El enlace que cumple $g(\mu)=\theta$ se llama **enlace canónico** (*canonical link*).

*Diagrama: **La familia exponencial y sus enlaces.** Una tabla con una fila por distribución: normal, Bernoulli (o binomial), Poisson y gamma. Columnas: el parámetro canónico $\theta$, la función $b(\theta)$, la dispersión $\phi$, la función de varianza $V(\mu)$, el enlace canónico y otros enlaces usados. Normal: $\theta=\mu$, $b=\theta^2/2$, $\phi=\sigma^2$, $V=1$, identidad. Bernoulli: $\operatorname{logit}$, $\log(1+e^\theta)$, 1, $\mu(1-\mu)$, logit, con probit y log-log complementario como alternativas. Poisson: $\log\mu$, $e^\theta$, 1, $\mu$, log. Gamma: $-1/\mu$, $-\log(-\theta)$, $1/\nu$, $\mu^2$, inverso, con el log como el más usado.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-6))

**Teorema 11.16** (IRLS para cualquier GLM). En un GLM con enlace $g$, el método de *scoring* de Fisher para el EMV de $\beta$ es el IRLS [(11.6)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-irls) con

$$
w_i=\frac{1}{V(\mu_i)\,g'(\mu_i)^2},\qquad z_i=\eta_i+(y_i-\mu_i)\,g'(\mu_i).\tag{11.9}
$$

Con el enlace canónico, la información observada es igual a la esperada y el *scoring* coincide con Newton-Raphson.

**Demostración · [Teorema 11.16](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-irls-general).** La contribución de la observación $i$ a la log-verosimilitud es $\ell_i=\bigl(y_i\theta_i-b(\theta_i)\bigr)/\phi+c$. Por la regla de la cadena,

$$
\frac{\partial\ell_i}{\partial\beta}=\frac{y_i-b'(\theta_i)}{\phi}\,\frac{d\theta_i}{d\mu_i}\,\frac{d\mu_i}{d\eta_i}\,x_i=\frac{y_i-\mu_i}{\phi\,V(\mu_i)\,g'(\mu_i)}\,x_i,
$$

porque $d\mu/d\theta=b''(\theta)=V(\mu)$ y $d\mu/d\eta=1/g'(\mu)$. Con $w_i$ de [(11.9)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-pesos), el *score* es $U=\frac1\phi X^\top W\bigl(\text{diag}\,g'(\mu_i)\bigr)(y-\mu)$. La información esperada es $\operatorname{Var}U$: como $\operatorname{Var}Y_i=\phi V(\mu_i)$ y las $Y_i$ son independientes, $\operatorname{Var}U=\frac1{\phi^2}\sum_i\frac{\phi V(\mu_i)}{V(\mu_i)^2g'(\mu_i)^2}x_ix_i^\top=\frac1\phi X^\top WX$. El paso de *scoring* $\beta+(\frac1\phi X^\top WX)^{-1}U$ es, igual que en la demostración del [Teorema 11.9](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-irls), $(X^\top WX)^{-1}X^\top Wz$, con $z=\eta+\operatorname{diag}(g'(\mu_i))(y-\mu)$; el $\phi$ se cancela. Con el enlace canónico, $\theta_i=\eta_i$ y $\partial\ell_i/\partial\beta=(y_i-\mu_i)x_i/\phi$; su derivada es $-V(\mu_i)x_ix_i^\top/\phi$, que no depende de $y_i$, así que la hessiana es menos la información esperada. $\blacksquare$

∎

Para la logística, $g'(\mu)=1/(\mu(1-\mu))$ y $V(\mu)=\mu(1-\mu)$, y [(11.9)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-pesos) da $w_i=\mu_i(1-\mu_i)$ y $z_i=\eta_i+(y_i-\mu_i)/(\mu_i(1-\mu_i))$, los de antes. Para la normal con identidad, $w_i=1$ y $z_i=y_i$: el IRLS converge en un paso a mínimos cuadrados. El modelo lineal de los capítulos anteriores es un GLM.

Con la venta en tres meses, otros enlaces dan casi el mismo ajuste: el probit, $\Phi^{-1}(\mu)=\eta$, llega a $\ell=-654{,}21$, y el **log-log complementario** (*complementary log-log*), $\log(-\log(1-\mu))=\eta$, a $-653{,}05$, frente a $-654{,}09$ de la logística. Los coeficientes probit son unas 1,63 veces menores. Con mil datos, los enlaces casi no se distinguen; se elige la logística por sus razones de ventajas.

*Diagrama: **¿Qué modelo lineal generalizado?** Un árbol de decisión según la respuesta. ¿Continua y simétrica, con varianza constante? Modelo lineal normal (este curso desde el [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html)). ¿Continua, positiva y asimétrica, con desviación proporcional a la media? Gamma con enlace log, o el logaritmo de la respuesta con el modelo normal. ¿Binaria, sí o no? Bernoulli con enlace logit (o probit). ¿Proporción de $m$ ensayos? Binomial con logit. ¿Conteo sin tope? Poisson con log; y si la varianza supera mucho a la media, cuasi-Poisson o binomial negativa. ¿Conteo con exposición distinta (meses, pólizas)? Poisson con el logaritmo de la exposición como desplazamiento (*offset*).* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-7))

## Regresión de Poisson para conteos y la devianza

Las visitas del primer mes son un conteo: 0, 1, 2, … sin tope. La **regresión de Poisson** (*Poisson regression*) supone $Y_i\sim\text{Poi}(\mu_i)$ con $\log\mu_i=x_i^\top\beta$; el logaritmo es el enlace canónico. Un coeficiente se lee como un cambio porcentual: si $x_j$ sube una unidad, la media se multiplica por $e^{\beta_j}$, una **razón de tasas** (*rate ratio*).

**Ejemplo 11.17** (las visitas del primer mes). Con las 1000 viviendas, $\log\mu=1{,}9856-0{,}004393\cdot\text{precio}+0{,}006630\cdot\text{área}$, con errores estándar $0{,}0343$; $0{,}000317$ y $0{,}000476$. Cada mil dólares de precio multiplica las visitas esperadas por $e^{-0{,}004393}=0{,}9956$ (un 0,44 % menos), y cada metro cuadrado, por $1{,}0067$. Una vivienda de 120 m² publicada en 150 mil espera $\hat\mu=8{,}35$ visitas.

Para medir el ajuste de un GLM se lo compara con el modelo que tiene un parámetro por observación y ajusta cada dato exactamente, el **modelo saturado** (*saturated model*).

**Definición 11.18** (devianza). La **devianza** (*deviance*) de un GLM ajustado es

$$
D=2\phi\bigl(\ell_{\text{sat}}-\ell(\hat\beta)\bigr),\tag{11.10}
$$

donde $\ell_{\text{sat}}$ es la log-verosimilitud del modelo saturado ($\hat\mu_i=y_i$). $D/\phi$ es la **devianza escalada** (*scaled deviance*). La **devianza nula** (*null deviance*) es la del modelo con solo el intercepto.

**Proposición 11.19** (tres devianzas). Para la normal con enlace identidad, $D=\sum(y_i-\hat\mu_i)^2=\text{SCE}$. Para la Poisson, $D=2\sum_i\bigl[y_i\log(y_i/\hat\mu_i)-(y_i-\hat\mu_i)\bigr]$, con $0\log0=0$. Para la Bernoulli, $D=-2\ell(\hat\beta)$.

**Demostración · [Proposición 11.19](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-devianzas).** **Normal.** $\ell=-\frac1{2\sigma^2}\sum(y_i-\mu_i)^2+c$, con el mismo $c$ en los dos modelos; en el saturado la suma es cero, y $D=2\sigma^2\cdot\frac1{2\sigma^2}\sum(y_i-\hat\mu_i)^2$. **Poisson.** $\ell=\sum(y_i\log\mu_i-\mu_i-\log y_i!)$ y $\phi=1$; restando la del ajustado a la del saturado ($\mu_i=y_i$), los $\log y_i!$ se cancelan y queda $\sum[y_i\log y_i-y_i-y_i\log\hat\mu_i+\hat\mu_i]$. **Bernoulli.** En el saturado, cada término $y_i\log y_i+(1-y_i)\log(1-y_i)$ vale 0 con $y_i\in\{0,1\}$, así que $\ell_{\text{sat}}=0$. $\blacksquare$

∎

La devianza generaliza la suma de cuadrados de los errores, y la diferencia de devianzas entre dos modelos anidados con $\phi=1$ es justo el $G^2$ de [(11.7)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-rv). Con la logística: devianza nula 1384,18, con el precio 1339,32 y con precio, área y edad 1308,18; las diferencias, $76{,}00$ y $31{,}15$, son las razones de verosimilitudes de antes. Así se arma una **tabla de análisis de la devianza** (*analysis of deviance*), el análogo de la tabla ANOVA del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html).

*Diagrama: **La escalera de la devianza.** Un eje vertical de log-verosimilitud con tres peldaños para la venta en tres meses: el modelo saturado arriba ($\ell=0$), el modelo con precio, área y edad ($-654{,}09$) y el modelo nulo abajo ($-692{,}09$). Entre el saturado y el ajustado, la devianza $1308{,}18$; entre el saturado y el nulo, la devianza nula $1384{,}18$; entre el ajustado y el nulo, su diferencia $76{,}00$, la prueba de razón de verosimilitudes con 3 grados de libertad. Al lado, el paralelo con el modelo lineal: SCE, SCT y SCR.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-10))

Con la Poisson de las visitas, la devianza es $3024{,}6$ con $997$ grados de libertad, y la nula, $3243{,}8$. Si el modelo fuera correcto y los conteos no muy chicos, $D$ sería aproximadamente $\chi^2_{997}$, de media 997: el ajuste es tres veces peor que lo esperable. Con datos binarios la devianza no mide el ajuste; ahí se usan pruebas de grupos como la de Hosmer y Lemeshow.

## Sobredispersión y separación perfecta

La Poisson ata la varianza a la media: $\operatorname{Var}Y=\mu$. Las visitas no le hacen caso: media 8,045 y varianza 26,73.

**Definición 11.20** (sobredispersión). Hay **sobredispersión** (*overdispersion*) cuando $\operatorname{Var}Y_i>\phi V(\mu_i)$ para el $\phi$ que supone el modelo, por ejemplo $\operatorname{Var}Y_i>\mu_i$ en una Poisson. Se estima con el **estadístico de Pearson** (*Pearson statistic*):

$$
\hat\phi=\frac{X^2}{n-p},\qquad X^2=\sum_{i=1}^n\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}.\tag{11.11}
$$

Con las visitas, $X^2/(n-p)=3025{,}5/997=3{,}03$. La sobredispersión no es una curiosidad: aparece cuando falta una variable que cambia la tasa de una vivienda a otra (las fotos del anuncio, el piso), porque una Poisson con media aleatoria tiene más varianza que una Poisson de media fija. Si la media es una gamma, la mezcla es una **binomial negativa** (*negative binomial*), con $\operatorname{Var}Y=\mu+\alpha\mu^2$.

**Proposición 11.21** (cuasi-verosimilitud). Si solo se supone $E\,Y_i=\mu_i(\beta)$ y $\operatorname{Var}Y_i=\phi V(\mu_i)$, las ecuaciones $X^\top W\operatorname{diag}(g'(\mu_i))(y-\mu)=0$ siguen teniendo esperanza cero en el $\beta$ verdadero, su solución $\hat\beta$ no depende de $\phi$, y su covarianza asintótica es $\phi\,(X^\top WX)^{-1}$: la de la Poisson multiplicada por $\phi$.

**Demostración · [Proposición 11.21](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-cuasi).** Sea $\psi(\beta)=X^\top W\operatorname{diag}(g'(\mu_i))(y-\mu)$, la función de estimación. Su esperanza es cero porque $E(y-\mu)=0$, sin usar la distribución. Multiplicar por la constante $1/\phi$ no cambia sus raíces: $\hat\beta$ es el de la Poisson. Por la misma cuenta de la demostración del [Teorema 11.16](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-irls-general), que usa solo la varianza, $\operatorname{Var}\psi=\phi\,X^\top WX$, y la esperanza de menos su derivada es $X^\top WX$ (los términos con $y-\mu$ tienen esperanza cero). El desarrollo de Taylor $0=\psi(\hat\beta)\approx\psi(\beta)-X^\top WX(\hat\beta-\beta)$ da $\hat\beta-\beta\approx(X^\top WX)^{-1}\psi(\beta)$, de covarianza $(X^\top WX)^{-1}\phi X^\top WX(X^\top WX)^{-1}=\phi(X^\top WX)^{-1}$. $\blacksquare$

∎

Robert Wedderburn propuso la **cuasi-verosimilitud** (*quasi-likelihood*) en 1974. Con las visitas, el modelo cuasi-Poisson da los mismos coeficientes y errores estándar multiplicados por $\sqrt{3{,}03}=1{,}742$: el del precio pasa de $0{,}000317$ a $0{,}00055$ y el del área, de $0{,}000476$ a $0{,}00083$. La binomial negativa, ajustada por máxima verosimilitud, da $\hat\alpha=0{,}258$ y $\ell=-2914{,}96$, frente a $-3360{,}35$ de la Poisson; las visitas de `viviendas.py` se generaron justo así, con $\alpha=0{,}25$.

*Diagrama: **La varianza crece más rápido que la media.** Las viviendas ordenadas por su media ajustada $\hat\mu_i$ y divididas en diez grupos de 100. Cada grupo es un punto: la media de sus visitas (de 5,8 a 10,9) en el eje horizontal y su varianza (de 15,8 a 45,2) en el vertical. La recta $\operatorname{Var}=\mu$ de la Poisson queda muy por debajo de todos los puntos; la recta $3{,}03\,\mu$ de la cuasi-Poisson pasa entre ellos, y la curva $\mu+0{,}258\,\mu^2$ de la binomial negativa los sigue mejor.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-8))

> **Laboratorio interactivo: Sobredispersión: simula conteos de visitas con varianza mayor que la media y mira cómo la Poisson subestima los errores estándar frente a la cuasi-Poisson**
>
> Con las medias $\mu_i$ de la Poisson ajustada a las 1000 viviendas, se simulan conteos binomiales negativos con $\operatorname{Var}=\mu+\alpha\mu^2$ (con $\alpha=0$, Poisson pura) y se ajusta la Poisson a cada conjunto simulado con IRLS. Con semilla 2026, por tandas, se juntan hasta 400 ajustes. El histograma es el de la pendiente del precio; encima, la normal que promete la Poisson y la que promete la cuasi-Poisson. La lectura compara la desviación real de las pendientes con los dos errores estándar y da el $\hat\phi$ promedio.
>
> Cada conjunto simulado tiene las 1000 viviendas con sus precios y áreas reales y visitas nuevas. Se ajusta la Poisson con IRLS y se guarda la pendiente del precio, su error estándar de Poisson y el φ de Pearson estimado.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-lab-5

La segunda manera de equivocarse está en la logística y es más sutil: los datos pueden ser demasiado buenos.

**Definición 11.22** (separación). Los datos de una regresión logística tienen **separación completa** (*complete separation*) si existe $b\ne0$ con $x_i^\top b>0$ para todo $y_i=1$ y $x_i^\top b<0$ para todo $y_i=0$: un hiperplano separa los unos de los ceros. Hay **cuasiseparación** (*quasi-complete separation*) si vale con desigualdades no estrictas, con alguna igualdad.

**Proposición 11.23** (con separación completa no hay EMV). Si los datos tienen separación completa con $b$, entonces $\ell(cb)\to0$ cuando $c\to\infty$, mientras que $\ell(\beta)<0$ para todo $\beta$. La log-verosimilitud no alcanza su supremo y el EMV no existe.

**Demostración · [Proposición 11.23](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-sin-emv).** Cada término de [(11.4)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-loglik) es $\log p_i<0$ si $y_i=1$ o $\log(1-p_i)<0$ si $y_i=0$, porque $0<p_i<1$; así que $\ell(\beta)<0$ para todo $\beta$. Con $\beta=cb$, si $y_i=1$ entonces $\eta_i=c\,x_i^\top b\to+\infty$ y $\log p_i\to0$; si $y_i=0$, $\eta_i\to-\infty$ y $\log(1-p_i)\to0$. La suma finita tiende a 0, que es el supremo y no se alcanza. $\blacksquare$

∎

**Ejemplo 11.24** (ocho viviendas). Ocho viviendas con precios 80, 95, 105 y 118 mil, vendidas, y 125, 140, 160 y 190 mil, no vendidas: un precio de corte las separa. Con el precio centrado en 120, Newton-Raphson da pendientes $-0{,}048$; $-0{,}088$; $-0{,}144$; $-0{,}228$; $-0{,}386$; $-0{,}697$; $-1{,}008$; $-1{,}302$; …; $-2{,}449$ en la iteración 12 y $-6{,}16$ en la 25, mientras $\ell$ sube a $-0{,}0004$ y luego a $-9\cdot10^{-10}$. La pendiente crece unas $0{,}29$ por iteración, sin fin. Si se intercambian las etiquetas de las viviendas de 118 y 125 mil, los datos dejan de estar separados y la pendiente converge a $-0{,}132$.

*Diagrama: **Con separación, la curva se vuelve un escalón.** Arriba, las ocho viviendas en $y=1$ (las cuatro baratas) y $y=0$ (las cuatro caras), con las curvas logísticas de las iteraciones 2, 6, 12 y 25, cada vez más empinadas alrededor de 121,5 mil. Abajo, la log-verosimilitud contra la iteración: sube hacia 0 sin tocarlo, y la pendiente $\hat\beta_1$ en el eje de la derecha baja en línea recta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-diagrama-9))

> **Laboratorio interactivo: Separación perfecta: arrastra los puntos hasta que una recta los separe y mira cómo β₁ crece sin límite en cada iteración**
>
> Diez viviendas en una recta de precios, cinco vendidas (arriba) y cinco no (abajo). Arrástralas a la izquierda o a la derecha. Con cada cambio se corren 30 iteraciones de Newton-Raphson y se dibujan la curva final y la tabla de la pendiente por iteración. Mientras haya mezcla, la pendiente se estabiliza en pocas iteraciones; cuando una recta separa los dos grupos, sigue creciendo y la lectura avisa «separación completa: no hay EMV».
>
> Arrastra los puntos de lado a lado con el dedo o el ratón, o elige una vivienda y mueve su precio con el deslizador.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#11-lab-3

Con separación, los errores estándar informados son enormes y la prueba de Wald pierde potencia (el efecto de Hauck y Donner). `statsmodels` avisa de la separación perfecta y R, de probabilidades ajustadas numéricamente 0 o 1. Las salidas son la logística penalizada de David Firth (1993), que siempre tiene solución finita, o juntar categorías. `scikit-learn` nunca la ve: su `LogisticRegression` penaliza por omisión con una norma L2, y sus coeficientes no son los de máxima verosimilitud ni sin separación; la penalización es tema del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) y de [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html).

> **En la práctica.** **Dónde viven la logística y la Poisson.** El **puntaje de crédito** (*credit scoring*) de bancos y financieras es, en su forma clásica, una regresión logística de «incumplió en 12 meses» con variables agrupadas, transformada a puntos con una escala en la que, por ejemplo, cada 20 puntos duplican la ventaja de pagar. La tarificación de seguros de autos usa Poisson para la frecuencia de siniestros, con el logaritmo de la exposición como desplazamiento, y gamma para su monto ([Matemática actuarial](https://aaramirez.github.io/mate-matematica-actuarial/temario.html)). En software: `statsmodels` (`Logit`, `GLM` con sus familias), R (`glm`, `MASS::glm.nb`) y `scikit-learn`, penalizado por omisión y pensado para predecir, no para inferir. La clasificación con logística como predictor está en [Aprendizaje estadístico, cap. 3](https://aaramirez.github.io/aprendizaje-estadistico/03-clasificacion.html).

## Ejercicios

**Ejercicio 11.1** ★☆☆. Con la tabla del Centro (104 vendidas y 135 no; en el resto, 419 y 342), calcula la razón de ventajas, su logaritmo y el error estándar de Woolf $\sqrt{1/a+1/b+1/c+1/d}$. Compara con el coeficiente y el error estándar de la logística con la indicadora del Centro.

**Pista.** $\log\mathrm{OR}=\log(104\cdot342)-\log(135\cdot419)$.

**Solución.** $\mathrm{OR}=35\,568/56\,565=0{,}6288$, $\log\mathrm{OR}=-0{,}4639$ y $\sqrt{1/104+1/135+1/419+1/342}=\sqrt{0{,}02233}=0{,}1494$. Son exactamente el coeficiente $-0{,}4639$ y su error estándar $0{,}1494$: con una sola indicadora, la logística reproduce la tabla de dos por dos.

**Ejercicio 11.2** ★★☆. Demuestra que en una regresión logística con intercepto, el EMV cumple $\sum_i\hat p_i=\sum_iy_i$, y que si además hay una indicadora de grupo, la proporción ajustada media de ese grupo es su proporción observada.

**Pista.** Mira la componente del *score* correspondiente a la columna de unos y a la de la indicadora.

**Solución.** Las ecuaciones de verosimilitud son $X^\top(y-\hat\mu)=0$. La fila de la columna de unos dice $\sum_i(y_i-\hat p_i)=0$. La de la indicadora $d_i$ dice $\sum_id_i(y_i-\hat p_i)=0$, es decir, la suma de $\hat p_i$ en el grupo es la suma de $y_i$ en el grupo; dividiendo por su tamaño, las proporciones coinciden.

**Ejercicio 11.3** ★★☆. Escribe la binomial con $m$ ensayos y proporción $Y/m$ en la forma [(11.8)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-familia). Halla $\theta$, $b(\theta)$, $\phi$ y $V(\mu)$, y verifica la [Proposición 11.14](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-momentos).

**Pista.** Con $\bar Y=Y/m$, la masa es $\binom{m}{m\bar y}p^{m\bar y}(1-p)^{m-m\bar y}$.

**Solución.** $\exp\{m[\bar y\log\frac p{1-p}+\log(1-p)]+\log\binom{m}{m\bar y}\}$, así que $\theta=\operatorname{logit}p$, $b(\theta)=\log(1+e^\theta)$, $\phi=1/m$ y $c=\log\binom m{m\bar y}$. Entonces $E\bar Y=b'(\theta)=e^\theta/(1+e^\theta)=p$ y $\operatorname{Var}\bar Y=\frac1mb''(\theta)=p(1-p)/m$, con $V(\mu)=\mu(1-\mu)$.

**Ejercicio 11.4** ★★☆. Para la regresión de Poisson con enlace log, escribe los pesos y la respuesta de trabajo del IRLS, y demuestra que la hessiana no depende de $y$.

**Pista.** Usa [(11.9)](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#eq:glm11-pesos) con $g(\mu)=\log\mu$ y $V(\mu)=\mu$.

**Solución.** $g'(\mu)=1/\mu$, así que $w_i=1/(\mu_i\cdot\mu_i^{-2})=\mu_i$ y $z_i=\eta_i+(y_i-\mu_i)/\mu_i$. Como $\ell=\sum(y_i\eta_i-e^{\eta_i})+c$, $\nabla\ell=X^\top(y-\mu)$ y $\nabla^2\ell=-\sum e^{\eta_i}x_ix_i^\top=-X^\top WX$, sin $y$.

**Ejercicio 11.5** ★★☆. Con las visitas: la Poisson con el precio solo tiene devianza 3215,94 y la de precio y área, 3024,64. Calcula la razón de verosimilitudes del área. ¿Cambia la conclusión si se tiene en cuenta la sobredispersión $\hat\phi=3{,}03$?

**Pista.** Con sobredispersión, la diferencia de devianzas se divide por $\hat\phi$ y se compara con una $F$ de 1 y 997 grados de libertad, o con la $\chi^2_1$ como aproximación.

**Solución.** $G^2=3215{,}94-3024{,}64=191{,}31$ con 1 grado de libertad: valor p del orden de $10^{-43}$. Dividida por $3{,}03$ da $63{,}1$, todavía con valor p menor que $10^{-14}$. La conclusión no cambia, pero el estadístico es tres veces menor; con un efecto más débil, la Poisson habría dado una significación falsa.

**Ejercicio 11.6** ★★★. Demuestra que con cuasiseparación (las desigualdades de la [Definición 11.22](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html#glm11-separacion) no estrictas, con al menos un $x_i^\top b\ne0$) la log-verosimilitud tampoco tiene máximo.

**Pista.** Descompón $\ell(\beta+cb)$ en los términos con $x_i^\top b\ne0$, que tienden a 0, y los de $x_i^\top b=0$, que no dependen de $c$.

**Solución.** Para cualquier $\beta$, $\ell(\beta+cb)=\sum_{x_i^\top b\ne0}\ell_i(\beta+cb)+\sum_{x_i^\top b=0}\ell_i(\beta)$. En el primer grupo, si $x_i^\top b>0$ entonces $y_i=1$ y $\log\sigma(\eta_i+c\,x_i^\top b)$ es estrictamente creciente en $c$; si $x_i^\top b<0$, $y_i=0$ y $\log(1-\sigma(\eta_i+c\,x_i^\top b))$ también lo es. El segundo grupo no cambia. Como el primer grupo no es vacío, $\ell(\beta+cb)>\ell(\beta)$ para todo $c>0$: ningún $\beta$ es un máximo. Las probabilidades de los puntos del borde convergen a un valor intermedio, pero las coordenadas de $\hat\beta$ en la dirección $b$ se van a infinito.

**Ejercicio 11.7** ★★★. Demuestra que en un GLM con enlace canónico el *score* es $\frac1\phi X^\top(y-\mu)$, de modo que $X^\top y$ es un estadístico suficiente para $\beta$ cuando $\phi$ es conocido.

**Pista.** Con $\theta_i=x_i^\top\beta$, la log-verosimilitud es $\frac1\phi\bigl(\beta^\top X^\top y-\sum b(x_i^\top\beta)\bigr)+\sum c(y_i,\phi)$.

**Solución.** Derivando, $\nabla\ell=\frac1\phi\bigl(X^\top y-\sum_ib'(x_i^\top\beta)x_i\bigr)=\frac1\phi X^\top(y-\mu)$. La densidad conjunta es $\exp\{\frac1\phi\beta^\top(X^\top y)-\frac1\phi\sum b(x_i^\top\beta)\}\cdot h(y)$ con $h(y)=\exp\sum c(y_i,\phi)$; por el criterio de factorización ([Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html)), $X^\top y$ es suficiente. Por eso con el enlace canónico las ecuaciones de verosimilitud igualan $X^\top y$ con su esperanza.

## Con la IA

### Prompt para la IA: ¿Qué GLM uso?

```
Dame ocho respuestas de datos reales (reclamos por póliza al año, días hasta la venta, si un cliente renueva, proporción de semillas que germinan de 50, monto de un siniestro, número de defectos por lote con lotes de tamaño distinto, nota de 0 a 20, cantidad de goles). Para cada una, yo diré la distribución, el enlace y si hace falta un desplazamiento. Corrígeme y dime qué diagnóstico revisarías después de ajustar.
```

### Prompt para la IA: Revisa mi derivación del IRLS

```
Te voy a pasar mi derivación del IRLS para un GLM con enlace no canónico, por ejemplo la Bernoulli con probit. Revisa dónde uso la regla de la cadena, si confundo la información observada con la esperada y si mis pesos y mi respuesta de trabajo son los correctos. Señala el primer error sin darme la derivación completa.
```

## La idea clave

Una respuesta binaria o de conteo no cabe en el modelo lineal normal, pero su media sí cabe en uno lineal después de una transformación: el logit de la probabilidad de venta, el logaritmo de las visitas esperadas. Los coeficientes se leen como razones de ventajas o de tasas, y se estiman por máxima verosimilitud con el IRLS, que es Newton-Raphson escrito como una cadena de mínimos cuadrados ponderados. La familia exponencial hace que la normal, la logística y la Poisson compartan algoritmo, pruebas y devianza; la sobredispersión y la separación recuerdan que el modelo sigue siendo un supuesto. **Un GLM es un modelo lineal para una transformación de la media, ajustado por máxima verosimilitud.**

## Pruébate

### Pruébate

- **Si $p_1=0{,}2$ y $p_0=0{,}1$, ¿cuánto valen RR y OR?**
  Respuesta: RR = 2 y OR = $(0{,}25)/(0{,}111)=2{,}25$; la razón de ventajas se aleja más de 1.
- **¿Qué significa $e^{\beta_j}$ en una regresión logística?**
  Respuesta: La razón de ventajas por una unidad más de $x_j$, con las demás variables fijas.
- **¿Por qué en la logística el *scoring* de Fisher y Newton-Raphson son el mismo algoritmo?**
  Respuesta: Porque el logit es el enlace canónico de la Bernoulli y la hessiana $-X^\top WX$ no depende de $y$.
- **¿Qué peso le da el IRLS a una vivienda con $\hat p_i=0{,}98$?**
  Respuesta: $0{,}98\cdot0{,}02=0{,}0196$, muy poco: un 1 allí casi no informa.
- **¿Qué cambia y qué no en el modelo cuasi-Poisson frente a la Poisson?**
  Respuesta: Los coeficientes son los mismos; los errores estándar se multiplican por $\sqrt{\hat\phi}$.
- **¿Qué le pasa al IRLS con separación completa?**
  Respuesta: Un coeficiente crece sin límite en cada iteración y la log-verosimilitud se acerca a 0 sin alcanzarlo: no hay EMV.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de Hosmer y Lemeshow y por qué se critica que dependa del número de grupos?
   Pista: busca «Hosmer-Lemeshow test number of groups criticism».
2. ¿Cómo funciona la logística penalizada de Firth y por qué su penalización equivale a la a priori de Jeffreys?
   Pista: busca «Firth 1993 bias reduction Jeffreys invariant prior».
3. ¿Qué son los modelos con exceso de ceros (*zero-inflated*) y los de valla (*hurdle*) para conteos?
   Pista: busca «zero-inflated Poisson hurdle model».

## Para saber más

### Para saber más

- [Logistic regression](https://en.wikipedia.org/wiki/Logistic_regression) · el modelo, su historia y su estimación, en inglés
- [Generalized linear model](https://en.wikipedia.org/wiki/Generalized_linear_model) · el modelo de Nelder y Wedderburn, los enlaces y el IRLS, en inglés
- [Odds ratio](https://en.wikipedia.org/wiki/Odds_ratio) · la razón de ventajas y su relación con el riesgo relativo, en inglés
- [Separation (statistics)](https://en.wikipedia.org/wiki/Separation_%28statistics%29) · la separación completa y la cuasiseparación, en inglés
- [Generalized Linear Models en statsmodels](https://www.statsmodels.org/stable/glm.html) · familias, enlaces y resultados del GLM en Python, en inglés
- [sklearn LogisticRegression](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html) · la logística penalizada por omisión de scikit-learn, en inglés

---

# Modelos de efectos aleatorios y componentes de la varianza

*Los seis barrios de la ciudad no son los únicos que habrá: mañana la inmobiliaria venderá en otros. Si el barrio es una muestra de muchos posibles, su efecto deja de ser un parámetro fijo y se vuelve una variable aleatoria con su propia varianza. Este capítulo separa la varianza del precio en una parte **entre barrios** y otra **dentro de ellos**, define la **correlación intraclase**, estima las dos componentes por el **método del análisis de la varianza**, por **máxima verosimilitud** y por **REML**, junta efectos fijos y aleatorios en el **modelo mixto** y demuestra que el mejor predictor del efecto de un barrio **se encoge hacia la media**: los barrios con pocas ventas toman prestada información de los demás.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) el barrio entró al modelo con cinco indicadoras y Los Pinos de referencia: seis efectos fijos, uno por barrio, estimados cada uno con sus propias ventas. Este capítulo mira el barrio de otra manera. En lugar de seis números desconocidos, el efecto de un barrio es una extracción de una población de barrios, normal con media cero y varianza $\sigma_a^2$. La pregunta cambia de «¿cuánto vale el Centro?» a «¿cuánto varían los barrios?», y la respuesta cambia lo que se estima de cada barrio. Usa la normal multivariante de [Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html), los mínimos cuadrados generalizados y el teorema de Aitken del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) y la versión geométrica de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).

## Efectos fijos frente a aleatorios: barrios elegidos o barrios al azar

> **Imagínalo así.** Una aplicación de restaurantes muestra dos con nota perfecta: uno con 2 reseñas de 5 estrellas y otro con 300 reseñas que promedian 4,6. ¿Cuál es mejor? Casi nadie apuesta por el de 2 reseñas: con tan pocas, la nota dice tanto de la suerte como del restaurante, y lo razonable es acercarla al promedio de todos los restaurantes. El de 300 reseñas ya habló por sí mismo. Un efecto aleatorio hace esa cuenta con precisión: acerca más a la media a quien tiene menos datos.

**Observación 12.1** (Las viviendas). Las 1000 ventas de la inmobiliaria, entre 2023 y 2024, en seis barrios: Centro (239), El Parque (203), Los Pinos (180), La Colina (179), San Rafael (130) y El Puerto (69). Son ficticias y las genera `viviendas.py` con semilla 2026 ([cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html)). La respuesta es el logaritmo del precio (en miles de dólares); las covariables, el área, las habitaciones y la edad.

Un factor tiene **efectos fijos** (*fixed effects*) si sus niveles son los que interesan y no se pretende hablar de otros: los seis barrios como seis tratamientos de un experimento, o dos versiones de un anuncio. Tiene **efectos aleatorios** (*random effects*) si sus niveles se ven como una muestra de una población de niveles y la pregunta es sobre esa población: los barrios de esta ciudad entre todos los barrios en que la inmobiliaria podría vender, las escuelas de un estudio entre todas las escuelas del país, los médicos de un ensayo multicéntrico.

La distinción no está en los datos sino en la pregunta y en el diseño. Dos consecuencias prácticas la deciden casi siempre: con efectos aleatorios se puede predecir para un barrio que no está en los datos (con el efecto medio y la varianza $\sigma_a^2$), y los barrios con pocas ventas se estiman mejor, con el predictor que se encoge de la última sección. El precio es un supuesto: los efectos deben parecerse a extracciones independientes de una normal, y ser independientes de las covariables. Con solo seis barrios, además, la varianza entre barrios se estima con muy poca precisión, como si se estimara una varianza con seis datos.

*Diagrama: **¿Efectos fijos o aleatorios?** Un árbol de decisión. ¿Interesan estos niveles en sí mismos, y no otros (tratamientos de un experimento, las dos versiones de un anuncio)? Efectos fijos. ¿Los niveles son una muestra de una población más grande y se quiere hablar de ella o predecir para niveles nuevos? Candidatos a aleatorios. ¿Hay al menos cinco o seis niveles? Si no, la varianza entre niveles casi no se puede estimar: fijos. ¿El efecto de grupo puede estar correlacionado con las covariables (los barrios caros tienen viviendas más grandes)? Si sí, los aleatorios sesgan las pendientes: fijos, o un modelo que agregue las medias de grupo de las covariables. Si no, efectos aleatorios, con encogimiento y predicción para grupos nuevos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-1))

## El modelo de un factor aleatorio y la correlación intraclase

**Definición 12.2** (modelo de un factor aleatorio). Con $k$ grupos y $n_i$ observaciones en el grupo $i$, $N=\sum n_i$, el **modelo de un factor aleatorio** (*one-way random effects model*) es

$$
y_{ij}=\mu+a_i+\varepsilon_{ij},\qquad a_i\sim N(0,\sigma_a^2),\quad\varepsilon_{ij}\sim N(0,\sigma^2),\tag{12.1}
$$

con todos los $a_i$ y $\varepsilon_{ij}$ independientes. Los parámetros son $\mu$ y las **componentes de la varianza** (*variance components*) $\sigma_a^2$ y $\sigma^2$.

En el modelo de efectos fijos, $y_{ij}=\mu+\alpha_i+\varepsilon_{ij}$ con $\alpha_i$ constantes, hay $k+1$ parámetros de media; aquí hay uno solo, más una varianza. Un contraejemplo de lo que el modelo permite: no hay una restricción $\sum a_i=0$; los $a_i$ observados no suman cero, y su media es una variable aleatoria.

*Diagrama: **Dos niveles de azar.** Arriba, la media de la ciudad $\mu$. En el medio, seis barrios: cada uno recibe un efecto $a_i$ sacado de una campana $N(0,\sigma_a^2)$, dibujada con los seis efectos como puntos sobre ella. Abajo, las viviendas de cada barrio, cada una con su propio ruido $\varepsilon_{ij}$ de una campana $N(0,\sigma^2)$ alrededor de $\mu+a_i$. Dos viviendas del mismo barrio comparten $a_i$; dos de barrios distintos no comparten nada.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-2))

**Proposición 12.3** (la covarianza del modelo de un factor aleatorio). En [(12.1)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-modelo), $\operatorname{Var}y_{ij}=\sigma_a^2+\sigma^2$, $\operatorname{Cov}(y_{ij},y_{ij'})=\sigma_a^2$ si $j\ne j'$ y $\operatorname{Cov}(y_{ij},y_{i'j'})=0$ si $i\ne i'$. En forma matricial, $y\sim N(\mu\mathbf 1,V)$ con $V$ diagonal por bloques y bloques $V_i=\sigma^2I_{n_i}+\sigma_a^2J_{n_i}$, donde $J$ es la matriz de unos. La correlación entre dos observaciones del mismo grupo es la **correlación intraclase** (*intraclass correlation*, ICC):

$$
\rho=\frac{\sigma_a^2}{\sigma_a^2+\sigma^2}.\tag{12.2}
$$

**Demostración · [Proposición 12.3](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#glm12-cov).** Por la independencia, $\operatorname{Var}(a_i+\varepsilon_{ij})=\sigma_a^2+\sigma^2$. Para $j\ne j'$, $\operatorname{Cov}(a_i+\varepsilon_{ij},a_i+\varepsilon_{ij'})=\operatorname{Var}a_i+0+0+0=\sigma_a^2$, porque los demás pares son independientes. Con $i\ne i'$ no hay término común y la covarianza es cero. Así, el bloque del grupo $i$ tiene $\sigma_a^2+\sigma^2$ en la diagonal y $\sigma_a^2$ fuera, que es $\sigma^2I+\sigma_a^2J$. El vector $y$ es una transformación lineal del vector normal de los $a_i$ y $\varepsilon_{ij}$, así que es normal multivariante ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). La correlación es la covarianza dividida por el producto de las desviaciones, $\sigma_a^2/(\sigma_a^2+\sigma^2)$. $\blacksquare$

∎

Esa estructura, con la misma varianza en la diagonal y la misma covarianza fuera, se llama **simetría compuesta** (*compound symmetry*). La ICC también es la fracción de la varianza total que se debe al grupo: con $\rho=0$ los barrios no importan; con $\rho$ cerca de 1, conocer el barrio casi dice el precio.

*Diagrama: **La matriz de covarianza por bloques.** Una matriz de $7\times7$ para siete viviendas: tres del barrio 1, dos del barrio 2 y dos del barrio 3. La diagonal, en el color más fuerte, vale $\sigma_a^2+\sigma^2$; dentro de cada bloque, fuera de la diagonal, $\sigma_a^2$ en un color más suave; fuera de los bloques, ceros en blanco. A la derecha, la misma matriz dividida por $\sigma_a^2+\sigma^2$: unos en la diagonal y $\rho$ en los bloques.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-3))

Las observaciones de un grupo no aportan información independiente. La media de un grupo tiene varianza $\operatorname{Var}\bar y_{i\cdot}=\sigma_a^2+\sigma^2/n_i$, que no baja de $\sigma_a^2$ por más ventas que haya: el barrio entero es una sola extracción de $a_i$. Si se estima la media de la ciudad con $n$ viviendas tomadas en grupos de $m$, la varianza crece por el **efecto de diseño** (*design effect*) $1+(m-1)\rho$ respecto de $n$ viviendas independientes; con $\rho=0{,}13$ y grupos de 167 ventas, el factor es 22,6.

> **Laboratorio interactivo: La correlación intraclase: mueve la proporción de varianza entre barrios y mira cómo la nube de pares de viviendas del mismo barrio se aprieta sobre la diagonal**
>
> Se simulan con semilla 2026 muchos barrios con dos viviendas cada uno, con varianza total 1 repartida en $\rho$ entre barrios y $1-\rho$ dentro. Cada barrio es un punto: la primera vivienda en el eje horizontal y la segunda en el vertical. Mueve $\rho$ y el número de barrios. La lectura compara la correlación de la nube (calculada con los dos órdenes de cada par, como pide una correlación intraclase) con la $\rho$ verdadera.
>
> Cada punto es un barrio con dos viviendas: y₁ = a + ε₁ y y₂ = a + ε₂, con Var a = ρ y Var ε = 1 − ρ. El efecto común a empuja los dos valores en la misma dirección.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-lab-3

## Estimar componentes de la varianza: el método del análisis de la varianza

La tabla del análisis de la varianza de un factor tiene las mismas sumas de cuadrados con efectos fijos o aleatorios: la suma de cuadrados entre grupos (SCA), $\sum_in_i(\bar y_{i\cdot}-\bar y_{\cdot\cdot})^2$ con $k-1$ grados de libertad, y la de los errores dentro de ellos (SCE), $\sum_{i,j}(y_{ij}-\bar y_{i\cdot})^2$ con $N-k$. Sus cuadrados medios (CMA y CME) las dividen por los grados de libertad, y lo que cambia es lo que estiman.

**Teorema 12.4** (esperanza de los cuadrados medios). En el modelo [(12.1)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-modelo), con $\text{CMA}=\text{SCA}/(k-1)$ y $\text{CME}=\text{SCE}/(N-k)$,

$$
E\,\text{CME}=\sigma^2,\qquad E\,\text{CMA}=\sigma^2+n_0\,\sigma_a^2,\qquad n_0=\frac{1}{k-1}\Bigl(N-\frac{\sum_in_i^2}{N}\Bigr).\tag{12.3}
$$

Con grupos iguales, $n_i=n$, se tiene $n_0=n$.

La idea: dentro de un grupo, $a_i$ se cancela y queda el ruido; entre grupos, cada media trae su $a_i$ y un ruido promediado, y la suma ponderada de cuadrados se calcula con la fórmula de la varianza de una media ponderada.

**Demostración · [Teorema 12.4](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#glm12-ecm).** **Dentro.** $y_{ij}-\bar y_{i\cdot}=\varepsilon_{ij}-\bar\varepsilon_{i\cdot}$, porque $\mu+a_i$ se cancela. Para $n_i$ normales independientes de varianza $\sigma^2$, $E\sum_j(\varepsilon_{ij}-\bar\varepsilon_{i\cdot})^2=(n_i-1)\sigma^2$; sumando en $i$, $E\,\text{SCE}=(N-k)\sigma^2$.

**Entre.** Sea $u_i=\bar y_{i\cdot}=\mu+a_i+\bar\varepsilon_{i\cdot}$. Las $u_i$ son independientes, con media $\mu$ y varianza $v_i=\sigma_a^2+\sigma^2/n_i$, y $\bar y_{\cdot\cdot}=\bar u=\sum_in_iu_i/N$. Desarrollando el cuadrado, $\text{SCA}=\sum_in_iu_i^2-N\bar u^2$. Como $E\,u_i^2=v_i+\mu^2$ y $E\,\bar u^2=\operatorname{Var}\bar u+\mu^2=\sum_in_i^2v_i/N^2+\mu^2$,

$$
E\,\text{SCA}=\sum_in_iv_i-\frac{\sum_in_i^2v_i}{N}=\sum_iv_in_i\Bigl(1-\frac{n_i}N\Bigr).
$$

Con $v_i=\sigma_a^2+\sigma^2/n_i$: el término de $\sigma_a^2$ es $\sigma_a^2\bigl(N-\sum n_i^2/N\bigr)$ y el de $\sigma^2$ es $\sigma^2\sum_i(1-n_i/N)=\sigma^2(k-1)$. Dividiendo por $k-1$ sale [(12.3)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-ecm). Si $n_i=n$, $N=kn$ y $n_0=(kn-kn^2/(kn))/(k-1)=n$. $\blacksquare$

∎

Igualar los cuadrados medios observados a sus esperanzas da los **estimadores del análisis de la varianza** (*ANOVA estimators*), insesgados:

$$
\hat\sigma^2=\text{CME},\qquad\hat\sigma_a^2=\frac{\text{CMA}-\text{CME}}{n_0}.\tag{12.4}
$$

**Ejemplo 12.5** (el logaritmo del precio, sin covariables). Con el logaritmo del precio y solo el barrio, las medias de los seis barrios van de $4{,}596$ (El Puerto) a $5{,}047$ (Centro), con media general $4{,}903$. Las sumas de cuadrados son $\text{SCA}=16{,}284$ con 5 grados de libertad (la misma suma secuencial del barrio del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)) y $\text{SCE}=126{,}997$ con 994; los cuadrados medios, $3{,}2569$ y $0{,}12776$. Como $\sum n_i^2=184\,432$, $n_0=(1000-184{,}432)/5=163{,}11$. Entonces $\hat\sigma_a^2=(3{,}2569-0{,}12776)/163{,}11=0{,}01918$ y $\hat\rho=0{,}01918/(0{,}01918+0{,}12776)=0{,}131$: sin covariables, el barrio explica un 13 % de la varianza del logaritmo del precio.

*Diagrama: **La tabla del análisis de la varianza con sus esperanzas.** Cuatro columnas: fuente, grados de libertad, cuadrado medio y su esperanza. Fila «entre barrios»: 5, $3{,}2569$, $\sigma^2+n_0\sigma_a^2$ con $n_0=163{,}11$. Fila «dentro»: 994, $0{,}12776$, $\sigma^2$. Debajo, el despeje: $\hat\sigma^2=0{,}12776$ y $\hat\sigma_a^2=(3{,}2569-0{,}12776)/163{,}11=0{,}01918$. Al costado, en gris, lo que la misma tabla diría con efectos fijos: $E\,\text{CMA}=\sigma^2+\sum n_i\alpha_i^2/(k-1)$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-4))

La prueba F de $H_0:\sigma_a^2=0$ usa el mismo cociente que con efectos fijos: bajo $H_0$, $F=\text{CMA}/\text{CME}\sim F_{k-1,N-k}$. Aquí $F=25{,}49$ con 5 y 994 grados de libertad: los barrios varían. Pero el estimador [(12.4)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-anova) tiene un defecto que el de efectos fijos no tiene: puede salir negativo.

**Proposición 12.6** (la probabilidad de una componente negativa). Con grupos iguales de tamaño $n$ y $\gamma=\sigma_a^2/\sigma^2$, la probabilidad de que $\hat\sigma_a^2<0$ es

$$
P\Bigl(F_{k-1,\,k(n-1)}<\frac{1}{1+n\gamma}\Bigr).\tag{12.5}
$$

**Demostración · [Proposición 12.6](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#glm12-negativo).** Con grupos iguales, las medias $\bar y_{i\cdot}$ son normales independientes de varianza $\sigma_a^2+\sigma^2/n$, y $\text{SCA}=n\sum_i(\bar y_{i\cdot}-\bar y_{\cdot\cdot})^2$; por el teorema de Fisher, $\text{SCA}/(\sigma^2+n\sigma_a^2)\sim\chi^2_{k-1}$. Además $\text{SCE}/\sigma^2\sim\chi^2_{k(n-1)}$, y las dos son independientes, porque $\text{SCE}$ depende solo de las desviaciones dentro de los grupos, independientes de las medias en cada grupo, y de los $a_i$. Así $\dfrac{\text{CMA}/(\sigma^2+n\sigma_a^2)}{\text{CME}/\sigma^2}=\dfrac{\text{CMA}}{\text{CME}}\cdot\dfrac{1}{1+n\gamma}\sim F_{k-1,k(n-1)}$. Por [(12.4)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-anova), $\hat\sigma_a^2<0$ si y solo si $\text{CMA}<\text{CME}$, es decir, si ese cociente $F$ es menor que $1/(1+n\gamma)$. $\blacksquare$

∎

Con seis barrios de 5 ventas y $\gamma=0{,}05$, la probabilidad es $P(F_{5,24}<0{,}8)=0{,}44$: casi la mitad de las veces el método da una varianza negativa. Con $\gamma=0$ es $P(F_{5,24}<1)$, más de la mitad. Truncar en cero arregla el signo pero rompe la insesgadez.

*Diagrama: **Cuándo sale negativa.** La probabilidad [(12.5)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-negativo) en el eje vertical contra la razón $\gamma=\sigma_a^2/\sigma^2$ en el horizontal, de 0 a 1, para seis barrios y tres tamaños: 5, 20 y 100 ventas por barrio. Las tres curvas empiezan entre $0{,}56$ y $0{,}58$ en $\gamma=0$ y bajan; la de 5 ventas sigue arriba de $0{,}2$ hasta $\gamma=0{,}2$, la de 100 ya está en $0{,}025$ en $\gamma=0{,}05$. Un punto marca seis barrios de 5 ventas con $\gamma=0{,}05$: $0{,}44$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-10))

> **Laboratorio interactivo: Un contraejemplo del método del análisis de la varianza: con poca varianza entre barrios, mira la componente estimada salir negativa en muchas simulaciones y cómo la verosimilitud restringida la deja en cero**
>
> Elige el número de barrios $k$, las ventas por barrio $n$ y la razón $\gamma=\sigma_a^2/\sigma^2$. Con semilla 2026 y por tandas se simulan 4000 ciudades con grupos iguales; el histograma es el de $\hat\sigma_a^2/\sigma^2$ por el método del análisis de la varianza, con los valores negativos en otro color. La lectura compara la proporción simulada de negativos con la exacta [(12.5)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-negativo), y la media del estimador del análisis de la varianza (insesgado) con la de la verosimilitud restringida de la sección siguiente, que en este diseño es el mismo estimador truncado en cero.
>
> Cada ciudad simulada tiene k barrios de n ventas, con σ² = 1 y σₐ² = γ. La barra roja de la izquierda del cero son las ciudades en que el método da una varianza negativa; REML las pone todas en cero.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-lab-4

## Máxima verosimilitud y máxima verosimilitud restringida (REML)

Como $y\sim N(X\beta,V(\theta))$ con $\theta=(\sigma_a^2,\sigma^2)$, la log-verosimilitud es

$$
\ell(\beta,\theta)=-\tfrac12\log|V(\theta)|-\tfrac12(y-X\beta)^\top V(\theta)^{-1}(y-X\beta)-\tfrac n2\log2\pi.\tag{12.6}
$$

Para $\theta$ fijo, el máximo en $\beta$ es el estimador de mínimos cuadrados generalizados $\hat\beta(\theta)=(X^\top V^{-1}X)^{-1}X^\top V^{-1}y$ del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html); sustituido, queda una función de $\theta$ que se maximiza numéricamente. El **estimador de máxima verosimilitud** (*maximum likelihood*, ML) de las componentes nunca es negativo, porque se busca en $\sigma_a^2\ge0$, pero está sesgado hacia abajo por la misma razón por la que $\hat\sigma^2_{\text{MV}}=\text{SCE}/n$ lo está en el modelo lineal: no descuenta los grados de libertad que se gastan en estimar $\beta$.

La **máxima verosimilitud restringida** (*restricted maximum likelihood*, REML), de H. Desmond Patterson y Robin Thompson (1971), los descuenta: maximiza la verosimilitud de la parte de $y$ que no depende de $\beta$. El caso más simple ya muestra la idea.

**Proposición 12.7** (REML en el modelo lineal es SCE/(n − p)). Sea $Y\sim N(X\beta,\sigma^2I_n)$ con $X$ de rango $p$, y sea $Q$ una matriz de $n\times(n-p)$ cuyas columnas son una base ortonormal de $\operatorname{col}(X)^\perp$. Entonces $Q^\top Y\sim N(0,\sigma^2I_{n-p})$, su distribución no depende de $\beta$, el máximo de su verosimilitud en $\sigma^2$ es $\text{SCE}/(n-p)$, y el resultado no depende de la base $Q$ elegida.

**Demostración · [Proposición 12.7](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#glm12-reml-simple).** Como $Q^\top X=0$, $Q^\top Y=Q^\top\varepsilon$, normal con media 0 y covarianza $\sigma^2Q^\top Q=\sigma^2I_{n-p}$. Su log-verosimilitud es $-\frac{n-p}2\log\sigma^2-\frac1{2\sigma^2}\|Q^\top Y\|^2$ más una constante. Como $QQ^\top$ es la proyección sobre $\operatorname{col}(X)^\perp$, es decir, $I-H$, se tiene $\|Q^\top Y\|^2=Y^\top QQ^\top Y=\|(I-H)Y\|^2=\text{SCE}$. Derivando, el máximo está en $\sigma^2=\text{SCE}/(n-p)$. Otra base ortonormal es $\tilde Q=QR$ con $R$ ortogonal de $(n-p)\times(n-p)$, y $\tilde Q\tilde Q^\top=QQ^\top$: la verosimilitud es la misma. $\blacksquare$

∎

Las $n-p$ coordenadas $Q^\top Y$ son los **contrastes del error** (*error contrasts*): combinaciones lineales con esperanza cero para todo $\beta$. Son las coordenadas normales independientes del residuo de la versión geométrica de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html). En el modelo general se hace lo mismo con $V(\theta)$ en lugar de $\sigma^2I$.

**Teorema 12.8** (la verosimilitud restringida). Si $y\sim N(X\beta,V(\theta))$ con $X$ de rango $p$, y $K$ es de $n\times(n-p)$ de rango $n-p$ con $K^\top X=0$, la log-verosimilitud de $K^\top y$ es, salvo una constante que no depende de $\theta$ ni de la $K$ elegida,

$$
\ell_R(\theta)=-\tfrac12\log|V|-\tfrac12\log|X^\top V^{-1}X|-\tfrac12\bigl(y-X\hat\beta(\theta)\bigr)^\top V^{-1}\bigl(y-X\hat\beta(\theta)\bigr).\tag{12.7}
$$

Se enuncia con su idea: $K^\top y\sim N(0,K^\top VK)$ no tiene $\beta$, y un cálculo de determinantes y de la identidad $K(K^\top VK)^{-1}K^\top=V^{-1}-V^{-1}X(X^\top V^{-1}X)^{-1}X^\top V^{-1}$ lleva a [(12.7)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-reml). La demostración está en el artículo de David Harville de 1977 sobre la estimación de componentes de la varianza. Comparada con [(12.6)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-ml) en $\hat\beta(\theta)$, la única diferencia es el término $-\frac12\log|X^\top V^{-1}X|$, que penaliza a los $\theta$ con los que $\beta$ se estima con poca precisión. En el diseño de un factor con grupos iguales, el REML coincide con el estimador del análisis de la varianza cuando este es positivo, y da $\hat\sigma_a^2=0$ cuando es negativo.

*Diagrama: **Lo que mira REML.** El espacio de las observaciones dibujado como un plano horizontal, $\operatorname{col}(X)$, y una recta perpendicular, su complemento ortogonal (en el dibujo, de dimensión 1; en los datos, de dimensión $n-p=996$). El vector $y$ se descompone en su sombra $Hy$ sobre el plano, que lleva la información de $\beta$, y su parte perpendicular $(I-H)y$, que no depende de $\beta$. ML usa las dos partes y gasta la perpendicular en ajustar $\beta$; REML usa solo la perpendicular, los contrastes del error $K^\top y$, para estimar las varianzas.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-6))

**Ejemplo 12.9** (las componentes con covariables). Con $\log(\text{precio})$ contra área, habitaciones y edad, y un intercepto aleatorio por barrio, REML da $\hat\sigma_a^2=0{,}0239$ y $\hat\sigma^2=0{,}0315$, con correlación intraclase $0{,}431$; ML da $0{,}0198$ y $0{,}0314$, con $0{,}387$. La varianza dentro de los barrios es la misma con los dos métodos, porque la estiman 1000 ventas; la de entre barrios cambia un 17 %, porque la estiman seis barrios y ML no descuenta el grado de libertad que se gasta en la media general: $0{,}0239\cdot\tfrac56=0{,}0199$. Con las covariables, la varianza dentro de los barrios bajó de $0{,}128$ a $0{,}0315$ y la entre barrios casi no cambió; por eso la ICC sube de $0{,}13$ a $0{,}43$: entre dos viviendas comparables del mismo barrio, casi la mitad de la varianza que queda es del barrio.

*Diagrama: **Seis barrios estiman mal una varianza.** La log-verosimilitud de perfil de $\sigma_a^2$, menos su máximo, para REML (azul) y ML (gris), con $\sigma_a^2$ de 0 a 0,2 en el eje horizontal. Las dos curvas son anchas y asimétricas, con el máximo en $0{,}0239$ y $0{,}0198$. Una recta horizontal en $-1{,}92$ marca el intervalo de perfil aproximado del 95 %: para REML va de $0{,}0085$ a $0{,}114$, un factor de 13 entre los extremos. Las 1000 ventas no ayudan: la información sobre $\sigma_a^2$ la ponen los seis barrios.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-7))

Con solo seis barrios, la varianza entre barrios se estima mal, y hay que decirlo cada vez que se informe. El error estándar que da `statsmodels` para $\hat\sigma_a^2$, $0{,}086$, es más grande que la estimación misma y no sirve para un intervalo: la verosimilitud de una varianza con pocos grupos está lejos de ser una parábola. La prueba de $H_0:\sigma_a^2=0$ por razón de verosimilitudes tiene la nula en la frontera del espacio de parámetros, y su distribución límite es la mezcla $\tfrac12\chi^2_0+\tfrac12\chi^2_1$ de [Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), no la $\chi^2_1$.

## Modelos mixtos: efectos fijos y aleatorios juntos

**Definición 12.10** (modelo lineal mixto). Un **modelo lineal mixto** (*linear mixed model*) es

$$
y=X\beta+Zu+\varepsilon,\qquad u\sim N(0,G),\quad\varepsilon\sim N(0,R),\quad u\text{ y }\varepsilon\text{ independientes},\tag{12.8}
$$

con $X$ la matriz de diseño de los efectos fijos $\beta$ y $Z$ la de los efectos aleatorios $u$. Entonces $y\sim N(X\beta,V)$ con $V=ZGZ^\top+R$.

El modelo de un factor es el caso $X=\mathbf 1$, $Z$ la matriz de indicadoras de los grupos, $G=\sigma_a^2I_k$ y $R=\sigma^2I_N$; $ZZ^\top$ es la matriz por bloques de unos. Agregar covariables es agregar columnas a $X$; agregar una **pendiente aleatoria** (*random slope*), como un efecto del área distinto en cada barrio, es agregar a $Z$ las columnas del área por las indicadoras, con su propia varianza y su covarianza con el intercepto. En la notación de R, `log(precio) ~ area + habitaciones + edad + (1 | barrio)` es el intercepto aleatorio, y `(1 + area | barrio)` agrega la pendiente. Con las viviendas no hace falta: la interacción área × barrio del [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) dio $F=0{,}334$, rectas paralelas.

**Ejemplo 12.11** (los coeficientes fijos del modelo mixto). Con REML, la parte fija es $4{,}1136$ (EE $0{,}066$) para el intercepto, $0{,}007164$ (EE $0{,}00026$) por metro cuadrado, $0{,}0231$ (EE $0{,}0086$) por habitación y $-0{,}00458$ (EE $0{,}00036$) por año de edad. Las pendientes son casi las del modelo de referencia con el barrio fijo ($0{,}007162$, $0{,}0232$ y $-0{,}0046$), porque las covariables están casi incorrelacionadas con el barrio. El intercepto cambia de significado y de precisión: en el modelo fijo, $4{,}0750$ con EE $0{,}023$ es el de Los Pinos; aquí, $4{,}1136$ con EE $0{,}066$ es el de un barrio típico de la población de barrios, y su error es tres veces mayor porque incluye la incertidumbre de haber visto solo seis.

*Diagrama: **Rectas paralelas con interceptos aleatorios.** El logaritmo del precio contra el área, de 40 a 300 m², para una vivienda de 3 habitaciones y 20 años. Una recta gruesa, la de la población: $4{,}1136+0{,}007164\,\text{área}+\dots$. Seis rectas finas paralelas, una por barrio, desplazadas por su predicción (el BLUP de la sección siguiente): el Centro $0{,}221$ arriba, El Puerto $-0{,}188$ abajo, las demás en medio.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-8))

Para $\theta$ conocido, Charles Henderson mostró en los años cincuenta que $\hat\beta$ y $\hat u$ salen juntos de las **ecuaciones del modelo mixto** (*mixed model equations*):

$$
\begin{pmatrix}X^\top R^{-1}X & X^\top R^{-1}Z\\ Z^\top R^{-1}X & Z^\top R^{-1}Z+G^{-1}\end{pmatrix}\begin{pmatrix}\hat\beta\\ \hat u\end{pmatrix}=\begin{pmatrix}X^\top R^{-1}y\\ Z^\top R^{-1}y\end{pmatrix},\tag{12.9}
$$

cuya solución en $\beta$ es el estimador de mínimos cuadrados generalizados y en $u$, el predictor de la sección siguiente. Son las ecuaciones normales de un modelo con $u$ como si fuera fijo, más $G^{-1}$ en el bloque de $u$: una penalización como la de ridge del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html), que tira de $\hat u$ hacia cero. Cuando $\theta$ se estima, el *software* pone $\hat\theta$ (REML, casi siempre) y resuelve. Los errores estándar de $\hat\beta$ no cuentan entonces la incertidumbre de $\hat\theta$; con pocos grupos, las pruebas usan correcciones de los grados de libertad como la de Kenward y Roger.

## El estimador que se encoge hacia la media: los BLUP

¿Cuánto vale el efecto de El Puerto? Con efectos fijos, la respuesta es la diferencia entre su media y la general. Con efectos aleatorios, $a_i$ no es un parámetro sino una variable aleatoria no observada, y lo que se busca es **predecirla** a partir de los datos.

**Teorema 12.12** (el mejor predictor del efecto de un grupo). En el modelo [(12.1)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-modelo) con $\mu$, $\sigma_a^2$ y $\sigma^2$ conocidos,

$$
E(a_i\mid y)=\lambda_i\,(\bar y_{i\cdot}-\mu),\qquad\lambda_i=\frac{\sigma_a^2}{\sigma_a^2+\sigma^2/n_i}\in(0,1),\tag{12.10}
$$

y su error cuadrático medio es $\operatorname{Var}(a_i\mid y)=(1-\lambda_i)\sigma_a^2=\lambda_i\,\sigma^2/n_i$, menor que el error $\sigma^2/n_i$ de predecir $a_i$ con $\bar y_{i\cdot}-\mu$.

La idea: $a_i$ y la media de su grupo son normales con correlación conocida, y lo demás de los datos no dice nada de $a_i$; la esperanza condicional de una normal bivariante es una recta con pendiente igual a la covarianza sobre la varianza.

**Demostración · [Teorema 12.12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#glm12-blup).** Escribe $y_{ij}-\mu=a_i+\varepsilon_{ij}$. Los datos se separan en tres bloques: $\bar y_{i\cdot}-\mu=a_i+\bar\varepsilon_{i\cdot}$; las desviaciones $y_{ij}-\bar y_{i\cdot}=\varepsilon_{ij}-\bar\varepsilon_{i\cdot}$ del grupo $i$, y las observaciones de los otros grupos. Las desviaciones no tienen $a_i$ y son incorrelacionadas con $\bar\varepsilon_{i\cdot}$ (en la normal, independientes, por el teorema de Fisher); los otros grupos no tienen ni $a_i$ ni $\varepsilon_{ij}$. Así, el par $(a_i,\bar y_{i\cdot})$ es independiente de los otros dos bloques, y $E(a_i\mid y)=E(a_i\mid\bar y_{i\cdot})$. El par es normal bivariante con $\operatorname{Cov}(a_i,\bar y_{i\cdot})=\sigma_a^2$ y $\operatorname{Var}\bar y_{i\cdot}=\sigma_a^2+\sigma^2/n_i$, y para una normal bivariante con medias $0$ y $\mu$, $E(a\mid\bar y)=\frac{\operatorname{Cov}}{\operatorname{Var}\bar y}(\bar y-\mu)$ y $\operatorname{Var}(a\mid\bar y)=\operatorname{Var}a-\frac{\operatorname{Cov}^2}{\operatorname{Var}\bar y}$ ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). Eso da $\lambda_i$ y $\sigma_a^2-\lambda_i\sigma_a^2=(1-\lambda_i)\sigma_a^2$. Como $1-\lambda_i=\frac{\sigma^2/n_i}{\sigma_a^2+\sigma^2/n_i}$, se tiene $(1-\lambda_i)\sigma_a^2=\lambda_i\sigma^2/n_i<\sigma^2/n_i$, y $\sigma^2/n_i=\operatorname{Var}(\bar\varepsilon_{i\cdot})$ es el error cuadrático medio de $\bar y_{i\cdot}-\mu$ como predictor de $a_i$. $\blacksquare$

∎

El predictor de la media del grupo, $\mu+E(a_i\mid y)=\lambda_i\bar y_{i\cdot}+(1-\lambda_i)\mu$, es un promedio entre la media propia y la general, con un peso que crece con $n_i$: un **estimador de encogimiento** (*shrinkage estimator*). Con $n_i=1$, $\lambda_i=\rho$, la correlación intraclase. Cuando $\mu$ se reemplaza por su estimador de mínimos cuadrados generalizados y las covariables entran por $X\beta$, el resultado es el **mejor predictor lineal insesgado** (*best linear unbiased predictor*, BLUP) de Henderson: entre los predictores lineales en $y$ con error de esperanza cero, el de menor error cuadrático medio, y no necesita la normalidad. En la práctica se ponen las componentes estimadas por REML, y el predictor pasa a llamarse BLUP empírico.

*Diagrama: **El factor de encogimiento según el tamaño del barrio.** La curva $\lambda(n)=\sigma_a^2/(\sigma_a^2+\sigma^2/n)$ con $n$ de 1 a 250 en escala logarítmica, para dos situaciones: con covariables ($\sigma^2/\sigma_a^2=1{,}32$, curva alta) y sin ellas ($\sigma^2/\sigma_a^2=5{,}22$, curva baja). Sobre cada curva, seis marcas en los tamaños de los barrios, de El Puerto (69) a Centro (239), todas de $0{,}93$ en adelante. Una marca aparte en $n=5$: con 5 ventas, $\lambda=0{,}79$ con covariables. En $n=1$, cada curva vale la correlación intraclase.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-9))

**Ejemplo 12.13** (cuánto se encogen los barrios). Con el modelo mixto y las componentes REML, la media de los residuos $\log\text{precio}-x^\top\hat\beta$ de cada barrio y su BLUP son:

| barrio | ventas | media de residuos | $\lambda_i$ | BLUP |
|---|---|---|---|---|
| Centro | 239 | 0,2218 | 0,9945 | 0,2206 |
| El Parque | 203 | 0,1224 | 0,9935 | 0,1216 |
| La Colina | 179 | 0,0172 | 0,9927 | 0,0171 |
| Los Pinos | 180 | −0,0388 | 0,9927 | −0,0385 |
| San Rafael | 130 | −0,1342 | 0,9900 | −0,1329 |
| El Puerto | 69 | −0,1915 | 0,9812 | −0,1879 |

El Puerto, con menos ventas, es el que más se encoge: un 1,9 %, frente al 0,55 % del Centro. Con 69 a 239 ventas por barrio y una varianza entre barrios grande, el encogimiento es chico. Si El Puerto tuviera solo 5 ventas, $\lambda=0{,}79$, y su efecto estimado perdería una quinta parte camino a la media. Sin covariables, donde $\sigma^2$ es mayor, el efecto de El Puerto pasa de $-0{,}262$ a $-0{,}244$, un 7 %.

*Diagrama: **De la media propia al BLUP.** Seis filas, una por barrio, sobre un eje del efecto en el logaritmo del precio, sin covariables. En cada fila, un círculo hueco en la desviación de la media del barrio respecto de la media general estimada ($4{,}858$), y un punto lleno en el BLUP, todos movidos hacia el cero: El Puerto de $-0{,}262$ a $-0{,}244$ y el Centro de $0{,}189$ a $0{,}185$, tan cerca que casi se tocan. Una séptima fila, aparte, supone que El Puerto tuviera solo 5 ventas con la misma media: $\lambda=0{,}489$ y una flecha larga hasta $-0{,}128$. A la derecha de cada fila, las ventas y el factor $\lambda_i$, de $0{,}930$ a $0{,}979$ para los barrios reales.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-diagrama-5))

> **Laboratorio interactivo: Mueve la varianza entre barrios y dentro de ellos y mira cómo los efectos estimados se encogen hacia la media general**
>
> Los seis barrios con la media de sus residuos del modelo mixto (con los coeficientes fijos del ajuste REML) y su número de ventas. Mueve $\sigma_a^2$ y $\sigma^2$. Cada fila muestra la media propia, el BLUP (que es $\lambda_i$ por la media propia) y la flecha entre los dos; la lectura da los seis $\lambda_i$, la correlación intraclase y cuánto se encoge cada barrio. Con los valores REML el encogimiento casi no se ve; baja $\sigma_a^2$ o sube $\sigma^2$ y mira cómo todos se juntan en el cero, El Puerto primero.
>
> El círculo hueco es la media de los residuos del barrio (su efecto si fuera fijo); el punto lleno, el BLUP λᵢ·media. La línea vertical es el cero: la media de la población de barrios.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-lab-1

> **Laboratorio interactivo: Barrios con pocas ventas y con muchas: mira cuál se encoge más y por qué**
>
> Elige cuántas ventas de El Puerto y cuántas de cada uno de los otros barrios entran al cálculo; las que entran se eligen al azar con semilla 2026. Las componentes quedan fijas en las de REML. Arriba, la curva $\lambda(n)$ con los seis barrios marcados en su tamaño actual; abajo, la media de los residuos de cada barrio con las ventas elegidas y su BLUP. La lectura da cuánto se mueve cada uno. Con 3 ventas de El Puerto y todas las de los demás, mira que El Puerto se encoge mucho más, y que su media propia salta de una muestra a otra mientras el BLUP se mueve menos.
>
> Las componentes quedan fijas en las de REML: σₐ² = 0,0239 y σ² = 0,0315. Arriba, el eje horizontal es el número de ventas en escala logarítmica.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#12-lab-2

El encogimiento es la versión de los modelos mixtos de una idea más general: Charles Stein demostró en 1956 que, con tres o más medias normales, estimar cada una por separado es inadmisible bajo pérdida cuadrática, y el estimador de James y Stein (1961), que encoge hacia un centro común, tiene menor error total. El BLUP con componentes estimadas es un **Bayes empírico** (*empirical Bayes*): la normal $N(0,\sigma_a^2)$ hace de distribución a priori de los $a_i$, estimada con los mismos datos. El tratamiento bayesiano completo, con una a priori también para $\sigma_a^2$, es de [Estadística bayesiana](https://aaramirez.github.io/mate-estadistica-bayesiana/temario.html).

### Práctica (en la terminal): Intercepto aleatorio por barrio con statsmodels y lme4

Vas a ajustar $\log(\text{precio})$ contra área, habitaciones y edad con un intercepto aleatorio por barrio, por REML y por ML, y a comparar la media de los residuos de cada barrio con su BLUP. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `mixto_barrios.py` en esa carpeta.

```
"""Intercepto aleatorio por barrio: componentes de la varianza, correlación intraclase y BLUP.

Uso: python mixto_barrios.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d.precio)
formula = "log_precio ~ area + habitaciones + edad"

reml = smf.mixedlm(formula, d, groups=d["barrio"]).fit(reml=True)
ml = smf.mixedlm(formula, d, groups=d["barrio"]).fit(reml=False)
for nombre, m in [("REML", reml), ("ML", ml)]:
    sa2, s2 = float(m.cov_re.iloc[0, 0]), m.scale
    print(f"{nombre}: entre barrios {sa2:.4f}  dentro {s2:.4f}  correlación intraclase {sa2 / (sa2 + s2):.3f}")

# BLUP contra el efecto fijo de cada barrio (centrado), y el factor de encogimiento
sa2, s2 = float(reml.cov_re.iloc[0, 0]), reml.scale
resid = d.log_precio - reml.predict(d)            # log precio menos la parte fija
print(f"{'barrio':<11}{'n':>4}{'media resid.':>14}{'factor':>8}{'BLUP':>9}")
filas = []
for b, g in resid.groupby(d.barrio):
    n = len(g)
    factor = sa2 / (sa2 + s2 / n)
    blup = reml.random_effects[b].iloc[0]
    filas.append((b, n, g.mean(), factor, blup))
    print(f"{b:<11}{n:>4}{g.mean():>14.4f}{factor:>8.4f}{blup:>9.4f}")

# Lo mismo si El Puerto tuviera solo 5 ventas: el factor cae
print("factor con 5 ventas:", round(sa2 / (sa2 + s2 / 5), 4))

filas.sort(key=lambda f: f[2])
plt.scatter([f[2] for f in filas], range(6), label="media de los residuos del barrio")
plt.scatter([f[4] for f in filas], range(6), marker="x", label="BLUP")
plt.yticks(range(6), [f[0] for f in filas])
plt.axvline(0, color="k", lw=0.8)
plt.xlabel("efecto en log precio")
plt.legend()
plt.tight_layout()
plt.savefig("mixto_barrios.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python mixto_barrios.py
```

3. Ahora en R con `lme4`. Guarda este guion como `mixto.R` y córrelo con R instalado (`Rscript mixto.R`, después de `install.packages("lme4")`) o, sin instalar nada, en webR (https://webr.r-wasm.org/latest/): sube `viviendas.csv` con el panel de archivos, corre `webr::install("lme4")` en la consola y luego el guion.

```
library(lme4)
d <- read.csv("viviendas.csv")
d$log_precio <- log(d$precio)
m <- lmer(log_precio ~ area + habitaciones + edad + (1 | barrio), data = d, REML = TRUE)
vc <- as.data.frame(VarCorr(m))
print(vc[, c("grp", "vcov")], digits = 4)
cat("correlación intraclase:", round(vc$vcov[1] / sum(vc$vcov), 3), "\n")
print(round(ranef(m)$barrio, 4))
m_ml <- update(m, REML = FALSE)
print(as.data.frame(VarCorr(m_ml))[, c("grp", "vcov")], digits = 4)
```

**Qué observar:** los dos programas dan las mismas componentes: por REML, $0{,}0239$ entre barrios y $0{,}0315$ dentro, con correlación intraclase $0{,}431$; por ML, $0{,}0198$ y $0{,}0314$ ($0{,}387$ en Python). Los BLUP coinciden en las cuatro cifras: Centro $0{,}2206$, El Parque $0{,}1216$, La Colina $0{,}0171$, Los Pinos $-0{,}0385$, San Rafael $-0{,}1329$ y El Puerto $-0{,}1879$. El factor de encogimiento va de $0{,}9945$ en el Centro a $0{,}9812$ en El Puerto, el barrio con menos ventas, y cae a $0{,}7913$ si tuviera solo 5. En el resumen de `reml.summary()`, la varianza del grupo aparece con un error estándar de $0{,}086$, mayor que ella misma: con seis grupos, la verosimilitud de $\sigma_a^2$ es muy plana.

> **En la práctica.** **Dónde viven los efectos aleatorios.** En los ensayos clínicos multicéntricos, el centro entra como efecto aleatorio para que el efecto del tratamiento se generalice a otros hospitales. En educación, los modelos de valor agregado estiman el aporte de cada escuela o docente con BLUP, y por eso una escuela con pocos alumnos queda cerca del promedio; la estimación en áreas pequeñas de las oficinas de estadística (el modelo de Fay y Herriot) hace lo mismo con municipios. En mejoramiento animal, donde Henderson inventó el BLUP, se predice el valor genético de cada toro con la información de sus parientes. En software: `statsmodels.MixedLM` en Python, `lme4::lmer` (que también corre en webR) y `nlme::lme` en R, y `PROC MIXED` en SAS. Para datos de panel en economía, la elección entre efectos fijos y aleatorios se discute con la prueba de Hausman en [Econometría](https://aaramirez.github.io/mate-econometria/temario.html); los bloques aleatorios de un experimento, en [Diseño de experimentos](https://aaramirez.github.io/mate-diseno-de-experimentos/temario.html).

## Ejercicios

**Ejercicio 12.1** ★☆☆. Con las componentes REML del modelo con covariables, calcula el factor de encogimiento de un barrio con 1, 10 y 100 ventas, y verifica que con una venta da la correlación intraclase.

**Pista.** $\lambda(n)=0{,}0239/(0{,}0239+0{,}0315/n)$.

**Solución.** $\lambda(1)=0{,}0239/0{,}0554=0{,}431$, que es la ICC; $\lambda(10)=0{,}0239/(0{,}0239+0{,}00315)=0{,}884$; $\lambda(100)=0{,}0239/(0{,}0239+0{,}000315)=0{,}987$.

**Ejercicio 12.2** ★☆☆. Con la tabla del análisis de la varianza del logaritmo del precio sin covariables ($\text{CMA}=3{,}2569$, $\text{CME}=0{,}12776$, $n_0=163{,}11$), calcula $\hat\sigma_a^2$, $\hat\rho$ y el estadístico F de $H_0:\sigma_a^2=0$.

**Pista.** Usa [(12.4)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-anova) y $F=\text{CMA}/\text{CME}$.

**Solución.** $\hat\sigma_a^2=(3{,}2569-0{,}12776)/163{,}11=0{,}01918$; $\hat\rho=0{,}01918/0{,}14694=0{,}131$; $F=3{,}2569/0{,}12776=25{,}49$ con 5 y 994 grados de libertad, valor p menor que $10^{-20}$.

**Ejercicio 12.3** ★★☆. Calcula $n_0$ con los tamaños de los seis barrios (239, 203, 180, 179, 130 y 69) y compáralo con el tamaño medio $166{,}7$. ¿Por qué $n_0$ es menor?

**Pista.** $\sum n_i^2=239^2+203^2+180^2+179^2+130^2+69^2$.

**Solución.** $\sum n_i^2=57\,121+41\,209+32\,400+32\,041+16\,900+4\,761=184\,432$, y $n_0=(1000-184{,}432)/5=163{,}11$. Es menor que la media porque los grupos son desiguales: $N-\sum n_i^2/N=\frac{1}{N}\bigl(N^2-\sum n_i^2\bigr)$, y con tamaños iguales $\sum n_i^2=N^2/k$ es lo más chico posible.

**Ejercicio 12.4** ★★☆. Demuestra que en el modelo de un factor con grupos iguales de tamaño $n$, $V_i^{-1}=\frac1{\sigma^2}\Bigl(I-\frac{\sigma_a^2}{\sigma^2+n\sigma_a^2}J\Bigr)$ y $|V_i|=\sigma^{2(n-1)}(\sigma^2+n\sigma_a^2)$.

**Pista.** $J$ tiene un valor propio $n$ con vector propio $\mathbf 1$ y el valor propio $0$ con multiplicidad $n-1$; usa $J^2=nJ$.

**Solución.** $(\sigma^2I+\sigma_a^2J)\cdot\frac1{\sigma^2}(I-cJ)=I+\frac{\sigma_a^2}{\sigma^2}J-cJ-\frac{c\sigma_a^2n}{\sigma^2}J$, que es $I$ si $\frac{\sigma_a^2}{\sigma^2}=c\bigl(1+\frac{n\sigma_a^2}{\sigma^2}\bigr)$, es decir, $c=\sigma_a^2/(\sigma^2+n\sigma_a^2)$. Los valores propios de $V_i$ son $\sigma^2+n\sigma_a^2$ (en $\mathbf 1$) y $\sigma^2$ ($n-1$ veces), y el determinante es su producto.

**Ejercicio 12.5** ★★☆. Demuestra que el predictor $\lambda_i\bar y_{i\cdot}+(1-\lambda_i)\mu$ minimiza, entre todos los de la forma $c\,\bar y_{i\cdot}+(1-c)\mu$, el error cuadrático medio $E\bigl(\mu+a_i-c\bar y_{i\cdot}-(1-c)\mu\bigr)^2$.

**Pista.** El error es $a_i-c(a_i+\bar\varepsilon_{i\cdot})=(1-c)a_i-c\,\bar\varepsilon_{i\cdot}$.

**Solución.** $E\bigl((1-c)a_i-c\bar\varepsilon_{i\cdot}\bigr)^2=(1-c)^2\sigma_a^2+c^2\sigma^2/n_i$. Derivando en $c$: $-2(1-c)\sigma_a^2+2c\sigma^2/n_i=0$, así que $c=\sigma_a^2/(\sigma_a^2+\sigma^2/n_i)=\lambda_i$, y la segunda derivada, $2(\sigma_a^2+\sigma^2/n_i)$, es positiva. No hace falta la normalidad: solo las varianzas.

**Ejercicio 12.6** ★★☆. Con seis barrios de 20 ventas y $\gamma=\sigma_a^2/\sigma^2=0{,}05$, calcula la probabilidad de que el estimador del análisis de la varianza salga negativo. Compara con el caso de 5 ventas.

**Pista.** Por [(12.5)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-negativo), es $P(F_{5,114}<1/(1+20\cdot0{,}05))$.

**Solución.** $1/(1+1)=0{,}5$ y $P(F_{5,114}<0{,}5)=0{,}22$. Con 5 ventas, $P(F_{5,24}<0{,}8)=0{,}44$. Cuatro veces más ventas por barrio reducen a la mitad la probabilidad de una componente negativa, pero no la eliminan: con seis barrios, el numerador tiene solo 5 grados de libertad.

**Ejercicio 12.7** ★★★. En el modelo de un factor con grupos iguales, demuestra que el EMV de $\mu$ es $\bar y_{\cdot\cdot}$ y que, cuando $\text{CMA}\ge\text{CME}$, el EMV de $\sigma_a^2$ es $\bigl((1-\frac1k)\text{CMA}-\text{CME}\bigr)/n$, menor que el de REML.

**Pista.** Con grupos iguales, $\ell=-\frac{k(n-1)}2\log\sigma^2-\frac k2\log(\sigma^2+n\sigma_a^2)-\frac{\text{SCE}}{2\sigma^2}-\frac{\text{SCA}+kn(\bar y_{\cdot\cdot}-\mu)^2}{2(\sigma^2+n\sigma_a^2)}$; reparametriza con $\tau=\sigma^2+n\sigma_a^2$.

**Solución.** El término en $\mu$ se anula en $\mu=\bar y_{\cdot\cdot}$. Con $\tau$ y $\sigma^2$ como parámetros libres, las derivadas dan $\hat\sigma^2=\text{SCE}/(k(n-1))=\text{CME}$ y $\hat\tau=\text{SCA}/k=\frac{k-1}k\text{CMA}$. Entonces $\hat\sigma_a^2=(\hat\tau-\hat\sigma^2)/n=\bigl((1-\frac1k)\text{CMA}-\text{CME}\bigr)/n$, siempre que sea no negativo. REML da $(\text{CMA}-\text{CME})/n$: divide $\text{SCA}$ por $k-1$ y no por $k$, como $s^2$ frente a $\hat\sigma^2_{\text{MV}}$.

**Ejercicio 12.8** ★★★. Demuestra que la solución en $u$ de las ecuaciones del modelo mixto [(12.9)](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html#eq:glm12-henderson) es $\hat u=GZ^\top V^{-1}(y-X\hat\beta)$.

**Pista.** De la segunda fila, $\hat u=(Z^\top R^{-1}Z+G^{-1})^{-1}Z^\top R^{-1}(y-X\hat\beta)$. Usa la identidad $(Z^\top R^{-1}Z+G^{-1})^{-1}Z^\top R^{-1}=GZ^\top(ZGZ^\top+R)^{-1}$.

**Solución.** La identidad se verifica multiplicando a la izquierda por $Z^\top R^{-1}Z+G^{-1}$ y a la derecha por $ZGZ^\top+R$: los dos lados dan $Z^\top R^{-1}ZGZ^\top+Z^\top=Z^\top R^{-1}(ZGZ^\top+R)$. Con $V=ZGZ^\top+R$ queda $\hat u=GZ^\top V^{-1}(y-X\hat\beta)$, que es $E(u\mid y)$ con $\beta=\hat\beta$, porque $\operatorname{Cov}(u,y)=GZ^\top$ y $\operatorname{Var}y=V$.

## Con la IA

### Prompt para la IA: ¿Fijo o aleatorio?

```
Dame ocho estudios (sucursales de un banco, lotes de un medicamento, pacientes medidos varias veces, las tres máquinas de una planta, colegios de una provincia, días de la semana, evaluadores de un concurso, países de la OCDE). Para cada uno, yo diré si el factor es fijo o aleatorio y por qué. Discute conmigo los casos dudosos, sobre todo cuando hay pocos niveles o el efecto puede correlacionarse con las covariables.
```

### Prompt para la IA: Revisa mi cuenta del encogimiento

```
Te paso mi cálculo del BLUP de un grupo en un modelo de intercepto aleatorio, con sus componentes de la varianza. Revisa si uso $\sigma^2/n_i$ y no $\sigma^2$ en el factor, si confundo la media general con la media de las medias de grupo y si mi error cuadrático medio está bien. Señala el primer error sin darme la cuenta completa.
```

## La idea clave

Un efecto aleatorio cambia la pregunta: en lugar de un número por grupo, una varianza entre grupos, $\sigma_a^2$, y la correlación intraclase, la fracción de la varianza que comparten las observaciones de un mismo grupo. Las componentes se estiman con los cuadrados medios (que pueden dar negativos), por ML (sesgado hacia abajo) o por REML, que usa solo los contrastes del error; con pocos grupos, $\sigma_a^2$ queda mal estimada. El efecto de cada grupo se predice con el BLUP, un promedio entre su media propia y la general con peso $\sigma_a^2/(\sigma_a^2+\sigma^2/n_i)$. **Un efecto aleatorio presta información entre grupos: los grupos con pocos datos se acercan a la media de todos.**

## Pruébate

### Pruébate

- **¿Qué diferencia hay entre un efecto fijo y uno aleatorio?**
  Respuesta: El fijo es un parámetro por nivel, de interés en sí; el aleatorio es una extracción de una población de niveles, y se estima su varianza.
- **¿Qué es la correlación intraclase?**
  Respuesta: La correlación entre dos observaciones del mismo grupo, $\sigma_a^2/(\sigma_a^2+\sigma^2)$: la fracción de la varianza que se debe al grupo.
- **¿Por qué el estimador del análisis de la varianza de $\sigma_a^2$ puede ser negativo?**
  Respuesta: Porque es una diferencia de cuadrados medios, $(\text{CMA}-\text{CME})/n_0$, y CMA puede salir menor que CME por azar.
- **¿Qué descuenta REML que ML no?**
  Respuesta: Los grados de libertad que se gastan en estimar los efectos fijos: usa solo los contrastes del error.
- **¿Qué barrio se encoge más hacia la media y por qué?**
  Respuesta: El de menos ventas: su $\lambda_i=\sigma_a^2/(\sigma_a^2+\sigma^2/n_i)$ es el menor.
- **¿Cuánto vale el factor de encogimiento con una sola observación?**
  Respuesta: La correlación intraclase $\rho$.
- **¿Qué distribución tiene la razón de verosimilitudes de $H_0:\sigma_a^2=0$?**
  Respuesta: Asintóticamente, la mezcla $\tfrac12\chi^2_0+\tfrac12\chi^2_1$, porque la nula está en la frontera.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de Hausman y cómo decide entre efectos fijos y aleatorios en datos de panel?
   Pista: busca «Hausman test fixed versus random effects».
2. ¿Qué es la corrección de Kenward y Roger de los grados de libertad en los modelos mixtos?
   Pista: busca «Kenward-Roger approximation mixed models».
3. ¿Qué es el modelo de Fay y Herriot para estimar en áreas pequeñas?
   Pista: busca «Fay-Herriot model small area estimation».
4. ¿Qué son los modelos lineales generalizados mixtos (GLMM) y por qué su verosimilitud necesita integrales numéricas?
   Pista: busca «GLMM Laplace approximation adaptive Gauss-Hermite».
5. ¿Por qué Efron y Morris usaron los promedios de bateo de 1970 para explicar el estimador de James y Stein?
   Pista: busca «Efron Morris 1975 baseball Stein estimator».

## Para saber más

### Para saber más

- [Random effects model](https://en.wikipedia.org/wiki/Random_effects_model) · el modelo de efectos aleatorios y su comparación con el de efectos fijos, en inglés
- [Restricted maximum likelihood](https://en.wikipedia.org/wiki/Restricted_maximum_likelihood) · la idea de REML y su historia, en inglés
- [Best linear unbiased prediction](https://en.wikipedia.org/wiki/Best_linear_unbiased_prediction) · el BLUP de Henderson y las ecuaciones del modelo mixto, en inglés
- [Intraclass correlation](https://en.wikipedia.org/wiki/Intraclass_correlation) · las varias definiciones de la correlación intraclase, en inglés
- [Linear Mixed Effects Models en statsmodels](https://www.statsmodels.org/stable/mixed_linear.html) · MixedLM, sus supuestos y ejemplos, en inglés
- [Fitting Linear Mixed-Effects Models Using lme4](https://cran.r-project.org/web/packages/lme4/vignettes/lmer.pdf) · el artículo de Bates, Mächler, Bolker y Walker sobre lmer, en inglés

---

# Estimación paramétrica de superficies de regresión

*¿El precio sube igual con cada metro cuadrado, sea la casa nueva o vieja? ¿Hay un tamaño y una edad donde el precio llega a un máximo? Para responder hay que dejar que la superficie del precio se curve. Este capítulo muestra que una superficie curva sigue siendo un **modelo lineal**, porque lo lineal son los parámetros y no las variables; clasifica el **punto estacionario** de una superficie de segundo orden con los valores propios de una forma cuadrática; explica por qué conviene **centrar** y usar **bases ortogonales**, y mide cuándo subir el grado deja de ayudar y empieza el **sobreajuste**.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el log del precio fue una función lineal del área, la edad y el barrio: en el espacio (área, edad, log precio) el modelo es un plano. El [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) enseñó a buscar curvatura en los residuos y el [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html) a elegir el grado de un polinomio en una variable. Este capítulo da el paso a dos variables: la superficie se curva, y su forma la decide una forma cuadrática. Se usan la proyección del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), la prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) y, de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/), los valores propios, el teorema espectral y las formas cuadráticas.

## Lineal en los parámetros, no en las variables

> **Imagínalo así.** Un pintor tiene seis tubos de colores fijos y prepara cualquier tono mezclando cantidades de cada uno. Los colores pueden ser tan raros como quiera; lo que decide es cuánto pone de cada tubo. Si el tono final es la suma de las cantidades por los colores, encontrar las cantidades es un problema lineal. Un modelo de regresión hace lo mismo: las funciones de las variables (el área, el área al cuadrado, el producto del área por la edad) son los tubos, y los coeficientes, las cantidades.

**Observación 13.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (`viviendas.py`, semilla 2026) con dos variables, el área (37 a 306 m²) y la edad (0 a 80 años), y la respuesta $\log(\text{precio})$. Para la sección del sobreajuste vuelve a las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) y usa las otras 149 de ese barrio como datos nuevos.

**Definición 13.2** (modelo lineal en los parámetros). Sean $f_0,\dots,f_{p-1}$ funciones conocidas de las variables $x\in\mathbb R^k$, con $f_0\equiv1$. El modelo

$$
Y_i=\sum_{j=0}^{p-1}\beta_j\,f_j(x_i)+\varepsilon_i\tag{13.1}
$$

es **lineal en los parámetros** (*linear in the parameters*): $E\,Y$ es una combinación lineal de $\beta_0,\dots,\beta_{p-1}$, aunque las $f_j$ no sean lineales en $x$. Su matriz de diseño tiene la entrada $X_{ij}=f_j(x_i)$.

El polinomio $\beta_0+\beta_1x+\beta_2x^2$ es lineal en los parámetros; también $\beta_0+\beta_1\log x$ y la superficie $\beta_0+\beta_1a+\beta_2e+\beta_{11}a^2+\beta_{22}e^2+\beta_{12}ae$, con $a$ el área y $e$ la edad. En cambio, $E\,Y=\beta_0e^{\beta_1x}$ no lo es: $\beta_1$ está dentro de la exponencial, y su ajuste es un problema de mínimos cuadrados no lineales, con iteraciones y sin fórmula cerrada. A veces una transformación lo arregla ($\log E\,Y=\log\beta_0+\beta_1x$ sí es lineal), pero cambia el error: un error aditivo en $Y$ no es aditivo en $\log Y$.

*Diagrama: **Lo lineal son los pesos.** Seis funciones fijas del área $a$ y la edad $e$ ($1$, $a$, $e$, $a^2$, $e^2$, $a\cdot e$) se evalúan en cada vivienda y llenan las seis columnas de la matriz de diseño. Desde ahí todo es el modelo $Y=X\beta+\varepsilon$ del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\hat Y$ es la proyección sobre $\operatorname{col}(X)$. Abajo, el contraejemplo: en $\beta_0e^{\beta_1x}$ el parámetro está dentro de la función.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-1))

Toda la teoría de los capítulos anteriores vale sin cambios: $\hat\beta=(X^\top X)^{-1}X^\top Y$, Gauss-Markov, las leyes de $\hat\beta$ y $s^2$, las pruebas F. Lo único que hay que revisar es que $X$ tenga rango completo, y para los polinomios eso tiene una respuesta exacta.

**Proposición 13.3** (rango de la matriz de un polinomio). Sea $X$ la matriz $n\times(g+1)$ con filas $(1,x_i,x_i^2,\dots,x_i^g)$. $X$ tiene rango $g+1$ si y solo si entre $x_1,\dots,x_n$ hay al menos $g+1$ valores distintos.

La idea: un vector del núcleo de $X$ son los coeficientes de un polinomio de grado $\le g$ que se anula en todos los $x_i$, y un polinomio no nulo de grado $\le g$ tiene a lo sumo $g$ raíces.

**Demostración · [Proposición 13.3](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-vandermonde).** Si $Xc=0$ con $c=(c_0,\dots,c_g)^\top$, el polinomio $q(t)=\sum_kc_kt^k$ cumple $q(x_i)=0$ para todo $i$. Si hay $g+1$ valores distintos, $q$ tiene $g+1$ raíces distintas con grado $\le g$, así que es el polinomio nulo y $c=0$: el núcleo es trivial y el rango es $g+1$. Si solo hay $r\le g$ valores distintos $t_1,\dots,t_r$, el polinomio $q(t)=\prod_{l=1}^r(t-t_l)$ tiene grado $r\le g$, no es nulo y se anula en todos los $x_i$; sus coeficientes son un vector no nulo del núcleo, y el rango es menor que $g+1$. $\blacksquare$

∎

Las 1000 viviendas tienen muchas más áreas distintas que cualquier grado razonable, así que el rango nunca es el problema. El problema, como se verá, es que las columnas $x$ y $x^2$ pueden ser **casi** colineales.

## Superficies de primer y segundo orden en R³

Con dos variables $x=(x_1,x_2)^\top$ hay dos superficies que se usan casi siempre.

**Definición 13.4** (superficies de primer y segundo orden). La **superficie de primer orden** es el plano $E\,Y=\beta_0+\beta_1x_1+\beta_2x_2$. La **superficie de segundo orden** (*second-order response surface*) agrega los cuadrados y el producto cruzado:

$$
E\,Y=\beta_0+\beta_1x_1+\beta_2x_2+\beta_{11}x_1^2+\beta_{22}x_2^2+\beta_{12}x_1x_2=\beta_0+b^\top x+x^\top Bx,\tag{13.2}
$$

con $b=(\beta_1,\beta_2)^\top$ y la matriz simétrica $B=\begin{pmatrix}\beta_{11}&\beta_{12}/2\\ \beta_{12}/2&\beta_{22}\end{pmatrix}$. Tiene 6 parámetros; con $k$ variables tendría $1+k+k(k+1)/2$.

El término $x^\top Bx$ es una **forma cuadrática** ([Álgebra lineal avanzada, cap. 11](https://aaramirez.github.io/mate-algebra-lineal-avanzada/11-formas-cuadraticas.html)). El producto cruzado se reparte por mitades fuera de la diagonal para que $B$ sea simétrica: $x^\top Bx=\beta_{11}x_1^2+2\cdot\frac{\beta_{12}}2x_1x_2+\beta_{22}x_2^2$. El término $\beta_{12}x_1x_2$ es una **interacción** (*interaction*): la pendiente en $x_1$ es $\beta_1+2\beta_{11}x_1+\beta_{12}x_2$, y depende de $x_2$. En las viviendas diría que un metro cuadrado vale distinto en una casa nueva que en una vieja.

**Ejemplo 13.5** (el plano y la cuadrática del precio). Con las 1000 viviendas, el plano es

$$
\widehat{\log\text{precio}}=4{,}1628+0{,}007645\,a-0{,}004199\,e,\qquad R^2=0{,}6554,
$$

y la superficie de segundo orden,

$$
\widehat{\log\text{precio}}=4{,}1148+0{,}008443\,a-0{,}004009\,e-2{,}211\cdot10^{-6}a^2+1{,}494\cdot10^{-5}e^2-1{,}027\cdot10^{-5}ae,
$$

con $R^2=0{,}6560$. La pregunta «¿hace falta la curvatura?» es la hipótesis lineal $H_0:\beta_{11}=\beta_{22}=\beta_{12}=0$, con $q=3$ restricciones. La prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) da $F=0{,}622$ con 3 y 994 grados de libertad y $p=0{,}601$: el plano basta. El $R^2$ de los dos es menor que el $0{,}7823$ del modelo de referencia porque aquí faltan el barrio y las habitaciones.

*Diagrama: **Dos mapas del precio que casi coinciden.** Curvas de nivel del precio ajustado (en miles de dólares: 75, 100, 150, 200, 300, 400 y 500) sobre la región de los datos, con las viviendas como puntos grises. A la izquierda, el plano en $\log$ precio: las curvas de nivel son rectas paralelas, porque $\log$ precio $=c$ es una recta. A la derecha, la superficie de segundo orden: las curvas se doblan apenas. La diferencia es del tamaño del ruido ($p=0{,}60$).* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-2))

En la industria, las superficies de segundo orden son el corazón de la **metodología de superficies de respuesta** (*response surface methodology*), que George Box y K. B. Wilson propusieron en 1951 para encontrar las condiciones óptimas de un proceso químico con pocos experimentos. Allí el investigador elige dónde medir; en las viviendas, no. El diseño de esos experimentos es de [Diseño de experimentos](https://aaramirez.github.io/mate-diseno-de-experimentos/temario.html); aquí interesa el modelo.

> **Laboratorio interactivo: Una superficie cuadrática sobre la nube de puntos en 3D: mueve los coeficientes y mira cómo pasa de cuenco a silla**
>
> La escena es el espacio de las variables, no $\mathbb R^{1000}$: cada punto es una vivienda con su área, su edad y su $\log$ precio, en unidades codificadas $u=(\text{área}-100)/100$ y $v=(\text{edad}-20)/10$. Mueve los tres coeficientes de segundo orden; el intercepto y los coeficientes lineales se reajustan por mínimos cuadrados para cada curvatura. La lectura da la matriz $B$, sus valores propios, el tipo de superficie, el punto estacionario y la suma de cuadrados de los errores comparada con la mínima. Prueba los botones «Un cuenco», «Una silla» y «Una cúpula», y vuelve al ajuste de mínimos cuadrados.
>
> El espacio dibujado es el de las variables (área, edad, log del precio), no ℝ¹⁰⁰⁰: cada punto es una vivienda. u = (área − 100)/100 y v = (edad − 20)/10. Para cada curvatura elegida, el intercepto y los dos coeficientes lineales se reajustan por mínimos cuadrados. Arrastra para girar.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-lab-1

## Formas cuadráticas y la naturaleza del punto estacionario

> **Imagínalo así.** En un paso de montaña, el camino sube hasta el punto más alto entre dos valles y vuelve a bajar; pero si caminas a lo largo de la cordillera, ese mismo punto es el más bajo entre dos cumbres. Es una silla de montar: máximo en una dirección y mínimo en la otra. Para saber qué tipo de punto es, no basta con ver que el suelo está plano; hay que mirar cómo se curva en cada dirección.

Un **punto estacionario** (*stationary point*) de la superficie [(13.2)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-segundo) es donde el gradiente se anula: $\nabla\hat y=b+2Bx=0$. Si $B$ es invertible, hay uno solo,

$$
x_s=-\tfrac12B^{-1}b,\qquad \hat y_s=\beta_0+\tfrac12\,b^\top x_s.\tag{13.3}
$$

La segunda igualdad sale de sustituir: $b^\top x_s+x_s^\top Bx_s=b^\top x_s-\frac12x_s^\top b=\frac12b^\top x_s$.

**Proposición 13.6** (forma canónica de una superficie de segundo orden). Si $B$ es invertible y $B=P\Lambda P^\top$ con $P$ ortogonal y $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_k)$, entonces, con $w=P^\top(x-x_s)$,

$$
\hat y(x)=\hat y_s+\sum_{i=1}^k\lambda_i\,w_i^2 .\tag{13.4}
$$

Las coordenadas $w_i$ se miden sobre los **ejes principales** (*principal axes*), las rectas que pasan por $x_s$ en la dirección de los vectores propios de $B$.

La idea: trasladar el origen al punto estacionario borra el término lineal, y girar con los vectores propios borra el producto cruzado.

**Demostración · [Proposición 13.6](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-canonica).** **Traslación.** Escribe $x=x_s+z$. Entonces

$$
\hat y=\beta_0+b^\top x_s+b^\top z+x_s^\top Bx_s+2z^\top Bx_s+z^\top Bz,
$$

donde se usó $x_s^\top Bz=z^\top Bx_s$ porque $B$ es simétrica. Como $2Bx_s=-b$, el término $2z^\top Bx_s=-z^\top b$ cancela a $b^\top z$, y lo que no depende de $z$ es $\beta_0+b^\top x_s+x_s^\top Bx_s=\hat y_s$. Queda $\hat y=\hat y_s+z^\top Bz$.

**Rotación.** Por el teorema espectral ([Álgebra lineal avanzada, cap. 9](https://aaramirez.github.io/mate-algebra-lineal-avanzada/09-teorema-espectral.html)), la matriz simétrica $B$ se escribe $P\Lambda P^\top$ con $P$ ortogonal. Con $w=P^\top z$, $z=Pw$ y $z^\top Bz=w^\top P^\top P\Lambda P^\top Pw=w^\top\Lambda w=\sum_i\lambda_iw_i^2$. Como $P$ es ortogonal, el cambio $z\mapsto w$ conserva distancias y ángulos: los ejes de las $w_i$ son perpendiculares y son las direcciones de los vectores propios. $\blacksquare$

∎

*Diagrama: **La demostración de la forma canónica en cinco pasos.** De arriba abajo: la superficie $\beta_0+b^\top x+x^\top Bx$; el gradiente se anula en $x_s=-\frac12B^{-1}b$; la traslación $x=x_s+z$ borra el término lineal; el giro $z=Pw$ con $B=P\Lambda P^\top$ borra el producto cruzado; se leen los signos de los $\lambda_i$. Al costado, qué se usa en cada paso: que $B$ sea invertible, que sea simétrica, el teorema espectral y que $P$ conserva distancias.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-4))

De [(13.4)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-canonica) sale la clasificación, que es la de las formas cuadráticas definidas, indefinidas y semidefinidas.

**Corolario 13.7** (naturaleza del punto estacionario). Con $B$ invertible: si todos los $\lambda_i<0$, $x_s$ es el **máximo** global de $\hat y$; si todos son $>0$, el **mínimo** global; si hay de los dos signos, es un **punto de silla** (*saddle point*): $\hat y$ sube desde $x_s$ a lo largo de los ejes con $\lambda_i>0$ y baja a lo largo de los ejes con $\lambda_i<0$. Si algún $\lambda_i=0$ ($B$ singular), no hay punto estacionario único: hay una **cresta** (*ridge*), una recta o un plano de puntos estacionarios, o ninguno.

**Demostración · [Corolario 13.7](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-naturaleza).** Si todos los $\lambda_i<0$, $\sum\lambda_iw_i^2\le0$ con igualdad solo en $w=0$, así que $\hat y(x)\le\hat y_s$ con igualdad solo en $x=x_s$: es el máximo global y es único. El caso positivo es igual con la desigualdad al revés. Si $\lambda_1<0<\lambda_2$, sobre el eje $w=(t,0,\dots,0)$ es $\hat y=\hat y_s+\lambda_1t^2<\hat y_s$ para $t\ne0$, y sobre $w=(0,t,0,\dots,0)$ es $\hat y_s+\lambda_2t^2>\hat y_s$: en todo entorno de $x_s$ hay valores mayores y menores, y $x_s$ no es máximo ni mínimo. Si $B$ es singular, $b+2Bx=0$ tiene un conjunto afín de soluciones de dimensión $\dim\ker B$, cuando $b\in\operatorname{col}(B)$, o ninguna, cuando no. $\blacksquare$

∎

*Diagrama: **La galería de las cuatro formas.** Cuatro mapas de curvas de nivel con los ejes principales punteados. Mínimo: dos valores propios positivos, elipses concéntricas alrededor del punto más bajo (un cuenco). Máximo: dos negativos, elipses alrededor del más alto (una cúpula). Silla: signos opuestos, hipérbolas que se cruzan en el punto estacionario. Cresta: un valor propio cero, rectas paralelas y una recta entera de máximos. Los signos deciden la forma; el tamaño de $|\lambda_i|$, qué tan rápido cambia $\hat y$ en cada eje.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-3))

Hay una sutileza: los valores propios dependen de las unidades. Si el área se mide en m² y la edad en años, $B$ tiene entradas de tamaños muy distintos, y si se cambia a cientos de m² y décadas, los $\lambda_i$ y los ejes cambian. Lo que **no** cambia es la cantidad de valores propios positivos, negativos y nulos.

**Proposición 13.8** (los signos no dependen de las unidades). Si $x=c+Du$ con $D$ invertible (un cambio de origen y de unidades, o cualquier cambio lineal), la superficie en $u$ tiene matriz de segundo orden $B_u=D^\top BD$, y $B_u$ tiene tantos valores propios positivos, negativos y nulos como $B$.

**Demostración · [Proposición 13.8](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-inercia).** Al sustituir, $x^\top Bx=(c+Du)^\top B(c+Du)=u^\top D^\top BDu+(\text{términos de grado}\le1\text{ en }u)$, así que $B_u=D^\top BD$. Que $D^\top BD$ y $B$ tengan la misma cantidad de valores propios de cada signo es la ley de inercia de Sylvester ([Álgebra lineal avanzada, cap. 11](https://aaramirez.github.io/mate-algebra-lineal-avanzada/11-formas-cuadraticas.html)); se ve así: el número de valores propios positivos de una matriz simétrica $M$ es la mayor dimensión de un subespacio donde $u^\top Mu>0$ para todo $u\ne0$, y $u\mapsto Du$ manda los subespacios de un tipo en subespacios de la misma dimensión del otro. Lo mismo vale para los negativos, y los nulos son el resto. $\blacksquare$

∎

Por eso el tipo de punto se puede leer en las unidades originales o en unidades **codificadas** (*coded units*), las que se usan en la práctica: centradas en el medio de la región y divididas por una escala, para que las variables queden en rangos parecidos. Las magnitudes de los $\lambda_i$ y la dirección de los ejes, en cambio, solo se comparan dentro de una misma codificación.

**Ejemplo 13.9** (el punto estacionario del precio). Con los coeficientes del [Ejemplo 13.5](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-ej-ajustes), en m² y años,

$$
b=\begin{pmatrix}0{,}008443\\-0{,}004009\end{pmatrix},\qquad B=\begin{pmatrix}-2{,}211\cdot10^{-6}&-5{,}135\cdot10^{-6}\\-5{,}135\cdot10^{-6}&1{,}494\cdot10^{-5}\end{pmatrix}.
$$

Entonces $\det B=-5{,}94\cdot10^{-11}<0$, y los valores propios son $\lambda_1=-3{,}631\cdot10^{-6}$, con vector propio $(0{,}964;\,0{,}266)$, casi la dirección del área, y $\lambda_2=1{,}636\cdot10^{-5}$, con $(-0{,}266;\,0{,}964)$, casi la de la edad. Signos opuestos: una **silla**. El punto estacionario [(13.3)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-estacionario) es $x_s=(888{,}6;\,439{,}5)$: una casa de 889 m² y 440 años, con $\hat y_s=6{,}985$, es decir, un precio de 1080 mil dólares. Las viviendas tienen entre 37 y 306 m² y entre 0 y 80 años: el punto está lejísimos de los datos, y la superficie ajustada no dice nada de lo que pasa allí. En unidades codificadas $u=(a-100)/100$ y $v=(e-20)/10$ los valores propios son $-0{,}02318$ y $0{,}00256$, de nuevo de signos opuestos, como manda la [Proposición 13.8](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-inercia).

*Diagrama: **Dónde queda la silla.** Curvas de nivel del $\log$ precio ajustado en unidades codificadas, con escala ancha para que entren los datos y el punto estacionario. Las viviendas ocupan el rectángulo verde de la esquina ($u$ de −0,63 a 2,06; $v$ de −2 a 6). La silla está en $u=7{,}89$ y $v=41{,}95$, con sus dos ejes principales: el de $\lambda_1=-0{,}0232$, por donde la superficie baja, y el de $\lambda_2=0{,}0026$, por donde sube. A la derecha, la lectura: extrapolación pura, no hay casas así.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-6))

La lección vale para cualquier superficie ajustada: el análisis canónico describe la forma de $\hat y$, pero el punto estacionario solo se interpreta si cae dentro de la región de los datos y si los términos de segundo orden son significativos. Si hay una silla o una cresta, la metodología de superficies de respuesta sigue la dirección de subida con el **análisis de cresta** (*ridge analysis*), que busca el máximo de $\hat y$ sobre esferas de radio creciente alrededor del centro de los datos.

*Diagrama: **¿Qué hacer con el punto estacionario?** Un diagrama de decisión. ¿Los términos de segundo orden son significativos con la F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)? Si no (viviendas: $F=0{,}62$, $p=0{,}60$), el plano basta. Si sí: ¿$B$ es invertible? Si no, hay una cresta. Si lo es, se calcula $x_s$; ¿cae dentro de los datos? Si no (viviendas: 889 m² y 440 años), se describe la forma y no se interpreta el punto. Si cae dentro, los signos de los valores propios dicen máximo, mínimo o silla, y con silla o cresta se sigue con el análisis de cresta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-5))

> **Laboratorio interactivo: Análisis canónico paso a paso: diagonaliza la matriz de la forma cuadrática ajustada y mira los ejes de las curvas de nivel y el signo de cada valor propio**
>
> Elige la superficie (la ajustada a las viviendas en unidades codificadas, un cuenco, una cúpula, una silla girada o una cresta) o mueve los coeficientes. Avanza el paso de 1 a 4: la matriz $B$ y el vector $b$; el punto estacionario $x_s=-\frac12B^{-1}b$; la descomposición $B=P\Lambda P^\top$, con los ejes principales dibujados sobre las curvas de nivel; la forma canónica con los signos. Las curvas por encima de $\hat y_s$ salen en azul y las de abajo en naranja. Con las viviendas, cambia la ventana a «sobre la región de los datos» y mira que allí las curvas son casi rectas.
>
> ŷ = β₀ + b₁u + b₂v + B₁₁u² + 2B₁₂uv + B₂₂v², con u = (área − 100)/100 y v = (edad − 20)/10. Los ejes tienen la misma escala, para que los ejes principales se vean perpendiculares. Avanza el paso de 1 a 4.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-lab-3

### Práctica (en la terminal): Una superficie de segundo orden para el precio

Vas a ajustar la superficie de segundo orden del $\log$ precio en función del área y la edad, probar si hace falta la curvatura y clasificar el punto estacionario con los valores propios de $B$. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `superficie_precio.py` dentro de `modelos-lineales`.

```
"""Superficie de segundo orden del log del precio en función del área y la edad.

Uso: python superficie_precio.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])

# 1. Las seis columnas de la superficie de segundo orden, armadas a mano.
a, e = d["area"].to_numpy(float), d["edad"].to_numpy(float)
X = np.column_stack([np.ones(len(d)), a, e, a**2, e**2, a * e])
ajuste = sm.OLS(d["log_precio"].to_numpy(), X).fit()
b0, b1, b2, b11, b22, b12 = ajuste.params
print("Coeficientes (1, área, edad, área², edad², área·edad):")
print(np.array2string(ajuste.params, precision=4))
print(f"R² = {ajuste.rsquared:.4f}")

# 2. La misma superficie con fórmula: los coeficientes coinciden.
formula = smf.ols("log_precio ~ area + edad + I(area**2) + I(edad**2) + I(area*edad)", d).fit()
print("Con fórmula, máxima diferencia:", np.abs(formula.params.to_numpy() - ajuste.params).max())

# 3. ¿Hacen falta los términos de segundo orden? Prueba F contra el plano.
plano = smf.ols("log_precio ~ area + edad", d).fit()
f, p, gl = formula.compare_f_test(plano)
print(f"Plano contra cuadrática: F = {f:.3f} con {gl:.0f} y {formula.df_resid:.0f} gl, p = {p:.3f}")

# 4. Análisis canónico: matriz de segundo orden, punto estacionario y valores propios.
b = np.array([b1, b2])
B = np.array([[b11, b12 / 2], [b12 / 2, b22]])
x_s = -0.5 * np.linalg.solve(B, b)
y_s = b0 + 0.5 * b @ x_s
lam, P = np.linalg.eigh(B)
print("B =\n", B)
print(f"Punto estacionario: área {x_s[0]:.1f} m², edad {x_s[1]:.1f} años; log precio {y_s:.3f}")
print("Valores propios de B:", lam)
tipo = "máximo" if (lam < 0).all() else "mínimo" if (lam > 0).all() else "silla"
print("Tipo de punto estacionario:", tipo)
print(f"Datos: área de {a.min():.0f} a {a.max():.0f} m², edad de {e.min():.0f} a {e.max():.0f} años")

# 5. Las mismas cuentas en unidades codificadas: área en cientos de m² desde 100, edad en décadas desde 20.
D = np.diag([1 / 100, 1 / 10])          # x = c + D⁻¹ u  =>  B_u = D⁻¹ B D⁻¹
Bu = np.linalg.inv(D) @ B @ np.linalg.inv(D)
print("Valores propios en unidades codificadas:", np.linalg.eigvalsh(Bu))

# 6. Curvas de nivel de la superficie sobre la región de los datos.
A, E = np.meshgrid(np.linspace(37, 306, 200), np.linspace(0, 80, 200))
Z = b0 + b1 * A + b2 * E + b11 * A**2 + b22 * E**2 + b12 * A * E
fig, eje = plt.subplots(figsize=(7, 5))
niveles = eje.contour(A, E, np.exp(Z), levels=12, cmap="viridis")
eje.clabel(niveles, fmt="%.0f", fontsize=8)
eje.scatter(a, e, s=4, color="0.5", alpha=0.4)
eje.set_xlabel("área (m²)")
eje.set_ylabel("edad (años)")
eje.set_title(f"Precio ajustado (miles de dólares); punto estacionario: {tipo}, fuera del mapa")
plt.tight_layout()
plt.savefig("superficie_precio.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python superficie_precio.py
```

3. Mira la salida y la figura `superficie_precio.png`. Si tienes scikit-learn, `PolynomialFeatures(degree=2)` arma las mismas seis columnas (en otro orden).

**Qué observar:** los coeficientes son $4{,}1148$, $0{,}008443$, $-0{,}004009$, $-2{,}211\cdot10^{-6}$, $1{,}494\cdot10^{-5}$ y $-1{,}027\cdot10^{-5}$, con $R^2=0{,}6560$, y la fórmula da los mismos. La F del plano contra la cuadrática es $0{,}622$ con 3 y 994 grados de libertad ($p=0{,}601$). Los valores propios de $B$ son $-3{,}63\cdot10^{-6}$ y $1{,}64\cdot10^{-5}$: de signos opuestos, una silla, en 888,6 m² y 439,5 años, fuera de la región de los datos. En unidades codificadas los valores propios cambian ($-0{,}0232$ y $0{,}0026$) pero sus signos no: el signo dice el tipo de superficie.

## Bases ortogonales y por qué conviene centrar

> **Imagínalo así.** Para describir un punto en un mapa, dos calles perpendiculares son la mejor referencia: moverse por una no cambia la posición en la otra. Con dos calles casi paralelas, un error chico al leer una se convierte en un error enorme en la otra. Las columnas $x$ y $x^2$ sin centrar son calles casi paralelas.

Si todas las áreas son positivas, $x$ y $x^2$ crecen juntas. Con las 1000 viviendas, la correlación entre las columnas área y área² es $0{,}972$. Esa casi colinealidad, que el [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) mide con el factor de inflación de la varianza, infla la varianza de los coeficientes. El remedio es **centrar** (*centering*): usar $x-c$ y $(x-c)^2$ con $c$ cerca de la media.

**Proposición 13.10** (lo que centrar cambia y lo que no). Para cualquier $c$, las matrices $X=[\mathbf 1,\,x,\,x^2]$ y $X_c=[\mathbf 1,\,x-c\mathbf 1,\,(x-c)^2]$ (el cuadrado coordenada a coordenada) tienen el mismo espacio columna. En consecuencia $\hat Y$, la SCE (suma de cuadrados de los errores), $s^2$ y $R^2$ son los mismos, y los coeficientes se relacionan por

$$
\gamma_2=\beta_2,\qquad \gamma_1=\beta_1+2\beta_2c,\qquad \gamma_0=\beta_0+\beta_1c+\beta_2c^2,\tag{13.5}
$$

donde $\gamma$ son los de $X_c$. En particular, $\hat\gamma_1$ estima la pendiente de la parábola en $x=c$.

**Demostración · [Proposición 13.10](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-centrar).** Cada columna de $X_c$ es combinación de las de $X$: $x-c\mathbf 1=x-c\cdot\mathbf 1$ y $(x-c)^2=x^2-2c\,x+c^2\mathbf 1$. Así que $X_c=XT$ con

$$
T=\begin{pmatrix}1&-c&c^2\\0&1&-2c\\0&0&1\end{pmatrix},
$$

triangular con unos en la diagonal, invertible. Entonces $\operatorname{col}(X_c)=\operatorname{col}(X)$, la proyección $H$ es la misma (depende solo del subespacio, [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)) y también $\hat Y=HY$ y $e=(I-H)Y$. Como $X\hat\beta=\hat Y=X_c\hat\gamma=XT\hat\gamma$ y $X$ tiene rango completo, $\hat\beta=T\hat\gamma$, es decir $\hat\gamma=T^{-1}\hat\beta$; al desarrollar $\beta_0+\beta_1x+\beta_2x^2$ en potencias de $x-c$ salen las fórmulas [(13.5)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-centrar). Que $\gamma_1$ sea la pendiente en $c$: la derivada de $\gamma_0+\gamma_1(x-c)+\gamma_2(x-c)^2$ en $x=c$ es $\gamma_1$. $\blacksquare$

∎

Centrar no mejora el ajuste: cambia la pregunta que responde $\gamma_1$. Sin centrar, $\beta_1$ es la pendiente en un área de 0 m², donde no hay viviendas; centrado en la media, es la pendiente en la vivienda típica, y se estima mucho mejor porque ahí están los datos.

**Ejemplo 13.11** (área y área al cuadrado). Con $\log$ precio contra área y área²: sin centrar, $\hat\beta_1=0{,}008622$ con error estándar $0{,}000803$ y $\hat\beta_2=-3{,}484\cdot10^{-6}$ con error $3{,}029\cdot10^{-6}$ ($t=-1{,}15$: es la $F=1{,}32$ del término cuadrático en el [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html)). Centrado en $\bar x=109{,}14$, $\hat\gamma_1=0{,}007862$ con error $0{,}000224$, casi cuatro veces menor, y $\hat\gamma_2$ y su error son idénticos a los de antes. Se comprueba [(13.5)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-centrar): $0{,}008622+2(-3{,}484\cdot10^{-6})(109{,}14)=0{,}007862$. La correlación de las columnas baja de $0{,}972$ a $0{,}534$, y el **número de condición** (*condition number*) de $X^\top X$, el cociente entre su mayor y su menor valor propio, de $1{,}31\cdot10^{10}$ a $1{,}45\cdot10^{7}$. $R^2=0{,}6264$ en los dos casos.

*Diagrama: **Calles casi paralelas y calles que se cruzan.** Dos nubes, un punto por vivienda. A la izquierda, el área contra el área al cuadrado: casi una recta, correlación 0,972. A la derecha, el área centrada contra su cuadrado: una parábola, correlación 0,534. Las dos parejas generan el mismo plano dentro de $\mathbb R^{1000}$; la de la derecha da una base mejor condicionada.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-7))

El número de condición importa también para la computadora: con $1{,}31\cdot10^{10}$, invertir $X^\top X$ pierde unos diez de los dieciséis dígitos de la aritmética de doble precisión. Por eso `numpy.linalg.lstsq` y `statsmodels` no invierten $X^\top X$: usan la descomposición QR (en una matriz ortogonal por una triangular superior) o la de valores singulares de $X$, cuyo número de condición es la raíz del de $X^\top X$ ([Análisis numérico](https://aaramirez.github.io/mate-analisis-numerico/temario.html) estudia esa estabilidad).

Centrar resuelve el grado 2. Para grados más altos, la solución completa es una base ortogonal.

**Definición 13.12** (polinomios ortogonales sobre los datos). Dados $x_1,\dots,x_n$, los **polinomios ortogonales** (*orthogonal polynomials*) de grado $0,1,\dots,g$ son los vectores $q_0,\dots,q_g\in\mathbb R^n$ que resultan de aplicar Gram-Schmidt ([Álgebra lineal avanzada, cap. 8](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html)) a las columnas $\mathbf 1,x,x^2,\dots,x^g$. Cada $q_k$ es un polinomio de grado $k$ evaluado en los datos, $\|q_k\|=1$ y $q_j^\top q_k=0$ si $j\ne k$.

**Proposición 13.13** (coeficientes estables y sumas de cuadrados separadas). Si $Q_g=[q_0,\dots,q_g]$ es una base ortonormal de $\operatorname{col}(X_g)$, con $X_g=[\mathbf 1,x,\dots,x^g]$, entonces $\hat Y=\sum_{k=0}^g(q_k^\top Y)\,q_k$: el coeficiente de $q_k$ es $\alpha_k=q_k^\top Y$, no cambia al subir el grado, y la suma de cuadrados que agrega el grado $k$ es $\alpha_k^2$. Bajo el modelo con errores $N(0,\sigma^2)$, los $\hat\alpha_k$ son independientes con varianza $\sigma^2$.

**Demostración · [Proposición 13.13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-base-ortogonal).** Gram-Schmidt construye $q_0,\dots,q_k$ como base ortonormal de $\operatorname{span}(\mathbf 1,\dots,x^k)$ para cada $k$, así que $\operatorname{col}(Q_g)=\operatorname{col}(X_g)$. La proyección sobre un subespacio con base ortonormal es $Q_gQ_g^\top$, luego $\hat Y=Q_gQ_g^\top Y=\sum_k(q_k^\top Y)q_k$, y cada coeficiente depende solo de su $q_k$, no de cuántos haya. Al pasar de grado $k-1$ a $k$, $\hat Y$ gana el término $\alpha_kq_k$, ortogonal a lo anterior, y por Pitágoras $\|\hat Y_k\|^2=\|\hat Y_{k-1}\|^2+\alpha_k^2$; como $\text{SCE}=\|Y\|^2-\|\hat Y\|^2$, el grado $k$ le quita $\alpha_k^2$. Por último, $\hat\alpha=Q_g^\top Y$ tiene covarianza $Q_g^\top(\sigma^2I)Q_g=\sigma^2I$, y siendo normal, sus coordenadas son independientes. $\blacksquare$

∎

**Ejemplo 13.14** (las 30 de La Colina en base ortogonal). Con las áreas de las 30 viviendas de La Colina y los signos elegidos para que el coeficiente principal de cada $q_k$ sea positivo, las coordenadas del precio son $\alpha_1=191{,}98$, $\alpha_2=-44{,}97$ y $\alpha_3=-5{,}74$. El grado 1 aporta $\alpha_1^2=36\,855$, que es exactamente la suma de cuadrados total menos la de los errores, $\text{SCT}-\text{SCE}=59\,065{,}7-22\,210{,}7$ de la recta del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html); el cuadrático agrega $2022$ y el cúbico, $33$. La prueba del término cuadrático es $F=2022{,}3/(20\,188{,}4/27)=2{,}70$ con 1 y 27 grados de libertad, $p=0{,}11$. Cómo encadenar esas pruebas para elegir el grado sin inflar el error es del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html).

*Diagrama: **Una base donde agregar un grado no mueve lo anterior.** Los valores de $q_1$, $q_2$ y $q_3$ en las 30 viviendas de La Colina, contra el área: una recta, una parábola y una cúbica, mutuamente ortogonales como vectores de $\mathbb R^{30}$. A la derecha, las coordenadas del precio en esa base y la suma de cuadrados que aporta cada grado.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-8))

En R, `poly(x, 3)` construye exactamente estas columnas y es la opción por omisión; `poly(x, 3, raw = TRUE)` da las potencias crudas. En Python, `numpy.polynomial` trae las familias clásicas (Legendre, Chebyshev, Hermite), que son ortogonales sobre un intervalo y no sobre los datos; `PolynomialFeatures` de scikit-learn da las potencias crudas.

> **Laboratorio interactivo: Centrar o no centrar: ajusta el área y el área al cuadrado sin centrar y centradas, y mira la correlación entre las dos columnas y los errores estándar**
>
> Mueve el centro $c$ de 0 a 250 m² y ajusta $\log\text{precio}=\gamma_0+\gamma_1(\text{área}-c)+\gamma_2(\text{área}-c)^2$ con las 1000 viviendas. Arriba, las dos columnas de la matriz de diseño una contra otra; abajo, la correlación entre ellas y el error estándar de $\hat\gamma_1$ en función de $c$. La lectura da los tres coeficientes con sus errores, el número de condición de $X^\top X$ y la SCE, que no cambia. Usa los botones para ir de «sin centrar» a «centrar en la media».
>
> Se ajusta log(precio) = γ₀ + γ₁(área − c) + γ₂(área − c)² con las 1000 viviendas. Cambiar c no cambia el espacio columna: cambia qué significan γ₀ y γ₁.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-lab-4

## Cuándo subir el grado y cuándo es sobreajuste

> **Imagínalo así.** Un estudiante que memoriza las respuestas de los exámenes viejos saca diez en esos exámenes y reprueba el nuevo. No aprendió la materia: aprendió el ruido de unos exámenes particulares. Un polinomio de grado alto hace lo mismo con los datos de ajuste.

Subir el grado nunca empeora el ajuste en los datos usados: es un hecho geométrico.

**Proposición 13.15** (la SCE no sube al subir el grado). Si $\operatorname{col}(X_0)\subseteq\operatorname{col}(X_1)$, entonces $\text{SCE}_1\le\text{SCE}_0$. En particular, con $n$ valores distintos de $x$, el polinomio de grado $n-1$ pasa por todos los puntos y $\text{SCE}=0$.

**Demostración · [Proposición 13.15](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-monotona).** $\hat Y_1$ es el punto de $\operatorname{col}(X_1)$ más cercano a $Y$, y $\hat Y_0$ es un punto de $\operatorname{col}(X_0)\subseteq\operatorname{col}(X_1)$, así que $\text{SCE}_1=\|Y-\hat Y_1\|^2\le\|Y-\hat Y_0\|^2=\text{SCE}_0$. Con grado $n-1$ y $n$ valores distintos, la [Proposición 13.3](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-vandermonde) dice que $X$ es $n\times n$ de rango $n$: $\operatorname{col}(X)=\mathbb R^n$, $\hat Y=Y$ y $\text{SCE}=0$. $\blacksquare$

∎

El error que importa es el de los datos que el modelo no vio. Cada coeficiente de más se lleva un poco del ruido, y esa parte se paga al predecir.

**Proposición 13.16** (el optimismo del error de ajuste). Sea $Y=X\beta+\varepsilon$ con $E\varepsilon=0$, $\operatorname{Var}\varepsilon=\sigma^2I$ y $X$ de $n\times p$ de rango $p$, y sea $Y^*$ una copia independiente de $Y$ en las mismas $x_i$. Entonces

$$
\frac1nE\|Y-\hat Y\|^2=\sigma^2\Bigl(1-\frac pn\Bigr),\qquad \frac1nE\|Y^*-\hat Y\|^2=\sigma^2\Bigl(1+\frac pn\Bigr).\tag{13.6}
$$

El error en los datos de ajuste subestima el de datos nuevos en $2p\sigma^2/n$, que crece con cada parámetro.

**Demostración · [Proposición 13.16](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-optimismo).** La primera es $E\,\text{SCE}=(n-p)\sigma^2$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Para la segunda, $Y^*-\hat Y=(Y^*-X\beta)-(\hat Y-X\beta)=\varepsilon^*-H\varepsilon$, porque $\hat Y=HY=X\beta+H\varepsilon$. Entonces $\|Y^*-\hat Y\|^2=\|\varepsilon^*\|^2-2\varepsilon^{*\top}H\varepsilon+\|H\varepsilon\|^2$. El primer término tiene esperanza $n\sigma^2$; el segundo, $0$, porque $\varepsilon^*$ es independiente de $\varepsilon$ y tiene media cero; el tercero, $E\,\varepsilon^\top H^\top H\varepsilon=E\,\varepsilon^\top H\varepsilon=\sigma^2\operatorname{tr}H=p\sigma^2$, porque $H$ es simétrica, idempotente y de traza $p$ ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)). Sumando, $(n+p)\sigma^2$. $\blacksquare$

∎

Esa corrección por $p$ es la idea de la $C_p$ de Mallows y del AIC (*Akaike information criterion*, criterio de información de Akaike), que el [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) usa para elegir modelos. Hay un segundo peligro, peor que el optimismo: fuera de la región de los datos un polinomio de grado alto no tiene ninguna razón para portarse bien. Carl Runge mostró en 1901 que, incluso sin ruido, interpolar una función suave con polinomios de grado creciente en puntos equiespaciados puede divergir cerca de los bordes; con ruido y fuera del rango, la curva se dispara.

**Ejemplo 13.17** (diez grados para La Colina). Se ajustan polinomios de grado 1 a 10 al precio contra el área de las 30 viviendas de La Colina (con el área estandarizada, para que las potencias no se desborden) y se evalúan en las otras 149 viviendas de La Colina. La raíz del **error cuadrático medio** (*mean squared error*, ECM), en miles de dólares:

| grado | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|---|
| ajuste (30) | 27,21 | 25,94 | 25,92 | 25,85 | 25,68 | 25,58 | 25,28 | 25,18 |
| nuevas en 57–188 m² (135) | 28,44 | 30,24 | 30,17 | 30,49 | 31,15 | 30,82 | 30,95 | 39,44 |
| todas las nuevas (149) | 34,07 | 47,57 | 53,49 | 39,89 | 471 | 1349 | 106 393 | 2 620 185 |

En el ajuste el error baja siempre, como manda la [Proposición 13.15](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-monotona). En las viviendas nuevas dentro del rango de áreas del ajuste, la recta es la mejor y el grado 10 es un 39 % peor. Al sumar las 14 viviendas nuevas fuera de ese rango (las nuevas van de 38 a 281 m²), los grados altos se disparan a precios absurdos. El AIC de las 30 elige el grado 2 (201,35 contra 202,21 de la recta), y la prueba F del [Ejemplo 13.14](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-ej-ortogonales) no encuentra curvatura: con 30 datos, la diferencia entre grado 1 y 2 está en el ruido.

*Diagrama: **El grado 10 memoriza.** A la izquierda, precio contra área en La Colina: las 30 viviendas del ajuste en azul, las demás en gris, y los polinomios de grado 1, 2 y 10; las líneas punteadas marcan el rango del ajuste, de 57 a 188 m². El de grado 10 serpentea entre los puntos azules y se escapa fuera del rango. A la derecha, la raíz del ECM contra el grado: la curva del ajuste baja siempre; la de las viviendas nuevas dentro del rango sube de 28,4 a 39,4.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-9))

> **Laboratorio interactivo: Sube el grado del polinomio y mira el error en los datos de ajuste y en datos nuevos**
>
> El polinomio se ajusta a las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) y se evalúa en las otras de La Colina, que no vio. Sube el grado de 1 a 10: arriba se mueve la curva sobre la nube, y abajo se marcan la raíz del ECM en el ajuste y en las nuevas. Marca la casilla para incluir las viviendas nuevas fuera del rango de 57 a 188 m² y mira cómo, con grados altos, el error se va a miles (la escala pasa a logarítmica). La lectura da el error de cada lado, el $R^2$ y el AIC de las 30.
>
> El polinomio se ajusta solo con las 30 viviendas de La Colina del cap. 1 (azules). Las otras de La Colina (grises) hacen de datos nuevos: el polinomio no las vio. Sube el grado y mira las dos curvas de error.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-lab-2

¿Cuándo, entonces, subir el grado? Cuando los residuos muestran curvatura contra una variable, cuando la teoría la pide (un rendimiento que primero sube y después baja) y cuando la prueba F de los términos nuevos, juntos, la confirma; y siempre comprobándolo con datos que no se usaron para ajustar, como hace la validación cruzada de [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/04-validacion.html). El equilibrio entre un modelo rígido y uno que persigue el ruido es el de sesgo y varianza ([Aprendizaje estadístico, cap. 6](https://aaramirez.github.io/aprendizaje-estadistico/06-sesgo-y-varianza.html)). Si hace falta mucha flexibilidad, un **spline** (*spline*), polinomios de grado bajo pegados en nudos, se porta mucho mejor en los bordes que un polinomio de grado alto, y sigue siendo lineal en los parámetros.

*Diagrama: **¿Subir el grado?** Un diagrama de decisión. ¿Hay curvatura en los residuos contra cada variable ([cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html))? Si no, quedarse con el modelo. Si sí, ¿basta una transformación, como el $\log$ de la respuesta? Si no, agregar un grado más, centrado o en base ortogonal, y probar los términos nuevos juntos con una F; si no es significativa, volver al grado anterior. Validar en datos nuevos. Si hace falta un grado alto, usar splines. Al costado, la regla que no cambia: nunca interpretar la superficie fuera de la región de los datos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#13-diagrama-10))

> **En la práctica.** **Superficies en el software y en la industria.** En `statsmodels`, las fórmulas aceptan `I(area**2)` y `area:edad`; en R, `lm(y ~ poly(area, edad, degree = 2))` ajusta la superficie completa y el paquete `rsm` hace el análisis canónico y el de cresta. scikit-learn arma las columnas con `PolynomialFeatures` y las encadena con `LinearRegression` en un `Pipeline`, sin errores estándar. Los modelos de valuación automática de viviendas (modelos hedónicos de precios) usan el área al cuadrado y la edad al cuadrado porque el valor por metro cuadrado no es constante; las superficies de respuesta se usan en química, farmacia y manufactura para encontrar las condiciones óptimas de un proceso, y en aprendizaje automático, para ajustar hiperparámetros con pocos experimentos.

## Ejercicios

**Ejercicio 13.1** ★☆☆. Encuentra el punto estacionario de $\hat y=10+2u-4v-u^2-2v^2+uv$ y clasifícalo.

**Pista.** $b=(2,-4)^\top$ y $B=\begin{pmatrix}-1&1/2\\1/2&-2\end{pmatrix}$.

**Solución.** $\det B=2-\frac14=\frac74$ y $B^{-1}=\frac47\begin{pmatrix}-2&-1/2\\-1/2&-1\end{pmatrix}$. Entonces $x_s=-\frac12B^{-1}b=-\frac27\bigl(-4+2,\;-1+4\bigr)^\top=(\frac47,-\frac67)^\top$ y $\hat y_s=10+\frac12(2\cdot\frac47+4\cdot\frac67)=10+\frac{16}7=12{,}29$. La traza es $-3<0$ y el determinante positivo: los dos valores propios son negativos ($\lambda=\frac{-3\pm\sqrt2}{2}$, es decir $-2{,}21$ y $-0{,}79$). Es un máximo.

**Ejercicio 13.2** ★☆☆. Con la matriz $B$ de las viviendas en unidades codificadas, $B_{11}=-0{,}02211$, $B_{22}=0{,}001494$ y $B_{12}=-0{,}005135$, comprueba sin calcular los valores propios que la superficie es una silla.

**Pista.** El producto de los valores propios es el determinante.

**Solución.** $\det B=(-0{,}02211)(0{,}001494)-(-0{,}005135)^2=-3{,}30\cdot10^{-5}-2{,}64\cdot10^{-5}=-5{,}94\cdot10^{-5}<0$. Como $\lambda_1\lambda_2=\det B<0$, tienen signos opuestos: silla. (El producto de los calculados, $-0{,}02318\cdot0{,}00256$, da lo mismo.)

**Ejercicio 13.3** ★★☆. Demuestra que, al centrar, $\operatorname{Var}\hat\gamma_1(c)=\operatorname{Var}\hat\beta_1+4c\operatorname{Cov}(\hat\beta_1,\hat\beta_2)+4c^2\operatorname{Var}\hat\beta_2$ y que su mínimo está en $c^*=-\operatorname{Cov}(\hat\beta_1,\hat\beta_2)/(2\operatorname{Var}\hat\beta_2)$. ¿Qué es $\hat\beta_1+2\hat\beta_2c^*$?

**Pista.** Usa [(13.5)](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#eq:glm13-centrar): $\hat\gamma_1=\hat\beta_1+2c\hat\beta_2$ es una combinación lineal de $\hat\beta$.

**Solución.** $\operatorname{Var}(\hat\beta_1+2c\hat\beta_2)=\operatorname{Var}\hat\beta_1+4c\operatorname{Cov}+4c^2\operatorname{Var}\hat\beta_2$, una parábola en $c$ con coeficiente principal positivo; su derivada $4\operatorname{Cov}+8c\operatorname{Var}\hat\beta_2$ se anula en $c^*$. Es la pendiente estimada en el área $c^*$, el punto donde la pendiente de la parábola se estima con menos varianza (cerca del centro de los datos).

**Ejercicio 13.4** ★★☆. Demuestra que la superficie de segundo orden en $k$ variables tiene $1+k+k(k+1)/2$ parámetros y calcula cuántas viviendas distintas, como mínimo, hacen falta para ajustarla con $k=2$. ¿Bastan seis viviendas cualesquiera?

**Pista.** Cuenta términos de grado 0, 1 y 2; para la segunda pregunta, piensa en seis viviendas con la misma edad.

**Solución.** Grado 0: 1; grado 1: $k$; grado 2: $k$ cuadrados y $\binom k2$ productos, en total $k+\frac{k(k-1)}2=\frac{k(k+1)}2$. Con $k=2$ son 6, así que hacen falta al menos 6 puntos distintos. No bastan seis cualesquiera: si todas tienen la misma edad, las columnas $\mathbf 1$, $e$ y $e^2$ son proporcionales y $X$ no tiene rango completo. En general, $X$ de $6\times6$ es singular exactamente cuando las seis viviendas están sobre una misma cónica del plano (área, edad): un vector del núcleo da los coeficientes de esa cónica.

**Ejercicio 13.5** ★★☆. Con los datos de las 30 viviendas de La Colina, verifica que la suma de cuadrados del grado 1 en base ortogonal, $\alpha_1^2=191{,}98^2$, coincide con $\text{SCR}$ de la recta del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), y explica por qué $\alpha_0^2=n\bar y^2$.

**Pista.** $q_0=\mathbf 1/\sqrt n$.

**Solución.** $191{,}98^2=36\,855$ y $\text{SCT}-\text{SCE}=59\,065{,}7-22\,210{,}7=36\,855{,}0$. Como $q_0=\mathbf 1/\sqrt{30}$, $\alpha_0=q_0^\top y=\sqrt{30}\,\bar y=\sqrt{30}\cdot128{,}19=702{,}1$, y $\alpha_0^2=30\bar y^2$: la suma de cuadrados del intercepto, que se resta para tener la SCT (suma de cuadrados total) centrada.

**Ejercicio 13.6** ★★★. Demuestra la [Proposición 13.8](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-inercia) directamente para $k=2$: si $D$ es invertible, $\det(D^\top BD)=\det(D)^2\det B$, y deduce que el tipo de punto (máximo o mínimo, silla) no cambia. Distingue máximo de mínimo con la traza de un caso concreto.

**Pista.** Con $k=2$, silla equivale a $\det<0$. Para máximo contra mínimo, mira el signo de $u^\top Bu$ en un vector cualquiera.

**Solución.** $\det(D^\top BD)=\det D^\top\det B\det D=\det(D)^2\det B$, con el mismo signo que $\det B$. Si $\det<0$ los dos son silla. Si $\det>0$, los dos valores propios tienen el mismo signo, que es el de $u^\top Mu$ para cualquier $u\ne0$. Como $u^\top D^\top BDu=(Du)^\top B(Du)$ y $Du\ne0$, ese signo es el mismo para $B$ y $D^\top BD$: un máximo sigue siendo máximo. Si $\det=0$, los dos tienen un valor propio nulo.

**Ejercicio 13.7** ★★★. Demuestra que el promedio de las varianzas de los valores ajustados es $\frac1n\sum_i\operatorname{Var}\hat Y_i=\sigma^2p/n$, la pieza de la [Proposición 13.16](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html#glm13-optimismo) que crece con $p$. ¿Qué dice esto de un polinomio de grado $n-1$?

**Pista.** $\operatorname{Var}\hat Y=\sigma^2H$.

**Solución.** $\operatorname{Var}\hat Y=\operatorname{Var}(HY)=H\sigma^2IH^\top=\sigma^2H$, así que $\sum_i\operatorname{Var}\hat Y_i=\sigma^2\operatorname{tr}H=\sigma^2p$. Con grado $n-1$, $p=n$ y cada $\hat Y_i=Y_i$ tiene varianza promedio $\sigma^2$: el ajuste copia el ruido entero, y el error en datos nuevos esperado es $2\sigma^2$, el doble del ruido.

**Ejercicio 13.8** ★★☆. Con la F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), comprueba que la prueba de la curvatura de las viviendas da $F=0{,}622$ a partir de $\text{SCE}_\text{plano}=49{,}3747$ y $\text{SCE}_\text{cuadrática}=49{,}2822$.

**Pista.** $q=3$ restricciones y $n-p=1000-6$.

**Solución.** $F=\dfrac{(49{,}3747-49{,}2822)/3}{49{,}2822/994}=\dfrac{0{,}03083}{0{,}04958}=0{,}622$, con 3 y 994 grados de libertad; el valor crítico al 5 % es $2{,}61$, así que no se rechaza ($p=0{,}601$).

## Con la IA

### Prompt para la IA: Clasifica superficies conmigo

```
Dame cinco superficies de segundo orden en dos variables con coeficientes enteros (al menos una silla girada, un máximo, un mínimo y una cresta). Para cada una yo calcularé la matriz $B$, el punto estacionario, los valores propios y el tipo. Corrígeme si olvido dividir el coeficiente del producto cruzado entre dos al armar $B$.
```

### Prompt para la IA: Revisa mi demostración de la forma canónica

```
Te voy a pasar mi demostración de que $\hat y=\hat y_s+\sum\lambda_iw_i^2$. Revisa dónde uso que $B$ es simétrica, que $B$ es invertible y que $P$ es ortogonal. Señala el primer paso equivocado sin darme la demostración correcta.
```

## La idea clave

Un modelo es lineal si lo es en sus parámetros: los cuadrados y los productos de las variables son columnas más de la matriz de diseño, y toda la teoría de la proyección sigue valiendo. La superficie de segundo orden $\beta_0+b^\top x+x^\top Bx$ tiene un punto estacionario en $-\frac12B^{-1}b$, y los signos de los valores propios de $B$, que no dependen de las unidades, deciden si es un máximo, un mínimo o una silla; en las viviendas es una silla lejísimos de los datos y la curvatura no es significativa. Centrar y usar bases ortogonales no cambia el ajuste, pero da coeficientes estables y bien estimados; subir el grado siempre baja el error de ajuste y, pasado un punto, sube el de los datos nuevos. **Una superficie curva es un modelo lineal en una base de polinomios, y su forma la decide una forma cuadrática.**

## Pruébate

### Pruébate

- **¿Por qué $\beta_0+\beta_1x+\beta_2x^2$ es un modelo lineal?**
  Respuesta: Porque $E\,Y$ es lineal en $\beta_0,\beta_1,\beta_2$; las potencias de $x$ son columnas fijas de la matriz de diseño.
- **¿Dónde está el punto estacionario de $\beta_0+b^\top x+x^\top Bx$?**
  Respuesta: En $x_s=-\frac12B^{-1}b$, si $B$ es invertible.
- **¿Qué dicen los signos de los valores propios de $B$?**
  Respuesta: Todos negativos: máximo; todos positivos: mínimo; mezclados: silla; alguno nulo: cresta.
- **¿Cambia el tipo de punto si el área se mide en cientos de m² en lugar de m²?**
  Respuesta: No: cambian los valores propios y los ejes, pero no sus signos (ley de inercia de Sylvester).
- **¿Qué cambia y qué no al centrar el área en el modelo con área²?**
  Respuesta: No cambian el ajuste, la SCE ni el coeficiente cuadrático; cambia el lineal, que pasa a ser la pendiente en el centro, con menor error estándar.
- **¿Por qué el error en los datos de ajuste es optimista?**
  Respuesta: Porque cada parámetro absorbe parte del ruido: en promedio subestima el error en datos nuevos en $2p\sigma^2/n$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el método del ascenso más pronunciado (*steepest ascent*) de Box y Wilson y cómo se combina con las superficies de primer orden?
   Pista: busca «steepest ascent response surface methodology».
2. ¿Qué es un diseño compuesto central y por qué permite estimar una superficie de segundo orden con pocos puntos?
   Pista: busca «central composite design».
3. ¿Por qué los nodos de Chebyshev evitan el fenómeno de Runge al interpolar con polinomios?
   Pista: busca «Chebyshev nodes Runge phenomenon».
4. ¿Qué es un spline cúbico natural y por qué se porta bien en los extremos de los datos?
   Pista: busca «natural cubic spline boundary behavior».
5. ¿Cómo se construyen los polinomios ortogonales de `poly()` en R con una recurrencia de tres términos?
   Pista: busca «three-term recurrence orthogonal polynomials poly R».

## Para saber más

### Para saber más

- [Response surface methodology](https://en.wikipedia.org/wiki/Response_surface_methodology) · la metodología de Box y Wilson, en inglés
- [Polynomial regression](https://en.wikipedia.org/wiki/Polynomial_regression) · la regresión polinomial como modelo lineal, en inglés
- [Sylvester's law of inertia](https://en.wikipedia.org/wiki/Sylvester%27s_law_of_inertia) · por qué los signos de una forma cuadrática no dependen de la base, en inglés
- [Runge's phenomenon](https://en.wikipedia.org/wiki/Runge%27s_phenomenon) · por qué un polinomio de grado alto se dispara en los bordes, en inglés
- [Overfitting](https://en.wikipedia.org/wiki/Overfitting) · el sobreajuste y cómo detectarlo, en inglés
- [PolynomialFeatures](https://scikit-learn.org/stable/modules/generated/sklearn.preprocessing.PolynomialFeatures.html) · las columnas polinomiales en scikit-learn, en inglés
- [numpy.polynomial](https://numpy.org/doc/stable/reference/routines.polynomials.html) · las familias de polinomios de NumPy, en inglés

---

# El modelo lineal multivariante

*La inmobiliaria no solo vende: también estima el alquiler de una vivienda comparable. El precio y el alquiler dependen de lo mismo (el área, el barrio) y sus errores se mueven juntos: si una casa sale cara para su tamaño, su alquiler también. Este capítulo ajusta las dos respuestas a la vez con el **modelo lineal multivariante**, estima la matriz de covarianzas de los errores, presenta la **distribución de Wishart**, demuestra que la **T² de Hotelling** es una F y compara las cuatro pruebas del análisis de la varianza multivariante (**Wilks, Pillai, Hotelling-Lawley y Roy**). Al final, un ejemplo donde dos pruebas separadas no ven nada y la prueba conjunta rechaza con fuerza.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html.

El material de Matemática está en proceso de curado: puede tener errores.

Todo el curso tuvo una sola respuesta, el $\log$ del precio. Aquí hay dos, y la pregunta deja de ser «¿influye el barrio en el precio?» para ser «¿influye el barrio en el precio y el alquiler, mirados juntos?». La herramienta es la misma proyección del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), aplicada a cada columna de respuestas; lo nuevo es la covarianza entre las columnas. Se usan el Cochran geométrico del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html), la prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) y la normal multivariante de [Probabilidad](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html).

## Una matriz de respuestas: precio de venta y precio de alquiler a la vez

> **Imagínalo así.** Un profesor pone notas de matemática y de física. Un estudiante que sale alto en una suele salir alto en la otra. Si el profesor compara dos grupos mirando cada nota por separado, puede no ver nada; pero si un grupo saca más en física de lo que su nota de matemática haría esperar, eso se ve solo mirando las dos notas juntas. Las respuestas correlacionadas se juzgan como pareja.

**Observación 14.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (`viviendas.py`, semilla 2026) con **dos respuestas**: el $\log$ del precio de venta (en miles de dólares) y el $\log$ del alquiler mensual de una vivienda comparable (en dólares). Los regresores son el área y el barrio, con Los Pinos de referencia: $p=7$ columnas y $n-p=993$ grados de libertad del error. Las dos respuestas tienen correlación $0{,}963$; sus residuos, después de quitar el área y el barrio, $0{,}845$.

**Definición 14.2** (modelo lineal multivariante). Con $m$ respuestas medidas en $n$ unidades, el **modelo lineal multivariante** (*multivariate linear model*) es

$$
Y=XB+\mathcal E,\tag{14.1}
$$

con $Y$ de $n\times m$ (una columna por respuesta), $X$ de $n\times p$ de rango $p$, $B$ de $p\times m$ (una columna de coeficientes por respuesta) y las filas $\varepsilon_1^\top,\dots,\varepsilon_n^\top$ de $\mathcal E$ independientes, cada una $N_m(0,\Sigma)$ con $\Sigma$ de $m\times m$ definida positiva.

Cada columna $y_{(j)}$ de $Y$ cumple el modelo de siempre, $y_{(j)}=X\beta_{(j)}+\varepsilon_{(j)}$ con $\varepsilon_{(j)}\sim N_n(0,\sigma_{jj}I)$; lo nuevo es que las columnas de error están correlacionadas entre sí: $\operatorname{Cov}(\varepsilon_{(j)},\varepsilon_{(k)})=\sigma_{jk}I_n$. Apilando las columnas, $\operatorname{vec}Y=(I_m\otimes X)\operatorname{vec}B+\operatorname{vec}\mathcal E$ con $\operatorname{Var}(\operatorname{vec}\mathcal E)=\Sigma\otimes I_n$, donde $\otimes$ es el **producto de Kronecker** (*Kronecker product*): un modelo lineal de una respuesta de tamaño $nm$ con errores correlacionados.

*Diagrama: **Una columna por respuesta.** $Y$ ($1000\times2$, $\log$ precio y $\log$ alquiler) es igual a $X$ ($1000\times7$: intercepto, área y cinco indicadoras de barrio) por $B$ ($7\times2$) más $\mathcal E$. Cada columna de $B$ son los coeficientes de una respuesta. Una fila de $\mathcal E$ es el error de una vivienda en las dos respuestas, $\varepsilon_i\sim N_2(0,\Sigma)$; las filas son independientes entre sí, pero dentro de cada fila los dos errores están correlacionados.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-1))

## Estimación de los parámetros y de la matriz de covarianzas

La primera sorpresa es que la correlación entre respuestas no cambia la estimación de $B$.

**Teorema 14.3** (estimación de B y Σ). En el modelo [(14.1)](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#eq:glm14-modelo), sea $\hat B=(X^\top X)^{-1}X^\top Y$ (mínimos cuadrados columna por columna) y $E=(Y-X\hat B)^\top(Y-X\hat B)=Y^\top(I-H)Y$, la matriz $m\times m$ de sumas de cuadrados y productos de los residuos. Entonces:

1. Para toda $B$, $(Y-XB)^\top(Y-XB)=E+(\hat B-B)^\top X^\top X(\hat B-B)$, así que $\hat B$ minimiza a la vez la traza, el determinante y cualquier función creciente (en el orden de matrices) de la matriz de residuos.
2. Los estimadores de máxima verosimilitud son $\hat B$ y $\hat\Sigma_{\text{MV}}=E/n$.
3. $E\,\hat B=B$, $\operatorname{Var}(\operatorname{vec}\hat B)=\Sigma\otimes(X^\top X)^{-1}$ y $\hat\Sigma=E/(n-p)$ es insesgado.

La idea: el término cruzado se anula porque el residuo es ortogonal a $\operatorname{col}(X)$, como en el [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), y eso vale para todas las columnas a la vez.

**Demostración · [Teorema 14.3](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-estimacion).** **1.** Escribe $Y-XB=(Y-X\hat B)+X(\hat B-B)$. Los productos cruzados son $(Y-X\hat B)^\top X(\hat B-B)$ y su transpuesta, y se anulan porque $X^\top(Y-X\hat B)=X^\top Y-X^\top X(X^\top X)^{-1}X^\top Y=0$. Queda $E+D^\top X^\top XD$ con $D=\hat B-B$, y $D^\top X^\top XD$ es semidefinida positiva y nula solo si $D=0$. Si $f$ es creciente en el orden de Loewner (como la traza o el determinante sobre las definidas positivas), $f(E+D^\top X^\top XD)\ge f(E)$.

**2.** La log-verosimilitud es, salvo constantes,

$$
\ell(B,\Sigma)=-\frac n2\log|\Sigma|-\frac12\operatorname{tr}\bigl(\Sigma^{-1}(Y-XB)^\top(Y-XB)\bigr),
$$

porque la densidad de la fila $i$ tiene exponente $-\frac12\varepsilon_i^\top\Sigma^{-1}\varepsilon_i$ y $\sum_i\varepsilon_i^\top\Sigma^{-1}\varepsilon_i=\operatorname{tr}(\Sigma^{-1}\mathcal E^\top\mathcal E)$. Por el punto 1, $\operatorname{tr}(\Sigma^{-1}(E+D^\top X^\top XD))=\operatorname{tr}(\Sigma^{-1}E)+\operatorname{tr}(\Sigma^{-1}D^\top X^\top XD)$, y el segundo sumando es $\ge0$ (traza del producto de dos semidefinidas): para cada $\Sigma$, el máximo en $B$ está en $\hat B$. Falta maximizar $g(\Sigma)=-n\log|\Sigma|-\operatorname{tr}(\Sigma^{-1}E)$. Con $E$ definida positiva, sean $\ell_1,\dots,\ell_m>0$ los valores propios de $E^{1/2}\Sigma^{-1}E^{1/2}$; entonces $\operatorname{tr}(\Sigma^{-1}E)=\sum\ell_i$ y $|\Sigma|^{-1}=\prod\ell_i/|E|$, así que $g=-n\log|E|+\sum_i(n\log\ell_i-\ell_i)$. Cada sumando $n\log\ell-\ell$ tiene su máximo en $\ell=n$, y todos los $\ell_i=n$ significa $E^{1/2}\Sigma^{-1}E^{1/2}=nI$, es decir $\Sigma=E/n$.

**3.** $\hat B=(X^\top X)^{-1}X^\top(XB+\mathcal E)=B+(X^\top X)^{-1}X^\top\mathcal E$, de media $B$. Para las columnas $j$ y $k$, $\operatorname{Cov}(\hat\beta_{(j)},\hat\beta_{(k)})=(X^\top X)^{-1}X^\top(\sigma_{jk}I)X(X^\top X)^{-1}=\sigma_{jk}(X^\top X)^{-1}$, que es el bloque $(j,k)$ de $\Sigma\otimes(X^\top X)^{-1}$. El insesgamiento de $E/(n-p)$ sale del [Teorema 14.7](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wishart-e): $E\sim W_m(\Sigma,n-p)$ y la media de una Wishart es los grados de libertad por $\Sigma$. $\blacksquare$

∎

Hay una razón más profunda para que la correlación no cambie $\hat B$. Por el teorema de Aitken del [cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html), el mejor estimador lineal insesgado con $\operatorname{Var}(\operatorname{vec}\mathcal E)=\Sigma\otimes I$ es el de mínimos cuadrados generalizados, y aquí coincide con el ordinario: $\bigl[(I\otimes X^\top)(\Sigma^{-1}\otimes I)(I\otimes X)\bigr]^{-1}(I\otimes X^\top)(\Sigma^{-1}\otimes I)=(\Sigma\otimes(X^\top X)^{-1})(\Sigma^{-1}\otimes X^\top)=I\otimes(X^\top X)^{-1}X^\top$. Arnold Zellner mostró en 1962 que esto deja de pasar si cada respuesta tiene sus propios regresores; ese modelo, el de **regresiones aparentemente no relacionadas** (*seemingly unrelated regressions*, SUR), es de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html).

**Ejemplo 14.4** (las dos regresiones de las viviendas). Las dos columnas de $\hat B$, con sus errores estándar:

| término | $\log$ precio | EE | $\log$ alquiler | EE |
|---|---|---|---|---|
| intercepto | 3,9707 | 0,0225 | 5,5378 | 0,0195 |
| área | 0,007825 | 0,000157 | 0,007785 | 0,000136 |
| Centro | 0,2536 | 0,0189 | 0,2604 | 0,0164 |
| El Parque | 0,1525 | 0,0196 | 0,1312 | 0,0170 |
| La Colina | 0,0496 | 0,0202 | 0,0365 | 0,0175 |
| San Rafael | −0,0921 | 0,0221 | −0,0960 | 0,0191 |
| El Puerto | −0,1544 | 0,0272 | −0,1761 | 0,0235 |

con $R^2$ de $0{,}746$ y $0{,}796$. La matriz de residuos y la covarianza estimada son

$$
E=\begin{pmatrix}36{,}383&26{,}654\\26{,}654&27{,}350\end{pmatrix},\qquad \hat\Sigma=\frac{E}{993}=\begin{pmatrix}0{,}03664&0{,}02684\\0{,}02684&0{,}02754\end{pmatrix},
$$

con correlación $0{,}02684/\sqrt{0{,}03664\cdot0{,}02754}=0{,}845$. Por el punto 3 del teorema, el coeficiente de un mismo término en las dos ecuaciones tiene esa misma correlación: los dos efectos del Centro, $0{,}2536$ y $0{,}2604$, se estiman con errores que van juntos.

*Diagrama: **Misma vivienda, mismo error.** Los residuos de las dos regresiones, un punto por vivienda: el del $\log$ precio en el eje horizontal y el del $\log$ alquiler en el vertical. La nube es una elipse inclinada, con la elipse del 95 % de una $N_2(0,\hat\Sigma)$ encima. Correlación $0{,}845$: si una casa sale cara para su área y su barrio, su alquiler también.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-2))

Por eso la región de confianza para los dos efectos del Centro a la vez no es el rectángulo de los dos intervalos, sino una elipse. Para una fila $\beta_j^\top$ de $B$ (un término, todas las respuestas), $\hat\beta_j\sim N_m(\beta_j,c_{jj}\Sigma)$ con $c_{jj}=[(X^\top X)^{-1}]_{jj}$, y la región es $\{\beta_j:(\hat\beta_j-\beta_j)^\top(c_{jj}\hat\Sigma)^{-1}(\hat\beta_j-\beta_j)\le k_\alpha\}$, con $k_\alpha$ de la T² de la sección de Hotelling ($k_{0{,}05}=6{,}02$ aquí).

*Diagrama: **La elipse y el rectángulo.** El efecto del Centro sobre el $\log$ precio (horizontal) y sobre el $\log$ alquiler (vertical). La elipse del 95 %, inclinada por la correlación $0{,}845$. El rectángulo continuo es el de los dos intervalos del 95 % por separado, que juntos cubren solo el 92,5 %; el punteado, el de Bonferroni, que cubre el 96,1 %. El punto P, a 1,59 y 1,52 errores estándar en cada coordenada, está dentro de los dos rectángulos y fuera de la elipse ($T^2=31{,}2$): cada valor es creíble solo, la pareja no.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-3))

> **Laboratorio interactivo: Dos respuestas correlacionadas: mira cómo la región de confianza conjunta es una elipse y no el rectángulo de las dos pruebas separadas**
>
> Mueve la correlación $\rho$ entre los dos estimadores y el nivel. Arrastra el punto P y mira si está dentro de la elipse y del rectángulo. Con semilla 2026 se simulan 2000 ajustes con la covarianza elegida (conocida, por eso la elipse usa la $\chi^2_2$), y la lectura compara la cobertura simulada de cada región con la exacta. Marca Bonferroni para ver el rectángulo que sí cubre al menos el nivel, a costa de ser más grande que la elipse en las esquinas.
>
> Arrastra el punto P (con el ratón o el dedo) para probar un valor de los dos coeficientes a la vez. Los errores estándar son los de las viviendas (0,0189 y 0,0164); la correlación de los dos estimadores es la de los residuos.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-lab-1

## La distribución de Wishart

> **Imagínalo así.** Si cada vivienda deja caer un palito en el plano, en la dirección de su error, la matriz $\sum z_iz_i^\top$ es la forma del manojo: con un palito es una línea; con muchos, una elipse que apunta hacia donde más se dispersan. La distribución de Wishart describe cómo varía la forma de ese manojo de una muestra a otra.

**Definición 14.5** (distribución de Wishart). Si $z_1,\dots,z_k$ son independientes con distribución $N_m(0,\Sigma)$, la matriz $W=\sum_{i=1}^kz_iz_i^\top$ tiene **distribución de Wishart** (*Wishart distribution*) con $k$ grados de libertad y matriz de escala $\Sigma$: $W\sim W_m(\Sigma,k)$. Con $m=1$ es $\sigma^2\chi^2_k$.

John Wishart la obtuvo en 1928 como la distribución de la matriz de sumas de cuadrados y productos de una muestra normal. Es a la covarianza lo que la $\chi^2$ es a la varianza.

**Proposición 14.6** (propiedades de la Wishart). Si $W\sim W_m(\Sigma,k)$:

1. $E\,W=k\Sigma$.
2. Para $A$ de $q\times m$, $AWA^\top\sim W_q(A\Sigma A^\top,k)$; en particular, $a^\top Wa\sim(a^\top\Sigma a)\,\chi^2_k$ para todo $a\ne0$ fijo.
3. Si $W_1\sim W_m(\Sigma,k_1)$ y $W_2\sim W_m(\Sigma,k_2)$ son independientes, $W_1+W_2\sim W_m(\Sigma,k_1+k_2)$.
4. Si $k\ge m$ y $\Sigma$ es definida positiva, $W$ es invertible con probabilidad 1.

**Demostración · [Proposición 14.6](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wishart-prop).** **1.** $E\,z_iz_i^\top=\operatorname{Var}z_i=\Sigma$, porque la media es cero; se suman $k$. **2.** $AWA^\top=\sum(Az_i)(Az_i)^\top$, y los $Az_i$ son independientes $N_q(0,A\Sigma A^\top)$. Con $A=a^\top$, $a^\top Wa=\sum(a^\top z_i)^2$ con $a^\top z_i\sim N(0,a^\top\Sigma a)$ independientes: $(a^\top\Sigma a)\chi^2_k$. **3.** Se concatenan las dos listas de vectores. **4.** $W=Z^\top Z$ con $Z$ de $k\times m$ de filas $z_i^\top$, y $W$ es invertible si y solo si $Z$ tiene rango $m$. Las filas $z_1,\dots,z_m$ son linealmente dependientes solo si alguna cae en el subespacio que generan las otras, que tiene dimensión $\le m-1$ y medida cero para la normal con $\Sigma$ definida positiva; así que con probabilidad 1 hay $m$ filas independientes. $\blacksquare$

∎

Para $k\ge m$, $W$ tiene densidad proporcional a $|W|^{(k-m-1)/2}\exp\bigl(-\tfrac12\operatorname{tr}(\Sigma^{-1}W)\bigr)$ sobre las matrices definidas positivas; se enuncia sin demostrar, y su estudio a fondo es de [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/temario.html). Lo que este capítulo necesita es de dónde aparece.

**Teorema 14.7** (la matriz de residuos es Wishart). En el modelo [(14.1)](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#eq:glm14-modelo), $E=Y^\top(I-H)Y\sim W_m(\Sigma,n-p)$, y $E$ es independiente de $\hat B$.

La idea es el Cochran geométrico del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html), hecho con las $m$ columnas a la vez: en una base ortonormal adaptada a $\operatorname{col}(X)$, las coordenadas de las filas de error son vectores normales independientes.

**Demostración · [Teorema 14.7](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wishart-e).** Sea $u_1,\dots,u_n$ una base ortonormal de $\mathbb R^n$ con $u_1,\dots,u_p$ base de $\operatorname{col}(X)$; entonces $I-H=\sum_{j>p}u_ju_j^\top$. Define $Z_j=\mathcal E^\top u_j=\sum_iu_{ij}\varepsilon_i\in\mathbb R^m$. Cada $Z_j$ es combinación lineal de los vectores normales independientes $\varepsilon_i$, luego el vector $(Z_1,\dots,Z_n)$ es normal conjunto, con $E\,Z_j=0$ y

$$
\operatorname{Cov}(Z_j,Z_l)=\sum_iu_{ij}u_{il}\Sigma=(u_j^\top u_l)\,\Sigma,
$$

que es $\Sigma$ si $j=l$ y $0$ si no. Siendo normales conjuntas e incorreladas, las $Z_j$ son independientes y $Z_j\sim N_m(0,\Sigma)$. Como $(I-H)X=0$, $(I-H)Y=(I-H)\mathcal E$, y

$$
E=\mathcal E^\top(I-H)\mathcal E=\sum_{j>p}\mathcal E^\top u_ju_j^\top\mathcal E=\sum_{j>p}Z_jZ_j^\top\sim W_m(\Sigma,n-p).
$$

Por otro lado, $\hat B-B=(X^\top X)^{-1}X^\top\mathcal E=(X^\top X)^{-1}X^\top H\mathcal E$ y $H\mathcal E=\sum_{j\le p}u_jZ_j^\top$ depende solo de $Z_1,\dots,Z_p$. Como $E$ depende solo de $Z_{p+1},\dots,Z_n$, son independientes. $\blacksquare$

∎

*Diagrama: **Por qué $E$ es Wishart, en cinco pasos.** Una base ortonormal de $\mathbb R^n$ cuyas primeras $p$ direcciones generan $\operatorname{col}(X)$; las coordenadas $Z_j=\mathcal E^\top u_j$ de las filas de error; las $Z_j$ son independientes y $N_m(0,\Sigma)$ porque la base es ortonormal; $E=\sum_{j>p}Z_jZ_j^\top$, una Wishart con $n-p$ grados de libertad; $\hat B$ usa solo las primeras $p$, así que es independiente de $E$. Al costado: es el Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) con una columna de respuestas por vez.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-5))

*Diagrama: **Una Wishart como suma de palitos.** A la izquierda, seis vectores $z_i\sim N_2(0,\Sigma)$ con correlación $0{,}8$ (semilla 2026), cada uno dibujado como un segmento: $z_iz_i^\top$ es una elipse aplastada. A la derecha, la elipse de $W=\sum z_iz_i^\top$ y, punteada, la de su media $6\Sigma$. La muestra apunta casi como la media, pero es más alargada.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-4))

Una observación que el laboratorio muestra: aunque $E\,W/k=\Sigma$, los valores propios de $W/k$ no son insesgados para los de $\Sigma$. Con $\Sigma=I$, el mayor valor propio de $W/k$ sale en promedio por encima de 1 y el menor por debajo, tanto más cuanto mayor es $m/k$; con $m$ y $k$ grandes, los valores propios se reparten entre $(1-\sqrt{m/k})^2$ y $(1+\sqrt{m/k})^2$, la ley de Marchenko y Pastur (1967). Con muchas respuestas y pocos datos, la covarianza estimada exagera las direcciones de mucha varianza y achica las de poca.

> **Laboratorio interactivo: Muestra matrices de Wishart y mira la distribución de sus valores propios al cambiar n**
>
> Elige la dimensión $m$ (2, 3 o 5) y los grados de libertad $k$. Con semilla 2026 se simulan 4000 matrices $W\sim W_m(I,k)$, por tandas, y se dibujan los histogramas del mayor y del menor valor propio de $W/k$, con la línea en 1 (el valor de la identidad) y los bordes de Marchenko-Pastur. La lectura compara la media de la diagonal y de fuera de la diagonal con la teoría ($E\,W=kI$) y da cuánto se apartan, en promedio, el mayor y el menor valor propio. Mueve $k$ de 5 a 200 con $m=5$.
>
> Cada muestra es W = z₁z₁ᵀ + … + zₖzₖᵀ con zᵢ ~ Nₘ(0, I). En promedio W/k es la identidad, cuyos valores propios valen todos 1; mira cuánto se apartan los de una muestra.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-lab-2

## La T² de Hotelling para una y dos medias vectoriales

La prueba $t$ de una media tiene su versión vectorial. Harold Hotelling la propuso en 1931.

**Definición 14.8** (T² de Hotelling). Con $X_1,\dots,X_n$ independientes $N_m(\mu,\Sigma)$, $\bar X$ la media y $S$ la covarianza muestral (con divisor $n-1$), la **T² de Hotelling** (*Hotelling's T²*) para $H_0:\mu=\mu_0$ es

$$
T^2=n(\bar X-\mu_0)^\top S^{-1}(\bar X-\mu_0).\tag{14.2}
$$

Para dos muestras independientes de tamaños $n_1,n_2$ con la misma $\Sigma$ y $H_0:\mu_1=\mu_2$, es $T^2=\frac{n_1n_2}{n_1+n_2}(\bar X_1-\bar X_2)^\top S_p^{-1}(\bar X_1-\bar X_2)$, con $S_p$ la covarianza combinada con $n_1+n_2-2$ grados de libertad.

Con $m=1$, $T^2=t^2$. La clave de la distribución es un lema que se demuestra con una proyección.

**Lema 14.9** (la esquina de la inversa de una Wishart). Si $W\sim W_m(I,k)$ con $k\ge m$, entonces $1/[W^{-1}]_{11}\sim\chi^2_{k-m+1}$.

**Demostración · [Lema 14.9](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-schur).** Escribe $W=Z^\top Z$ con $Z$ de $k\times m$ de entradas $N(0,1)$ independientes, y parte $Z=[z_1\;Z_2]$ con $z_1\in\mathbb R^k$ la primera columna y $Z_2$ de $k\times(m-1)$, de rango $m-1$ con probabilidad 1. Por la fórmula de la inversa por bloques (complemento de Schur),

$$
\frac1{[W^{-1}]_{11}}=z_1^\top z_1-z_1^\top Z_2(Z_2^\top Z_2)^{-1}Z_2^\top z_1=z_1^\top(I-P_{Z_2})z_1=\|(I-P_{Z_2})z_1\|^2,
$$

el cuadrado del residuo de proyectar $z_1$ sobre $\operatorname{col}(Z_2)$. Condicionado a $Z_2$, $z_1\sim N_k(0,I)$ (es independiente de $Z_2$) y $I-P_{Z_2}$ es la proyección sobre un subespacio fijo de dimensión $k-m+1$; por el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html), $\|(I-P_{Z_2})z_1\|^2\sim\chi^2_{k-m+1}$. Como esa ley condicional no depende de $Z_2$, es también la ley sin condicionar. $\blacksquare$

∎

**Teorema 14.10** (la T² es una F). Si $d\sim N_m(0,\Sigma)$ y $W\sim W_m(\Sigma,k)$ son independientes con $k\ge m$, entonces

$$
\frac{k-m+1}{km}\;k\,d^\top W^{-1}d\sim F_{m,\,k-m+1}.
$$

En particular, bajo $H_0$, $\frac{n-m}{m(n-1)}T^2\sim F_{m,n-m}$ para una muestra, y $\frac{n_1+n_2-m-1}{m(n_1+n_2-2)}T^2\sim F_{m,n_1+n_2-m-1}$ para dos.

La idea: girar el espacio para que $d$ apunte al primer eje; entonces $d^\top W^{-1}d$ es $\|d\|^2$ por la esquina de la inversa, y el lema da la χ² del denominador.

**Demostración · [Teorema 14.10](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-t2-f).** **Estandarizar.** Con $y=\Sigma^{-1/2}d\sim N_m(0,I)$ y $V=\Sigma^{-1/2}W\Sigma^{-1/2}\sim W_m(I,k)$ (propiedad 2), $d^\top W^{-1}d=y^\top V^{-1}y$, con $y$ y $V$ independientes.

**Girar.** Para $y\ne0$ (probabilidad 1), sea $Q$ ortogonal, función de $y$, con $Qy=\|y\|e_1$. Entonces $y^\top V^{-1}y=(Qy)^\top(QVQ^\top)^{-1}(Qy)=\|y\|^2[(QVQ^\top)^{-1}]_{11}$. Condicionado a $y$, $Q$ es fija y $QVQ^\top\sim W_m(QQ^\top,k)=W_m(I,k)$ por la propiedad 2, porque $V$ es independiente de $y$.

**El lema.** Condicionado a $y$, $\|y\|^2/(y^\top V^{-1}y)=1/[(QVQ^\top)^{-1}]_{11}\sim\chi^2_{k-m+1}$ por el [Lema 14.9](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-schur). Como esa ley no depende de $y$, la variable $U=\|y\|^2/(y^\top V^{-1}y)$ es $\chi^2_{k-m+1}$ e independiente de $y$, y por lo tanto de $\|y\|^2\sim\chi^2_m$.

**Cociente.** $d^\top W^{-1}d=\|y\|^2/U$, y $\frac{k-m+1}{m}\cdot\frac{\|y\|^2}U=\frac{\|y\|^2/m}{U/(k-m+1)}\sim F_{m,k-m+1}$. Para una muestra, $d=\sqrt n(\bar X-\mu_0)$ y $W=(n-1)S\sim W_m(\Sigma,n-1)$, independiente de $\bar X$ por el [Teorema 14.7](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wishart-e) con $X=\mathbf 1$; entonces $T^2=k\,d^\top W^{-1}d$ con $k=n-1$, y $k-m+1=n-m$. Para dos, $d=\sqrt{n_1n_2/(n_1+n_2)}(\bar X_1-\bar X_2)$ y $k=n_1+n_2-2$. $\blacksquare$

∎

*Diagrama: **De la T² a la F en cinco pasos.** Estandarizar con $\Sigma^{-1/2}$; escribir $T^2/k=d^\top W^{-1}d$ con $d$ normal y $W$ Wishart independientes; girar con $Q$ ortogonal para que $d$ apunte al primer eje; el complemento de Schur convierte la esquina de $W^{-1}$ en el residuo de una proyección, $\chi^2_{k-m+1}$, independiente de $d$; el cociente de dos χ² independientes da la $F_{m,k-m+1}$. Al costado, qué se usa: la independencia de $\bar X$ y $S$, la invariancia de la Wishart por giros, el Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-6))

La T² tiene otra lectura, que explica para qué sirve: es la peor prueba $t$ de todas las combinaciones lineales de las respuestas.

**Proposición 14.11** (la T² como unión de pruebas t). Para $a\in\mathbb R^m$, $a\ne0$, sea $t(a)=\sqrt n\,a^\top(\bar X-\mu_0)/\sqrt{a^\top Sa}$ la prueba $t$ de la combinación $a^\top X$. Entonces $T^2=\max_{a\ne0}t(a)^2$, y el máximo se alcanza en $a\propto S^{-1}(\bar X-\mu_0)$.

**Demostración · [Proposición 14.11](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-union).** Con $v=\bar X-\mu_0$ y $b=S^{1/2}a$, $t(a)^2=n(b^\top S^{-1/2}v)^2/(b^\top b)\le n\|S^{-1/2}v\|^2=nv^\top S^{-1}v=T^2$ por Cauchy-Schwarz, con igualdad si $b\propto S^{-1/2}v$, es decir $a\propto S^{-1}v$. $\blacksquare$

∎

Rechazar con la T² es lo mismo que encontrar alguna combinación con $t(a)^2$ grande, con un valor crítico que ya tiene en cuenta que se buscó la mejor: es la idea de Scheffé del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), en el espacio de las respuestas. Samarendra Nath Roy la convirtió en 1953 en el principio de **unión-intersección** (*union-intersection*).

**Ejemplo 14.12** (Centro contra El Parque). Las medias de ($\log$ precio; $\log$ alquiler) son $(5{,}0470;\,6{,}6167)$ en el Centro (239 ventas) y $(5{,}0058;\,6{,}5471)$ en El Parque (203). La diferencia es $\bar d=(0{,}0412;\,0{,}0696)$ y la covarianza combinada, con 440 grados de libertad,

$$
S_p=\begin{pmatrix}0{,}12767&0{,}11628\\0{,}11628&0{,}11532\end{pmatrix},
$$

con correlación $0{,}958$. Entonces $T^2=\frac{239\cdot203}{442}\bar d^\top S_p^{-1}\bar d=13{,}45$, $F=\frac{439}{2\cdot440}\,13{,}45=6{,}71$ con 2 y 439 grados de libertad, y $p=0{,}0013$. Por separado, la prueba $t$ del $\log$ precio da $t=1{,}21$ ($p=0{,}228$) y la del $\log$ alquiler $t=2{,}15$ ($p=0{,}032$), que no pasa Bonferroni ($0{,}025$). La combinación que más separa es $a\propto S_p^{-1}\bar d\propto(-0{,}82;\,1)$: $\log\text{alquiler}-0{,}82\log\text{precio}$, el alquiler en relación con el precio. En el Centro las viviendas se alquilan caro para lo que valen, y eso solo se ve mirando las dos respuestas juntas. En cambio La Colina contra Los Pinos da $T^2=1{,}47$, $F=0{,}73$ y $p=0{,}48$.

*Diagrama: **El origen cae fuera de la elipse.** El plano de la diferencia de medias entre el Centro y El Parque. La elipse del 95 % de la T², muy delgada porque las dos diferencias tienen correlación $0{,}958$; el rectángulo continuo de los dos intervalos $t$ y el punteado de Bonferroni. El origen («sin diferencia») está dentro del rectángulo de Bonferroni y fuera de la elipse (a 1,49 veces su radio en esa dirección): la diferencia observada va contra la correlación. A la derecha, las cifras de las pruebas separadas y de la conjunta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-7))

> **Laboratorio interactivo: La T² de Hotelling paso a paso: la diferencia de los vectores de medias de dos barrios, la covarianza combinada, la forma cuadrática y su conversión a una F**
>
> Elige dos barrios y avanza el paso de 1 a 5: las medias de ($\log$ precio; $\log$ alquiler), la diferencia, la covarianza combinada, la forma cuadrática $T^2$ y la $F$ con su valor p. En la vista «las viviendas de los dos barrios» se ven las dos nubes con sus medias y las elipses de $S_p$; en «la diferencia de medias», la elipse de confianza de la T², el rectángulo de las dos pruebas $t$ y el origen. La lectura da además las dos pruebas separadas y la combinación que más separa. Compara Centro con El Parque y La Colina con Los Pinos.
>
> Avanza el paso de 1 a 5: las medias, la diferencia, la covarianza combinada, la forma cuadrática T² y su paso a F. En la vista de la diferencia, la prueba rechaza si el origen (sin diferencia) queda fuera de la elipse.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-lab-4

## Pruebas de hipótesis: Wilks, Pillai, Hotelling-Lawley y Roy

Con más de dos grupos, o con covariables, la pregunta es una hipótesis lineal general sobre $B$, como en el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html): por ejemplo, «los cinco coeficientes de barrio valen cero en las dos respuestas». Se compara el modelo completo, con $\operatorname{col}(X)$, con el reducido, con $\operatorname{col}(X_0)\subset\operatorname{col}(X)$ de dimensión $p-q$.

**Definición 14.13** (matrices de hipótesis y de error). Con $P_X$ y $P_0$ las proyecciones sobre $\operatorname{col}(X)$ y $\operatorname{col}(X_0)$, la **matriz de error** es $E=Y^\top(I-P_X)Y$ y la **matriz de hipótesis** es $H=Y^\top(P_X-P_0)Y$, las dos de $m\times m$. (Esta $H$ no es la matriz sombrero: es el nombre que le da la literatura multivariante.) La matriz de residuos del modelo reducido es $E_0=Y^\top(I-P_0)Y=E+H$.

**Teorema 14.14** (H y E bajo la hipótesis nula). Si $XB\in\operatorname{col}(X_0)$ columna por columna (la hipótesis nula), entonces $H\sim W_m(\Sigma,q)$, $E\sim W_m(\Sigma,n-p)$, y $H$ y $E$ son independientes.

**Demostración · [Teorema 14.14](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-h-wishart).** Toma la base ortonormal del [Teorema 14.7](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wishart-e) con $u_1,\dots,u_{p-q}$ base de $\operatorname{col}(X_0)$ y $u_1,\dots,u_p$ base de $\operatorname{col}(X)$. Entonces $P_X-P_0=\sum_{p-q<j\le p}u_ju_j^\top$ e $I-P_X=\sum_{j>p}u_ju_j^\top$. Bajo $H_0$, $(P_X-P_0)XB=0$, así que $(P_X-P_0)Y=(P_X-P_0)\mathcal E$ y $H=\sum_{p-q<j\le p}Z_jZ_j^\top$; y $E=\sum_{j>p}Z_jZ_j^\top$. Las $Z_j$ son independientes $N_m(0,\Sigma)$, y las dos sumas usan índices disjuntos. $\blacksquare$

∎

*Diagrama: **Tres piezas ortogonales.** $\mathbb R^n$ partido en $\operatorname{col}(X_0)$ (dimensión $p-q=2$: intercepto y área), lo que agregan los barrios (dimensión $q=5$) y el complemento de $\operatorname{col}(X)$ (dimensión $n-p=993$). Cada columna de $Y$ se proyecta en las tres. $H$ junta las proyecciones sobre la pieza del medio; $E$, sobre la última. Son independientes, y bajo $H_0$ las dos son Wishart.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-8))

Con una sola respuesta, la F es el cociente $(H/q)/(E/(n-p))$. Con $m$ respuestas, $H$ y $E$ son matrices y no hay un único cociente: lo que no depende de cómo se midan las respuestas son los valores propios $\lambda_1\ge\dots\ge\lambda_s$ de $E^{-1}H$, con $s=\min(m,q)$ no nulos. Son reales y no negativos, porque $E^{-1}H$ es semejante a la matriz simétrica semidefinida $E^{-1/2}HE^{-1/2}$.

**Definición 14.15** (las cuatro estadísticas)

$$
\Lambda=\frac{|E|}{|E+H|}=\prod_i\frac1{1+\lambda_i},\qquad V=\operatorname{tr}\bigl(H(E+H)^{-1}\bigr)=\sum_i\frac{\lambda_i}{1+\lambda_i},
$$

$$
U=\operatorname{tr}(E^{-1}H)=\sum_i\lambda_i,\qquad \theta=\lambda_1 .
$$

Son la **lambda de Wilks** (*Wilks' lambda*, 1932), que rechaza si es chica; la **traza de Pillai** (*Pillai's trace*, 1955); la **traza de Hotelling-Lawley** (*Hotelling-Lawley trace*), y la **raíz mayor de Roy** (*Roy's largest root*); las tres últimas rechazan si son grandes.

Las igualdades con los valores propios salen de que $|E+H|/|E|=|I+E^{-1}H|=\prod(1+\lambda_i)$, y de que si $E^{-1}Hv=\lambda v$ entonces $(E+H)v=(1+\lambda)Ev$ y $(E+H)^{-1}Hv=\frac\lambda{1+\lambda}v$.

**Proposición 14.16** (la lambda de Wilks es la razón de verosimilitudes). La razón de verosimilitudes generalizada para $H_0$ es $\Lambda^{n/2}$.

**Demostración · [Proposición 14.16](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-wilks-rv).** Por el [Teorema 14.3](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-estimacion), el máximo de la log-verosimilitud del modelo completo se alcanza en $\hat\Sigma_{\text{MV}}=E/n$ y vale $-\frac n2\log|E/n|-\frac12\operatorname{tr}(nI_m)+c=-\frac n2\log|E/n|-\frac{nm}2+c$. El modelo reducido es otro modelo lineal multivariante, con $X_0$, y su máximo es el mismo con $E_0=E+H$. La razón de los dos máximos es $\exp\bigl(-\frac n2\log|E_0/n|+\frac n2\log|E/n|\bigr)=(|E|/|E+H|)^{n/2}$. $\blacksquare$

∎

Por el teorema de Wilks de [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), $-n\log\Lambda$ es aproximadamente $\chi^2_{mq}$; Bartlett mejoró la aproximación con el factor $n-p-\frac{m-q+1}2$ en lugar de $n$. La distribución exacta de $\Lambda$ (un producto de variables beta independientes) se enuncia sin demostración; de ella sale la aproximación F de C. R. Rao (1951), que es **exacta** cuando $m\le2$ o $q\le2$. Para Pillai y Hotelling-Lawley se usan aproximaciones F parecidas, y para Roy una F que es solo una **cota superior**: su valor p es optimista.

**Proposición 14.17** (con un solo grado de libertad, las cuatro coinciden). Si $q=1$, $H$ tiene rango 1, hay un solo $\lambda_1$ no nulo, y $\Lambda=1/(1+\lambda_1)$, $V=\lambda_1/(1+\lambda_1)$, $U=\theta=\lambda_1$. Bajo $H_0$, $\frac{n-p-m+1}m\lambda_1\sim F_{m,n-p-m+1}$ exactamente.

**Demostración · [Proposición 14.17](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-s1).** Con $q=1$, $H=Z_pZ_p^\top$ con $Z_p\sim N_m(0,\Sigma)$ independiente de $E\sim W_m(\Sigma,n-p)$. El único valor propio no nulo de $E^{-1}Z_pZ_p^\top$ es $Z_p^\top E^{-1}Z_p$ (con vector propio $E^{-1}Z_p$), y las cuatro fórmulas dan funciones crecientes de él (decreciente, la de Wilks). Por el [Teorema 14.10](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-t2-f) con $d=Z_p$, $W=E$ y $k=n-p$, $\frac{k-m+1}m\lambda_1\sim F_{m,k-m+1}$. $\blacksquare$

∎

**Ejemplo 14.18** (el barrio en las dos respuestas). Para «el barrio no influye en ninguna de las dos respuestas, dada el área» ($q=5$, $m=2$, $s=2$):

$$
H=\begin{pmatrix}17{,}212&17{,}674\\17{,}674&18{,}254\end{pmatrix},
$$

y los valores propios de $E^{-1}H$ son $\lambda_1=0{,}6675$ y $\lambda_2=0{,}00963$. Entonces $\Lambda=1/(1{,}6675\cdot1{,}00963)=0{,}5940$ ($F=59{,}03$ con 10 y 1984 gl, exacta porque $m=2$); $V=0{,}4098$ ($F=51{,}19$, 10 y 1986); $U=0{,}6771$ ($F=67{,}13$, 10 y 1485,3), y $\theta=0{,}6675$ ($F=132{,}57$, 5 y 993, cota superior). La de Bartlett da $-(993+1)\log0{,}5940=517{,}8$ con 10 grados de libertad. Las cuatro rechazan con valores p menores que $10^{-80}$. Casi todo el efecto está en una dirección ($\lambda_2$ es diminuto), y esa dirección es casi la del $\log$ alquiler: la F de Roy coincide con la F univariante del barrio en el $\log$ alquiler, $132{,}55$. Para el área ($q=1$) las cuatro son la misma prueba: $\Lambda=0{,}2333$ y $F=1630{,}3$ con 2 y 992 gl.

¿Cuál usar? Cuando el efecto está concentrado en una dirección, Roy es la más potente, y Wilks y Hotelling-Lawley le siguen; cuando está repartido en varias, Pillai. Pillai es además la más robusta a la falta de normalidad y a covarianzas distintas entre grupos, según los estudios de simulación de Olson (1974), y por eso muchos la informan primero.

*Diagrama: **Concentrado o repartido.** Valores p de las cuatro pruebas con dos respuestas, $q=5$ y 40 grados de libertad del error, en dos situaciones con la misma suma de valores propios, 0,5. Concentrado, $\lambda=(0{,}5;\,0)$: Wilks 0,084, Pillai 0,122, Hotelling-Lawley 0,062 y Roy 0,005; solo Roy rechaza. Repartido, $\lambda=(0{,}25;\,0{,}25)$: 0,051, 0,044, 0,062 y 0,100; solo Pillai rechaza. La línea marca 0,05.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-9))

> **Laboratorio interactivo: Wilks, Pillai, Hotelling-Lawley y Roy lado a lado: mueve los valores propios de E⁻¹H y mira cuándo coinciden las cuatro pruebas y cuándo la de Roy se adelanta**
>
> Con dos respuestas, mueve los dos valores propios $\lambda_1\ge\lambda_2$ de $E^{-1}H$, los grados de libertad del error $\nu$ y los de la hipótesis $q$. El plano $(\lambda_1,\lambda_2)$ muestra la frontera de rechazo al 5 % de cada prueba, y el punto, tus valores. La tabla da el valor de cada estadística, su aproximación F, los grados de libertad, el valor p y la decisión, con las fórmulas de `statsmodels`. Prueba los botones «Efecto concentrado» y «Efecto repartido», pon $q=1$ para ver las cuatro curvas juntarse, y carga el barrio de las viviendas.
>
> Dos respuestas (m = 2). Cada curva separa la zona donde su prueba no rechaza (cerca del origen) de la zona donde rechaza al 5 %. Con q = 1 solo hay un valor propio no nulo y las cuatro curvas coinciden.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-lab-3

### Práctica (en la terminal): MANOVA de las viviendas en Python y en R

Vas a ajustar las dos regresiones, estimar $\Sigma$ y correr las cuatro pruebas multivariantes del área y del barrio, en Python con `statsmodels` y en R con `manova`. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `manova_viviendas.py` dentro de `modelos-lineales`.

```
"""MANOVA del log del precio y el log del alquiler contra el área y el barrio.

Uso: python manova_viviendas.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.multivariate.manova import MANOVA
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])
d["log_alquiler"] = np.log(d["alquiler"])
lado_derecho = 'area + C(barrio, Treatment("Los Pinos"))'

# 1. Una regresión por respuesta: los coeficientes de B̂ son los de cada columna.
m_precio = smf.ols("log_precio ~ " + lado_derecho, d).fit()
m_alquiler = smf.ols("log_alquiler ~ " + lado_derecho, d).fit()
B = np.column_stack([m_precio.params, m_alquiler.params])
print("B̂ (columnas: log precio, log alquiler):")
for nombre, fila in zip(m_precio.params.index, B):
    nombre = nombre.replace('C(barrio, Treatment("Los Pinos"))[T.', "").rstrip("]")
    print(f"  {nombre:>10}  {fila[0]: .5f}  {fila[1]: .5f}")

# 2. La matriz E de los residuos y la covarianza estimada Σ̂ = E/(n − p).
R = np.column_stack([m_precio.resid, m_alquiler.resid])
E = R.T @ R
Sigma = E / m_precio.df_resid
print("Σ̂ =\n", Sigma.round(5))
print(f"Correlación de los residuos: {Sigma[0, 1] / np.sqrt(Sigma[0, 0] * Sigma[1, 1]):.3f}")

# 3. Las cuatro pruebas multivariantes de cada término.
manova = MANOVA.from_formula("log_precio + log_alquiler ~ " + lado_derecho, d)
print(manova.mv_test())

# 4. Las pruebas F de cada respuesta por separado, para el barrio.
for nombre, m in [("log precio", m_precio), ("log alquiler", m_alquiler)]:
    reducido = smf.ols(m.model.endog_names + " ~ area", d).fit()
    f, p, gl = m.compare_f_test(reducido)
    print(f"Barrio en {nombre}, sola: F = {f:.2f} con {gl:.0f} y {m.df_resid:.0f} gl")

# 5. Los residuos de las dos regresiones: no son independientes.
fig, eje = plt.subplots(figsize=(5.5, 5))
eje.scatter(R[:, 0], R[:, 1], s=6, alpha=0.5)
eje.set_xlabel("residuo del log precio")
eje.set_ylabel("residuo del log alquiler")
eje.set_title("Residuos de las dos regresiones")
plt.tight_layout()
plt.savefig("manova_viviendas.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python manova_viviendas.py
```

3. El mismo análisis en R. Guarda este guion como `manova_viviendas.R` en la misma carpeta y córrelo con R instalado (`Rscript manova_viviendas.R`) o, sin instalar nada, en [webR](https://webr.r-wasm.org/latest/): sube `viviendas.csv` con el panel de archivos y pega el guion en la consola.

```
d <- read.csv("viviendas.csv")
d$barrio <- relevel(factor(d$barrio), "Los Pinos")
Y <- cbind(log_precio = log(d$precio), log_alquiler = log(d$alquiler))
ajuste <- manova(Y ~ area + barrio, data = d)
coef(ajuste)
E <- crossprod(residuals(ajuste))
Sigma <- E / ajuste$df.residual
print(round(Sigma, 5))
print(cov2cor(Sigma))
for (prueba in c("Wilks", "Pillai", "Hotelling-Lawley", "Roy")) print(summary(ajuste, test = prueba))
summary.aov(ajuste)
```

**Qué observar:** los coeficientes de las dos columnas son los de la tabla del [Ejemplo 14.4](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-ej-b) en los dos programas, y $\hat\Sigma$ tiene correlación $0{,}845$. Para el barrio, las cuatro estadísticas son $0{,}5940$, $0{,}4098$, $0{,}6771$ y $0{,}6675$ en los dos, y todas rechazan; la F de Roy ($132{,}57$) se separa de las otras ($59{,}03$; $51{,}19$; $67{,}13$) porque es una cota superior y porque casi todo el efecto está en una dirección, la del $\log$ alquiler, cuya F por separado es $132{,}55$. Dos diferencias entre programas: R prueba el área sin ajustar por el barrio (sumas secuenciales: $\Lambda=0{,}2353$) y `statsmodels` ajustándola ($0{,}2333$); y para Hotelling-Lawley usan aproximaciones F distintas (1982 y 1485,3 grados de libertad del denominador).

## Por qué no basta con hacer una regresión por cada respuesta

Para estimar, sí basta: $\hat B$ son las regresiones separadas, y por el argumento de Aitken no hay estimador lineal insesgado mejor. Lo que no basta es la inferencia, por tres razones.

**La pregunta es conjunta.** «¿Difieren el Centro y El Parque?» es una pregunta sobre el vector de medias. Dos pruebas separadas miran dos direcciones fijas, los ejes, y la diferencia puede estar en otra: en el [Ejemplo 14.12](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-ej-t2) está en el cociente entre alquiler y precio, que ninguna de las dos mira, y la prueba conjunta da $p=0{,}0013$ donde las separadas, con Bonferroni, no rechazan.

**La incertidumbre es una elipse.** Los estimadores de las dos ecuaciones están correlacionados como los errores ($0{,}845$). Un rectángulo de intervalos separados cubre menos de lo prometido (92,5 % en lugar de 95 %) y, a la vez, incluye combinaciones que los datos descartan.

**El error de familia.** Con $m$ pruebas separadas al 5 %, la probabilidad de alguna falsa alarma sube con $m$. La prueba multivariante da una sola decisión con nivel exacto, y si rechaza, las pruebas univariantes de cada respuesta, o la dirección de Roy, dicen dónde está la diferencia.

Tampoco es gratis: si el efecto está en una sola respuesta y hay muchas otras sin relación, el MANOVA (*multivariate analysis of variance*, análisis de la varianza multivariante) diluye la señal y puede perder potencia frente a la prueba univariante de esa respuesta; si $m$ se acerca a $n-p$, $E$ se vuelve casi singular (el laboratorio de Wishart muestra por qué) y las pruebas dejan de funcionar. Y el modelo supone normalidad multivariante y la misma $\Sigma$ en todos los grupos.

*Diagrama: **¿MANOVA o regresiones separadas?** Un diagrama de decisión. ¿La pregunta es sobre varias respuestas a la vez? Si no, una regresión por respuesta. Si sí: ¿$m$ es chico frente a $n-p$? Si no, reducir la dimensión o hacer pruebas separadas con Bonferroni o FDR ([cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html)). ¿Los mismos regresores en todas las respuestas? Si no, regresiones aparentemente no relacionadas. Si sí, el modelo multivariante: $\hat B$ por columnas, $\hat\Sigma=E/(n-p)$, las cuatro pruebas y las elipses; revisar la normalidad y la igualdad de covarianzas; si rechaza, buscar qué respuesta o qué combinación.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#14-diagrama-10))

> **En la práctica.** **Varias respuestas en el software y en la industria.** En `statsmodels`, `MANOVA.from_formula` y `_MultivariateOLS`; en R, `lm(cbind(y1, y2) ~ x)` ajusta las dos columnas, `manova` y `summary(..., test = "Pillai")` hacen las pruebas, y `car::Manova` da las sumas de cuadrados parciales. En scikit-learn, `LinearRegression` acepta una `y` de varias columnas y da $\hat B$, sin inferencia. Los ensayos clínicos con varios desenlaces, los estudios de educación con varias pruebas por alumno y las pruebas A/B con varias métricas son problemas multivariantes; las plataformas de experimentos suelen tratarlos con pruebas separadas y una corrección por multiplicidad, y el MANOVA es la alternativa cuando las métricas están muy correlacionadas.

## Ejercicios

**Ejercicio 14.1** ★☆☆. Con los errores estándar del efecto del Centro ($0{,}01891$ y $0{,}01640$) y $\hat\Sigma$, comprueba que la covarianza de los dos estimadores es $\hat\sigma_{12}c_{jj}$ y que su correlación es $0{,}845$.

**Pista.** $c_{jj}=\text{EE}_1^2/\hat\sigma_{11}$.

**Solución.** $c_{jj}=0{,}01891^2/0{,}03664=0{,}009760$; también $0{,}01640^2/0{,}02754=0{,}009766$ (iguales salvo redondeo). La covarianza es $0{,}02684\cdot0{,}00976=0{,}000262$ y la correlación, $0{,}000262/(0{,}01891\cdot0{,}01640)=0{,}845$, la de los residuos: el factor $c_{jj}$ se cancela.

**Ejercicio 14.2** ★☆☆. Con $\lambda_1=0{,}6675$ y $\lambda_2=0{,}00963$, calcula las cuatro estadísticas del barrio.

**Pista.** Usa las fórmulas con los valores propios de la [Definición 14.15](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-cuatro).

**Solución.** $\Lambda=1/(1{,}6675\cdot1{,}00963)=0{,}5940$; $V=0{,}6675/1{,}6675+0{,}00963/1{,}00963=0{,}4003+0{,}0095=0{,}4098$; $U=0{,}6771$; $\theta=0{,}6675$.

**Ejercicio 14.3** ★★☆. Demuestra que con $m=1$ la T² de dos muestras es el cuadrado del estadístico $t$ de Student y que el teorema da $t^2\sim F_{1,n_1+n_2-2}$.

**Pista.** Con $m=1$, $S_p$ es un número.

**Solución.** $T^2=\frac{n_1n_2}{n_1+n_2}(\bar x_1-\bar x_2)^2/s_p^2=\bigl((\bar x_1-\bar x_2)/(s_p\sqrt{1/n_1+1/n_2})\bigr)^2=t^2$. El factor es $\frac{n_1+n_2-1-1}{1\cdot(n_1+n_2-2)}=1$ y los grados de libertad, $1$ y $n_1+n_2-2$: $t^2\sim F_{1,n_1+n_2-2}$, que es lo mismo que $t\sim t_{n_1+n_2-2}$.

**Ejercicio 14.4** ★★☆. Con los datos del [Ejemplo 14.12](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-ej-t2), calcula la T² a mano: la matriz $V=S_p(1/239+1/203)$, su inversa y $\bar d^\top V^{-1}\bar d$.

**Pista.** $1/239+1/203=0{,}009110$.

**Solución.** $V=\begin{pmatrix}0{,}0011631&0{,}0010593\\0{,}0010593&0{,}0010506\end{pmatrix}$, $\det V=1{,}2220\cdot10^{-6}-1{,}1221\cdot10^{-6}=0{,}999\cdot10^{-7}$. Entonces $\bar d^\top V^{-1}\bar d=(0{,}0010506\cdot0{,}0412^2-2\cdot0{,}0010593\cdot0{,}0412\cdot0{,}0696+0{,}0011631\cdot0{,}0696^2)/\det V=(1{,}783-6{,}075+5{,}634)\cdot10^{-6}/0{,}999\cdot10^{-7}\approx13{,}4$. Con todos los decimales, $13{,}45$. El determinante es chico porque la correlación es $0{,}958$: por eso un desvío contra la correlación pesa tanto.

**Ejercicio 14.5** ★★☆. Demuestra la propiedad 2 de la Wishart para $a^\top Wa$ y úsala para probar que cada elemento diagonal de $\hat\Sigma$ cumple $(n-p)\hat\sigma_{jj}/\sigma_{jj}\sim\chi^2_{n-p}$.

**Pista.** Toma $a=e_j$.

**Solución.** $a^\top Wa=\sum_i(a^\top z_i)^2$ con $a^\top z_i\sim N(0,a^\top\Sigma a)$ independientes, así que $a^\top Wa/(a^\top\Sigma a)\sim\chi^2_k$. Con $W=E\sim W_m(\Sigma,n-p)$ y $a=e_j$: $E_{jj}/\sigma_{jj}=(n-p)\hat\sigma_{jj}/\sigma_{jj}\sim\chi^2_{n-p}$, el resultado de una respuesta del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html).

**Ejercicio 14.6** ★★★. Demuestra que $\Lambda$, $V$, $U$ y $\theta$ no cambian si las respuestas se transforman con $Y\mapsto YA$, con $A$ de $m\times m$ invertible (por ejemplo, cambiar de unidades o usar $\log$ alquiler $-\log$ precio en lugar de $\log$ alquiler).

**Pista.** $E\mapsto A^\top EA$ y $H\mapsto A^\top HA$.

**Solución.** Las proyecciones actúan por la izquierda, así que $E_A=(YA)^\top(I-P_X)(YA)=A^\top EA$ y $H_A=A^\top HA$. Entonces $E_A^{-1}H_A=A^{-1}E^{-1}(A^\top)^{-1}A^\top HA=A^{-1}(E^{-1}H)A$, semejante a $E^{-1}H$: mismos valores propios, y las cuatro estadísticas dependen solo de ellos.

**Ejercicio 14.7** ★★★. Demuestra que $\hat\Sigma_{\text{MV}}=E/n$ es sesgado y calcula su sesgo; con $n=1000$ y $p=7$, ¿cuánto vale el factor?

**Pista.** $E\,E=(n-p)\Sigma$.

**Solución.** $E(E/n)=\frac{n-p}n\Sigma$, con sesgo $-\frac pn\Sigma$. Con $n=1000$ y $p=7$, el factor es $0{,}993$: subestima en 0,7 %. Es la versión matricial del divisor $n$ contra $n-p$ de una respuesta.

**Ejercicio 14.8** ★★☆. Comprueba que para el área ($q=1$) la F de las cuatro pruebas es $1630{,}3$ a partir de $U=3{,}2869$, y explica de dónde salen los grados de libertad 2 y 992.

**Pista.** Usa la [Proposición 14.17](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html#glm14-s1) con $n-p=993$ y $m=2$.

**Solución.** $F=\frac{n-p-m+1}m\lambda_1=\frac{993-2+1}{2}\,3{,}2869=496\cdot3{,}2869=1630{,}3$, con $m=2$ y $n-p-m+1=992$ grados de libertad.

## Con la IA

### Prompt para la IA: ¿Una prueba conjunta o varias separadas?

```
Dame cinco situaciones con varias respuestas (dos medidas muy correlacionadas, diez métricas de un experimento casi independientes, un efecto que solo está en una respuesta, más respuestas que datos, grupos con covarianzas distintas). Para cada una yo diré si usaría un MANOVA, cuál de las cuatro estadísticas o pruebas separadas con qué corrección. Corrígeme y explica qué perdería con la otra opción.
```

### Prompt para la IA: Revisa mi demostración de que la T² es una F

```
Te voy a pasar mi demostración de que $\frac{n-m}{m(n-1)}T^2\sim F_{m,n-m}$. Revisa dónde uso la independencia de $\bar X$ y $S$, la invariancia de la Wishart por giros y el complemento de Schur, y si justifico que la χ² del denominador es independiente del numerador. Señala el primer paso equivocado sin darme la demostración correcta.
```

## La idea clave

Con varias respuestas, $Y=XB+\mathcal E$ se estima columna por columna, porque la correlación entre respuestas no cambia el mejor estimador de $B$; pero sí cambia la inferencia. La matriz de residuos es Wishart por el mismo argumento de Cochran de una respuesta, la T² de Hotelling es una F por un giro y un complemento de Schur, y las cuatro pruebas multivariantes leen de formas distintas los valores propios de $E^{-1}H$. En las viviendas, el Centro y El Parque no difieren en el precio ni, con Bonferroni, en el alquiler por separado, pero sí en la pareja: la diferencia va contra la correlación. **Con varias respuestas correlacionadas, la incertidumbre es una elipse: probar cada una por separado ignora su forma.**

## Pruébate

### Pruébate

- **¿Por qué $\hat B$ del modelo multivariante son las regresiones separadas?**
  Respuesta: Porque el término cruzado se anula columna por columna y $\hat B$ minimiza la matriz de residuos en el orden de matrices; además, mínimos cuadrados generalizados con $\Sigma\otimes I$ da el mismo estimador.
- **¿Qué es una Wishart $W_m(\Sigma,k)$?**
  Respuesta: La ley de $\sum_{i=1}^kz_iz_i^\top$ con $z_i$ independientes $N_m(0,\Sigma)$; con $m=1$, $\sigma^2\chi^2_k$.
- **¿Qué distribución tiene $E$ y de qué es independiente?**
  Respuesta: $W_m(\Sigma,n-p)$, independiente de $\hat B$.
- **¿Qué factor convierte la T² de una muestra en una F?**
  Respuesta: $\frac{n-m}{m(n-1)}$, con $m$ y $n-m$ grados de libertad.
- **¿Cuándo coinciden las cuatro pruebas multivariantes?**
  Respuesta: Cuando hay un solo valor propio no nulo, por ejemplo con $q=1$; entonces dan la misma F exacta.
- **¿Cuándo se adelanta Roy?**
  Respuesta: Cuando el efecto está concentrado en una dirección; su F es una cota superior, así que su valor p es optimista.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba M de Box para la igualdad de matrices de covarianza y por qué es tan sensible a la falta de normalidad?
   Pista: busca «Box's M test sensitivity».
2. ¿Cómo se relaciona la dirección de la raíz mayor de Roy con el análisis discriminante lineal de Fisher?
   Pista: busca «Fisher linear discriminant MANOVA eigenvector».
3. ¿Qué es el análisis de correlación canónica y qué tiene que ver con los valores propios de $E^{-1}H$?
   Pista: busca «canonical correlation analysis multivariate regression».
4. ¿Qué es el estimador de encogimiento de Ledoit y Wolf y por qué corrige la dispersión de los valores propios de una covarianza estimada?
   Pista: busca «Ledoit Wolf shrinkage covariance eigenvalues».
5. ¿Cómo se analizan las medidas repetidas (la misma vivienda tasada varios años) con un modelo multivariante, y qué es la esfericidad de Mauchly?
   Pista: busca «repeated measures MANOVA sphericity Mauchly».

## Para saber más

### Para saber más

- [Wishart distribution](https://en.wikipedia.org/wiki/Wishart_distribution) · definición, propiedades y densidad, en inglés
- [Hotelling's T-squared distribution](https://en.wikipedia.org/wiki/Hotelling%27s_T-squared_distribution) · la T² de una y dos muestras y su relación con la F, en inglés
- [Multivariate analysis of variance](https://en.wikipedia.org/wiki/Multivariate_analysis_of_variance) · el MANOVA y sus cuatro estadísticas, en inglés
- [Marchenko–Pastur distribution](https://en.wikipedia.org/wiki/Marchenko%E2%80%93Pastur_distribution) · cómo se reparten los valores propios de una covarianza estimada, en inglés
- [statsmodels MANOVA](https://www.statsmodels.org/stable/generated/statsmodels.multivariate.manova.MANOVA.html) · la clase de Python que usa la práctica, en inglés
- [summary.manova](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/summary.manova.html) · las pruebas multivariantes en R, en inglés
