---
titulo: "Modelos de efectos aleatorios y componentes de la varianza"
curso: "Modelos lineales"
posicion: "Capítulo 12 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
