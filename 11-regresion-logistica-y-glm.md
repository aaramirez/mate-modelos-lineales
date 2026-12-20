---
titulo: "Regresión logística y modelos lineales generalizados"
curso: "Modelos lineales"
posicion: "Capítulo 11 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
