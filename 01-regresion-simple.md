---
titulo: "El modelo de regresión lineal simple"
curso: "Modelos lineales"
posicion: "Capítulo 01 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
