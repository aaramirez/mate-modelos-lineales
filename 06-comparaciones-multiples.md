---
titulo: "Contrastes y comparaciones múltiples"
curso: "Modelos lineales"
posicion: "Capítulo 06 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
