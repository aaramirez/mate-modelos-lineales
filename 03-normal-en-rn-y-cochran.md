---
titulo: "La distribución normal en Rⁿ y el teorema de Cochran"
curso: "Modelos lineales"
posicion: "Capítulo 03 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
