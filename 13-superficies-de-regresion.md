---
titulo: "Estimación paramétrica de superficies de regresión"
curso: "Modelos lineales"
posicion: "Capítulo 13 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
