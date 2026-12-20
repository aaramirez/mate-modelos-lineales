---
titulo: "El modelo lineal multivariante"
curso: "Modelos lineales"
posicion: "Capítulo 14 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
