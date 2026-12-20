---
titulo: "Heterocedasticidad, autocorrelación y mínimos cuadrados generalizados"
curso: "Modelos lineales"
posicion: "Capítulo 08 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
