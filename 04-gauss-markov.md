---
titulo: "Los supuestos de Gauss-Markov y de Laplace-Gauss"
curso: "Modelos lineales"
posicion: "Capítulo 04 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
