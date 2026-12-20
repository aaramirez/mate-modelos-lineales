---
titulo: "Multicolinealidad y la búsqueda de la mejor ecuación"
curso: "Modelos lineales"
posicion: "Capítulo 09 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
