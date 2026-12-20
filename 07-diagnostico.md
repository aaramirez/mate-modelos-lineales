---
titulo: "Diagnóstico: residuos, puntos atípicos e influyentes"
curso: "Modelos lineales"
posicion: "Capítulo 07 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Diagnóstico: residuos, puntos atípicos e influyentes

*Un modelo ajustado siempre da números: coeficientes, errores estándar, valores p. Si esos números valen depende de supuestos que el ajuste no revisa. Este capítulo enseña a leer los **residuos** para encontrar lo que el modelo no explica: define los residuos estandarizados y estudentizados y demuestra que estos siguen una t exacta; usa gráficos de residuos y de residuos parciales para ver curvaturas y embudos; elige una transformación con **Box-Cox**; mide el **apalancamiento** con la diagonal de la matriz sombrero y la **influencia** con la distancia de Cook y DFFITS, y demuestra cuánto se sesga un coeficiente cuando se omite una variable relevante.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html.

El material de Matemática está en proceso de curado: puede tener errores.

Los capítulos anteriores supusieron que el modelo $Y=X\beta+\varepsilon$ es correcto: la media es lineal en las variables, los errores tienen la misma varianza, no se correlacionan y, para las pruebas exactas, son normales. Con esos supuestos el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dio las leyes de $\hat\beta$ y $s^2$, y el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), la prueba F. Este capítulo da las herramientas para revisar cada supuesto con los datos. Usa la matriz sombrero $H=X(X^\top X)^{-1}X^\top$ y el teorema de Frisch-Waugh-Lovell del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html).

## Residuos crudos, estandarizados y estudentizados

> **Imagínalo así.** Un médico no mira el termómetro una sola vez: compara cada lectura con lo que espera de ese paciente. Una fiebre de 38 grados alarma en un adulto y no tanto en un niño que acaba de correr. Con los residuos pasa lo mismo: un residuo de 50 mil dólares dice poco hasta saber cuánto se esperaba que variara el residuo de *esa* vivienda.

**Observación 7.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (generadas por `viviendas.py`, semilla 2026): la recta simple del precio en niveles contra el área, $\hat y=3{,}70+1{,}2968\,x$ con $s=37{,}61$; el modelo de referencia, $\log(\text{precio})$ contra área, habitaciones, edad y barrio con Los Pinos de referencia ($p=9$, $R^2=0{,}7823$), y el mismo modelo con el precio en niveles ($R^2=0{,}759$). También las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

El **residuo** (*residual*) es $e=(I-H)Y$, la parte de $Y$ perpendicular a $\operatorname{col}(X)$. Aunque los errores $\varepsilon_i$ tengan todos la misma varianza, los residuos no.

**Proposición 7.2** (momentos de los residuos). Si $E\varepsilon=0$ y $\operatorname{Cov}\varepsilon=\sigma^2I$, entonces $Ee=0$, $\operatorname{Cov}e=\sigma^2(I-H)$ y $\operatorname{Cov}(e,\hat Y)=0$. En particular, $\operatorname{Var}e_i=\sigma^2(1-h_{ii})$.

**Demostración · [Proposición 7.2](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-var-e).** Como $(I-H)X=0$, $e=(I-H)(X\beta+\varepsilon)=(I-H)\varepsilon$, de media cero. Con $I-H$ simétrica e idempotente ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\operatorname{Cov}e=(I-H)\sigma^2I(I-H)^\top=\sigma^2(I-H)$. Además $\hat Y=HY$, y $\operatorname{Cov}(e,\hat Y)=(I-H)\sigma^2I\,H=\sigma^2(H-H^2)=0$. $\blacksquare$

∎

Los puntos con $h_{ii}$ grande, los alejados del centro de las variables, tienen residuos de varianza chica: la recta se les acerca. Para comparar residuos hay que dividirlos por su desviación.

**Definición 7.3** (residuos estandarizados y estudentizados). El **residuo estandarizado** (*standardized residual*, también llamado internamente estudentizado) es $r_i=e_i/\bigl(s\sqrt{1-h_{ii}}\bigr)$. El **residuo estudentizado** (*studentized residual*, o externamente estudentizado) es

$$
t_i=\frac{e_i}{s_{(i)}\sqrt{1-h_{ii}}},\tag{7.1}
$$

donde $s_{(i)}^2$ es el $s^2$ del modelo ajustado **sin** la observación $i$.

*Diagrama: **Tres maneras de medir el mismo residuo.** El residuo crudo $e_i$ está en las unidades del precio y su varianza es $\sigma^2(1-h_{ii})$. El estandarizado $r_i$ lo divide por su desviación estimada con $s$; el estudentizado $t_i$ la estima con $s_{(i)}$, sin la vivienda $i$, y por eso tiene distribución exacta. Abajo, la vivienda $i$ con su residuo como distancia vertical a la recta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-1))

Para calcular $s_{(i)}$ no hace falta reajustar el modelo $n$ veces. Todo sale de una fórmula para invertir una matriz a la que se le quita una fila.

**Lema 7.4** (Sherman-Morrison). Si $A$ es invertible y $1-u^\top A^{-1}u\ne0$, entonces $(A-uu^\top)^{-1}=A^{-1}+\dfrac{A^{-1}uu^\top A^{-1}}{1-u^\top A^{-1}u}$.

**Demostración · [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm).** Con $c=u^\top A^{-1}u$, multiplica: $(A-uu^\top)\bigl(A^{-1}+\frac{A^{-1}uu^\top A^{-1}}{1-c}\bigr)=I+\frac{uu^\top A^{-1}}{1-c}-uu^\top A^{-1}-\frac{u\,c\,u^\top A^{-1}}{1-c}=I+uu^\top A^{-1}\,\frac{1-(1-c)-c}{1-c}=I$. $\blacksquare$

∎

Sea $x_i^\top$ la fila $i$ de $X$, $X_{(i)}$ la matriz sin esa fila y $\hat\beta_{(i)}$ el estimador sin la observación $i$. Se supone $h_{ii}<1$, para que $X_{(i)}$ siga teniendo rango $p$.

**Proposición 7.5** (ajustar sin una observación)

$$
\hat\beta-\hat\beta_{(i)}=\frac{(X^\top X)^{-1}x_i\,e_i}{1-h_{ii}},\qquad y_i-x_i^\top\hat\beta_{(i)}=\frac{e_i}{1-h_{ii}},\qquad \text{SCE}_{(i)}=\text{SCE}-\frac{e_i^2}{1-h_{ii}}.\tag{7.2}
$$

**Demostración · [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i).** Con $A=X^\top X$, $X_{(i)}^\top X_{(i)}=A-x_ix_i^\top$ y $X_{(i)}^\top Y_{(i)}=X^\top Y-x_iy_i$. Como $x_i^\top A^{-1}x_i=h_{ii}$, el [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm) da

$$
\hat\beta_{(i)}=\Bigl(A^{-1}+\frac{A^{-1}x_ix_i^\top A^{-1}}{1-h_{ii}}\Bigr)(X^\top Y-x_iy_i)=\hat\beta-A^{-1}x_iy_i+\frac{A^{-1}x_i(\hat y_i-h_{ii}y_i)}{1-h_{ii}},
$$

y como $-y_i(1-h_{ii})+\hat y_i-h_{ii}y_i=-(y_i-\hat y_i)=-e_i$, queda la primera igualdad. Para la segunda, $y_i-x_i^\top\hat\beta_{(i)}=e_i+x_i^\top(\hat\beta-\hat\beta_{(i)})=e_i+h_{ii}e_i/(1-h_{ii})=e_i/(1-h_{ii})$.

Para la tercera, si $j\ne i$, $y_j-x_j^\top\hat\beta_{(i)}=e_j+h_{ji}e_i/(1-h_{ii})$. Al sumar los cuadrados sobre $j\ne i$ se usan dos hechos: $\sum_jh_{ji}e_j=(He)_i=0$, así que $\sum_{j\ne i}h_{ji}e_j=-h_{ii}e_i$; y $\sum_jh_{ji}^2=(H^2)_{ii}=h_{ii}$, así que $\sum_{j\ne i}h_{ji}^2=h_{ii}-h_{ii}^2$. Entonces

$$
\text{SCE}_{(i)}=(\text{SCE}-e_i^2)-\frac{2h_{ii}e_i^2}{1-h_{ii}}+\frac{e_i^2\,h_{ii}(1-h_{ii})}{(1-h_{ii})^2}=\text{SCE}-e_i^2\Bigl(1+\frac{h_{ii}}{1-h_{ii}}\Bigr)=\text{SCE}-\frac{e_i^2}{1-h_{ii}}.\qquad\blacksquare
$$

∎

El residuo $e_i/(1-h_{ii})$ es el **residuo de predicción** (*PRESS residual*): el error al predecir $y_i$ con un modelo que no la vio. Con él se demuestra la distribución exacta de $t_i$.

**Teorema 7.6** (distribución del residuo estudentizado). Si $\varepsilon\sim N(0,\sigma^2I)$ y $h_{ii}<1$, entonces $t_i\sim t_{n-p-1}$.

**Demostración · [Teorema 7.6](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-ti-t).** Por el [Lema 7.4](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sm), $x_i^\top(X_{(i)}^\top X_{(i)})^{-1}x_i=h_{ii}+h_{ii}^2/(1-h_{ii})=h_{ii}/(1-h_{ii})$. El estimador $\hat\beta_{(i)}$ y $s_{(i)}^2$ se calculan con las otras $n-1$ observaciones, independientes de $y_i$. Por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) aplicado al modelo sin la fila $i$, $\hat\beta_{(i)}\sim N\bigl(\beta,\sigma^2(X_{(i)}^\top X_{(i)})^{-1}\bigr)$, $(n-1-p)s_{(i)}^2/\sigma^2\sim\chi^2_{n-p-1}$ y los dos son independientes. Luego $y_i-x_i^\top\hat\beta_{(i)}$ es normal, de media $0$ y varianza $\sigma^2\bigl(1+h_{ii}/(1-h_{ii})\bigr)=\sigma^2/(1-h_{ii})$, e independiente de $s_{(i)}^2$. Así

$$
\frac{(y_i-x_i^\top\hat\beta_{(i)})\sqrt{1-h_{ii}}/\sigma}{s_{(i)}/\sigma}\sim t_{n-p-1},
$$

y por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i) el numerador es $e_i/\sqrt{1-h_{ii}}$: el cociente es $t_i$. $\blacksquare$

∎

El residuo estandarizado $r_i$ no tiene distribución t: $s$ incluye a $e_i$, y por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i), $r_i^2\le n-p$. Los dos se relacionan por $t_i=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$, una función creciente de $r_i$. Con $n$ grande casi coinciden; con $n$ chico y un residuo grande, $t_i$ es mucho mayor.

**Ejemplo 7.7** (la vivienda que se sale en La Colina). Con las 30 viviendas de La Colina, la de 129 m² y 248,9 mil tiene $e=91{,}80$ y $h=0{,}0560$; con $s=28{,}165$, $r=91{,}80/(28{,}165\sqrt{0{,}944})=3{,}355$. Sin ella, $\text{SCE}_{(i)}=22\,210{,}7-91{,}80^2/0{,}944=13\,284$, $s_{(i)}=22{,}18$ y $t=4{,}260$. Como hay 30 residuos y se mira el mayor, se compara con $t_{27;\,0{,}05/60}=3{,}49$ (Bonferroni, [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html)): es un atípico. Sin ella, la pendiente baja de 1,0005 a 0,924.

## Gráficos de residuos y de residuos parciales

Si el modelo es correcto, los residuos se ven como ruido. Cualquier forma en un gráfico de residuos es información que el modelo dejó pasar. Los gráficos básicos son los residuos contra los valores ajustados $\hat y_i$, contra cada variable, contra el orden de recolección (la fecha) y contra variables que no están en el modelo.

¿Por qué contra $\hat y$ y no contra $y$? Por la [Proposición 7.2](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-var-e), $e$ y $\hat Y$ no se correlacionan, y con intercepto $\sum e_i=0$ y $\sum e_i\hat y_i=0$: la recta de mínimos cuadrados de $e$ contra $\hat y$ es horizontal siempre, y lo que se vea será una forma no lineal. En cambio, $e$ contra $y$ tiene pendiente $1-R^2$ aunque el modelo sea perfecto (ejercicio), y engaña.

*Diagrama: **La galería de los residuos.** Cuatro gráficos de residuos contra ajustados, simulados con semilla 2026. Nube sin forma: el modelo está bien. Una U: falta un término no lineal. Un embudo que se abre: la varianza crece con la media. Un punto solo y lejos: un atípico. La línea punteada es el cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-2))

> **Laboratorio interactivo: La galería de residuos: identifica en seis gráficos cuál muestra curvatura, embudo, un atípico o nada; el laboratorio revela el modelo que generó cada uno**
>
> Cada gráfico sale de ajustar una recta por mínimos cuadrados a 80 puntos simulados con semilla. Elige en cada uno qué patrón ves y pulsa «Comprobar»: el recuadro se pinta de verde o naranja y aparece el modelo verdadero. Con «Otra semilla» la galería cambia; mira cuántas veces una nube sin forma parece tener algo.
>
> Residuos contra valores ajustados; la línea del cero está en el medio de cada gráfico.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-4

Con varias variables, el gráfico contra una $x_j$ mezcla su efecto con el de las demás. El **gráfico de residuos parciales** (*partial residual plot* o *component-plus-residual plot*) separa la parte de $x_j$: dibuja $e_i+\hat\beta_jx_{ij}$ contra $x_{ij}$.

**Proposición 7.8** (la pendiente del gráfico de residuos parciales). Si el modelo tiene intercepto, la recta de mínimos cuadrados de $e+\hat\beta_jx_j$ contra $x_j$ tiene pendiente exactamente $\hat\beta_j$.

**Demostración · [Proposición 7.8](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-parcial).** La pendiente es $\sum(x_{ij}-\bar x_j)(e_i+\hat\beta_jx_{ij})\big/\sum(x_{ij}-\bar x_j)^2$. Como $x_j$ y $\mathbf 1$ están en $\operatorname{col}(X)$ y $e$ es perpendicular a ese espacio, $\sum(x_{ij}-\bar x_j)e_i=0$, y queda $\hat\beta_j\sum(x_{ij}-\bar x_j)x_{ij}/\sum(x_{ij}-\bar x_j)^2=\hat\beta_j$. $\blacksquare$

∎

La recta del gráfico es el coeficiente del modelo, y lo que se aparta de ella es curvatura que el término lineal no captura. El gráfico de **variable agregada** (*added-variable plot*) del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), residuo contra residuo, tiene la misma pendiente por Frisch-Waugh-Lovell y además los mismos residuos $e$; el de residuos parciales conserva la escala de $x_j$ y deja ver mejor la forma.

*Diagrama: **El área entra de forma lineal.** Residuos parciales del área en el modelo de referencia con las mil viviendas: en horizontal el área, en vertical $e_i+0{,}007162\,x_i$. La recta naranja tiene la pendiente del modelo, $0{,}007162$; la curva verde punteada es un suavizado local (*lowess*) que casi coincide con ella. Si hubiera curvatura, la verde se separaría.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-3))

*Diagrama: **Qué hacer ante cada patrón.** Un árbol de decisión que parte del gráfico de residuos. ¿Curvatura? Agregar un término, transformar $x$ o usar polinomios ([cap. 13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html)). ¿Embudo? Transformar $y$, ponderar o usar errores robustos ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). ¿Colas pesadas en el gráfico cuantil-cuantil? Transformar $y$ o revisar los atípicos. ¿Un punto aparte? Verificar el dato, mirar Cook y DFFITS y reportar con y sin él. ¿Rachas en el orden de las fechas? Durbin-Watson y mínimos cuadrados generalizados ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). Si nada, el modelo pasa el diagnóstico.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-8))

## No linealidad y transformaciones: logaritmo y Box-Cox

El precio en niveles contra el área da residuos en embudo: las viviendas caras varían en decenas de miles de dólares y las baratas en miles. Es lo esperable si el área multiplica el precio en lugar de sumarle. Con $\log(\text{precio})=\beta_0+\beta_1\,\text{área}+\dots+\varepsilon$, un metro cuadrado más multiplica el precio por $e^{\beta_1}$: con $\beta_1=0{,}007162$, sube un 0,72 %. Además, si $Y$ tiene coeficiente de variación constante, $\operatorname{Var}(\log Y)\approx\operatorname{Var}(Y)/\mu^2$ es constante: el logaritmo estabiliza la varianza.

¿Por qué el logaritmo y no la raíz u otra potencia? George Box y David Cox propusieron en 1964 dejar que los datos elijan dentro de una familia.

**Definición 7.9** (transformación de Box-Cox). Para $y>0$ y $\lambda\in\mathbb R$, $y^{(\lambda)}=(y^\lambda-1)/\lambda$ si $\lambda\ne0$ y $y^{(0)}=\log y$. El modelo de **Box-Cox** (*Box-Cox transformation*) supone que, para algún $\lambda$, $y_i^{(\lambda)}=x_i^\top\beta+\varepsilon_i$ con $\varepsilon\sim N(0,\sigma^2I)$.

La familia es continua en $\lambda$, porque $(e^{\lambda\log y}-1)/\lambda\to\log y$ cuando $\lambda\to0$, y creciente en $y$ para cada $\lambda$. $\lambda=1$ es no transformar, $\lambda=\tfrac12$ la raíz, $\lambda=-1$ el recíproco.

**Proposición 7.10** (perfil de verosimilitud de Box-Cox). Salvo una constante, el máximo de la log-verosimilitud en $\beta$ y $\sigma^2$ con $\lambda$ fijo es

$$
\ell_p(\lambda)=-\frac n2\log\frac{\text{SCE}(\lambda)}{n}+(\lambda-1)\sum_{i=1}^n\log y_i,\tag{7.3}
$$

donde $\text{SCE}(\lambda)$ es la suma de cuadrados de los residuos al regresar $y^{(\lambda)}$ contra $X$.

**Demostración · [Proposición 7.10](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-perfil).** La densidad de $y_i$ se obtiene de la normal de $y_i^{(\lambda)}$ por cambio de variable, con jacobiano $dy^{(\lambda)}/dy=y^{\lambda-1}$. Entonces

$$
\ell(\beta,\sigma^2,\lambda)=-\frac n2\log(2\pi\sigma^2)-\frac{\|y^{(\lambda)}-X\beta\|^2}{2\sigma^2}+(\lambda-1)\sum\log y_i.
$$

Con $\lambda$ fijo, el máximo en $\beta$ es el de mínimos cuadrados y el máximo en $\sigma^2$ es $\text{SCE}(\lambda)/n$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Al sustituir, el segundo término vale $-n/2$, una constante. $\blacksquare$

∎

Sin el jacobiano, $\text{SCE}(\lambda)$ no se puede comparar entre valores de $\lambda$, porque cambia la escala de la respuesta. El intervalo de confianza para $\lambda$ sale del teorema de Wilks ([Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)): los $\lambda$ con $\ell_p(\lambda)\ge\ell_p(\hat\lambda)-\tfrac12\chi^2_{1;0{,}05}=\ell_p(\hat\lambda)-1{,}92$.

**Ejemplo 7.11** (Box-Cox del precio). Con todas las variables del modelo de referencia, el perfil tiene su máximo en $\hat\lambda=0{,}05$. En una rejilla de 0,05 en 0,05 el intervalo del 95 % va de 0 a 0,1 (con una rejilla fina, de −0,04 a 0,13), y $\lambda=1$ queda 259 unidades de log-verosimilitud por debajo. El logaritmo está dentro del intervalo y se interpreta en porcentajes: se elige $\lambda=0$. Si se aplica Box-Cox al precio solo, sin variables, el máximo está en $-0{,}37$: esa transformación vuelve simétrica la distribución marginal del precio, que es una mezcla de viviendas de todos los tamaños, y no los errores del modelo. Box-Cox se hace siempre con el modelo.

| $\lambda$ | 1 | 0,5 | 0 | −0,5 | −1 |
|---|---|---|---|---|---|
| asimetría de los residuos | 1,486 | 0,338 | −0,065 | −0,417 | −0,866 |
| curtosis | 12,45 | 4,06 | 3,12 | 3,37 | 4,48 |
| Breusch-Pagan (8 gl) | 110,6 | 62,35 | 8,71 | 34,47 | 57,66 |

*Diagrama: **El perfil de Box-Cox del precio.** La curva $\ell_p(\lambda)$ menos su máximo, para $\lambda$ de $-1$ a $1$, con el máximo en $0{,}05$. La recta horizontal naranja, 1,92 por debajo del máximo, corta el intervalo del 95 %, angosto y alrededor de cero. El punto gris es $-0{,}37$, el óptimo del precio sin variables, y el naranja, $\lambda=1$, a 259 unidades.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-4))

> **Laboratorio interactivo: Mueve λ de Box-Cox sobre el precio y mira cómo el gráfico de residuos pasa de embudo a nube**
>
> Mueve $\lambda$ de $-1$ a $1$. A la izquierda, los residuos contra los ajustados del modelo de referencia con la respuesta transformada, para las mil viviendas, con una banda de dos desviaciones calculada por tramos. A la derecha, el perfil $\ell_p(\lambda)$ con un punto en tu $\lambda$. La lectura da la asimetría, la curtosis y la prueba de Breusch-Pagan de los residuos. Mira cómo el embudo se cierra cerca de 0 y se invierte si bajas a $-1$.
>
> El modelo es el de referencia (área, habitaciones, edad y barrio, con Los Pinos de referencia) con la respuesta (precio^λ − 1)/λ, y log(precio) si λ = 0. Las mil viviendas.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-2

Una advertencia: con la respuesta en logaritmo, $\exp(\hat y)$ estima la **mediana** del precio, no la media; si los errores son normales, la media es $\exp(\hat y+\sigma^2/2)$.

## No normalidad: el gráfico cuantil-cuantil y sus pruebas

La normalidad importa para las distribuciones exactas de $t$, $F$ y $t_i$, y sobre todo para los intervalos de predicción, que dependen de la forma de las colas del error. Para los coeficientes importa menos: $\hat\beta$ es una combinación lineal de muchos errores, y por el teorema central del límite ([Probabilidades avanzadas, cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html)) es casi normal con $n$ grande aunque los errores no lo sean.

El **gráfico cuantil-cuantil** (*quantile-quantile plot*, QQ) ordena los residuos estandarizados, $r_{(1)}\le\dots\le r_{(n)}$, y los dibuja contra los cuantiles normales $\Phi^{-1}\bigl((i-\tfrac12)/n\bigr)$. Con errores normales, los puntos siguen la diagonal. Una curva convexa indica asimetría a la derecha; una S, colas pesadas.

Dos pruebas formales. La de **Shapiro-Wilk** (1965) compara la varianza estimada con una combinación lineal óptima de los datos ordenados y la usual; su estadístico $W$ vale 1 con normalidad perfecta. La de **Jarque-Bera** (1980) usa la asimetría $S$ y la curtosis $K$ de los residuos: $JB=\frac n6\bigl(S^2+\tfrac14(K-3)^2\bigr)$, aproximadamente $\chi^2_2$ con $n$ grande.

**Ejemplo 7.12** (niveles contra logaritmo). En el modelo con el precio en niveles, los residuos tienen asimetría 1,49 y curtosis 12,5; $JB=4093$ y Shapiro-Wilk $W=0{,}925$, con valores p prácticamente cero. En el modelo de referencia, con el logaritmo, la asimetría es $-0{,}065$, la curtosis 3,12, $JB=1{,}34$ con $p=0{,}51$ y $W=0{,}9989$ con $p=0{,}80$: nada contra la normalidad.

*Diagrama: **Dos gráficos cuantil-cuantil.** Residuos estandarizados de las mil viviendas contra los cuantiles normales. A la izquierda, el precio en niveles: la cola derecha se dispara (la vivienda 204 queda cerca de 9). A la derecha, el logaritmo: los puntos siguen la diagonal punteada de punta a punta.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-5))

Los residuos no son independientes ($\operatorname{Cov}e=\sigma^2(I-H)$), así que las pruebas son aproximadas; con $h_{ii}$ chicos la diferencia no importa. Con $n=1000$, además, rechazan desviaciones tan pequeñas que no afectan a nadie: el gráfico dice más que el valor p.

## Puntos atípicos y apalancamiento: la diagonal de la matriz sombrero

Un **atípico** (*outlier*) es una observación con un residuo inusual: su $y$ no sigue al modelo. Un punto con **apalancamiento** (*leverage*) alto es una observación con un $x$ inusual, lejos del centro de las variables. Son cosas distintas: una mansión de 306 m² cuyo precio cae justo en la recta tiene mucho apalancamiento y ningún residuo raro.

**Definición 7.13** (apalancamiento). El **apalancamiento** de la observación $i$ es $h_{ii}=x_i^\top(X^\top X)^{-1}x_i$, el elemento $i$ de la diagonal de $H$. Como $\hat y_i=\sum_jh_{ij}y_j$, $h_{ii}=\partial\hat y_i/\partial y_i$: cuánto se mueve el ajuste de $i$ cuando se mueve su propio $y_i$.

**Proposición 7.14** (propiedades del apalancamiento). (a) $0\le h_{ii}\le1$ y $\sum_ih_{ii}=p$. (b) Si el modelo tiene intercepto, $h_{ii}\ge1/n$. (c) En la regresión simple, $h_{ii}=\dfrac1n+\dfrac{(x_i-\bar x)^2}{S_{xx}}$, con $S_{xx}=\sum(x_j-\bar x)^2$.

**Demostración · [Proposición 7.14](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-h-prop).** (a) $H$ es simétrica e idempotente, así que $h_{ii}=(H^2)_{ii}=\sum_jh_{ij}^2=h_{ii}^2+\sum_{j\ne i}h_{ij}^2\ge h_{ii}^2$, lo que da $0\le h_{ii}\le1$. La suma es la traza, que vale $p$ ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)).

(b) Sea $J=\frac1n\mathbf 1\mathbf 1^\top$, la proyección sobre $\mathbf 1\in\operatorname{col}(X)$. Entonces $HJ=JH=J$ y $H-J$ es simétrica e idempotente: $(H-J)^2=H-J-J+J=H-J$. Su diagonal es no negativa por (a), y $h_{ii}-1/n\ge0$.

(c) Con $X=[\mathbf 1\;x]$, $\operatorname{col}(X)$ tiene la base ortogonal $\mathbf 1$ y $x-\bar x\mathbf 1$, y $H$ es la suma de las proyecciones sobre cada una: $H=J+(x-\bar x\mathbf 1)(x-\bar x\mathbf 1)^\top/S_{xx}$. Su elemento $(i,i)$ es la fórmula. $\blacksquare$

∎

En general, $h_{ii}-1/n$ es la distancia de Mahalanobis de $x_i$ al centro de las variables, dividida por $n-1$. El promedio de los $h_{ii}$ es $p/n$; la regla de Hoaglin y Welsch (1978) llama alto a un apalancamiento mayor que $2p/n$.

**Ejemplo 7.15** (las viviendas más alejadas). En la recta simple con las mil viviendas, $p/n=0{,}002$ y el umbral es $2p/n=0{,}004$. La de mayor apalancamiento es la 127, de 306 m² y 480,5 mil: $h=0{,}0268$, casi siete veces el umbral. Le siguen la 204 (281 m², 668 mil, la más cara) y la 743 (281 m², 525,2 mil), con $h=0{,}0206$ cada una: tienen la misma área.

Para buscar atípicos se usa el residuo estudentizado: por el [Teorema 7.6](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-ti-t), si no hay ninguno, cada $|t_i|$ supera $t_{n-p-1;\alpha/2}$ con probabilidad $\alpha$. Como se miran los $n$ residuos a la vez, se compara el mayor con el valor de Bonferroni $t_{n-p-1;\alpha/(2n)}$. Con $n=1000$ y $\alpha=0{,}05$ es $4{,}07$. En la recta del precio en niveles seis viviendas lo superan, encabezadas por la 204 con $t=8{,}33$; en el modelo de referencia, con el logaritmo, el mayor $|t_i|$ es $3{,}60$ y no hay ninguno. Muchos «atípicos» de los niveles eran solo la cola del embudo.

*Diagrama: **Lejos en el área.** A la izquierda, la nube de precio contra área de las mil viviendas con la recta y las viviendas 204, 743 y 127 resaltadas. A la derecha, $h_{ii}$ como función del área: una parábola con mínimo $1/n$ en el área media, 109,14, que llega a 0,0268 en la 127. La línea naranja marca $2p/n=0{,}004$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-6))

## Puntos influyentes: la distancia de Cook y DFFITS

Un punto es **influyente** (*influential*) si quitarlo cambia mucho el ajuste. Hace falta las dos cosas: estar lejos en las $x$, para tener palanca, y lejos de la recta de los demás, para tirar de ella.

**Definición 7.16** (distancia de Cook). La **distancia de Cook** (*Cook's distance*), propuesta por R. Dennis Cook en 1977, es

$$
D_i=\frac{(\hat\beta-\hat\beta_{(i)})^\top X^\top X(\hat\beta-\hat\beta_{(i)})}{p\,s^2}=\frac{\|\hat Y-\hat Y_{(i)}\|^2}{p\,s^2},
$$

donde $\hat Y_{(i)}=X\hat\beta_{(i)}$ son las predicciones para todas las observaciones con el modelo ajustado sin la $i$.

La métrica es la de la región de confianza elíptica del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html): $D_i$ dice a qué región de confianza llevaría a $\hat\beta$ quitar la observación $i$. Con $D_i=1$, $\hat\beta_{(i)}$ está más o menos en el borde de la región del 50 %, porque la mediana de $F_{p,n-p}$ está cerca de 1.

**Teorema 7.17** (fórmula de Cook)

$$
D_i=\frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}.\tag{7.4}
$$

**Demostración · [Teorema 7.17](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-cook-h).** Por la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i), $\hat\beta-\hat\beta_{(i)}=(X^\top X)^{-1}x_ie_i/(1-h_{ii})$. Entonces

$$
(\hat\beta-\hat\beta_{(i)})^\top X^\top X(\hat\beta-\hat\beta_{(i)})=\frac{e_i^2}{(1-h_{ii})^2}\,x_i^\top(X^\top X)^{-1}X^\top X(X^\top X)^{-1}x_i=\frac{e_i^2\,h_{ii}}{(1-h_{ii})^2}.
$$

Al dividir por $p\,s^2$ y usar $r_i^2=e_i^2/\bigl(s^2(1-h_{ii})\bigr)$ queda la fórmula. $\blacksquare$

∎

La influencia es el tamaño del residuo por una función creciente del apalancamiento. Un residuo enorme con $h_{ii}$ chico, o un $h_{ii}$ grande con residuo chico, dan $D_i$ chico.

*Diagrama: **La demostración de Cook en cuatro pasos.** Quitar la fila $i$ es restar $x_ix_i^\top$ a $X^\top X$, y Sherman-Morrison da la inversa; de ahí sale cuánto cambia el coeficiente, $(X^\top X)^{-1}x_ie_i/(1-h_{ii})$; se mide ese cambio con la métrica de $X^\top X$, la de la región de confianza; al sustituir, $D_i$ queda como residuo al cuadrado por apalancamiento. En las cajas, $b$ es $\hat\beta$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-10))

Belsley, Kuh y Welsch (1980) propusieron mirar el cambio en la predicción de la propia observación, estandarizado:

$$
\text{DFFITS}_i=\frac{\hat y_i-x_i^\top\hat\beta_{(i)}}{s_{(i)}\sqrt{h_{ii}}}=t_i\sqrt{\frac{h_{ii}}{1-h_{ii}}},
$$

con la misma estructura que Cook (ejercicio). Umbrales usuales: $D_i>4/n$ merece una mirada y $D_i>1$ es muy influyente; $|\text{DFFITS}_i|>2\sqrt{p/n}$.

**Ejemplo 7.18** (la vivienda más cara). En la recta simple con las mil viviendas, la 204 tiene $r=8{,}056$ y $h=0{,}02065$, así que $D=8{,}056^2\cdot0{,}02065/(2\cdot0{,}97935)=0{,}684$, la mayor de todas, y $\text{DFFITS}=1{,}21$. Sin ella, la pendiente baja de 1,2968 a 1,2618. La 743, de la misma área y residuo menor, tiene $D=0{,}188$. La 127, con el mayor apalancamiento, tiene $r=2{,}16$ y $D=0{,}064$: sin ella, la pendiente pasa a 1,2861. Alto apalancamiento y poca influencia.

*Diagrama: **Residuo contra apalancamiento.** Las mil viviendas de la recta simple: en horizontal $h_{ii}$, en vertical $t_i$, y el área de cada círculo proporcional a $D_i$. Las curvas punteadas son las de Cook constante, 0,1 en verde y 0,5 en naranja. La 204 está arriba a la derecha, más allá de 0,5; la 127, a la derecha pero a media altura; los residuos grandes con $h$ chico quedan a la izquierda, con círculos chicos.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-7))

> **Laboratorio interactivo: Arrastra una mansión fuera de la nube y mira cómo cambian la recta, su apalancamiento y su distancia de Cook**
>
> A las 30 viviendas de La Colina del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) se suma una mansión que arrastras con el dedo o el ratón (o con los deslizadores). La recta naranja es la de las 31; la gris punteada, la de las 30. La lectura da $h$, $t$, la distancia de Cook y DFFITS de la mansión, con sus umbrales, y cuánto cambió la pendiente. Prueba los tres botones: en la línea y lejos, cara y lejos, cara y en el medio.
>
> Arrastra el punto naranja (o usa los deslizadores). Los 30 puntos azules son las viviendas de La Colina del cap. 1; la mansión es la número 31.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-1

¿Qué hacer con un punto influyente? Primero, verificar el dato: un error de digitación (668 en lugar de 266) se corrige. Si el dato es bueno, no se borra en silencio: se reporta el ajuste con y sin él, se piensa si el modelo es el adecuado (con el logaritmo, la 204 deja de ser influyente: su Cook en el modelo de referencia es menor que 0,002) o se usa un método robusto.

### Práctica (en la terminal): Apalancamiento e influencia con las mil viviendas, en Python y en R

Vas a listar las viviendas con mayor distancia de Cook y mayor apalancamiento en la recta del precio contra el área, y a ver cuánto cambia la pendiente sin ellas. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `diagnostico.py` dentro de `modelos-lineales`.

```
"""Diagnóstico de la recta precio contra área con las 1000 viviendas: apalancamiento, Cook y DFFITS.

Uso: python diagnostico.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
modelo = smf.ols("precio ~ area", data=d).fit()
inf = modelo.get_influence()
n, p = len(d), int(modelo.df_model) + 1

tabla = inf.summary_frame()[["hat_diag", "student_resid", "cooks_d", "dffits"]]
tabla = tabla.join(d[["area", "precio", "barrio"]])
print(f"n = {n}, p = {p}, umbral de apalancamiento 2p/n = {2 * p / n:.3f}")
print("\nLas 5 viviendas con mayor distancia de Cook:")
print(tabla.sort_values("cooks_d", ascending=False).head(5).round(4))
print("\nLas 5 viviendas con mayor apalancamiento:")
print(tabla.sort_values("hat_diag", ascending=False).head(5).round(4))

# ¿Cuánto cambia la recta si se quita cada una de las dos más llamativas?
for i in [204, 127]:
    sin = smf.ols("precio ~ area", data=d.drop(index=i)).fit()
    print(f"Sin la vivienda {i}: pendiente {sin.params['area']:.4f} (con todas: {modelo.params['area']:.4f})")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4.2))
sm.graphics.influence_plot(modelo, ax=ejes[0], criterion="cooks", size=20)
ejes[0].set_title("Residuo estudentizado contra apalancamiento")
ejes[1].scatter(d["area"], d["precio"], s=8, alpha=0.4)
for i in [204, 743, 127]:
    ejes[1].annotate(str(i), (d["area"][i], d["precio"][i]), color="crimson")
x = np.linspace(d["area"].min(), d["area"].max(), 50)
ejes[1].plot(x, modelo.params["Intercept"] + modelo.params["area"] * x, color="k")
ejes[1].set_xlabel("área (m²)")
ejes[1].set_ylabel("precio (miles de dólares)")
plt.tight_layout()
plt.savefig("diagnostico.png", dpi=120)

fig2 = plt.figure(figsize=(10, 7))
sm.graphics.plot_regress_exog(modelo, "area", fig=fig2)
plt.savefig("diagnostico_area.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python diagnostico.py
```

3. En R, con `viviendas.csv` en la misma carpeta (o, sin instalar nada, en [webR](https://webr.r-wasm.org/latest/), subiendo `viviendas.csv` con el panel de archivos), guarda y corre `diagnostico.R`:

```
# Diagnóstico de la recta precio contra área con las 1000 viviendas.
d <- read.csv("viviendas.csv")
m <- lm(precio ~ area, data = d)
h <- hatvalues(m)
cook <- cooks.distance(m)
t <- rstudent(m)
# R numera las filas desde 1: la vivienda 204 de Python es la fila 205.
orden <- order(cook, decreasing = TRUE)[1:5]
print(round(data.frame(fila = orden, area = d$area[orden], precio = d$precio[orden],
                       h = h[orden], t = t[orden], cook = cook[orden]), 4))
cat("Mayor apalancamiento: fila", which.max(h), "con h =", round(max(h), 4), "\n")
par(mfrow = c(2, 2))
plot(m)
```

**Qué observar:** el umbral $2p/n$ es 0,004. La mayor distancia de Cook es la de la vivienda 204 (281 m², 668 mil): $h=0{,}0206$, residuo estudentizado 8,33 y Cook 0,684; le siguen la 743 (0,188) y la 754 (0,114). La de mayor apalancamiento es la 127 (306 m²), con $h=0{,}0268$ pero Cook 0,064 y residuo 2,16: sin ella, la pendiente apenas pasa de 1,2968 a 1,2861; sin la 204, baja a 1,2618. En `diagnostico_area.png`, el panel de residuos contra el área muestra el embudo. R da los mismos números en las filas 205, 744, 755 y 128, y `plot(m)` dibuja los cuatro gráficos clásicos: residuos contra ajustados, QQ, escala-ubicación y residuos contra apalancamiento con las curvas de Cook.

## Omitir una variable relevante: el sesgo que aparece, demostrado

El diagnóstico también busca lo que no está. Supón que el modelo verdadero es $Y=X_1\beta_1+X_2\beta_2+\varepsilon$, con $X_1$ de $n\times p_1$ y $X_2$ de $n\times p_2$, pero se ajusta solo con $X_1$: $b_1=(X_1^\top X_1)^{-1}X_1^\top Y$.

**Teorema 7.19** (sesgo por variable omitida). Sea $\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$, la matriz de coeficientes de regresar cada columna de $X_2$ contra $X_1$. Entonces

$$
E\,b_1=\beta_1+\Delta\beta_2,\qquad \operatorname{Var}b_1=\sigma^2(X_1^\top X_1)^{-1}\preceq\operatorname{Var}\hat\beta_1,\tag{7.5}
$$

donde $\hat\beta_1$ es el estimador del modelo completo. Además $E\,\text{SCE}_1=(n-p_1)\sigma^2+\beta_2^\top X_2^\top(I-H_1)X_2\beta_2$, con $H_1$ la matriz sombrero de $X_1$.

La idea: lo que $X_2$ hace sobre $Y$ no desaparece; la parte de $X_2$ que se parece a $X_1$ se la lleva $b_1$, y el resto va al error y lo infla.

**Demostración · [Teorema 7.19](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-omitida).** $E\,b_1=(X_1^\top X_1)^{-1}X_1^\top(X_1\beta_1+X_2\beta_2)=\beta_1+\Delta\beta_2$. La varianza es la de siempre, porque $b_1$ es lineal en $Y$ con $\operatorname{Cov}Y=\sigma^2I$. En el modelo completo, Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)) da $\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2Y$ con $M_2=I-H_2$, de varianza $\sigma^2(X_1^\top M_2X_1)^{-1}$. Como $X_1^\top X_1-X_1^\top M_2X_1=X_1^\top H_2X_1=(H_2X_1)^\top(H_2X_1)\succeq0$, y la inversión invierte el orden entre matrices definidas positivas, $(X_1^\top X_1)^{-1}\preceq(X_1^\top M_2X_1)^{-1}$.

Para la SCE, $\text{SCE}_1=Y^\top(I-H_1)Y$ y $E\,Y^\top AY=\operatorname{tr}(A\operatorname{Cov}Y)+(EY)^\top A\,EY$. Con $A=I-H_1$, la traza da $\sigma^2(n-p_1)$, y como $(I-H_1)X_1=0$, el término de la media es $\beta_2^\top X_2^\top(I-H_1)X_2\beta_2\ge0$. $\blacksquare$

∎

Omitir una variable tiene entonces tres efectos: sesga el coeficiente de las que se parecen a ella, reduce su varianza y sesga $s^2$ hacia arriba. No hay sesgo si $\beta_2=0$ o si $X_2$ es ortogonal a $X_1$ ($\Delta=0$). El signo del sesgo, con una sola variable omitida, es el de $\beta_2$ por el de su relación con $x_1$.

Con los datos hay una versión exacta, sin esperanzas: si $\hat\beta_1,\hat\beta_2$ son los del modelo completo y $\hat\Delta$ los de la regresión auxiliar, $b_1=\hat\beta_1+\hat\Delta\hat\beta_2$ (ejercicio).

**Ejemplo 7.20** (olvidar las habitaciones). En el modelo de referencia, el área vale $0{,}007162$ y las habitaciones $0{,}0232$. La regresión auxiliar de las habitaciones contra el área, la edad y el barrio da $\hat\delta=0{,}02516$ habitaciones por m². Sin las habitaciones, el área pasa a $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$, un 8 % más: el área se atribuye el efecto de las habitaciones que vienen con cada metro. Si en cambio se olvida el barrio, el área casi no cambia (0,007219): el área se parece poco al barrio. Lo que cambia es el coeficiente de las habitaciones, de 0,0232 a 0,0170.

*Diagrama: **De dónde sale el sesgo.** Dos flechas llegan al logaritmo del precio: desde el área, con $\beta_1=0{,}007162$, y desde las habitaciones, con $\beta_2=0{,}0232$. Una flecha vertical une el área con las habitaciones: $\delta=0{,}02516$ habitaciones por m². Sin las habitaciones, el camino indirecto se suma al directo: $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-diagrama-9))

> **Laboratorio interactivo: El sesgo por variable omitida: mueve la correlación entre el área y la variable olvidada y mira cómo el coeficiente del área se corre del valor real**
>
> Mueve la correlación $\rho$ entre el área y una variable $z$ que no se mide (la calidad de los acabados, por ejemplo) y el efecto $\beta_2$ de $z$ sobre el precio. Con semilla 2026 se simulan 2000 muestras de 100 viviendas, y se dibujan los histogramas del coeficiente del área con $z$ en el modelo y sin ella, con líneas en el valor real 1 y en $1+\beta_2\rho$. La lectura compara el sesgo simulado con la fórmula. Mira qué pasa con $\rho=0$ y con $\beta_2=0$.
>
> Cada muestra tiene 100 viviendas con área x y una variable z (por ejemplo, la calidad de los acabados), ambas estandarizadas y con correlación ρ; y = 1 + 1·x + β₂·z + ε, con ε normal de desviación 1.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#07-lab-3

El sesgo por variable omitida es el centro de la diferencia entre asociación y causa. En datos observacionales nunca se miden todas las variables, y la comparación «manteniendo lo demás constante» solo mantiene constante lo que está en el modelo. Los experimentos aleatorizados, como las pruebas A/B, lo resuelven por diseño: si el tratamiento se asigna al azar, es independiente de toda variable omitida y $\Delta=0$. Fuera de los experimentos, las variables instrumentales y los datos de panel son temas de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html).

> **En la práctica.** **El diagnóstico en el software.** En `statsmodels`, `modelo.get_influence()` devuelve un objeto `OLSInfluence` con `hat_matrix_diag`, `resid_studentized_internal` y `resid_studentized_external`, `cooks_distance`, `dffits` y `summary_frame()`; `sm.graphics.influence_plot`, `plot_regress_exog`, `plot_ccpr` (residuos parciales) y `qqplot` dibujan los gráficos; `scipy.stats.boxcox` estima $\lambda$ sin variables y `scipy.stats.shapiro` y `jarque_bera` dan las pruebas. En R, `plot(lm)` dibuja los cuatro gráficos clásicos, `influence.measures` reúne todas las medidas y `MASS::boxcox` dibuja el perfil con el modelo. Los modelos de valuación automática de viviendas (modelos hedónicos de precios) usan el logaritmo del precio por las razones de este capítulo, y los índices de precios de vivienda del tipo Case-Shiller comparan ventas repetidas de la misma vivienda en parte para no depender de las variables omitidas.

## Ejercicios

**Ejercicio 7.1** ★☆☆. Con la vivienda de La Colina de 129 m² ($e=91{,}80$, $h=0{,}0560$, $s=28{,}165$, $n=30$, $p=2$), calcula $r$, $s_{(i)}$ y $t$, y decide si es atípica con Bonferroni al 5 %.

**Pista.** $\text{SCE}=(n-p)s^2$ y $\text{SCE}_{(i)}=\text{SCE}-e^2/(1-h)$, con $n-p-1=27$ grados de libertad.

**Solución.** $r=91{,}80/(28{,}165\cdot0{,}9716)=3{,}355$. $\text{SCE}=28\cdot28{,}165^2=22\,211$ y $\text{SCE}_{(i)}=22\,211-8427{,}2/0{,}944=13\,284$, así que $s_{(i)}=\sqrt{13\,284/27}=22{,}18$ y $t=91{,}80/(22{,}18\cdot0{,}9716)=4{,}26$. Como $4{,}26>t_{27;\,0{,}05/60}=3{,}49$, es atípica.

**Ejercicio 7.2** ★☆☆. Con $r=8{,}056$ y $h=0{,}02065$ para la vivienda 204 en la recta simple ($p=2$), calcula la distancia de Cook con la [(7.4)](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#eq:glm07-cook) y explica por qué la 743, con el mismo $h$, tiene un $D$ casi cuatro veces menor.

**Pista.** $D$ es proporcional a $r^2$ cuando $h$ está fijo. La 743 tiene $r=4{,}220$.

**Solución.** $D=8{,}056^2\cdot0{,}02065/(2\cdot0{,}97935)=0{,}684$. Con el mismo apalancamiento, el cociente es $(8{,}056/4{,}220)^2=3{,}64$, y $0{,}684/3{,}64=0{,}188$.

**Ejercicio 7.3** ★★☆. Demuestra que $\text{DFFITS}_i=t_i\sqrt{h_{ii}/(1-h_{ii})}$.

**Pista.** $\hat y_i-x_i^\top\hat\beta_{(i)}=x_i^\top(\hat\beta-\hat\beta_{(i)})$, y usa la [Proposición 7.5](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-sin-i).

**Solución.** $x_i^\top(\hat\beta-\hat\beta_{(i)})=h_{ii}e_i/(1-h_{ii})$. Al dividir por $s_{(i)}\sqrt{h_{ii}}$ queda $\sqrt{h_{ii}}\,e_i/\bigl((1-h_{ii})s_{(i)}\bigr)=\dfrac{e_i}{s_{(i)}\sqrt{1-h_{ii}}}\sqrt{\dfrac{h_{ii}}{1-h_{ii}}}=t_i\sqrt{h_{ii}/(1-h_{ii})}$.

**Ejercicio 7.4** ★★☆. Demuestra que $r_i^2\le n-p$ y que $t_i=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$.

**Pista.** Divide $\text{SCE}_{(i)}=\text{SCE}-e_i^2/(1-h_{ii})$ por $s^2$.

**Solución.** $\text{SCE}_{(i)}/s^2=(n-p)-r_i^2\ge0$, de donde $r_i^2\le n-p$. Además $s_{(i)}^2=s^2(n-p-r_i^2)/(n-p-1)$, y $t_i=r_i\,s/s_{(i)}=r_i\sqrt{(n-p-1)/(n-p-r_i^2)}$.

**Ejercicio 7.5** ★★☆. Demuestra la identidad muestral $b_1=\hat\beta_1+\hat\Delta\hat\beta_2$, con $\hat\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$, y comprueba con las viviendas que olvidar las habitaciones da $0{,}007745$ para el área.

**Pista.** Escribe $Y=X_1\hat\beta_1+X_2\hat\beta_2+e$ con el ajuste completo y multiplica por $(X_1^\top X_1)^{-1}X_1^\top$; recuerda que $X_1^\top e=0$.

**Solución.** $b_1=(X_1^\top X_1)^{-1}X_1^\top Y=\hat\beta_1+\hat\Delta\hat\beta_2+(X_1^\top X_1)^{-1}X_1^\top e$, y el último término es cero porque $e\perp\operatorname{col}(X)\supset\operatorname{col}(X_1)$. Con las viviendas, la componente del área es $0{,}007162+0{,}02516\cdot0{,}0232=0{,}007745$.

**Ejercicio 7.6** ★★☆. Con intercepto, demuestra que la recta de mínimos cuadrados de los residuos $e_i$ contra las respuestas $y_i$ tiene pendiente $1-R^2$, y calcúlala para el modelo de referencia.

**Pista.** La pendiente es $\sum e_i(y_i-\bar y)/\text{SCT}$ y $y=\hat y+e$.

**Solución.** $\sum e_i(y_i-\bar y)=\sum e_i\hat y_i+\sum e_i^2-\bar y\sum e_i=\text{SCE}$, porque $\sum e_i\hat y_i=\sum e_i=0$. La pendiente es $\text{SCE}/\text{SCT}=1-R^2$; con el modelo de referencia, $1-0{,}7823=0{,}2177$. Por eso los residuos contra $y$ siempre suben, aunque el modelo sea correcto.

**Ejercicio 7.7** ★★★. Demuestra que $(y^\lambda-1)/\lambda\to\log y$ cuando $\lambda\to0$, y que maximizar la [(7.3)](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#eq:glm07-perfil) es lo mismo que minimizar la SCE de la respuesta normalizada $z=y^{(\lambda)}/\dot y^{\lambda-1}$, con $\dot y$ la media geométrica de los $y_i$.

**Pista.** Para el límite, $y^\lambda=e^{\lambda\log y}=1+\lambda\log y+O(\lambda^2)$. Para lo otro, $\sum\log y_i=n\log\dot y$, y dividir la respuesta por una constante $c$ divide la SCE por $c^2$.

**Solución.** $(y^\lambda-1)/\lambda=\log y+O(\lambda)\to\log y$. Con $c=\dot y^{\lambda-1}$, $\text{SCE}_z=\text{SCE}(\lambda)/c^2$ y $-\frac n2\log\text{SCE}_z=-\frac n2\log\text{SCE}(\lambda)+n(\lambda-1)\log\dot y=-\frac n2\log\text{SCE}(\lambda)+(\lambda-1)\sum\log y_i$, que es $\ell_p(\lambda)$ salvo constantes.

**Ejercicio 7.8** ★★★. Demuestra que si $X_1^\top X_2=0$, omitir $X_2$ no sesga $b_1$ pero sí $s^2$ cuando $X_2\beta_2\ne0$, y que en ese caso $b_1$ coincide con $\hat\beta_1$ del modelo completo.

**Pista.** Usa el [Teorema 7.19](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html#glm07-omitida) con $\Delta=0$ y la identidad del ejercicio 5.

**Solución.** Con $X_1^\top X_2=0$, $\Delta=0$ y $E\,b_1=\beta_1$; por la identidad muestral, $b_1=\hat\beta_1$. En cambio, $(I-H_1)X_2=X_2$ porque $H_1X_2=X_1(X_1^\top X_1)^{-1}X_1^\top X_2=0$, así que $E\,\text{SCE}_1=(n-p_1)\sigma^2+\|X_2\beta_2\|^2>(n-p_1)\sigma^2$: $s^2$ sobrestima $\sigma^2$, y los intervalos para $\beta_1$ salen más anchos que los del modelo completo.

## Con la IA

### Prompt para la IA: Lee mis gráficos de residuos

```
Te voy a describir, con palabras, cuatro gráficos de residuos de un modelo que ajusté (contra ajustados, QQ, escala-ubicación y residuos contra apalancamiento). Para cada uno dime qué supuesto pone a prueba, qué patrón esperarías si el supuesto falla y qué haría yo a continuación. No me des la respuesta antes de que yo proponga mi lectura.
```

### Prompt para la IA: Revisa mi demostración de la fórmula de Cook

```
Te paso mi demostración de que $D_i=\frac{r_i^2}{p}\frac{h_{ii}}{1-h_{ii}}$. Revisa si uso bien la fórmula de Sherman-Morrison, si justifico que $x_i^\top(X^\top X)^{-1}x_i=h_{ii}$ y si sustituyo bien $r_i$. Señala el primer paso flojo sin escribirme la demostración completa.
```

## La idea clave

Los residuos $e=(I-H)Y$ son la parte de los datos que el modelo no explica, y su varianza $\sigma^2(1-h_{ii})$ cambia de una observación a otra; por eso se estandarizan, y el estudentizado sigue una $t_{n-p-1}$ exacta. Los gráficos de residuos revelan curvaturas, embudos, colas pesadas y rachas; Box-Cox elige la transformación con la verosimilitud, y con las viviendas elige el logaritmo. El apalancamiento $h_{ii}$ mide cuán lejos está un punto en las variables y la distancia de Cook combina ese apalancamiento con el residuo para medir la influencia. Omitir una variable relevante sesga los coeficientes de las que se le parecen en $\Delta\beta_2$. **El modelo se juzga por sus residuos: lo que queda sin explicar dice qué supuesto falló.**

## Pruébate

### Pruébate

- **¿Por qué los residuos no tienen todos la misma varianza aunque los errores sí?**
  Respuesta: Porque $\operatorname{Cov}e=\sigma^2(I-H)$: la varianza de $e_i$ es $\sigma^2(1-h_{ii})$, menor en los puntos de mayor apalancamiento.
- **¿Qué distribución tiene el residuo estudentizado bajo normalidad?**
  Respuesta: Una $t$ con $n-p-1$ grados de libertad, exacta.
- **¿Por qué se grafican los residuos contra $\hat y$ y no contra $y$?**
  Respuesta: Porque $e$ y $\hat y$ no se correlacionan, mientras que $e$ contra $y$ tiene pendiente $1-R^2$ aunque el modelo sea correcto.
- **¿Cuánto suman los $h_{ii}$ y qué umbral se usa para el apalancamiento alto?**
  Respuesta: Suman $p$; se llama alto a $h_{ii}>2p/n$.
- **¿De qué dos factores depende la distancia de Cook?**
  Respuesta: Del residuo estandarizado al cuadrado y de $h_{ii}/(1-h_{ii})$, una función creciente del apalancamiento.
- **¿Cuándo omitir una variable relevante no sesga los demás coeficientes?**
  Respuesta: Cuando es ortogonal a las variables incluidas, o cuando su coeficiente es cero.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el efecto de enmascaramiento (*masking*) cuando hay varios atípicos juntos, y por qué Cook puede no detectarlos uno por uno?
   Pista: busca «masking swamping outliers regression».
2. ¿Qué es la prueba **RESET** (*regression equation specification error test*) de Ramsey y cómo detecta una forma funcional incorrecta?
   Pista: busca «Ramsey RESET test».
3. ¿Qué es la transformación de Yeo-Johnson y en qué se diferencia de Box-Cox con datos que tienen ceros o negativos?
4. ¿Cómo funciona la regresión robusta con la función de Huber (M-estimadores) y cómo pesa a los atípicos?
   Pista: busca «Huber M-estimator iteratively reweighted least squares».
5. ¿Qué es la prueba de Anderson-Darling y por qué da más peso a las colas que la de Kolmogorov-Smirnov?

## Para saber más

### Para saber más

- [Studentized residual](https://en.wikipedia.org/wiki/Studentized_residual) · residuos estandarizados y estudentizados y su distribución, en inglés
- [Leverage (statistics)](https://en.wikipedia.org/wiki/Leverage_%28statistics%29) · el apalancamiento, sus propiedades y su relación con Mahalanobis, en inglés
- [Cook's distance](https://en.wikipedia.org/wiki/Cook%27s_distance) · la distancia de Cook, su fórmula y sus umbrales, en inglés
- [Power transform](https://en.wikipedia.org/wiki/Power_transform) · la familia de Box-Cox y la de Yeo-Johnson, en inglés
- [Omitted-variable bias](https://en.wikipedia.org/wiki/Omitted-variable_bias) · el sesgo por variable omitida con su fórmula, en inglés
- [statsmodels: OLSInfluence](https://www.statsmodels.org/stable/generated/statsmodels.stats.outliers_influence.OLSInfluence.html) · todas las medidas de influencia de un ajuste de mínimos cuadrados, en inglés
