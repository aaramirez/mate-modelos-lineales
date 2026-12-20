---
titulo: "La hipótesis lineal general y el análisis de la varianza"
curso: "Modelos lineales"
posicion: "Capítulo 05 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# La hipótesis lineal general y el análisis de la varianza

*¿Valen lo mismo los seis barrios, a igual área, habitaciones y edad? ¿Sobran a la vez las habitaciones y la edad? ¿Es el efecto del área el 0,68 % por metro cuadrado que daba una tasación anterior? Las tres preguntas tienen la misma forma, $C\beta=d$, y una sola prueba las responde: ajustar el modelo con la restricción y sin ella, y medir cuánto empeora el ajuste. Este capítulo demuestra que esa diferencia de sumas de cuadrados, bien escalada, tiene distribución **F**, que la prueba es la **razón de verosimilitudes**, arma la **tabla de análisis de la varianza**, separa las sumas de cuadrados **secuenciales** de las **parciales** y cierra con los **intervalos de predicción** del modelo múltiple, que fijan el precio de una vivienda nueva en La Colina.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dio la ley de $\hat\beta$ y de $s^2$ bajo normalidad, y con ellas una prueba $t$ para cada coeficiente y una región de confianza elíptica para todos. Pero muchas preguntas no son sobre un coeficiente: «los barrios no importan» son cinco igualdades a la vez, y «un metro cuadrado vale lo que media habitación» compara dos coeficientes. Este capítulo trata todas esas preguntas con una sola herramienta. Usa la proyección y la matriz sombrero del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) y las distribuciones χ², $t$ y $F$ de [Probabilidad](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html).

## Hipótesis de la forma Cβ = d

> **Imagínalo así.** Un tasador te dice: «en esta ciudad el barrio no cambia el precio, solo el tamaño y la edad». Para comprobarlo no basta con mirar los coeficientes de los barrios uno por uno. Le pides que tase las mil viviendas con su regla (todos los barrios iguales) y tú las tasas con la tuya (cada barrio con su efecto). Tu tasación siempre se equivoca menos, porque tiene más libertad. La pregunta es si se equivoca *mucho* menos: si su regla obliga a errores grandes, la regla es falsa.

**Observación 5.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria (2023 y 2024, seis barrios) y el **modelo de referencia** del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\log(\text{precio})$ contra área, habitaciones, edad y barrio, con Los Pinos como barrio de referencia, $p=9$ parámetros y $n-p=991$ grados de libertad del error. Sus coeficientes son: intercepto $4{,}0750$; área $0{,}007162$; habitaciones $0{,}0232$; edad $-0{,}0046$; Centro $0{,}2606$, El Parque $0{,}1611$, La Colina $0{,}0560$, San Rafael $-0{,}0955$ y El Puerto $-0{,}1528$. Su suma de cuadrados residual, SCE (suma de cuadrados del error), vale $31{,}192$ y $s^2=0{,}03148$.

**Definición 5.2** (hipótesis lineal general). En el modelo $Y=X\beta+\varepsilon$, con $X$ de $n\times p$ y rango $p$, una **hipótesis lineal general** (*general linear hypothesis*) es

$$
H_0:\ C\beta=d,\tag{5.1}
$$

donde $C$ es una matriz conocida de $q\times p$ con **rango $q$** (filas linealmente independientes) y $d\in\mathbb R^q$ es un vector conocido. Cada fila de $C$ es una restricción; $q$ es el número de restricciones.

El rango completo de $C$ no es un capricho: si una fila es combinación de las otras, esa restricción ya está implícita y contarla dos veces daría grados de libertad de más. Con los coeficientes en el orden del modelo de referencia (intercepto; Centro (Cen), El Parque (Par), La Colina (Col), San Rafael (SR) y El Puerto (Pue) contra Los Pinos; área, habitaciones y edad),

$$
\begin{aligned}\beta=(&\beta_0,\beta_{\text{Cen}},\beta_{\text{Par}},\beta_{\text{Col}},\beta_{\text{SR}},\\&\beta_{\text{Pue}},\beta_{\text{área}},\beta_{\text{hab}},\beta_{\text{edad}})^\top,\end{aligned}
$$

cuatro preguntas de la inmobiliaria se escriben así:

**Ejemplo 5.3** (cuatro preguntas, una forma). 1. **Los seis barrios valen lo mismo** a igual área, habitaciones y edad: los cinco efectos son cero. $C$ tiene cinco filas, cada una con un 1 en la columna de un barrio, y $d=0$; $q=5$.
2. **Sobran las habitaciones y la edad**: $\beta_{\text{hab}}=\beta_{\text{edad}}=0$, con $q=2$.
3. **Centro y El Parque valen lo mismo**: $\beta_{\text{Cen}}-\beta_{\text{Par}}=0$, una fila $(0,1,-1,0,0,0,0,0,0)$, $q=1$.
4. **El área vale 0,68 % por m²**, como decía una tasación anterior: $\beta_{\text{área}}=0{,}0068$, una fila con un 1 en la columna del área y $d=0{,}0068\neq0$.

*Diagrama: **La matriz C de «los seis barrios valen lo mismo».** Una cuadrícula de 5 filas por 9 columnas, con las columnas rotuladas como los coeficientes del modelo de referencia (intercepto, Centro, El Parque, La Colina, San Rafael, El Puerto, área, habitaciones, edad). Cada fila tiene un único 1, en la columna de un barrio, coloreado como esa indicadora; el resto son ceros grises. A la derecha, el vector $d$ de cinco ceros. Debajo, en otra cuadrícula, las filas de las preguntas 3 y 4: $(0,1,-1,0,\dots,0)$ con $d=0$, y $(0,\dots,0,1,0,0)$ con $d=0{,}0068$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-1))

Una hipótesis que no tiene esa forma no se prueba con este capítulo: «el efecto del área es el doble del de la edad *en valor absoluto*» no es lineal, y «el efecto del área es positivo» es una desigualdad. Para $q=1$, la prueba $t$ del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) ya responde. Lo nuevo aparece con $q\ge2$, cuando hay que juntar varias restricciones en una sola decisión.

## El modelo reducido y la prueba F por diferencia de sumas de cuadrados

Imponer $C\beta=d$ es ajustar un modelo más chico, el **modelo reducido** (*reduced model*): se minimiza $\|Y-X\beta\|^2$ solo entre los $\beta$ que cumplen la restricción. Su mínimo es $\text{SCE}_0\ge\text{SCE}$, porque se busca en un conjunto más chico. Para la pregunta de los barrios el reducido es fácil de escribir, porque es el modelo sin barrios: $\text{SCE}_0=49{,}251$, frente a $\text{SCE}=31{,}192$ del completo.

**Teorema 5.4** (la prueba F de la hipótesis lineal general). Sea $Y\sim N_n(X\beta,\sigma^2I)$ con $X$ de rango $p$, sea $C$ de $q\times p$ con rango $q$ y sea $M=C(X^\top X)^{-1}C^\top$. Entonces:

1. El estimador restringido, que minimiza $\|Y-X\beta\|^2$ sujeto a $C\beta=d$, es único y vale

$$
\hat\beta_0=\hat\beta-(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d).\tag{5.2}
$$

2. La diferencia de sumas de cuadrados residuales es

$$
\text{SCE}_0-\text{SCE}=\|X\hat\beta-X\hat\beta_0\|^2=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d).\tag{5.3}
$$

3. Si $H_0:C\beta=d$ es cierta,

$$
F=\frac{(\text{SCE}_0-\text{SCE})/q}{\text{SCE}/(n-p)}\sim F_{q,\,n-p}.\tag{5.4}
$$

La idea: el residuo del completo es perpendicular a todo lo que $X$ genera, así que el costo de la restricción se suma por Pitágoras; ese costo depende solo de $C\hat\beta-d$, que es normal, y se mide con la inversa de su covarianza.

**Demostración · [Teorema 5.4](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-f).** **La matriz $M$ es invertible.** $(X^\top X)^{-1}$ es definida positiva y $C^\top a\neq0$ si $a\neq0$ (las filas de $C$ son independientes), así que $a^\top Ma=(C^\top a)^\top(X^\top X)^{-1}(C^\top a)>0$.

**Pitágoras con el residuo.** Para cualquier $\beta$, $Y-X\beta=(Y-X\hat\beta)+X(\hat\beta-\beta)$, y las ecuaciones normales dicen $X^\top(Y-X\hat\beta)=0$; el término cruzado se anula y

$$
\|Y-X\beta\|^2=\text{SCE}+(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta).
$$

Minimizar $\|Y-X\beta\|^2$ con $C\beta=d$ es entonces minimizar $Q(\beta)=(\hat\beta-\beta)^\top X^\top X(\hat\beta-\beta)$ con esa restricción.

**El mínimo restringido.** El $\hat\beta_0$ de [(5.2)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-b0) cumple la restricción: $C\hat\beta_0=C\hat\beta-MM^{-1}(C\hat\beta-d)=d$. Sea $\beta$ otro vector con $C\beta=d$. Escribe $\hat\beta-\beta=(\hat\beta-\hat\beta_0)+(\hat\beta_0-\beta)$. El término cruzado es

$$
(\hat\beta_0-\beta)^\top X^\top X(\hat\beta-\hat\beta_0)=(\hat\beta_0-\beta)^\top C^\top M^{-1}(C\hat\beta-d)=\bigl(C\hat\beta_0-C\beta\bigr)^\top M^{-1}(C\hat\beta-d)=0,
$$

porque $C\hat\beta_0=C\beta=d$. Luego $Q(\beta)=Q(\hat\beta_0)+(\hat\beta_0-\beta)^\top X^\top X(\hat\beta_0-\beta)\ge Q(\hat\beta_0)$, con igualdad solo si $X(\hat\beta_0-\beta)=0$, es decir, $\beta=\hat\beta_0$, porque $X$ tiene rango $p$.

**La diferencia.** $\text{SCE}_0-\text{SCE}=Q(\hat\beta_0)=\|X(\hat\beta-\hat\beta_0)\|^2$, y con $\hat\beta-\hat\beta_0=(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d)$,

$$
Q(\hat\beta_0)=(C\hat\beta-d)^\top M^{-1}C(X^\top X)^{-1}X^\top X(X^\top X)^{-1}C^\top M^{-1}(C\hat\beta-d)=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d).
$$

**La distribución.** Por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), $\hat\beta\sim N_p(\beta,\sigma^2(X^\top X)^{-1})$, así que $C\hat\beta-d\sim N_q(C\beta-d,\sigma^2M)$; bajo $H_0$ su media es cero. Con $M^{-1/2}$ la raíz simétrica de $M^{-1}$, el vector $Z=M^{-1/2}(C\hat\beta-d)/\sigma$ es $N_q(0,I)$ y $(\text{SCE}_0-\text{SCE})/\sigma^2=\|Z\|^2\sim\chi^2_q$. También por el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$ es independiente de $\hat\beta$, y por tanto de $Z$. El cociente de dos χ² independientes divididas por sus grados de libertad es $F_{q,n-p}$ ([Probabilidad cap. 15](https://aaramirez.github.io/mate-probabilidad/15-distribuciones-de-la-normal.html)); la $\sigma^2$ se cancela. $\blacksquare$

∎

El reducido también es una proyección. Si $d=0$, el conjunto $V_0=\{X\beta:C\beta=0\}$ es un subespacio de $V=\operatorname{col}(X)$ de dimensión $p-q$, porque el núcleo de $C$ tiene dimensión $p-q$ y $X$ es inyectiva. Entonces $\hat Y_0=X\hat\beta_0=P_{V_0}Y$, y $\mathbb R^n$ se parte en tres piezas perpendiculares: $V_0$, de dimensión $p-q$; $W=V\ominus V_0$, lo que $V$ agrega a $V_0$, de dimensión $q$, y $V^\perp$, de dimensión $n-p$. El costo de la restricción es $\|P_WY\|^2$ y el error es $\|P_{V^\perp}Y\|^2$. Bajo $H_0$, $X\beta\in V_0$, así que las dos proyecciones solo ven el error, $P_W\varepsilon$ y $P_{V^\perp}\varepsilon$, y el teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html) da directamente dos χ² independientes con $q$ y $n-p$ grados de libertad. Si $d\neq0$, se elige un $\beta^*$ con $C\beta^*=d$ y se trabaja con $Y-X\beta^*$: el reducido es una proyección sobre un plano que no pasa por el origen.

*Diagrama: **Completo contra reducido.** El vector $Y$ sale del origen; el plano gris es $V=\operatorname{col}(X)$ y, dentro de él, una recta azul es $V_0$. $\hat Y$ es el pie de la perpendicular desde $Y$ al plano; $\hat Y_0$, el pie de la perpendicular desde $Y$ a la recta. Tres segmentos forman un triángulo rectángulo con el ángulo recto en $\hat Y$: el residuo del completo, $Y-\hat Y$ (rojo, longitud al cuadrado SCE), el del reducido, $Y-\hat Y_0$ (la hipotenusa, $\text{SCE}_0$), y el cateto $\hat Y-\hat Y_0$ dentro del plano (verde, $\text{SCE}_0-\text{SCE}$). La F compara el cateto verde con el rojo, cada uno por sus grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-2))

*Diagrama: **La F como cociente de proyecciones.** Un flujo de izquierda a derecha. A la izquierda, $\mathbb R^n=V_0\oplus W\oplus V^\perp$ con dimensiones $p-q$, $q$ y $n-p$, en tres franjas de color. Bajo $H_0$, la media $X\beta$ vive en $V_0$: la franja de $V_0$ se queda con la señal y las otras dos solo ven ruido. Cochran (cap. 3): $\|P_W\varepsilon\|^2/\sigma^2\sim\chi^2_q$ y $\|P_{V^\perp}\varepsilon\|^2/\sigma^2\sim\chi^2_{n-p}$, independientes. Cociente de las dos divididas por sus grados de libertad: $F_{q,n-p}$, sin $\sigma^2$. Bajo la alternativa, la señal se filtra a $W$ y el numerador crece.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-3))

> **Laboratorio interactivo: Modelo completo contra reducido en 3D: mira las dos proyecciones y la distancia entre ellas que mide la F**
>
> Con $n$ grande no se puede dibujar $\mathbb R^n$: el laboratorio toma **tres** viviendas de La Colina, así que el vector de precios vive en $\mathbb R^3$, y el modelo $\text{precio}=\beta_0+\beta_1\,\text{área}$ proyecta sobre el plano generado por $\mathbf 1$ y el vector de áreas. Elige el trío y la hipótesis ($\beta_1=0$, la recta de los múltiplos de $\mathbf 1$; o $\beta_1=1$, mil dólares por m², una recta paralela que no pasa por el origen). Mueve los tres precios y gira la escena. La lectura da SCE, $\text{SCE}_0$, el cateto $\|\hat Y-\hat Y_0\|^2$, la comprobación de Pitágoras y la F con 1 y 1 grados de libertad.
>
> Con tres viviendas, el vector de precios vive en ℝ³. «Desde el origen» muestra los ejes x, y, z (precios de las viviendas 1, 2 y 3, en cientos de miles de dólares): los tres vectores casi se tapan. «De cerca» centra la escena en Ŷ y la amplía para que se vea el triángulo. Arrastra en la escena para girarla. Mira el triángulo rectángulo entre Y, Ŷ y Ŷ₀: su cateto verde es lo que mide la F.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-1

Con las viviendas, las cuatro preguntas dan:

**Ejemplo 5.5** (las cuatro preguntas, respondidas). 1. **Barrios.** $F=\dfrac{(49{,}251-31{,}192)/5}{31{,}192/991}=\dfrac{3{,}612}{0{,}03148}=114{,}75$ con 5 y 991 grados de libertad; el valor crítico al 5 % es $F_{5,991;0{,}05}=2{,}223$ y el valor p, del orden de $10^{-95}$. Los barrios importan.
2. **Habitaciones y edad.** El reducido (área y barrio) tiene $\text{SCE}_0=36{,}383$, y $F=\frac{(36{,}383-31{,}192)/2}{0{,}03148}=82{,}45$ con 2 y 991 grados de libertad.
3. **Centro contra El Parque.** $C\hat\beta=0{,}2606-0{,}1611=0{,}0995$ con error estándar $0{,}0170$: $t=5{,}86$ y $F=t^2=34{,}35$. A igual área, habitaciones y edad, Centro es $e^{0{,}0995}-1=10{,}5\,\%$ más caro que El Parque.
4. **Área igual a 0,0068.** $t=(0{,}007162-0{,}0068)/0{,}00026=1{,}39$, $F=1{,}93$ con 1 y 991 grados de libertad, valor p $0{,}165$: los datos no contradicen la tasación anterior.

Con $q=1$ la F es el cuadrado de la $t$ del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html), porque $M$ es el número $c^\top(X^\top X)^{-1}c$ y [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif) queda $(c^\top\hat\beta-d)^2/(c^\top(X^\top X)^{-1}c)$; dividir entre $s^2$ da $t^2$, y $F_{1,k}$ es la ley de $T^2$ con $T\sim t_k$.

*Diagrama: **El valor p de la tasación anterior.** La densidad $F_{1,991}$ entre 0 y 6, que baja desde el infinito en el cero. Una línea vertical en el valor observado $F=1{,}93$ y su cola derecha sombreada, de área $0{,}165$; otra en el valor crítico $3{,}85$, con su cola de área $0{,}05$ rayada. Al costado, en una caja, la equivalencia: $t=1{,}39$ con 991 grados de libertad, bilateral, da el mismo valor p.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-10))

Si $H_0$ es falsa, $\text{SCE}_0-\text{SCE}$ sigue siendo una forma cuadrática de un vector normal, pero de media $C\beta-d\neq0$, y la F tiene una distribución **F no central** (*noncentral F*) con parámetro $\lambda=(C\beta-d)^\top M^{-1}(C\beta-d)/\sigma^2=\|P_WX\beta\|^2/\sigma^2$: la potencia crece con la distancia de la media verdadera a $V_0$, medida en unidades de $\sigma$. La potencia como función de ese parámetro es tema de [Inferencia cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html).

> **Laboratorio interactivo: Arma tu propia hipótesis (por ejemplo, que dos barrios valen lo mismo) y mira la F, sus grados de libertad y el valor p**
>
> El laboratorio ajusta el modelo de referencia con las 1000 viviendas. Agrega restricciones de dos tipos: «un coeficiente vale un número» y «dos barrios valen lo mismo» (Los Pinos vale 0, por ser la referencia). La lectura muestra la matriz $C$ y el vector $d$, el rango (si una fila repite lo que dicen las otras, se descarta y se avisa), $\text{SCE}_0-\text{SCE}$, la F, sus grados de libertad y el valor p, y la gráfica dibuja la densidad $F_{q,991}$ con el valor crítico y la F observada. Prueba los botones de las cuatro preguntas y luego arma «Centro = El Parque, El Parque = La Colina, Centro = La Colina» para ver una fila redundante.
>
> El modelo de referencia: log del precio contra área, habitaciones, edad y barrio (Los Pinos de referencia), con las 1000 viviendas. Los Pinos no tiene coeficiente: «La Colina = Los Pinos» es «el coeficiente de La Colina vale 0».
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-2

### Práctica (en la terminal): Dos modelos anidados en R y en Python

Vas a ajustar el modelo sin barrios y el modelo con barrios, y a compararlos con `anova(m0, m1)` en R y con `compare_f_test` en `statsmodels`. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `modelos_anidados.py` dentro de `modelos-lineales`.

```
"""Dos modelos anidados para el log del precio: ¿los seis barrios valen lo mismo?

Uso: python modelos_anidados.py   (en la carpeta modelos-lineales, junto a viviendas.py)
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.anova import anova_lm
from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])
barrio = 'C(barrio, Treatment("Los Pinos"))'

m0 = smf.ols("log_precio ~ area + habitaciones + edad", data=d).fit()               # reducido
m1 = smf.ols(f"log_precio ~ area + habitaciones + edad + {barrio}", data=d).fit()   # completo

print(anova_lm(m0, m1).round(4))                    # la misma tabla que anova(m0, m1) en R
F, p, q = m1.compare_f_test(m0)
print(f"compare_f_test: F = {F:.2f} con {q:.0f} y {m1.df_resid:.0f} gl, p = {p:.3g}")

# La misma F a mano, con las dos sumas de cuadrados residuales
sce0, sce1 = m0.ssr, m1.ssr
F_mano = ((sce0 - sce1) / 5) / (sce1 / m1.df_resid)
print(f"SCE reducido = {sce0:.3f}, SCE completo = {sce1:.3f}, F a mano = {F_mano:.2f}")

# La misma hipótesis escrita como C beta = 0, con las cinco indicadoras
nombres = [n for n in m1.params.index if n.startswith("C(barrio")]
print(m1.f_test(", ".join(f"{n} = 0" for n in nombres)))

# La razón de verosimilitudes es una función creciente de F
n = len(d)
print(f"-2 log Lambda = n log(SCE0/SCE) = {n * np.log(sce0 / sce1):.2f}")

x = np.linspace(0.01, 6, 400)
plt.plot(x, stats.f.pdf(x, 5, m1.df_resid), label="densidad F(5, 991)")
plt.axvline(stats.f.ppf(0.95, 5, m1.df_resid), ls="--", color="k", label="valor crítico al 5 %")
plt.title(f"F observada = {F:.1f}: muy fuera de la gráfica")
plt.legend()
plt.savefig("modelos_anidados.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python modelos_anidados.py
```

3. Ahora en R. Si no tienes R instalado, abre webR en el navegador (https://webr.r-wasm.org/latest/), sube `viviendas.csv` con el panel de archivos y pega el guion en la consola. Con R instalado, guárdalo como `modelos_anidados.R` en la misma carpeta y córrelo con `Rscript modelos_anidados.R`.

```
d <- read.csv("viviendas.csv")
d$barrio <- relevel(factor(d$barrio), "Los Pinos")
m0 <- lm(log(precio) ~ area + habitaciones + edad, data = d)
m1 <- lm(log(precio) ~ area + habitaciones + edad + barrio, data = d)
anova(m0, m1)
sce0 <- deviance(m0); sce1 <- deviance(m1)
F <- ((sce0 - sce1) / 5) / (sce1 / df.residual(m1))
cat("SCE reducido =", round(sce0, 3), " SCE completo =", round(sce1, 3), " F =", round(F, 2), "\n")
nuevo <- data.frame(area = 120, habitaciones = 3, edad = 10, barrio = "La Colina")
exp(predict(m1, nuevo, interval = "confidence"))
exp(predict(m1, nuevo, interval = "prediction"))
```

**Qué observar:** las dos tablas dicen lo mismo: el reducido tiene 996 grados de libertad y suma de cuadrados residual $49{,}251$; el completo, 991 y $31{,}192$; la diferencia, $18{,}059$ con 5 grados de libertad, y $F=114{,}75$. `compare_f_test`, `f_test` con las cinco indicadoras y la cuenta a mano dan la misma F, y el valor p es $9{,}5\cdot10^{-96}$ (R escribe `< 2.2e-16`). $-2\log\Lambda=456{,}77$. Las dos últimas líneas de R dan la predicción de la vivienda nueva de la última sección: $150{,}5$ mil dólares, con intervalos $(146{,}4;\,154{,}8)$ y $(106{,}2;\,213{,}5)$.

## Es la razón de verosimilitudes, y por eso es la prueba natural

La F no salió de la nada. Es la **razón de verosimilitudes generalizada** (*generalized likelihood ratio*) de [Inferencia cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), que compara el mejor ajuste bajo $H_0$ con el mejor ajuste libre, y en el modelo lineal normal la cuenta sale exacta, sin aproximaciones asintóticas.

**Proposición 5.6** (la F es la razón de verosimilitudes). Con $Y\sim N_n(X\beta,\sigma^2I)$ y $\beta$ y $\sigma^2$ desconocidos, la razón de verosimilitudes generalizada de $H_0:C\beta=d$ es

$$
\Lambda=\Bigl(\frac{\text{SCE}}{\text{SCE}_0}\Bigr)^{n/2}=\Bigl(1+\frac{q}{n-p}F\Bigr)^{-n/2},\tag{5.5}
$$

una función decreciente de $F$. La prueba de razón de verosimilitudes de nivel $\alpha$ es la prueba F.

**Demostración · [Proposición 5.6](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-rv).** La log-verosimilitud es $\ell(\beta,\sigma^2)=-\frac n2\log(2\pi\sigma^2)-\|Y-X\beta\|^2/(2\sigma^2)$. Para $\beta$ fijo, el máximo en $\sigma^2$ está en $\|Y-X\beta\|^2/n$ y vale $-\frac n2\log(2\pi\|Y-X\beta\|^2/n)-\frac n2$, una función decreciente de $\|Y-X\beta\|^2$. Por eso maximizar la verosimilitud en $\beta$ es minimizar la suma de cuadrados: sin restricción el máximo usa $\text{SCE}$, y con $C\beta=d$, $\text{SCE}_0$. Restando,

$$
\log\Lambda=-\frac n2\log\frac{\text{SCE}_0}{\text{SCE}},\qquad \frac{\text{SCE}_0}{\text{SCE}}=1+\frac{\text{SCE}_0-\text{SCE}}{\text{SCE}}=1+\frac{q}{n-p}F.
$$

Como $u\mapsto(1+u)^{-n/2}$ es decreciente, $\Lambda\le c$ equivale a $F\ge c'$ para un $c'$, y la ley exacta de $F$ bajo $H_0$ fija $c'=F_{q,n-p;\alpha}$. $\blacksquare$

∎

Con los barrios, $-2\log\Lambda=1000\log(49{,}251/31{,}192)=456{,}77$. El teorema de Wilks lo compararía con una $\chi^2_5$, cuyo valor p es $1{,}7\cdot10^{-96}$, del mismo orden que el exacto de la F: con 991 grados de libertad del error, la aproximación asintótica y la cuenta exacta casi coinciden. Con pocos datos no: la F es exacta para todo $n$, y la χ² no.

Las otras dos pruebas clásicas también tienen fórmula cerrada aquí. Con $x=(\text{SCE}_0-\text{SCE})/\text{SCE}$ y la varianza estimada por máxima verosimilitud, la de **Wald** (*Wald test*) vale $W=nx$, la de razón de verosimilitudes $-2\log\Lambda=n\log(1+x)$ y la del **score** (*score test*, de los multiplicadores de Lagrange) $LM=nx/(1+x)$. Como $x\ge\log(1+x)\ge x/(1+x)$ para $x\ge0$, siempre se cumple $W\ge-2\log\Lambda\ge LM$. Con los barrios, $x=0{,}579$ y las tres valen $578{,}96$, $456{,}77$ y $366{,}67$: muy distintas en número, pero las tres son funciones crecientes de la F, así que con sus distribuciones exactas darían la misma prueba. Los programas econométricos que informan la «prueba de Wald» de varias restricciones informan, en el fondo, $qF$ escalado.

*Diagrama: **Tres estadísticos, una misma F.** Eje horizontal: $x=(\text{SCE}_0-\text{SCE})/\text{SCE}$, de 0 a 1. Tres curvas crecientes, divididas por $n$: Wald $x$ (recta, azul), razón de verosimilitudes $\log(1+x)$ (verde) y *score* $x/(1+x)$ (roja), que nacen juntas en el origen con pendiente 1 y se separan. Una vertical punteada en $x=0{,}579$, el valor de los barrios, con los tres puntos $0{,}579$, $0{,}457$ y $0{,}367$. Rótulo: «el orden $W\ge RV\ge LM$ vale siempre; las tres son funciones monótonas de F».* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-4))

¿Por qué llamarla *la* prueba natural? Por tres razones. Es la razón de verosimilitudes, la receta general de la inferencia. No depende de cómo se escriban las restricciones: si se cambia $C$ por $AC$ y $d$ por $Ad$, con $A$ invertible, $V_0$ es el mismo y la F también (ejercicio). Y es óptima en un sentido preciso, que aquí solo se enuncia: entre las pruebas cuya decisión no cambia al rotar los datos dentro de $W$ y de $V^\perp$, ni al cambiar la escala, la F es la uniformemente más potente (Lehmann y Romano, *Testing Statistical Hypotheses*, cap. 7).

## La tabla de análisis de la varianza

El caso más común de la hipótesis lineal general es «ninguna variable sirve»: todos los coeficientes salvo el intercepto son cero, $q=p-1$. El reducido es el modelo de la media, con $\text{SCE}_0$ igual a la suma de cuadrados total, SCT (de *total*), y la diferencia $\text{SCT}-\text{SCE}$ es la suma de cuadrados de la regresión, SCR (de *regresión*) ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)). La F global es

$$
F=\frac{\text{SCR}/(p-1)}{\text{SCE}/(n-p)}=\frac{R^2/(p-1)}{(1-R^2)/(n-p)},\tag{5.6}
$$

donde la segunda forma sale de dividir arriba y abajo entre SCT. Las cuentas se ordenan en la **tabla de análisis de la varianza** (*analysis of variance table*, ANOVA), que Fisher popularizó en los años 1920 para los experimentos agrícolas.

**Ejemplo 5.7** (la tabla del modelo de referencia)

| Fuente | gl | SC | CM | F |
|---|---|---|---|---|
| Regresión | 8 | 112,089 | 14,011 | 445,1 |
| Error | 991 | 31,192 | 0,03148 |  |
| Total | 999 | 143,281 |  |  |

Los CM (cuadrados medios) son las sumas divididas por sus grados de libertad: CMR (el de la regresión) $=112{,}089/8$ y CME (el del error) $=s^2=31{,}192/991$. La F es $\text{CMR}/\text{CME}=445{,}1$, y con [(5.6)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-Fglobal) y $R^2=0{,}7823$ sale lo mismo: $(0{,}7823/8)/(0{,}2177/991)=445{,}1$.

La F global casi siempre rechaza en un modelo razonable, y por eso dice poco. Lo útil es desglosar la fila de la regresión en una fila por término, como hacen `anova` de R y `anova_lm` de `statsmodels`. Ese desglose es el tema de la sección siguiente. El análisis de la varianza de un factor de [Inferencia cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html) es el caso en que las únicas variables son las indicadoras de los grupos: su SC (suma de cuadrados) «entre grupos» es la SCR de ese modelo.

*Diagrama: **La tabla ANOVA como diagrama.** Arriba, una barra horizontal de largo SCT = 143,281 partida en dos tramos: SCR = 112,089 (azul, 78 %) y SCE = 31,192 (rojo, 22 %), con sus grados de libertad, 8 y 991, debajo de cada tramo. Abajo, dos barras más cortas, los cuadrados medios: CMR = 14,011 y CME = 0,0315, en escala logarítmica para que se vean las dos. Una flecha del cociente al número F = 445,1. La lección: las sumas de cuadrados se reparten como Pitágoras, pero la F compara promedios por grado de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-5))

> **Laboratorio interactivo: Predice el rechazo: mira la nube y la hipótesis propuesta, apuesta si la F rechaza al 5 % y compruébalo**
>
> Cada nube es una situación simulada con semilla: dos barrios con rectas paralelas de log precio contra área, con un número de viviendas, una dispersión y una diferencia verdadera que cambian de una nube a otra. Elige la hipótesis («los dos barrios valen lo mismo a igual área» o «el área no influye») y apuesta con los botones «Rechaza» o «No rechaza» antes de ver nada más. «Comprobar» dibuja las rectas del modelo completo y del reducido, y la lectura da $\text{SCE}_0$, SCE, la F, el valor p y tu marcador de aciertos. Fíjate en lo que engaña al ojo: con muchas viviendas, una diferencia pequeña ya rechaza; con pocas y mucha dispersión, una diferencia que se ve grande no alcanza.
>
> Apuesta primero con «Rechaza» o «No rechaza»; después pulsa «Comprobar». Cada nube se simula con su semilla, que aparece en la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-4

## Sumas de cuadrados secuenciales y parciales

Hay dos maneras de repartir la SCR entre los términos, y responden preguntas distintas.

**Definición 5.8** (sumas de cuadrados secuenciales y parciales). Sean $T_1,\dots,T_K$ los términos del modelo (un término puede tener varias columnas, como las cinco del barrio) y $V_0=\operatorname{span}(\mathbf 1)\subset V_1\subset\dots\subset V_K=\operatorname{col}(X)$ los espacios que generan el intercepto y los primeros $j$ términos. La **suma de cuadrados secuencial** (*sequential sum of squares*, o de tipo I) del término $j$ es

$$
\text{SC}(T_j\mid T_1,\dots,T_{j-1})=\text{SCE}(V_{j-1})-\text{SCE}(V_j)=\|P_{V_j}Y-P_{V_{j-1}}Y\|^2.
$$

La **suma de cuadrados parcial** (*partial sum of squares*, o de tipo II cuando no hay interacciones) es lo que el término agrega cuando entra último: $\text{SC}(T_j\mid\text{todos los demás})=\text{SCE}(\text{sin }T_j)-\text{SCE}$.

La secuencial depende del orden; la parcial, no. La parcial de un término es su numerador de la F de [(5.4)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-F) con la hipótesis «este término sobra», y por eso es la que se usa para decidir si un término se queda.

**Proposición 5.9** (las secuenciales reparten la SCR). 1. Las sumas secuenciales suman la SCR: $\sum_{j=1}^K\text{SC}(T_j\mid T_1,\dots,T_{j-1})=\text{SCR}$.
2. Si $X\beta\in V_{j-1}$ (los términos $j,\dots,K$ no aportan), las sumas secuenciales de $T_j,\dots,T_K$ divididas por $\sigma^2$ son χ² independientes con tantos grados de libertad como columnas nuevas aporta cada término, e independientes de SCE.

**Demostración · [Proposición 5.9](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-secuenciales).** **Suma.** Cada $\text{SCE}(V_j)=\|Y-P_{V_j}Y\|^2$, y la suma telescópica da $\text{SCE}(V_0)-\text{SCE}(V_K)=\text{SCT}-\text{SCE}=\text{SCR}$. La segunda forma de la definición sale de Pitágoras: como $V_{j-1}\subset V_j$, $Y-P_{V_{j-1}}Y=(Y-P_{V_j}Y)+(P_{V_j}Y-P_{V_{j-1}}Y)$ con el primer sumando en $V_j^\perp$ y el segundo en $V_j$, perpendiculares.

**Distribución.** Sea $W_j=V_j\ominus V_{j-1}$, de dimensión igual al número de columnas que $T_j$ agrega (las que no están ya en $V_{j-1}$). Los subespacios $V_0,W_1,\dots,W_K,V_K^\perp$ son perpendiculares dos a dos y suman $\mathbb R^n$, y $P_{V_j}-P_{V_{j-1}}=P_{W_j}$. Si $X\beta\in V_{j-1}$, para $i\ge j$ se tiene $P_{W_i}X\beta=0$, así que $P_{W_i}Y=P_{W_i}\varepsilon$, y también $P_{V_K^\perp}Y=P_{V_K^\perp}\varepsilon$. El teorema de Cochran del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html), aplicado a la suma directa ortogonal, dice que $\|P_{W_j}\varepsilon\|^2,\dots,\|P_{W_K}\varepsilon\|^2,\|P_{V_K^\perp}\varepsilon\|^2$, divididas por $\sigma^2$, son χ² independientes con las dimensiones como grados de libertad. $\blacksquare$

∎

*Diagrama: **La cadena de subespacios.** Cinco cajas anidadas de izquierda a derecha: $V_0=\operatorname{span}(\mathbf 1)$ (dimensión 1), $V_1$ = + barrio (6), $V_2$ = + área (7), $V_3$ = + habitaciones (8), $V_4$ = + edad (9). Entre cada par, una flecha con la suma secuencial de ese paso: 16,284 (5 gl), 90,614 (1), 0,187 (1), 5,004 (1). Abajo, la suma: 112,089 = SCR. Al costado, el residuo que queda fuera de todo: SCE = 31,192 con 991 gl.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-6))

**Ejemplo 5.10** (el orden importa). Con las viviendas, en tres órdenes distintos (sumas de cuadrados del log precio):

| término | barrio, área, hab., edad | área, hab., barrio, edad | hab., área, barrio, edad | parcial |
|---|---|---|---|---|
| barrio | 16,284 | 17,304 | 17,304 | 18,059 |
| área | 90,614 | 89,687 | 25,409 | 23,787 |
| habitaciones | 0,187 | 0,095 | 64,372 | 0,230 |
| edad | 5,004 | 5,004 | 5,004 | 5,004 |

Cada columna secuencial suma $112{,}089$; las parciales suman $47{,}08$. Las habitaciones explican mucho si entran primero ($64{,}372$) y casi nada después del área ($0{,}095$), porque área y habitaciones tienen correlación $0{,}829$: lo que mide una, ya lo midió la otra. La parcial de habitaciones, $0{,}230$, da $F=0{,}230/0{,}03148=7{,}31$ y $p=0{,}007$: aporta algo, aunque poco, a igual área. La edad, casi incorrelacionada con lo demás, da lo mismo en casi cualquier orden.

*Diagrama: **Secuencial contra parcial.** Tres barras apiladas horizontales del mismo largo total, 112,089, una por orden de entrada (barrio–área–habitaciones–edad; área–habitaciones–barrio–edad; habitaciones–área–barrio–edad), con los tramos coloreados por término: el tramo de habitaciones es casi invisible en las dos primeras y enorme en la tercera; el de área hace lo contrario. Abajo, una cuarta barra con las parciales, que no llega al total (47,08): lo que área y habitaciones comparten no se asigna a ninguna.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-7))

Si las columnas de un término son perpendiculares a las de los demás (después de centrar), su suma secuencial es la misma en cualquier orden e igual a la parcial: es el caso de los diseños experimentales balanceados, donde por eso basta una sola tabla. Con datos observacionales, como las viviendas, nunca pasa del todo. Las de **tipo III** (*type III*), que piden SAS (un programa estadístico comercial) y `car::Anova` en R, coinciden con las parciales en un modelo sin interacciones y difieren cuando las hay; el [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) vuelve sobre eso.

> **Laboratorio interactivo: Secuencial contra parcial: cambia el orden en que entran área, habitaciones y barrio y mira qué sumas de cuadrados cambian y cuáles no**
>
> El laboratorio ajusta, con las 1000 viviendas, los 16 modelos que se forman con área, habitaciones, edad y barrio. Cambia el orden con los botones «Subir» o elige uno de los órdenes guardados. La gráfica muestra, por término, la suma secuencial (barra llena) y la parcial (marca vacía), y una barra apilada con la SCR repartida. La lectura da la tabla con grados de libertad, sumas, F secuenciales y parciales. Busca el orden que más le da a las habitaciones y el que menos, y fíjate en qué término no se mueve.
>
> La suma secuencial de un término es lo que baja la SCE cuando entra, con los anteriores ya en el modelo; la parcial, lo que baja cuando entra último. Las 1000 viviendas, log del precio.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-lab-3

*Diagrama: **Cómo probar una hipótesis lineal.** Un flujo de arriba abajo. Escribir la pregunta como $C\beta=d$ y contar $q$. ¿Las filas de $C$ son independientes? Si no, quitar las redundantes. Ajustar el completo (SCE, $n-p$) y el reducido ($\text{SCE}_0$), o usar directamente $(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d)$. Calcular F y compararla con $F_{q,n-p}$. Si $q=1$, informar además la estimación de $C\beta$ con su intervalo. Al costado, dos advertencias: los supuestos (normalidad, varianza constante, independencia) se revisan en los caps. 7 y 8, y si se prueban muchas hipótesis, el cap. 6.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-9))

## Predicción: el intervalo para la media y para una observación nueva

El [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) dio las bandas de confianza y de predicción de la recta. En el modelo múltiple el razonamiento es el mismo, con $x_0^\top(X^\top X)^{-1}x_0$ en el lugar que allí ocupaba $1/n+(x_0-\bar x)^2/S_{xx}$.

**Teorema 5.11** (intervalos para la media y para una observación nueva). Sea $x_0\in\mathbb R^p$ una fila nueva de la matriz de diseño y $h_0=x_0^\top(X^\top X)^{-1}x_0$. Con las hipótesis del [Teorema 5.4](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-f):

1. El intervalo de confianza $1-\alpha$ para la media $x_0^\top\beta$ es $x_0^\top\hat\beta\pm t_{n-p;\alpha/2}\,s\sqrt{h_0}$.
2. Si $Y_0=x_0^\top\beta+\varepsilon_0$, con $\varepsilon_0\sim N(0,\sigma^2)$ independiente de la muestra, el intervalo de predicción $1-\alpha$ para $Y_0$ es $x_0^\top\hat\beta\pm t_{n-p;\alpha/2}\,s\sqrt{1+h_0}$.

**Demostración · [Teorema 5.11](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#glm05-pred).** $x_0^\top\hat\beta$ es una función lineal de $\hat\beta\sim N_p(\beta,\sigma^2(X^\top X)^{-1})$, así que $x_0^\top\hat\beta\sim N(x_0^\top\beta,\sigma^2h_0)$, y es independiente de $\text{SCE}/\sigma^2\sim\chi^2_{n-p}$ ([cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)). Entonces

$$
\frac{x_0^\top\hat\beta-x_0^\top\beta}{s\sqrt{h_0}}=\frac{(x_0^\top\hat\beta-x_0^\top\beta)/(\sigma\sqrt{h_0})}{\sqrt{\text{SCE}/(\sigma^2(n-p))}}\sim t_{n-p},
$$

y despejar da el primer intervalo. Para el segundo, $Y_0-x_0^\top\hat\beta=\varepsilon_0-(x_0^\top\hat\beta-x_0^\top\beta)$ es la diferencia de dos normales independientes de media cero (una depende de $\varepsilon_0$ y la otra de la muestra), así que $Y_0-x_0^\top\hat\beta\sim N(0,\sigma^2(1+h_0))$; además es independiente de SCE, porque $\varepsilon_0$ lo es y $\hat\beta$ también. El mismo cociente con $\sqrt{1+h_0}$ es $t_{n-p}$. $\blacksquare$

∎

El 1 dentro de la raíz es la variabilidad de una vivienda individual, que no baja con más datos: con $n\to\infty$, $h_0\to0$ y el intervalo para la media se angosta hasta un punto, pero el de predicción se queda con un ancho cercano a $2\,t\,\sigma$.

**Ejemplo 5.12** (la vivienda nueva de La Colina). Una vivienda de 120 m², 3 habitaciones y 10 años en La Colina tiene $x_0=(1,0,0,1,0,0,120,3,10)^\top$ en el orden de los coeficientes del modelo de referencia. Su log precio estimado es

$$
x_0^\top\hat\beta=4{,}0750+0{,}0560+0{,}007162\cdot120+0{,}0232\cdot3-0{,}0046\cdot10=5{,}0141,
$$

con $h_0=0{,}00649$, error estándar de la media $s\sqrt{h_0}=0{,}0143$ y de predicción $s\sqrt{1+h_0}=0{,}1780$. Con $t_{991;0{,}025}=1{,}9624$:

- intervalo para la media del log precio: $(4{,}9861;\,5{,}0422)$;
- intervalo de predicción del log precio: $(4{,}6649;\,5{,}3634)$.

Al volver a la escala del precio con la exponencial, $e^{5{,}0141}=150{,}5$ mil dólares. Como el logaritmo del precio es normal, $e^{x_0^\top\beta}$ es la **mediana** del precio de esas viviendas, no su media: el intervalo $(146{,}4;\,154{,}8)$ es para la mediana. La media de una lognormal es $e^{x_0^\top\beta+\sigma^2/2}$, que se estima en $e^{5{,}0141+0{,}03148/2}=152{,}9$ mil. El intervalo de predicción sí pasa directo, porque la exponencial es creciente y $P(a<\log Y_0<b)=P(e^a<Y_0<e^b)$: la vivienda nueva se venderá, con 95 % de confianza, entre $106{,}2$ y $213{,}5$ mil dólares.

*Diagrama: **Las dos bandas de la vivienda de La Colina.** El precio predicho (en miles, escala logarítmica en el eje vertical) contra el área, de 40 a 300 m², para viviendas de La Colina con 3 habitaciones y 10 años. La curva central es $e^{x_0^\top\hat\beta}$; alrededor, una banda angosta azul (intervalo para la mediana) que se abre en los extremos, y una banda ancha roja (predicción) casi del mismo ancho en todo el rango. Un punto marcado en 120 m²: 150,5, con la barra azul (146,4; 154,8) y la roja (106,2; 213,5). En gris, las viviendas de La Colina con 3 habitaciones.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#05-diagrama-8))

El valor $h_0$ dice además si la predicción es una **extrapolación** (*extrapolation*). La media de los $h_{ii}$ de la muestra es $p/n=0{,}009$ y el mayor es $0{,}0334$; la vivienda nueva tiene $h_0=0{,}0065$, por debajo del promedio: está en el centro de la nube. Una vivienda con $h_0$ mayor que el máximo de la muestra estaría fuera de la región que los datos cubren, aunque cada variable por separado esté en su rango (una vivienda de 40 m² con 7 habitaciones, por ejemplo): es la **extrapolación oculta** (*hidden extrapolation*), y el intervalo, aunque se pueda calcular, descansa en que el modelo valga donde no hay datos. El [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html) usa los mismos $h_{ii}$ como apalancamiento.

> **En la práctica.** **Hipótesis lineales en el software y en la industria.** En `statsmodels`, `f_test` y `wald_test` reciben la hipótesis como texto («área = 0,0068, habitaciones = edad») o como la matriz $C$; `compare_f_test` y `anova_lm(m0, m1)` comparan modelos anidados, y `get_prediction(...).summary_frame()` da los dos intervalos. En R, `anova(m0, m1)`, `car::linearHypothesis` y `predict(..., interval = "prediction")`. Por dentro, ninguno invierte $X^\top X$: usan la descomposición QR (producto de una ortogonal Q por una triangular R) de LAPACK y calculan las sumas de cuadrados como normas de piezas de $Q^\top Y$, que es la descomposición en subespacios perpendiculares de este capítulo. Los modelos de valuación automática de viviendas, con los que portales inmobiliarios y bancos tasan millones de propiedades, son modelos hedónicos de este tipo (log precio contra atributos y ubicación), y sus intervalos de predicción son los que separan una tasación confiable de una que hay que revisar a mano. En las pruebas A/B, ajustar por una covariable medida antes del experimento (la técnica CUPED, *controlled-experiment using pre-experiment data*) es comparar dos modelos anidados con una F, con menos varianza que la diferencia de medias sola.

## Ejercicios

**Ejercicio 5.1** ★☆☆. Escribe la matriz $C$ y el vector $d$ de la hipótesis «Centro vale lo mismo que El Parque y La Colina vale lo mismo que Los Pinos» en el modelo de referencia. ¿Cuántos grados de libertad tiene el numerador de la F?

**Pista.** Los Pinos es la referencia: «La Colina vale lo mismo que Los Pinos» es $\beta_{\text{Col}}=0$.

**Solución.** Con el orden de los coeficientes de la sección 1, $C=\begin{pmatrix}0&1&-1&0&0&0&0&0&0\\0&0&0&1&0&0&0&0&0\end{pmatrix}$ y $d=(0,0)^\top$. Las filas son independientes, así que $q=2$ y la F tiene 2 y 991 grados de libertad.

**Ejercicio 5.2** ★☆☆. Con $R^2=0{,}7823$, $n=1000$ y $p=9$, calcula la F global del modelo de referencia sin usar sumas de cuadrados.

**Pista.** Usa la segunda forma de [(5.6)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-Fglobal).

**Solución.** $F=\dfrac{0{,}7823/8}{0{,}2177/991}=\dfrac{0{,}09779}{0{,}0002197}=445{,}1$, la misma de la tabla.

**Ejercicio 5.3** ★★☆. Las sumas de cuadrados residuales del log precio son $36{,}383$ con área y barrio, $31{,}422$ con área, barrio y edad, y $31{,}192$ con los cuatro términos. Calcula la F de «habitaciones y edad sobran» y la F parcial de las habitaciones.

**Pista.** El denominador es siempre $s^2=31{,}192/991=0{,}03148$, el del modelo completo.

**Solución.** «Habitaciones y edad sobran»: $F=\frac{(36{,}383-31{,}192)/2}{0{,}03148}=82{,}45$ con 2 y 991 grados de libertad. Parcial de habitaciones: $F=\frac{31{,}422-31{,}192}{0{,}03148}=7{,}31$ con 1 y 991, valor p $0{,}007$.

**Ejercicio 5.4** ★★☆. La misma vivienda nueva (120 m², 3 habitaciones, 10 años), ¿qué mediana de precio tiene en Centro? ¿En qué porcentaje supera a la de La Colina?

**Pista.** Solo cambia la indicadora del barrio: se quita $0{,}0560$ y se suma $0{,}2606$.

**Solución.** El log precio es $5{,}0141-0{,}0560+0{,}2606=5{,}2187$ y la mediana, $e^{5{,}2187}=184{,}7$ mil dólares. El cociente es $e^{0{,}2606-0{,}0560}=e^{0{,}2046}=1{,}227$: un 22,7 % más.

**Ejercicio 5.5** ★★☆. Demuestra que si $q=1$ y $C=c^\top$, la F de [(5.4)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-F) es el cuadrado del estadístico $t=(c^\top\hat\beta-d)/(s\sqrt{c^\top(X^\top X)^{-1}c})$.

**Pista.** Con $q=1$, $M$ es un número.

**Solución.** $M=c^\top(X^\top X)^{-1}c>0$ y, por [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif), $\text{SCE}_0-\text{SCE}=(c^\top\hat\beta-d)^2/M$. Dividido entre $q=1$ y entre $s^2=\text{SCE}/(n-p)$ queda $(c^\top\hat\beta-d)^2/(s^2M)=t^2$.

**Ejercicio 5.6** ★★☆. Demuestra que la F no depende de cómo se escriban las restricciones: si $A$ es una matriz invertible de $q\times q$, la hipótesis $AC\beta=Ad$ da la misma F que $C\beta=d$.

**Pista.** Sustituye en [(5.3)](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html#eq:glm05-dif): $M$ cambia a $AMA^\top$.

**Solución.** Con $C'=AC$ y $d'=Ad$, $M'=AC(X^\top X)^{-1}C^\top A^\top=AMA^\top$ y $C'\hat\beta-d'=A(C\hat\beta-d)$. Entonces $(C'\hat\beta-d')^\top M'^{-1}(C'\hat\beta-d')=(C\hat\beta-d)^\top A^\top A^{-\top}M^{-1}A^{-1}A(C\hat\beta-d)=(C\hat\beta-d)^\top M^{-1}(C\hat\beta-d)$. Geométricamente: las dos hipótesis definen el mismo conjunto $\{\beta:C\beta=d\}$, y por tanto el mismo reducido.

**Ejercicio 5.7** ★★★. Demuestra que $W\ge-2\log\Lambda\ge LM$, con $W=nx$, $-2\log\Lambda=n\log(1+x)$ y $LM=nx/(1+x)$ para $x\ge0$, y que las tres son funciones crecientes de la F.

**Pista.** Estudia $g(x)=x-\log(1+x)$ y $h(x)=\log(1+x)-x/(1+x)$ en $x=0$ y sus derivadas.

**Solución.** $g(0)=0$ y $g'(x)=1-1/(1+x)=x/(1+x)\ge0$, así que $g\ge0$. $h(0)=0$ y $h'(x)=1/(1+x)-1/(1+x)^2=x/(1+x)^2\ge0$, así que $h\ge0$. Las tres son crecientes en $x$, y $x=qF/(n-p)$ es creciente en $F$.

**Ejercicio 5.8** ★★★. Supón que las columnas de $X$ se parten en dos bloques, $X=[X_1\ X_2]$, con $X_1^\top X_2=0$. Demuestra que la suma secuencial de $X_2$ después de $X_1$ es igual a la de $X_2$ entrando primero, y que la de $X_1$ tampoco depende del orden.

**Pista.** Si los bloques son perpendiculares, $P_{\operatorname{col}(X)}=P_{\operatorname{col}(X_1)}+P_{\operatorname{col}(X_2)}$.

**Solución.** Con $V_1=\operatorname{col}(X_1)\perp V_2=\operatorname{col}(X_2)$, la proyección sobre $V_1\oplus V_2$ es $P_{V_1}+P_{V_2}$. La secuencial de $X_2$ después de $X_1$ es $\|P_{V_1\oplus V_2}Y-P_{V_1}Y\|^2=\|P_{V_2}Y\|^2$, que es la suma de $X_2$ sola (medida desde el origen). Por simetría, la de $X_1$ es $\|P_{V_1}Y\|^2$ en cualquier orden. Con intercepto, el mismo argumento vale con las columnas centradas: se pide que los bloques sean perpendiculares después de restarles su media.

## Con la IA

### Prompt para la IA: Traduce mis preguntas a Cβ = d

```
Te voy a dar preguntas sobre un modelo de log precio de viviendas con área, habitaciones, edad y cinco indicadoras de barrio (Los Pinos de referencia), por ejemplo «El Puerto y San Rafael valen lo mismo» o «diez metros cuadrados valen lo que una habitación». Para cada una, yo escribiré la matriz C, el vector d y q. Corrígeme si las filas no son independientes, si la hipótesis no es lineal o si confundo un efecto con su diferencia respecto de la referencia.
```

### Prompt para la IA: Revisa mi demostración de la prueba F

```
Te voy a pasar mi demostración de que la diferencia de sumas de cuadrados del modelo reducido y el completo, dividida por q y por s², tiene distribución F. Revisa dónde uso que el residuo es perpendicular a col(X), que M es invertible, la independencia entre β̂ y SCE y el teorema de Cochran. Señala el primer paso flojo sin darme la demostración correcta.
```

## La idea clave

Toda pregunta lineal sobre los coeficientes, de una o de muchas restricciones, se escribe $C\beta=d$ y se responde igual: se ajusta el modelo con la restricción y sin ella, y se mide cuánto crece la suma de cuadrados residual. Geométricamente, el modelo reducido es la proyección sobre un subespacio más chico, y la diferencia es el cuadrado del cateto entre las dos proyecciones; el teorema de Cochran la vuelve una χ² con $q$ grados de libertad, independiente del error, y su cociente es una F exacta. Esa F es la razón de verosimilitudes, la tabla ANOVA es su caso más común, las sumas secuenciales reparten la regresión según el orden de entrada y las parciales dicen qué aporta cada término cuando entra último. **Probar una hipótesis lineal es medir cuánto empeora el ajuste al imponerla.**

## Pruébate

### Pruébate

- **¿Por qué $\text{SCE}_0\ge\text{SCE}$?**
  Respuesta: Porque el reducido minimiza la misma suma de cuadrados en un conjunto más chico de coeficientes, los que cumplen $C\beta=d$.
- **¿Cuántos grados de libertad tiene el numerador de la F de los barrios, y por qué?**
  Respuesta: Cinco: son cinco restricciones independientes, las cinco indicadoras iguales a cero.
- **¿Qué relación hay entre la F con una restricción y la $t$ del coeficiente?**
  Respuesta: La F es el cuadrado de la $t$.
- **¿Por qué la prueba F es la de razón de verosimilitudes?**
  Respuesta: Porque la verosimilitud máxima, con o sin restricción, es una función decreciente de la suma de cuadrados residual, y la razón queda $(1+qF/(n-p))^{-n/2}$.
- **¿Las sumas de cuadrados secuenciales dependen del orden? ¿Y las parciales?**
  Respuesta: Las secuenciales sí, salvo que los términos sean perpendiculares; las parciales no, porque cada una se calcula con todos los demás términos presentes.
- **¿Por qué el intervalo de predicción no se angosta del todo con más datos?**
  Respuesta: Porque incluye la varianza $\sigma^2$ de la observación nueva, que no depende de $n$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se calcula la potencia de una prueba F con la distribución F no central, y cómo se usa para decidir cuántas viviendas hacen falta?
   Pista: busca «noncentral F distribution power analysis linear regression».
2. ¿Qué diferencia hay entre las sumas de cuadrados de tipo II y de tipo III cuando hay interacciones, y por qué hay una polémica entre programas?
   Pista: busca «type II vs type III sums of squares Langsrud».
3. ¿Qué es el estimador *smearing* de Duan para volver de la escala logarítmica a la media del precio sin suponer normalidad?
   Pista: busca «Duan smearing estimate retransformation».
4. ¿Cómo se prueba una hipótesis lineal cuando la varianza del error no es constante, con una matriz de covarianza robusta?
   Pista: busca «heteroskedasticity robust Wald test linear restrictions».
5. ¿Qué son los intervalos de predicción conformes y qué suponen en lugar de la normalidad?
   Pista: busca «conformal prediction intervals regression».

## Para saber más

### Para saber más

- [F-test](https://en.wikipedia.org/wiki/F-test) · la prueba F, incluida la comparación de modelos de regresión anidados, en inglés
- [Analysis of variance](https://en.wikipedia.org/wiki/Analysis_of_variance) · la historia y la lógica del análisis de la varianza, en inglés
- [compare_f_test en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.compare_f_test.html) · la F de dos modelos anidados, en inglés
- [anova_lm en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.anova.anova_lm.html) · tablas ANOVA de tipo I, II y III, en inglés
- [anova.lm en R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/anova.lm.html) · la tabla secuencial y la comparación de modelos en R, en inglés
- [Prediction interval](https://en.wikipedia.org/wiki/Prediction_interval) · los intervalos de predicción en regresión, en inglés
