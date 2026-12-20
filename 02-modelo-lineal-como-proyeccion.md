---
titulo: "El modelo lineal general como proyección ortogonal"
curso: "Modelos lineales"
posicion: "Capítulo 02 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# El modelo lineal general como proyección ortogonal

*Con una sola variable, la recta de mínimos cuadrados se dibuja en el plano. Con el área, las habitaciones, la edad y el barrio a la vez ya no hay dibujo, pero hay algo mejor: una geometría. Los 1000 precios forman un vector de ℝ¹⁰⁰⁰, las variables generan un subespacio, y ajustar el modelo es **proyectar** ese vector sobre el subespacio. De esa sola idea salen las **ecuaciones normales**, la **matriz sombrero**, la descomposición **SCT = SCR + SCE**, el **R²** y su versión **ajustada**, las **correlaciones parciales** y el teorema de **Frisch-Waugh-Lovell**, que dice qué significa de verdad «manteniendo lo demás constante».*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html) ajustó una recta a las 30 viviendas de La Colina. Aquí entran todas las variables a la vez, y el cálculo, que con dos coeficientes se hacía a mano, se vuelve álgebra lineal. Se usan el producto interno y las proyecciones ortogonales de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html) y, para el caso sin rango completo, la pseudoinversa del [cap. 13 de ese curso](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html). Todo este capítulo es geometría y álgebra: no usa ninguna distribución. Las propiedades estadísticas de los estimadores son del [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) y las distribuciones de las sumas de cuadrados, del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).

## La matriz de diseño y el modelo Y = Xβ + ε

> **Imagínalo así.** A mediodía, con el sol justo encima, la sombra de un palo inclinado cae sobre el piso. La sombra es el punto del piso más cercano a la punta del palo, y la línea que une la punta con su sombra es vertical: perpendicular al piso. Ajustar un modelo lineal es lo mismo. El palo es el vector de los precios; el piso, todo lo que se puede escribir con las variables; la sombra, los valores ajustados, y la línea vertical, los residuos.

**Observación 2.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias que registró una inmobiliaria de la ciudad entre 2023 y 2024 (las genera `viviendas.py`, del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html)), y a veces las 30 de La Colina del capítulo anterior. El **modelo de referencia** del curso explica el logaritmo del precio con el área, las habitaciones, la edad y el barrio, con Los Pinos como barrio de referencia.

Escribe, para cada vivienda $i=1,\dots,n$, $y_i=\beta_0+\beta_1x_{i1}+\dots+\beta_{p-1}x_{i,p-1}+\varepsilon_i$. Las $n$ ecuaciones juntas son una sola ecuación entre vectores.

**Definición 2.2** (modelo lineal general). El **modelo lineal general** (*general linear model*) es

$$
Y=X\beta+\varepsilon,\tag{2.1}
$$

donde $Y\in\mathbb R^n$ es el vector de respuestas; $X$, la **matriz de diseño** (*design matrix*), es una matriz conocida de $n\times p$ con rango $p$, cuya primera columna es el vector de unos $\mathbf 1$ si el modelo tiene término constante; $\beta=(\beta_0,\dots,\beta_{p-1})^\top$ son los parámetros desconocidos, y el error $\varepsilon$ cumple $E\varepsilon=0$ y $\operatorname{Var}\varepsilon=\sigma^2I_n$. El número $p$ cuenta la columna de unos.

«Lineal» quiere decir lineal en $\beta$, no en las variables. Las columnas de $X$ pueden ser el área, su cuadrado, un logaritmo o una **variable indicadora** (*dummy variable*), que vale 1 si la vivienda está en un barrio y 0 si no. El modelo de referencia tiene $p=9$ columnas: la de unos, área, habitaciones, edad y cinco indicadoras de barrio; Los Pinos no lleva la suya y queda como referencia. Las codificaciones de un factor y sus trampas son del [cap. 10](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html).

*Diagrama: **La matriz de diseño del modelo de referencia.** Cinco de sus 1000 filas: la columna de unos, las tres variables numéricas y las cinco indicadoras, con el 1 de cada vivienda coloreado en la columna de su barrio. La vivienda de Los Pinos tiene las cinco en cero. A la derecha, el vector $y$ de los logaritmos de los precios. Si se agregara la indicadora de Los Pinos, las seis sumarían la columna de unos y $X$ perdería rango.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-1))

**Ejemplo 2.3** (el modelo de referencia). Con $Y=\log(\text{precio})$, el ajuste del modelo de referencia da, entre otros, área $0{,}007162$, edad $-0{,}0046$ y Centro $0{,}2606$. Como $e^{0{,}007162}-1=0{,}0072$, cada metro cuadrado más sube el precio un 0,72 %, **comparando viviendas con las mismas habitaciones, la misma edad y el mismo barrio**. La sección de Frisch-Waugh-Lovell dice qué quiere decir exactamente esa frase.

El rango $p$ es lo que permite separar los efectos: si una columna fuera combinación lineal de otras, dos vectores $\beta$ distintos darían el mismo $X\beta$ y los datos no podrían distinguirlos. Se dice entonces que $\beta$ no es **identificable** (*identifiable*).

## Mínimos cuadrados como proyección: las ecuaciones normales y la matriz sombrero

El **espacio columna** $\operatorname{col}(X)=\{Xb:b\in\mathbb R^p\}$ es un subespacio de $\mathbb R^n$ de dimensión $p$: el «piso» de la analogía. Cada $b$ da unos valores ajustados $Xb$, un punto del piso.

**Definición 2.4** (estimador de mínimos cuadrados). El **estimador de mínimos cuadrados ordinarios** (*ordinary least squares*, MCO u OLS) es el $\hat\beta$ que minimiza $S(b)=\|y-Xb\|^2=\sum_i(y_i-x_i^\top b)^2$. Los **valores ajustados** son $\hat y=X\hat\beta$ y los **residuos**, $e=y-\hat y$.

Buscar el $b$ que minimiza $\|y-Xb\|$ es buscar el punto de $\operatorname{col}(X)$ más cercano a $y$. El teorema de la proyección de [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html) dice que ese punto existe, es único y es el único punto $\hat y$ del subespacio con $y-\hat y$ perpendicular al subespacio. Aquí se demuestra de nuevo con matrices, porque la cuenta da la fórmula.

**Teorema 2.5** (ecuaciones normales). Si $X$ tiene rango $p$, la matriz $X^\top X$ es invertible y el único minimizador de $S$ es

$$
\hat\beta=(X^\top X)^{-1}X^\top y,\tag{2.2}
$$

la única solución de las **ecuaciones normales** (*normal equations*) $X^\top X\hat\beta=X^\top y$, que equivalen a $X^\top e=0$. Además, $\hat y=X\hat\beta$ es la proyección ortogonal de $y$ sobre $\operatorname{col}(X)$.

La idea: si los residuos son perpendiculares al piso, moverse dentro del piso solo agrega un cateto y alarga la hipotenusa.

**Demostración · [Teorema 2.5](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-normales).** **$X^\top X$ es invertible.** Si $X^\top Xv=0$, entonces $0=v^\top X^\top Xv=\|Xv\|^2$, así que $Xv=0$, y como las columnas de $X$ son linealmente independientes (rango $p$), $v=0$.

**Mínimo.** Sea $\hat\beta$ la solución de $X^\top X\hat\beta=X^\top y$, de modo que $X^\top(y-X\hat\beta)=0$. Para cualquier $b$,

$$
y-Xb=(y-X\hat\beta)+X(\hat\beta-b),
$$

y el producto cruzado vale $2(\hat\beta-b)^\top X^\top(y-X\hat\beta)=0$. Por eso

$$
S(b)=S(\hat\beta)+\|X(\hat\beta-b)\|^2\ \ge\ S(\hat\beta),\tag{2.3}
$$

con igualdad si y solo si $X(\hat\beta-b)=0$, es decir, $b=\hat\beta$ por el rango.

**Proyección.** $\hat y=X\hat\beta\in\operatorname{col}(X)$, y $X^\top e=0$ dice que $e$ es ortogonal a cada columna de $X$, luego a todo $\operatorname{col}(X)$. Un punto del subespacio cuyo residuo es ortogonal al subespacio es, por definición, la proyección ortogonal. $\blacksquare$

∎

Las ecuaciones normales también salen de derivar: $\nabla S(b)=-2X^\top(y-Xb)$ se anula en $\hat\beta$, y la matriz de segundas derivadas, $2X^\top X$, es definida positiva. La demostración de arriba es mejor porque da el mínimo global sin cálculo y muestra el triángulo rectángulo.

*Diagrama: **La sombra de $y$.** El plano $\operatorname{col}(X)$ generado por $\mathbf 1$ y el vector de áreas; el vector $y$ de precios sale del plano; su proyección $\hat y=Hy$ cae en el plano, y el residuo $e=(I-H)y$ une las dos puntas con un ángulo recto. Es el caso $n=3$, $p=2$; con $n$ viviendas el dibujo es el mismo en $\mathbb R^n$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-2))

> **Laboratorio interactivo: El vector de precios, el plano de dos variables y la proyección en 3D: gira la escena y mira el residuo perpendicular al plano**
>
> Con 1000 viviendas, $y$ vive en $\mathbb R^{1000}$ y no se puede dibujar. Aquí se eligen 3 de las 30 viviendas de La Colina: su vector de precios $y\in\mathbb R^3$ (en cientos de miles de dólares) y el plano $\operatorname{col}(X)$ que generan $\mathbf 1$ y las áreas (en cientos de m²). Cambia las viviendas o mueve sus precios, y gira la vista con el dedo, el ratón o el deslizador. La lectura da la recta de las tres, $\hat y$, $e$, los productos $\mathbf 1^\top e$ y $(\text{área})^\top e$, que siempre valen cero, y el Pitágoras $\|y\|^2=\|\hat y\|^2+\|e\|^2$.
>
> Cada eje es una vivienda: la coordenada x es la primera, la y la segunda y la z la tercera. Precios en cientos de miles de dólares y áreas en cientos de m², para que todo quepa en la misma escala. Arrastra en el dibujo para girarlo y busca la posición en que el plano se ve de canto: el residuo queda como un segmento que sale derecho del plano.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-1

Sustituyendo [(2.2)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-beta), los ajustados son $\hat y=Hy$ con una matriz que solo depende de $X$.

**Definición 2.6** (matriz sombrero). La **matriz sombrero** (*hat matrix*) es $H=X(X^\top X)^{-1}X^\top$, de $n\times n$. Se llama así porque le pone el sombrero a $y$: $\hat y=Hy$. Su diagonal, $h_{ii}$, es el **apalancamiento** (*leverage*) de la vivienda $i$.

**Proposición 2.7** (propiedades de H). $H$ es simétrica e idempotente ($H^2=H$), cumple $HX=X$, tiene traza y rango $p$, y $0\le h_{ii}\le1$. La matriz $I-H$ también es simétrica e idempotente, con traza $n-p$, y $H(I-H)=0$.

**Demostración · [Proposición 2.7](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-h-prop).** $H^\top=X\bigl((X^\top X)^{-1}\bigr)^\top X^\top=H$, porque $X^\top X$ es simétrica y su inversa también. $H^2=X(X^\top X)^{-1}X^\top X(X^\top X)^{-1}X^\top=X(X^\top X)^{-1}X^\top=H$, y $HX=X(X^\top X)^{-1}X^\top X=X$. Por la propiedad cíclica de la traza, $\operatorname{tr}H=\operatorname{tr}\bigl((X^\top X)^{-1}X^\top X\bigr)=\operatorname{tr}I_p=p$. Una matriz idempotente tiene valores propios 0 o 1 (si $Hv=\lambda v$, entonces $\lambda v=H^2v=\lambda^2v$), y la simétrica se diagonaliza, así que su rango es el número de unos, que es su traza: $p$. Por simetría e idempotencia, $h_{ii}=(H^2)_{ii}=\sum_jh_{ij}^2\ge h_{ii}^2$, de donde $0\le h_{ii}\le1$. Para $I-H$: $(I-H)^2=I-2H+H^2=I-H$, su traza es $n-p$ y $H(I-H)=H-H^2=0$. $\blacksquare$

∎

Así, $y=Hy+(I-H)y=\hat y+e$ parte cada vector de $\mathbb R^n$ en dos piezas ortogonales, una en $\operatorname{col}(X)$, de dimensión $p$, y otra en su complemento, de dimensión $n-p$. Esas dimensiones serán los grados de libertad del [cap. 3](https://aaramirez.github.io/mate-modelos-lineales/03-normal-en-rn-y-cochran.html).

*Diagrama: **Los dos proyectores.** El vector $y$ entra a $H$ y sale $\hat y\in\operatorname{col}(X)$, de dimensión $p=9$; entra a $I-H$ y sale $e$, en el complemento ortogonal, de dimensión $n-p=991$. Debajo, las propiedades de cada uno: simétrico, idempotente, traza $p$ o $n-p$, y $H(I-H)=0$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-4))

**Ejemplo 2.8** (la matriz sombrero de las viviendas). En el modelo de referencia, $H$ es de $1000\times1000$, su traza es 9 y la media de los $h_{ii}$ es $p/n=0{,}009$. El menor es $0{,}0042$ y el mayor, $0{,}0334$, el de la vivienda de 306 m² de Los Pinos, la más grande de todas: su precio pesa casi cuatro veces el promedio en su propio ajustado. Con la recta de las 30 de La Colina, el mayor es el de la vivienda de 188 m², $h=0{,}2432$, frente a una media de $2/30=0{,}067$.

Cada ajustado es un promedio ponderado de todos los precios: $\hat y_i=\sum_jh_{ij}y_j$. Si el modelo tiene término constante, $H\mathbf 1=\mathbf 1$ y los pesos de cada fila suman 1, aunque algunos sean negativos.

> **Laboratorio interactivo: La matriz sombrero por dentro: elige una vivienda y mira su fila de H como pesos sobre los demás precios; comprueba que H² = H y que su traza es el número de parámetros**
>
> Con las 30 viviendas de La Colina, elige el modelo (recta, recta con habitaciones o parábola en el área) y una vivienda, o toca su barra. La gráfica dibuja la fila de $H$ de esa vivienda: el peso $h_{ij}$ de cada precio en su ajustado, sobre el área de cada vivienda. La lectura da $\hat y_i=\sum_jh_{ij}y_j$, la suma de la fila, la traza, $\max|H-H^\top|$, $\max|H^2-H|$ y la vivienda de mayor apalancamiento.
>
> Toca una barra para elegir esa vivienda. Las viviendas de área parecida a la elegida pesan más; con la recta, las del otro extremo pesan en negativo.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-4

### Práctica (en la terminal): La matriz sombrero del modelo de referencia con NumPy

Vas a construir $H$ para las 1000 viviendas y a comprobar sus propiedades. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `sombrero.py` dentro de `modelos-lineales`.

```
"""La matriz sombrero del modelo de referencia: simétrica, idempotente y de traza p.

Uso: python sombrero.py
"""
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from viviendas import cargar

d = cargar()
modelo = smf.ols('np.log(precio) ~ area + habitaciones + edad + C(barrio, Treatment("Los Pinos"))', data=d).fit()
X = modelo.model.exog                  # matriz de diseño: 1000 x 9, con la columna de unos
y = modelo.model.endog                 # log precio
n, p = X.shape

H = X @ np.linalg.inv(X.T @ X) @ X.T   # solo para estudiarla: para ajustar se usa QR o SVD
e = (np.eye(n) - H) @ y

print(f"X es de {n} x {p}")
print(f"simetría   max |H - H.T|  = {np.abs(H - H.T).max():.2e}")
print(f"idempotente max |H@H - H| = {np.abs(H @ H - H).max():.2e}")
print(f"traza de H = {np.trace(H):.6f}   (p = {p})")
print(f"max |Hy - ajustados de statsmodels| = {np.abs(H @ y - modelo.fittedvalues.values).max():.2e}")
print(f"X.T (I - H) y, máximo en valor absoluto = {np.abs(X.T @ e).max():.2e}")
h = np.diag(H)
print(f"h_ii: mínimo {h.min():.5f}, media {h.mean():.5f} (= p/n), máximo {h.max():.5f} en la vivienda {h.argmax()} "
      f"({d.area[h.argmax()]} m2, {d.barrio[h.argmax()]})")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
ejes[0].scatter(d.area, h, s=8, alpha=0.5)
ejes[0].axhline(p / n, color="k", ls="--", lw=1, label="p/n")
ejes[0].set_xlabel("área (m²)")
ejes[0].set_ylabel("h_ii")
ejes[0].legend()
ejes[1].imshow(H[:60, :60], cmap="RdBu_r", vmin=-0.03, vmax=0.03)
ejes[1].set_title("H, primeras 60 filas y columnas")
plt.tight_layout()
plt.savefig("sombrero.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python sombrero.py
```

3. Mira la salida y la figura `sombrero.png`.

**Qué observar:** que $X$ es de $1000\times9$; que $\max|H-H^\top|$ y $\max|H^2-H|$ son del orden de $10^{-16}$, el error de redondeo; que la traza es $9{,}000000$; que $Hy$ coincide con los ajustados de `statsmodels` hasta unos $10^{-13}$, y que $X^\top(I-H)y$ es del orden de $10^{-10}$: el residuo es ortogonal a cada columna. Los $h_{ii}$ van de $0{,}00424$ a $0{,}03338$, con media $0{,}009=p/n$; el máximo es la vivienda 127, de 306 m², en Los Pinos. En la gráfica, el apalancamiento crece con el área lejos de la media, y en el mapa de $H$ la diagonal destaca sobre el resto.

¿Y si $X$ no tiene rango completo? La proyección $\hat y$ sigue siendo única, porque depende solo del subespacio $\operatorname{col}(X)$, pero $\hat\beta$ no: hay infinitas soluciones de las ecuaciones normales. La de menor norma es $X^+y$, con la pseudoinversa ([Álgebra lineal avanzada, cap. 13](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html)).

**Observación 2.9** (cómo se calcula de verdad). Nadie calcula $(X^\top X)^{-1}$ para ajustar. Formar $X^\top X$ eleva al cuadrado el **número de condición** (*condition number*), que mide cuánto se amplifican los errores de redondeo: en el modelo de referencia, $\operatorname{cond}(X^\top X)\approx5{,}8\cdot10^5$. Los programas factorizan $X$ directamente: con la descomposición **QR**, $X=QR$ con $Q$ de columnas ortonormales y $R$ triangular, y entonces $R\hat\beta=Q^\top y$ se resuelve hacia atrás; o con los valores singulares. El [curso de Análisis numérico](https://aaramirez.github.io/mate-analisis-numerico/temario.html) estudia su estabilidad.

*Diagrama: **Cómo lo resuelve el software.** De $X$ e $y$ salen dos caminos, sin formar nunca $(X^\top X)^{-1}$. Por QR (Householder), $R\hat\beta=Q^\top y$ por sustitución hacia atrás: es lo que usa `lm` en R, y `statsmodels` con `method="qr"`. Por la descomposición en valores singulares, $\hat\beta=V\Sigma^+U^\top y$: es la rutina `gelsd` de LAPACK que llaman `numpy.linalg.lstsq` y `LinearRegression` de scikit-learn; `statsmodels` usa por omisión la pseudoinversa. Al pie, la razón: $\operatorname{cond}(X^\top X)=\operatorname{cond}(X)^2$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-10))

## El modelo con término constante y la descomposición de la suma de cuadrados

¿Cuánto de la variación de los precios explica el modelo? La variación se mide respecto de la media $\bar y$.

**Definición 2.10** (sumas de cuadrados). La **suma de cuadrados total** es $\text{SCT}=\|y-\bar y\mathbf 1\|^2=\sum_i(y_i-\bar y)^2$; la **de la regresión**, $\text{SCR}=\|\hat y-\bar y\mathbf 1\|^2$, y la **de los errores** o residual, $\text{SCE}=\|e\|^2=\sum_ie_i^2$.

Cuidado con las siglas en inglés, que cambian de un libro a otro: la total es *TSS* (*total sum of squares*), pero *ESS* puede ser la explicada (*explained*) o la de los errores (*error*), y *SSR* es en unos libros la de la regresión y en otros la de los residuos (*sum of squared residuals*, que también se escribe *RSS*). Este curso usa siempre SCT, SCR y SCE.

**Teorema 2.11** (SCT = SCR + SCE). Si $\mathbf 1\in\operatorname{col}(X)$, en particular si el modelo tiene término constante, los residuos suman cero, la media de los ajustados es $\bar y$ y

$$
\text{SCT}=\text{SCR}+\text{SCE}.\tag{2.4}
$$

**Demostración · [Teorema 2.11](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-descomp).** Como $\mathbf 1\in\operatorname{col}(X)$ y $e$ es ortogonal a $\operatorname{col}(X)$, $\mathbf 1^\top e=\sum_ie_i=0$. Entonces $\sum_i\hat y_i=\sum_iy_i-\sum_ie_i=n\bar y$. Ahora

$$
y-\bar y\mathbf 1=(\hat y-\bar y\mathbf 1)+e .
$$

El primer sumando está en $\operatorname{col}(X)$, porque $\hat y$ y $\mathbf 1$ lo están, y el segundo es ortogonal a $\operatorname{col}(X)$. Por Pitágoras, $\|y-\bar y\mathbf 1\|^2=\|\hat y-\bar y\mathbf 1\|^2+\|e\|^2$. $\blacksquare$

∎

*Diagrama: **Pitágoras con las viviendas.** Un triángulo rectángulo con vértices $\bar y\mathbf 1$, $\hat y$ e $y$. La hipotenusa $y-\bar y\mathbf 1$ tiene cuadrado SCT = 143,28; el cateto $\hat y-\bar y\mathbf 1$, SCR = 112,09, y el cateto $e$, SCE = 31,19. El ángulo $\theta$ en $\bar y\mathbf 1$ cumple $\cos^2\theta=R^2=0{,}7823$. Los grados de libertad también se suman: $999=8+991$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-3))

Los grados de libertad siguen la misma cuenta. El vector $\hat y-\bar y\mathbf 1$ vive en $\operatorname{col}(X)\cap\mathbf 1^\perp$, de dimensión $p-1$, y su proyector es $H-\tfrac1n\mathbf 1\mathbf 1^\top$; $e$ vive en un espacio de dimensión $n-p$, y $y-\bar y\mathbf 1$, en $\mathbf 1^\perp$, de dimensión $n-1=(p-1)+(n-p)$.

**Ejemplo 2.12** (la descomposición del modelo de referencia). Con el logaritmo del precio, $\text{SCT}=143{,}281$, $\text{SCR}=112{,}089$ y $\text{SCE}=31{,}192$; en efecto, $112{,}089+31{,}192=143{,}281$. El cuadrado medio de los errores es $s^2=\text{SCE}/(n-p)=31{,}192/991=0{,}03148$.

Sin término constante, el teorema falla. Con $\log(\text{precio})$ contra el área **sin** intercepto, la pendiente es $0{,}04075$, los residuos suman $454{,}8$ en lugar de cero, y $\text{SCR}=2703{,}06$ y $\text{SCE}=1900{,}04$ suman $4603{,}1$, nada que ver con $\text{SCT}=143{,}28$. La recta obligada a pasar por el origen es tan mala que su SCE es trece veces la SCT. Por eso los programas, cuando no hay intercepto, informan un $R^2$ **no centrado**, $\|\hat y\|^2/\|y\|^2$, que aquí vale $0{,}9214$ y no significa lo mismo.

## R² y R² ajustado: qué miden y cómo se engañan

**Definición 2.13** (coeficiente de determinación). En un modelo con término constante, el **coeficiente de determinación** (*coefficient of determination*) es

$$
R^2=\frac{\text{SCR}}{\text{SCT}}=1-\frac{\text{SCE}}{\text{SCT}}\in[0,1],\tag{2.5}
$$

la fracción de la variación de $y$ alrededor de su media que el modelo explica. Geométricamente, $R^2=\cos^2\theta$, con $\theta$ el ángulo entre $y-\bar y\mathbf 1$ y $\hat y-\bar y\mathbf 1$.

En el modelo de referencia, $R^2=112{,}089/143{,}281=0{,}7823$: las variables explican el 78 % de la variación del logaritmo del precio.

**Proposición 2.14** (R² nunca baja al agregar columnas). Si $\operatorname{col}(X_1)\subseteq\operatorname{col}(X_2)$, con $\mathbf 1\in\operatorname{col}(X_1)$, entonces $\text{SCE}_2\le\text{SCE}_1$ y $R^2_2\ge R^2_1$.

**Demostración · [Proposición 2.14](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-r2-sube).** $\text{SCE}_k=\min_{v\in\operatorname{col}(X_k)}\|y-v\|^2$, y el mínimo sobre un conjunto más grande no puede ser mayor. La SCT no depende del modelo. $\blacksquare$

∎

Una columna de puro ruido, sin relación con el precio, sube el $R^2$ casi siempre un poco. Por eso el $R^2$ no sirve para decidir si una variable vale la pena.

**Definición 2.15** (R² ajustado). El **$R^2$ ajustado** (*adjusted R²*) cambia las sumas de cuadrados por sus cuadrados medios:

$$
\bar R^2=1-\frac{\text{SCE}/(n-p)}{\text{SCT}/(n-1)}=1-(1-R^2)\,\frac{n-1}{n-p}.\tag{2.6}
$$

**Proposición 2.16** (cuándo sube el ajustado). Si a un modelo con $p$ columnas se le agregan $q$ columnas nuevas, linealmente independientes de las anteriores, $\bar R^2$ sube si y solo si

$$
F=\frac{(\text{SCE}_1-\text{SCE}_2)/q}{\text{SCE}_2/(n-p-q)}>1 .
$$

Con una sola columna nueva, $F=t^2$, y el ajustado sube si y solo si $|t|>1$.

**Demostración · [Proposición 2.16](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-aj-f).** $\bar R^2$ sube si y solo si baja $s^2$, porque $\text{SCT}/(n-1)$ es fija: $\text{SCE}_2/(n-p-q)<\text{SCE}_1/(n-p)$. Multiplicando, $(n-p)\,\text{SCE}_2<(n-p-q)\,\text{SCE}_1$, es decir, $q\,\text{SCE}_2<(n-p-q)(\text{SCE}_1-\text{SCE}_2)$, que es $F>1$. Que $F=t^2$ con $q=1$ se ve en el [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html). $\blacksquare$

∎

El ajustado no es una prueba: $F>1$ es una vara muy baja, y con el valor crítico de una F al 5 % (cerca de 4 para una columna) se pide mucho más. Los criterios para elegir variables, como el criterio de información de Akaike (*Akaike information criterion*, AIC) y el bayesiano (*Bayesian information criterion*, BIC), son del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html).

*Diagrama: **R² y ajustado al ir agregando variables.** A la izquierda, las 1000 viviendas con el logaritmo del precio: área, habitaciones, edad, barrio y fecha llevan el $R^2$ de 0,6260 a 0,6266, 0,6563, 0,7823 y 0,7855, y el ajustado casi igual, de 0,6256 a 0,7835. A la derecha, las 30 de La Colina con el precio: área, habitaciones, edad y fecha dan $R^2$ de 0,6240, 0,6638, 0,7249 y 0,7249, y el ajustado de 0,6105, 0,6389, 0,6932 y **0,6809**: la fecha no mueve el $R^2$ pero baja el ajustado.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-5))

> **Laboratorio interactivo: Agrega variables una a una y mira cómo R² sube siempre y R² ajustado no**
>
> Elige los datos: las 1000 viviendas con el logaritmo del precio o las 30 de La Colina con el precio. Antes de cada paso, apuesta si el ajustado subirá o bajará; luego agrega la variable siguiente (área, habitaciones, edad, barrio, fecha y cinco columnas de ruido normal simuladas con semilla 2026) y mira las barras. La lectura da $R^2$, el ajustado y la $F$ parcial de la variable nueva, para comprobar que el ajustado sube justo cuando $F>1$. Con 30 viviendas, el ruido hace subir el $R^2$ mucho más que con 1000.
>

>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-2

El $R^2$ engaña de varias maneras más:

- **No mide si el modelo es correcto.** Una relación curva ajustada con una recta puede tener $R^2$ alto y residuos con un patrón evidente ([cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html)).
- **Depende del rango de las variables.** Con solo las 431 viviendas de 80 a 120 m², la pendiente del logaritmo del precio contra el área casi no cambia ($0{,}00749$ contra $0{,}00772$), pero el $R^2$ baja de $0{,}626$ a $0{,}124$: la SCT se achica y el ruido no.
- **No compara respuestas distintas.** El $R^2=0{,}7823$ del logaritmo y el $0{,}759$ del precio en niveles miden fracciones de varianzas diferentes.
- **No dice nada de la causa.** Explicar el 78 % de la variación no significa que cambiar el área de una vivienda cambie su precio en 0,72 % por m².

## Correlación múltiple y correlaciones parciales

En el [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), $R^2=r^2$. Con muchas variables, el papel de $r$ lo toma la correlación de $y$ con su propia sombra.

**Definición 2.17** (correlación múltiple). La **correlación múltiple** (*multiple correlation*) de $y$ con las columnas de $X$ es $R=\operatorname{corr}(y,\hat y)$.

**Proposición 2.18** (R² es la correlación múltiple al cuadrado). Si $\mathbf 1\in\operatorname{col}(X)$, entonces $R^2=\operatorname{corr}(y,\hat y)^2$, y $\hat y$ es, entre todas las combinaciones lineales $Xb$ de las columnas, la que tiene mayor correlación con $y$.

**Demostración · [Proposición 2.18](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-rmult-prop).** Sea $V=\operatorname{col}(X)\cap\mathbf 1^\perp$ y $\tilde y=y-\bar y\mathbf 1$. Los vectores centrados de la forma $Xb-\overline{Xb}\,\mathbf 1$ recorren $V$, y la correlación de $y$ con $Xb$ es $\langle\tilde y,z\rangle/(\|\tilde y\|\|z\|)$ con $z\in V$ el centrado de $Xb$. Como $\tilde y=(\hat y-\bar y\mathbf 1)+e$, con $\hat y-\bar y\mathbf 1=P_V\tilde y\in V$ y $e\perp V$, se tiene $\langle\tilde y,z\rangle=\langle P_V\tilde y,z\rangle\le\|P_V\tilde y\|\,\|z\|$ por Cauchy-Schwarz, con igualdad si $z$ es un múltiplo positivo de $P_V\tilde y$, es decir, si $Xb=\hat y$ salvo escala y traslación. El máximo vale $\|P_V\tilde y\|/\|\tilde y\|=\sqrt{\text{SCR}/\text{SCT}}=\sqrt{R^2}$. $\blacksquare$

∎

En el modelo de referencia, $R=\sqrt{0{,}7823}=0{,}8845$, y la correlación entre los 1000 logaritmos de los precios y sus ajustados da exactamente ese número.

La correlación simple entre el logaritmo del precio y las habitaciones es $0{,}670$: más habitaciones, precio más alto. Pero las viviendas con más habitaciones también son más grandes (la correlación entre área y habitaciones es $0{,}829$). ¿Cuánto se relacionan las habitaciones con el precio **entre viviendas de la misma área**?

**Definición 2.19** (correlación parcial). La **correlación parcial** (*partial correlation*) de $y$ y $x$ dadas las columnas $Z$ (que incluyen $\mathbf 1$) es la correlación entre los residuos de $y$ y de $x$ al regresarlas sobre $Z$:

$$
r_{yx\cdot Z}=\operatorname{corr}\bigl((I-P_Z)y,\,(I-P_Z)x\bigr).
$$

**Proposición 2.20** (la parcial sale de la t). Si $t$ es el cociente entre el coeficiente de $x$ y su error estándar en la regresión de $y$ sobre $x$ y $Z$, con $p$ columnas en total, entonces

$$
r^2_{yx\cdot Z}=\frac{t^2}{t^2+(n-p)},\tag{2.7}
$$

y $r_{yx\cdot Z}$ tiene el signo de $t$.

La demostración usa el teorema de Frisch-Waugh-Lovell y está en la sección siguiente, después de él.

*Diagrama: **Correlación simple contra parcial.** Para el área, las habitaciones y la edad, la correlación simple con el logaritmo del precio (0,791; 0,670; −0,209) y la parcial en el modelo de referencia (0,658; 0,086; −0,372). Las habitaciones casi desaparecen al fijar el área; la edad se vuelve más fuerte al comparar dentro de cada barrio.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-8))

**Ejemplo 2.21** (tres correlaciones parciales). En el modelo de referencia, $n-p=991$ y las $t$ del área, las habitaciones y la edad son $27{,}49$, $2{,}70$ y $-12{,}61$. Por [(2.7)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-parcial-t), las parciales son $27{,}49/\sqrt{27{,}49^2+991}=0{,}658$, $0{,}086$ y $-0{,}372$. Con solo el área como $Z$, la parcial de las habitaciones es $0{,}042$: casi nada.

## El teorema de Frisch-Waugh-Lovell: qué significa «manteniendo lo demás constante»

En la regresión de $\log(\text{precio})$ solo contra el área, la pendiente es $0{,}007724$; con el área y las habitaciones, el coeficiente del área baja a $0{,}007353$. Nadie mantuvo nada constante: las 1000 viviendas tienen habitaciones distintas. ¿Qué hace el modelo, entonces? Ragnar Frisch y Frederick Waugh lo respondieron en 1933, y Michael Lovell lo generalizó en 1963.

**Teorema 2.22** (Frisch-Waugh-Lovell). Parte $X=[X_1\ X_2]$ y $\hat\beta=(\hat\beta_1,\hat\beta_2)$ en los mismos bloques, con $X$ de rango completo. Sea $M_2=I-P_{X_2}$ el proyector sobre el complemento ortogonal de $\operatorname{col}(X_2)$. Entonces $\hat\beta_1$ es el estimador de mínimos cuadrados de la regresión de $M_2y$ sobre $M_2X_1$:

$$
\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2y,\tag{2.8}
$$

y los residuos de esa regresión son exactamente los residuos $e$ del modelo completo.

En palabras: para el coeficiente del área, se le quita al precio lo que explican las demás variables, se le quita al área lo que explican las demás variables, y se regresa un residuo contra el otro.

**Demostración · [Teorema 2.22](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl).** Del ajuste completo, $y=X_1\hat\beta_1+X_2\hat\beta_2+e$, con $e$ ortogonal a $\operatorname{col}(X)$, y en particular a $\operatorname{col}(X_2)$. Multiplica por $M_2$: como $M_2X_2=0$ y $M_2e=e-P_{X_2}e=e$,

$$
M_2y=(M_2X_1)\hat\beta_1+e .
$$

El vector $(M_2X_1)\hat\beta_1$ está en $\operatorname{col}(M_2X_1)$, y $e$ es ortogonal a ese espacio: $(M_2X_1)^\top e=X_1^\top M_2e=X_1^\top e=0$. Por la caracterización de la proyección del [Teorema 2.5](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-normales), $(M_2X_1)\hat\beta_1$ es la proyección de $M_2y$ sobre $\operatorname{col}(M_2X_1)$, y $e$ su residuo. Falta ver que $M_2X_1$ tiene rango completo, para que el coeficiente sea único: si $M_2X_1v=0$, entonces $X_1v=P_{X_2}X_1v\in\operatorname{col}(X_2)$, es decir, $X_1v=X_2w$ para algún $w$, y como las columnas de $X$ son independientes, $v=0$. Las ecuaciones normales de esa regresión, con $M_2$ simétrica e idempotente, son $X_1^\top M_2X_1\hat\beta_1=X_1^\top M_2y$, que es [(2.8)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-fwl). $\blacksquare$

∎

*Diagrama: **Frisch-Waugh-Lovell en tres pasos.** Arriba, el modelo completo $y=x\beta_x+Z\gamma+\varepsilon$. Rama 1: regresar $y$ sobre $Z$ y guardar el residuo $\tilde y$. Rama 2: regresar $x$ sobre $Z$ y guardar $\tilde x$. Paso 3: regresar $\tilde y$ sobre $\tilde x$ sin intercepto; la pendiente $\tilde x^\top\tilde y/\tilde x^\top\tilde x$ es el coeficiente del modelo completo y los residuos son los mismos. El error estándar se corrige por los grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-6))

*Diagrama: **La geometría de Frisch-Waugh-Lovell.** Una recta horizontal hace de $\operatorname{col}(Z)$. El vector del área, $x$, se parte en su sombra $P_Zx$ sobre la recta y en $\tilde x$, perpendicular. Lo mismo el precio: $y$ se parte en su sombra y en $\tilde y$. El coeficiente es $\langle\tilde x,\tilde y\rangle/\|\tilde x\|^2$, que es igual a $\langle\tilde x,y\rangle/\|\tilde x\|^2$: solo cuenta la parte del área que $Z$ no explica.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-7))

Como $\tilde x$ es ortogonal a $\operatorname{col}(Z)$, $\langle\tilde x,\tilde y\rangle=\langle\tilde x,y\rangle$: basta purgar el área; purgar también el precio no cambia el coeficiente, pero sí los residuos de la regresión auxiliar.

**Corolario 2.23** (el elemento diagonal de la inversa). Con $X_1=x$ una sola columna y $\tilde x=M_2x$, el elemento de $(X^\top X)^{-1}$ que corresponde a $x$ es $1/\|\tilde x\|^2$.

**Demostración · [Corolario 2.23](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl-var).** $\hat\beta_x$ es una función lineal de $y$ de dos maneras: por [(2.2)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-beta), $\hat\beta_x=c^\top y$ con $c=X(X^\top X)^{-1}u$, donde $u$ es el vector canónico de la columna $x$; por [(2.8)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-fwl), $\hat\beta_x=\tilde x^\top y/\|\tilde x\|^2$. Como valen para todo $y$, $c=\tilde x/\|\tilde x\|^2$. Entonces $\|c\|^2=u^\top(X^\top X)^{-1}X^\top X(X^\top X)^{-1}u=u^\top(X^\top X)^{-1}u$, y también $\|c\|^2=1/\|\tilde x\|^2$. $\blacksquare$

∎

El error estándar que da el software es $s\sqrt{u^\top(X^\top X)^{-1}u}=s/\|\tilde x\|$ (el [cap. 4](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) dice por qué), con $s^2=\text{SCE}/(n-p)$. La regresión de residuo contra residuo tiene la misma SCE, pero un programa que no sabe de dónde vienen los residuos divide entre $n-1$: su error estándar sale multiplicado por $\sqrt{(n-p)/(n-1)}$ y hay que corregirlo.

Ahora se puede demostrar la [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t).

**Demostración · [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t).** Sea $\tilde y=M_Zy$, $\tilde x=M_Zx$ y $r=r_{yx\cdot Z}=\langle\tilde x,\tilde y\rangle/(\|\tilde x\|\|\tilde y\|)$; los dos residuos tienen media cero porque $\mathbf 1\in\operatorname{col}(Z)$. Por Frisch-Waugh-Lovell, $\hat\beta_x=\langle\tilde x,\tilde y\rangle/\|\tilde x\|^2$ y el residuo completo es $e=\tilde y-\hat\beta_x\tilde x$, así que, por Pitágoras,

$$
\text{SCE}=\|\tilde y\|^2-\frac{\langle\tilde x,\tilde y\rangle^2}{\|\tilde x\|^2}=\|\tilde y\|^2(1-r^2).
$$

Por el [Corolario 2.23](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl-var), $t^2=\hat\beta_x^2\|\tilde x\|^2/s^2=\dfrac{\langle\tilde x,\tilde y\rangle^2}{\|\tilde x\|^2}\cdot\dfrac{n-p}{\text{SCE}}=\dfrac{(n-p)\,r^2}{1-r^2}$. Despejando, $r^2=t^2/(t^2+n-p)$, y $t$ y $r$ tienen el signo de $\langle\tilde x,\tilde y\rangle$. $\blacksquare$

∎

**Ejemplo 2.24** (el área, purgada de las habitaciones). Regresar el área sobre las habitaciones da $\widehat{\text{área}}=29{,}90+27{,}41\cdot\text{habitaciones}$: cada habitación más trae, en promedio, 27 m² más. Regresar el residuo del logaritmo del precio contra el residuo del área da $0{,}007353$, el mismo coeficiente del área en el modelo con área y habitaciones; la correlación de los dos residuos, la parcial, es $0{,}567$. El coeficiente de las habitaciones en ese modelo es $0{,}01483$, y en la regresión simple, $0{,}2164$. La diferencia es justo el camino que pasa por el área: $0{,}01483+0{,}007353\cdot27{,}41=0{,}2164$. En la regresión simple, las habitaciones se llevaban el mérito del área; la fórmula general del sesgo por omitir una variable es del [cap. 7](https://aaramirez.github.io/mate-modelos-lineales/07-diagnostico.html).

Con $Z$ = habitaciones, edad y barrio, el residuo contra residuo da $0{,}007162$, el coeficiente del área en el modelo de referencia. Su error estándar en la regresión auxiliar es $0{,}0002595$; multiplicado por $\sqrt{999/991}$ da $0{,}000261$, el del modelo completo.

> **Laboratorio interactivo: Frisch-Waugh-Lovell paso a paso: quita el efecto de las habitaciones al precio y al área, regresa residuo contra residuo y mira aparecer el mismo coeficiente del modelo completo**
>
> Con las 1000 viviendas, aprieta los botones en orden. El paso 0 es la nube del logaritmo del precio contra el área, con la recta simple. El paso 1 purga las habitaciones del precio; el 2, del área; el 3 dibuja la recta de residuo contra residuo. La lectura compara la pendiente con el coeficiente del modelo completo y los errores estándar con y sin la corrección de grados de libertad. Cambia lo que se mantiene constante a «habitaciones, edad y barrio» para ver aparecer el $0{,}007162$ del modelo de referencia.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-lab-3

«Manteniendo lo demás constante» es, entonces, una forma de hablar. El modelo no compara viviendas idénticas en todo salvo el área, que casi no existen; usa la parte de la variación del área que las otras variables no predicen linealmente. Si esa parte es chica, porque el área casi se deduce de las otras variables, $\|\tilde x\|$ es chica y el coeficiente se estima mal: es la multicolinealidad del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html). Y el coeficiente no es un efecto causal: describe cómo cambia el precio medio entre viviendas que difieren en el área y no en las otras variables del modelo.

> **En la práctica.** **Purgar covariables en la industria.** Los modelos hedónicos de precios de vivienda, base de los modelos de valuación automática que usan portales inmobiliarios y bancos, son modelos lineales como el de referencia: el coeficiente de cada atributo es su «precio implícito» con lo demás fijo, en el sentido de Frisch-Waugh-Lovell. En las pruebas A/B de las plataformas digitales, el método **CUPED** (*Controlled-experiment Using Pre-Experiment Data*), publicado por ingenieros de Microsoft en 2013, resta a la métrica la parte que predice la misma métrica antes del experimento: es una regresión sobre una covariable, que achica la varianza sin sesgar el efecto. En econometría, el estimador de efectos fijos de datos de panel es Frisch-Waugh-Lovell con las indicadoras de cada individuo ([Econometría](https://aaramirez.github.io/mate-econometria/temario.html)). En el software, `statsmodels.OLS` y `lm` de R dan los coeficientes, errores estándar y $R^2$ del modelo completo; `LinearRegression` de scikit-learn da solo coeficientes y $R^2$.

## La regresión multilineal desde el operador de covarianza

Todo lo anterior trató a $X$ como fija. Otra manera de ver la regresión parte de un vector aleatorio $(X,Y)$, con $X\in\mathbb R^k$, y pregunta por el mejor predictor lineal de $Y$. La respuesta usa solo el **operador de covarianza** $\Sigma_{xx}=\operatorname{Var}X$ y la covarianza cruzada $\sigma_{xy}=\operatorname{Cov}(X,Y)$ ([Probabilidad, cap. 12](https://aaramirez.github.io/mate-probabilidad/12-momentos-de-vectores.html)).

**Teorema 2.25** (mejor predictor lineal). Sea $(X,Y)$ con segundos momentos finitos, medias $\mu_x$, $\mu_y$, $\Sigma_{xx}$ invertible y $\sigma_{yy}=\operatorname{Var}Y$. El mínimo de $E(Y-a-b^\top X)^2$ sobre $a\in\mathbb R$ y $b\in\mathbb R^k$ se alcanza solo en

$$
b^*=\Sigma_{xx}^{-1}\sigma_{xy},\qquad a^*=\mu_y-\mu_x^\top b^*,\tag{2.9}
$$

y vale $\sigma_{yy}-\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}$. El error $Y-a^*-b^{*\top}X$ tiene media cero y no está correlacionado con $X$.

**Demostración · [Teorema 2.25](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-mplin).** Como $E(W^2)=\operatorname{Var}W+(EW)^2$ con $W=Y-a-b^\top X$,

$$
E(Y-a-b^\top X)^2=\operatorname{Var}(Y-b^\top X)+(\mu_y-a-b^\top\mu_x)^2 .
$$

El segundo término se anula, y solo así, con $a=\mu_y-b^\top\mu_x$. El primero es $\sigma_{yy}-2b^\top\sigma_{xy}+b^\top\Sigma_{xx}b$; completando el cuadrado con $b^*=\Sigma_{xx}^{-1}\sigma_{xy}$,

$$
\operatorname{Var}(Y-b^\top X)=\sigma_{yy}-\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}+(b-b^*)^\top\Sigma_{xx}(b-b^*),
$$

y el último término es positivo salvo en $b=b^*$, porque $\Sigma_{xx}$ es definida positiva (una matriz de covarianzas semidefinida e invertible). Por último, $\operatorname{Cov}(X,Y-b^{*\top}X)=\sigma_{xy}-\Sigma_{xx}b^*=0$. $\blacksquare$

∎

Las ecuaciones $\Sigma_{xx}b=\sigma_{xy}$ son las ecuaciones normales de la población. Si $(X,Y)$ es normal multivariante, la esperanza condicional $E(Y\mid X)$ es lineal y coincide con este predictor ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)); si no, el predictor lineal sigue siendo el mejor entre los lineales. La fracción de la varianza que explica, $\sigma_{xy}^\top\Sigma_{xx}^{-1}\sigma_{xy}/\sigma_{yy}$, es el $R^2$ de la población.

**Proposición 2.26** (con las covarianzas muestrales salen los MCO). Sean $S_{xx}$ y $s_{xy}$ las covarianzas muestrales de las variables y de la respuesta, con $S_{xx}$ invertible. Las pendientes de mínimos cuadrados del modelo con término constante son $\hat b=S_{xx}^{-1}s_{xy}$ y el intercepto es $\bar y-\bar x^\top\hat b$, se divida entre $n$ o entre $n-1$.

**Demostración · [Proposición 2.26](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-cov-mco).** Aplica el [Teorema 2.25](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-mplin) a la distribución empírica, la que pone masa $1/n$ en cada vivienda $(x_i,y_i)$. Para ella, $E(Y-a-b^\top X)^2=\frac1n\sum_i(y_i-a-b^\top x_i)^2=\frac1nS(a,b)$, así que el mejor predictor lineal es el de mínimos cuadrados. Sus medias son $\bar x$ e $\bar y$ y su operador de covarianza es la covarianza muestral con divisor $n$; cambiar el divisor a $n-1$ multiplica $S_{xx}$ y $s_{xy}$ por el mismo número, que se cancela en $S_{xx}^{-1}s_{xy}$. $\blacksquare$

∎

En la regresión simple, $S_{xx}^{-1}s_{xy}=s_{xy}/s_x^2=r\,s_y/s_x$: la fórmula del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

*Diagrama: **La regresión desde la matriz de covarianzas.** La matriz de covarianzas muestrales de área, habitaciones, edad y logaritmo del precio, de $4\times4$, partida en el bloque $\Sigma_{xx}$ de las tres variables (azul) y la columna $\sigma_{xy}$ (naranja). Abajo, $\Sigma_{xx}^{-1}\sigma_{xy}=(0{,}007219;\ 0{,}01695;\ -0{,}004215)$ y el intercepto $4{,}9026-(109{,}144;\ 2{,}891;\ 22{,}517)\cdot\beta=4{,}1605$: los coeficientes de mínimos cuadrados con esas tres variables.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#02-diagrama-9))

**Ejemplo 2.27** (las pendientes sin matriz de diseño). Con las 1000 viviendas, la varianza del área es $1504{,}64$, la de las habitaciones $1{,}3765$ y la de la edad $240{,}06$; las covarianzas con el logaritmo del precio son $11{,}622$, $0{,}2978$ y $-1{,}2270$. Resolver $S_{xx}b=s_{xy}$ da $b=(0{,}007219;\ 0{,}01695;\ -0{,}004215)$, y con las medias, el intercepto $4{,}1605$. Son exactamente los coeficientes de `smf.ols("np.log(precio) ~ area + habitaciones + edad", d)`, cuyo $R^2$ es $0{,}6563$.

Esta mirada explica por qué la regresión es simétrica a medias: el mejor predictor lineal de $Y$ dado $X$ usa $\Sigma_{xx}^{-1}\sigma_{xy}$, y el de una variable de $X$ dadas las demás y $Y$ usa otra parte de la misma matriz. Es la puerta al [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/temario.html) y al modelo con varias respuestas del [cap. 14](https://aaramirez.github.io/mate-modelos-lineales/14-modelo-lineal-multivariante.html).

## Ejercicios

**Ejercicio 2.1** ★☆☆. El modelo de referencia tiene $R^2=0{,}7823$, $n=1000$ y $p=9$. Calcula el $R^2$ ajustado.

**Pista.** Usa [(2.6)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-r2aj).

**Solución.** $\bar R^2=1-(1-0{,}7823)\cdot999/991=1-0{,}2177\cdot1{,}00807=0{,}7805$.

**Ejercicio 2.2** ★☆☆. En el modelo de referencia, la $t$ de la edad es $-12{,}61$ con 991 grados de libertad. Calcula la correlación parcial de la edad y el logaritmo del precio, y compárala con la simple, $-0{,}209$.

**Pista.** [(2.7)](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#eq:glm02-parcial-t), con el signo de $t$.

**Solución.** $r=-12{,}61/\sqrt{12{,}61^2+991}=-12{,}61/33{,}91=-0{,}372$. Es más fuerte que la simple. El área y el barrio explican la mayor parte de la variación del precio; lo que queda es mucho más chico, y en ese resto la edad pesa una fracción mayor. La correlación simple mezcla el efecto de la edad con toda la variación debida al tamaño.

**Ejercicio 2.3** ★★☆. Con las tres primeras viviendas de La Colina (79, 141 y 65 m²; 102,5, 146,2 y 115,6 miles de dólares), resuelve las ecuaciones normales de la recta y comprueba que los residuos son ortogonales a $\mathbf 1$ y al vector de áreas.

**Pista.** $\sum x=285$, $\sum x^2=30\,347$, $\sum y=364{,}3$, $\sum xy=36\,225{,}7$.

**Solución.** El sistema es $3b_0+285b_1=364{,}3$ y $285b_0+30\,347b_1=36\,225{,}7$, con solución $b_1=0{,}4943$ y $b_0=74{,}48$. Los ajustados son $113{,}53$, $144{,}17$ y $106{,}61$, y los residuos $-11{,}03$, $2{,}03$ y $8{,}99$: suman cero, y $79(-11{,}03)+141(2{,}03)+65(8{,}99)\approx0$ (por redondeo). Es el ajuste que muestra el laboratorio 3D si eliges las viviendas n.º 1, 2 y 3.

**Ejercicio 2.4** ★★☆. Demuestra que si $\mathbf 1\in\operatorname{col}(X)$, cada fila de $H$ suma 1 y $1/n\le h_{ii}\le1$.

**Pista.** $H\mathbf 1=\mathbf 1$ porque $\mathbf 1$ está en el espacio sobre el que proyecta $H$. Luego mira $H-\frac1n\mathbf 1\mathbf 1^\top$.

**Solución.** $H$ deja fijos los vectores de $\operatorname{col}(X)$, así que $H\mathbf 1=\mathbf 1$: las filas suman 1. La matriz $G=H-\frac1n\mathbf 1\mathbf 1^\top$ es simétrica e idempotente: $H\mathbf 1\mathbf 1^\top=\mathbf 1\mathbf 1^\top$ y $\mathbf 1\mathbf 1^\top H=\mathbf 1\mathbf 1^\top$, de modo que $G^2=H-\frac2n\mathbf 1\mathbf 1^\top+\frac1n\mathbf 1\mathbf 1^\top=G$. Como en la [Proposición 2.7](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-h-prop), su diagonal es $\ge0$, es decir, $h_{ii}\ge1/n$.

**Ejercicio 2.5** ★★☆. Demuestra que si $\tilde X=XA$ con $A$ de $p\times p$ invertible, la matriz sombrero de $\tilde X$ es la misma que la de $X$. ¿Qué dice esto de medir el área en pies cuadrados en lugar de metros cuadrados?

**Pista.** Sustituye en $\tilde X(\tilde X^\top\tilde X)^{-1}\tilde X^\top$ y usa $(ABC)^{-1}=C^{-1}B^{-1}A^{-1}$; o, sin cuentas, compara los espacios columna.

**Solución.** $\tilde X(A^\top X^\top XA)^{-1}A^\top X^\top=XAA^{-1}(X^\top X)^{-1}(A^\top)^{-1}A^\top X^\top=H$. Sin cuentas: $\operatorname{col}(XA)=\operatorname{col}(X)$ y la proyección depende solo del subespacio. Cambiar de unidades multiplica una columna por una constante: los ajustados, los residuos, el $R^2$ y las $t$ no cambian; el coeficiente del área se divide entre $10{,}764$ (pies cuadrados por metro cuadrado).

**Ejercicio 2.6** ★★☆. Comprueba con las cifras del texto la relación $0{,}2164=0{,}01483+0{,}007353\cdot27{,}41$ entre el coeficiente simple de las habitaciones, su coeficiente con el área y la regresión del área sobre las habitaciones, y demuestra que vale en general para dos variables.

**Pista.** Escribe $y=\hat a+\hat\beta_x x+\hat\beta_hh+e$ y regresa los dos lados sobre $(\mathbf 1,h)$; la regresión es lineal en la respuesta.

**Solución.** $0{,}01483+0{,}20155=0{,}21638$. En general, la pendiente de la regresión de $y$ sobre $(\mathbf 1,h)$ es una función lineal de $y$; aplicada a $\hat a\mathbf 1+\hat\beta_xx+\hat\beta_hh+e$ da $0+\hat\beta_x\,\delta+\hat\beta_h\cdot1+0$, donde $\delta$ es la pendiente del área sobre las habitaciones y el último término es 0 porque $e$ es ortogonal a $\mathbf 1$ y a $h$. Así, pendiente simple $=\hat\beta_h+\hat\beta_x\delta$.

**Ejercicio 2.7** ★★★. Con $\log(\text{precio})$ contra el área **sin** intercepto, $\text{SCE}=1900{,}04$, $\text{SCT}=143{,}28$ y $\|\hat y\|^2/\|y\|^2=0{,}9214$. Calcula $1-\text{SCE}/\text{SCT}$ y demuestra que, sin intercepto, $\|y\|^2=\|\hat y\|^2+\|e\|^2$ sigue valiendo pero $\text{SCT}=\text{SCR}+\text{SCE}$ no tiene por qué.

**Pista.** El Pitágoras sin centrar solo usa que $e\perp\operatorname{col}(X)$; el centrado usa además que $\mathbf 1\in\operatorname{col}(X)$.

**Solución.** $1-1900{,}04/143{,}28=-12{,}26$: negativo. $y=\hat y+e$ con $\hat y\in\operatorname{col}(X)$ y $e\perp\operatorname{col}(X)$ da siempre $\|y\|^2=\|\hat y\|^2+\|e\|^2$. En el centrado, $y-\bar y\mathbf 1=(\hat y-\bar y\mathbf 1)+e$, y el producto cruzado es $2\langle\hat y-\bar y\mathbf 1,e\rangle=-2\bar y\,\mathbf 1^\top e$, que no se anula si $\mathbf 1\notin\operatorname{col}(X)$: aquí $\mathbf 1^\top e=454{,}8$.

**Ejercicio 2.8** ★★★. En la notación del [Teorema 2.22](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-fwl), demuestra que la SCE del modelo completo es la SCE de la regresión de $y$ sobre $X_2$ solo, multiplicada por $1-r^2_{yx\cdot X_2}$ cuando $X_1=x$ es una columna. Úsalo para obtener el $R^2$ del modelo con área y habitaciones, $0{,}6266$, a partir del $R^2$ con solo las habitaciones, $0{,}4493$, y la parcial $0{,}5675$.

**Pista.** En la demostración de la [Proposición 2.20](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html#glm02-parcial-t) apareció $\text{SCE}=\|\tilde y\|^2(1-r^2)$, y $\|\tilde y\|^2$ es la SCE de $y$ sobre $X_2$. Divide entre SCT.

**Solución.** $\|\tilde y\|^2=\|M_2y\|^2$ es la SCE de la regresión sobre $X_2$, y la demostración citada da $\text{SCE}=\|\tilde y\|^2(1-r^2)$. Dividiendo entre la SCT: $1-R^2=(1-R^2_2)(1-r^2)$. Con los números, $1-R^2=(1-0{,}4493)(1-0{,}5675^2)=0{,}5507\cdot0{,}6779=0{,}3733$, y $R^2=0{,}6267$, el $0{,}6266$ del texto salvo redondeo. ($0{,}4493=0{,}6703^2$, la correlación simple de las habitaciones al cuadrado.)

## Con la IA

### Prompt para la IA: Revisa mi demostración de Frisch-Waugh-Lovell

```
Te voy a pasar mi demostración del teorema de Frisch-Waugh-Lovell para un modelo $y=X_1\beta_1+X_2\beta_2+\varepsilon$. Revisa si uso que el residuo del modelo completo es ortogonal a $\operatorname{col}(X_2)$, si justifico que $M_2X_1$ tiene rango completo y si distingo el coeficiente (que coincide) del error estándar (que cambia por los grados de libertad). Señala el primer paso flojo sin darme la demostración completa.
```

### Prompt para la IA: ¿Sube o baja el ajustado?

```
Dame seis situaciones de regresión con $n$, $p$, el $R^2$ antes y después de agregar una o varias columnas. Para cada una yo diré si el $R^2$ ajustado sube o baja y cuánto vale la $F$ parcial. Corrígeme y, cuando falle, muéstrame la cuenta con $F>1$.
```

## La idea clave

El modelo lineal escribe las $n$ respuestas como un vector y las variables como las columnas de una matriz de diseño. Mínimos cuadrados busca el punto del espacio columna más cercano a $y$, y ese punto es la proyección ortogonal $\hat y=Hy$, con la matriz sombrero simétrica, idempotente y de traza $p$. Los residuos son perpendiculares a todas las columnas; con término constante, Pitágoras da SCT = SCR + SCE y el $R^2$ es el coseno al cuadrado del ángulo entre los datos centrados y su sombra. Frisch-Waugh-Lovell traduce «lo demás constante» en una proyección más: purgar las otras variables y regresar residuo contra residuo. **Ajustar un modelo lineal es proyectar: los ajustados son la sombra de los datos y los residuos, lo perpendicular.**

## Pruébate

### Pruébate

- **¿Qué condición sobre $X$ garantiza que $X^\top X$ sea invertible?**
  Respuesta: Que tenga rango $p$: columnas linealmente independientes.
- **¿Qué dicen las ecuaciones normales en palabras?**
  Respuesta: Que el residuo es ortogonal a cada columna de $X$: $X^\top e=0$.
- **¿Cuánto vale la traza de la matriz sombrero?**
  Respuesta: El número de columnas $p$, contando la de unos; la de $I-H$ vale $n-p$.
- **¿Por qué hace falta el término constante para que SCT = SCR + SCE?**
  Respuesta: Porque con $\mathbf 1\in\operatorname{col}(X)$ los residuos suman cero y $\hat y-\bar y\mathbf 1$ queda en el espacio columna, ortogonal a $e$.
- **¿Cuándo sube el $R^2$ ajustado al agregar una variable?**
  Respuesta: Cuando su $|t|$ es mayor que 1, o su $F$ parcial mayor que 1 si son varias columnas.
- **¿Qué se regresa contra qué en Frisch-Waugh-Lovell?**
  Respuesta: El residuo de $y$ sobre las demás variables contra el residuo de $x$ sobre las demás variables.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Por qué la ortogonalización de Householder es numéricamente más estable que Gram-Schmidt clásico para calcular la descomposición QR?
   Pista: busca «Householder QR versus classical Gram-Schmidt loss of orthogonality».
2. ¿Qué es la correlación semiparcial y en qué se diferencia de la parcial?
   Pista: busca «semipartial correlation part correlation».
3. ¿Cómo se usa Frisch-Waugh-Lovell para estimar modelos con miles de efectos fijos sin construir la matriz de indicadoras?
   Pista: busca «high-dimensional fixed effects alternating projections».
4. ¿Qué es el $R^2$ fuera de muestra y por qué puede ser negativo aunque el modelo tenga intercepto?
   Pista: busca «out-of-sample R squared negative».
5. ¿Qué es la descomposición de Shapley, o de Lindeman, Merenda y Gold, para repartir el $R^2$ entre variables correlacionadas?
   Pista: busca «Lindeman Merenda Gold relative importance R squared».

## Para saber más

### Para saber más

- [Ordinary least squares](https://en.wikipedia.org/wiki/Ordinary_least_squares) · el modelo lineal, las ecuaciones normales y su geometría, en inglés
- [Projection matrix](https://en.wikipedia.org/wiki/Projection_matrix) · la matriz sombrero y sus propiedades, en inglés
- [Frisch–Waugh–Lovell theorem](https://en.wikipedia.org/wiki/Frisch%E2%80%93Waugh%E2%80%93Lovell_theorem) · el enunciado y su demostración, en inglés
- [Coefficient of determination](https://en.wikipedia.org/wiki/Coefficient_of_determination) · el R², el ajustado y sus trampas, en inglés
- [Partial correlation](https://en.wikipedia.org/wiki/Partial_correlation) · la correlación parcial por residuos y su relación con la t, en inglés
- [statsmodels: OLS](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.OLS.html) · la clase de mínimos cuadrados y sus métodos de ajuste, en inglés
- [numpy.linalg.lstsq](https://numpy.org/doc/stable/reference/generated/numpy.linalg.lstsq.html) · mínimos cuadrados con la descomposición en valores singulares, en inglés
