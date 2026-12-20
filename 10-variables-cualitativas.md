---
titulo: "Regresión con variables explicativas cualitativas"
curso: "Modelos lineales"
posicion: "Capítulo 10 de 14"
url: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Regresión con variables explicativas cualitativas

*El barrio no es un número: no tiene sentido decir que El Parque vale «dos» y La Colina «tres». Para que entre al modelo se convierte en un conjunto de **variables indicadoras**, que se encienden con un 1 en las viviendas de su barrio. Este capítulo muestra por qué no caben las seis junto al intercepto (la **trampa de las indicadoras**), qué preguntan los coeficientes con las codificaciones de **tratamiento**, **suma** y **Helmert**, cómo las **interacciones** dan una pendiente por barrio, cómo el **análisis de la covarianza** compara barrios a igual área y cómo la **prueba de Chow** decide si las ventas de 2023 y de 2024 siguen la misma ecuación. Todo termina en una prueba F de la hipótesis lineal general.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este capítulo usa el modelo como proyección del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), la prueba F de la hipótesis lineal general $C\beta=d$ del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) y las comparaciones de Tukey del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html). El análisis de la varianza de un factor como prueba de hipótesis está en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html); aquí aparece como un caso del modelo lineal.

## Variables indicadoras y la trampa de las indicadoras

> **Imagínalo así.** Una casa tiene seis cuartos y un interruptor por cuarto, y en cada momento hay exactamente un cuarto con la luz prendida. En el pasillo hay una lámpara que nunca se apaga. Un medidor registra la luz total. Si quieres saber cuánto aporta cada lámpara, tienes un problema: sumar un poco a la del pasillo y restar lo mismo a cada cuarto da exactamente la misma lectura, porque siempre hay un cuarto, y solo uno, encendido. Las diferencias entre cuartos sí se pueden medir; la luz del pasillo por separado, no.

**Observación 10.1** (Las viviendas). Este capítulo usa las 1000 ventas ficticias de la inmobiliaria en seis barrios: Centro (239 ventas), El Parque (203), Los Pinos (180), La Colina (179), San Rafael (130) y El Puerto (69), y el **modelo de referencia** del [cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html): $\log(\text{precio})$ contra área, habitaciones, edad y barrio, con $p=9$ y suma de cuadrados residual (*residual sum of squares*, SCE) igual a $31{,}192$.

**Definición 10.2** (variable indicadora). Si una variable cualitativa (un **factor**, *factor*) toma $K$ niveles, la **indicadora** (*indicator* o *dummy variable*) del nivel $b$ es la columna $D_b$ con $D_b(i)=1$ si la observación $i$ está en el nivel $b$ y $0$ si no.

Con Los Pinos como **nivel de referencia** (*reference level*), el modelo de referencia es

$$
\log y_i=\beta_0+\beta_1\,\text{área}_i+\beta_2\,\text{hab}_i+\beta_3\,\text{edad}_i+\sum_{b\neq\text{Los Pinos}}\delta_b\,D_b(i)+\varepsilon_i,\tag{10.1}
$$

y cada $\delta_b$ es la diferencia en $\log(\text{precio})$ entre el barrio $b$ y Los Pinos, a igual área, habitaciones y edad. Con $\hat\delta_{\text{Centro}}=0{,}2606$, una vivienda del Centro cuesta $e^{0{,}2606}-1=29{,}8\,\%$ más que una igual de Los Pinos; con $\hat\delta_{\text{El Puerto}}=-0{,}1528$, una de El Puerto cuesta $14{,}2\,\%$ menos.

*Diagrama: **La matriz de diseño con las indicadoras.** Siete filas de la matriz $X$ del modelo de referencia: una vivienda de cada barrio y otra del Centro. Las columnas son la de unos, el área, las habitaciones, la edad y cinco indicadoras (Centro, El Parque, La Colina, San Rafael, El Puerto). En cada fila se enciende una sola indicadora, coloreada como su barrio. La vivienda de Los Pinos tiene las cinco en cero: su nivel queda en el intercepto.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-1))

¿Por qué cinco indicadoras y no seis?

**Proposición 10.3** (la trampa de las indicadoras). Sea $X$ la matriz con la columna de unos, las indicadoras de los $K$ niveles de un factor y otras columnas $W$, y supón que la matriz sin la indicadora de un nivel tiene rango completo. Entonces el núcleo de $X$ es la recta generada por $v$, el vector con $1$ en el intercepto, $-1$ en cada indicadora y $0$ en $W$. En particular, el rango de $X$ es $p-1$, $X^\top X$ no tiene inversa, y $\beta$ y $\beta+cv$ dan el mismo $X\beta$ para todo $c$.

**Demostración · [Proposición 10.3](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-trampa).** Cada observación está en exactamente un nivel, así que $\sum_bD_b=\mathbf 1$ y $Xv=\mathbf 1-\sum_bD_b=0$: $v$ está en el núcleo. Sea ahora $c$ con $Xc=0$ y sea $c_K$ su coordenada en la indicadora del nivel $K$. El vector $c'=c+c_Kv$ tiene coordenada $0$ en esa indicadora y cumple $Xc'=0$, así que es un vector del núcleo de la matriz sin esa columna, que tiene rango completo: $c'=0$ y $c=-c_Kv$. El núcleo tiene dimensión 1 y, por el teorema de la dimensión, el rango es $p-1$. Como $X^\top Xu=0$ implica $\|Xu\|^2=0$, el núcleo de $X^\top X$ es el de $X$, y $X^\top X$ es singular. $\blacksquare$

∎

*Diagrama: **Por qué no caben las seis.** Las seis columnas indicadoras, una por barrio, para seis viviendas, una de cada barrio, con un 1 coloreado por fila. Sumadas, fila por fila, dan la columna de unos del intercepto. A la derecha: el rango de $X$ es $p-1$, $X^\top X$ no se invierte y el vector $v=(1,-1,\dots,-1)$ cambia los coeficientes sin cambiar $X\beta$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-2))

Los coeficientes ya no son únicos, pero el ajuste sí: $\hat Y$ es la proyección sobre $\operatorname{col}(X)$, que no depende de la base ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), y la SCE tampoco. Las combinaciones $\lambda^\top\beta$ que no cambian al pasar de $\beta$ a $\beta+cv$, las que cumplen $\lambda^\top v=0$, se llaman **funciones estimables** (*estimable functions*): las diferencias $\delta_b-\delta_{b'}$ lo son; el intercepto solo, no. La pseudoinversa elige la solución de norma mínima ([Álgebra lineal avanzada, cap. 13](https://aaramirez.github.io/mate-algebra-lineal-avanzada/13-pseudoinversas-y-minimos-cuadrados.html)), pero lo usual es quitar una dependencia: borrar una indicadora (la referencia), borrar el intercepto o imponer una restricción como $\sum_b\delta_b=0$.

Sin el intercepto y con las seis indicadoras queda el **modelo de medias de celda** (*cell means model*): si no hay otras variables, cada coeficiente es la media de su barrio. Las medias de $\log(\text{precio})$ son Centro $5{,}0470$, El Parque $5{,}0058$, La Colina $4{,}8524$, Los Pinos $4{,}8384$, San Rafael $4{,}7965$ y El Puerto $4{,}5962$. La F de «los seis barrios valen lo mismo» con solo el barrio es $25{,}49$, con 5 y 994 grados de libertad: es el análisis de la varianza de un factor de [Inferencia](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html), escrito como regresión.

> **Laboratorio interactivo: La trampa de las indicadoras: agrega una indicadora por barrio junto con el intercepto y mira cómo XᵀX pierde rango y los coeficientes dejan de ser únicos**
>
> Marca o desmarca el intercepto y cada una de las seis indicadoras del modelo $\log(\text{precio})\sim\text{barrio}$ con las mil viviendas. La gráfica muestra $X^\top X$, con los conteos por barrio, y una solución de las ecuaciones normales en barras, con el valor ajustado de cada barrio como punto. Con el intercepto y las seis, mueve $c$: todos los coeficientes cambian y los ajustados no. La lectura da el rango, los coeficientes, los ajustados y la SCE.
>
> El modelo es log(precio) ~ barrio, sin otras variables, para que XᵀX quepa en pantalla. El deslizador c solo actúa cuando las columnas son dependientes: suma c al intercepto y lo resta de las seis indicadoras.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-3

## Codificaciones: tratamiento, suma y Helmert

Borrar una indicadora es una de varias formas de escribir el factor. En general, con $Z$ la matriz $n\times K$ de las $K$ indicadoras y $C$ una **matriz de contrastes** (*contrast matrix*) de $K\times(K-1)$, el factor entra como las $K-1$ columnas de $ZC$.

**Proposición 10.4** (todas las codificaciones ajustan lo mismo). Si la matriz $K\times K$ $[\mathbf 1_K\;C]$ es invertible, entonces $\operatorname{col}([W\;\mathbf 1\;ZC])=\operatorname{col}([W\;Z])$ para cualquier matriz $W$ de otras variables. Por lo tanto, todas esas codificaciones dan los mismos $\hat Y$, la misma SCE, las mismas predicciones y la misma F para el factor.

**Demostración · [Proposición 10.4](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-codificaciones).** Como $Z\mathbf 1_K=\mathbf 1$, se tiene $[\mathbf 1\;ZC]=Z[\mathbf 1_K\;C]$. Si $[\mathbf 1_K\;C]$ es invertible, $Z=[\mathbf 1\;ZC][\mathbf 1_K\;C]^{-1}$, así que cada columna de $Z$ es combinación de las de $[\mathbf 1\;ZC]$ y al revés: los dos espacios columna coinciden, y agregar las mismas columnas $W$ a los dos no cambia la igualdad. La proyección, la SCE y la F del factor (que compara con el modelo sin el factor, el mismo en todos los casos) dependen solo del espacio columna. $\blacksquare$

∎

Lo que cambia es la pregunta que responde cada coeficiente. Sea $\mu_b$ el nivel del barrio $b$ (el $\log$ precio esperado de una vivienda fija en ese barrio). Con $\theta$ los coeficientes del intercepto y del factor, $\mu=[\mathbf 1_K\;C]\,\theta$, así que $\theta=[\mathbf 1_K\;C]^{-1}\mu$:

- **Tratamiento** (*treatment coding*): la fila de la referencia es de ceros y las demás forman la identidad. El intercepto es $\mu_{\text{ref}}$ y cada coeficiente, $\mu_b-\mu_{\text{ref}}$.
- **Suma** (*sum* o *deviation coding*): la identidad en $K-1$ niveles y una fila de $-1$ en el último. El intercepto es el promedio simple $\bar\mu=\frac1K\sum_b\mu_b$ y cada coeficiente, $\mu_b-\bar\mu$; el del último nivel es menos la suma de los demás.
- **Helmert** (*Helmert coding*): la columna $j$ tiene $-1$ en los $j$ primeros niveles, $j$ en el nivel $j+1$ y $0$ después. El intercepto es $\bar\mu$ y el coeficiente $j$ es $\bigl(\mu_{j+1}-\frac1j\sum_{b\le j}\mu_b\bigr)/(j+1)$: el nivel contra el promedio de los anteriores, dividido por $j+1$. Las columnas de $C$ son ortogonales y suman cero.

*Diagrama: **Tres matrices de contrastes.** Para los seis barrios en el orden Los Pinos, Centro, El Parque, La Colina, San Rafael y El Puerto, una cuadrícula de 6 filas por 5 columnas para cada codificación, con los positivos en azul y los negativos en rojo. Tratamiento: Los Pinos en ceros y la identidad debajo. Suma: la identidad arriba y una fila de $-1$ para El Puerto. Helmert: una escalera de $-1$ arriba de la diagonal $1,2,3,4,5$. Las tres generan el mismo espacio columna.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-3))

**Ejemplo 10.5** (los barrios en tres codificaciones). En el orden de la figura, el modelo de referencia da:

| coeficiente | tratamiento (Los Pinos) | suma | Helmert |
|---|---|---|---|
| intercepto | 4,0750 | 4,1132 | 4,1132 |
| Centro | 0,2606 | 0,2224 | 0,1303 |
| El Parque | 0,1611 | 0,1229 | 0,0103 |
| La Colina | 0,0560 | 0,0177 | −0,0211 |
| San Rafael | −0,0955 | −0,1337 | −0,0430 |
| El Puerto | −0,1528 | (−0,1910) | −0,0382 |

En la columna de suma, Los Pinos vale $-0{,}0382$ y El Puerto, entre paréntesis, es menos la suma de los demás. El coeficiente de Helmert del Centro es $(0{,}2606-0)/2=0{,}1303$, y el de El Parque, $(0{,}1611-0{,}1303)/3=0{,}0103$. Las tres dan $\text{SCE}=31{,}192$, los mismos coeficientes de área, habitaciones y edad, y la misma predicción para la vivienda nueva de 120 m², 3 habitaciones y 10 años en La Colina: $e^{5{,}0141}=150{,}5$ mil dólares ([cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)).

*Diagrama: **Qué mide cada coeficiente.** Los efectos de barrio sobre un eje de $\log(\text{precio})$. Arriba, la codificación de tratamiento: flechas desde Los Pinos, en el cero, hasta cada barrio (Centro $0{,}261$, El Puerto $-0{,}153$). Abajo, la de suma: flechas desde el promedio de los seis, $0{,}038$ a la derecha de Los Pinos (Centro $0{,}222$, El Puerto $-0{,}191$). Los puntos son los mismos; solo se mueve el cero.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-4))

Los programas eligen la referencia por orden alfabético. En R (`contr.treatment`) y en `statsmodels` (`Treatment`), la referencia por omisión sería el Centro, y entonces El Puerto vale $-0{,}4134=-0{,}1528-0{,}2606$; por eso el curso fija Los Pinos con `relevel` y con `Treatment("Los Pinos")`. R ofrece además `contr.sum`, `contr.helmert` y `contr.poly` (polinomios ortogonales, para factores ordenados), y `statsmodels`, `Sum`, `Helmert`, `Diff` y `Poly`.

> **Laboratorio interactivo: Cambia la categoría de referencia y mira qué coeficientes cambian y cuáles predicciones no**
>
> Elige el barrio de referencia y la codificación (tratamiento, suma o Helmert) del modelo de referencia con las mil viviendas. La gráfica sitúa los seis barrios a la altura que el modelo predice para una vivienda de 120 m², 3 habitaciones y 10 años, y dibuja con flechas lo que mide cada coeficiente. La lectura da el intercepto, los cinco coeficientes de barrio, los de área, habitaciones y edad, la SCE y la predicción de la vivienda nueva de La Colina.
>
> El modelo es el de referencia: log(precio) ~ área + habitaciones + edad + barrio, con 9 parámetros. Cambiar la codificación cambia la matriz de diseño, pero no su espacio columna.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-2

## Interacciones: pendientes distintas por grupo

El modelo con indicadoras dice que el barrio sube o baja toda la recta, con la misma pendiente para el área en todos los barrios: rectas paralelas. Para permitir una pendiente por barrio se agregan los productos de cada indicadora por el área:

$$
\log y_i=\beta_0+\gamma\,\text{área}_i+\sum_{b\ne\text{Los Pinos}}\bigl(\delta_b+\eta_b\,\text{área}_i\bigr)D_b(i)+\varepsilon_i .\tag{10.2}
$$

En Los Pinos la pendiente es $\gamma$; en el barrio $b$, $\gamma+\eta_b$. El término $\eta_b\,\text{área}\cdot D_b$ es una **interacción** (*interaction*): el efecto del área depende del barrio, y el del barrio depende del área.

*Diagrama: **Rectas paralelas por barrio.** La nube de $\log(\text{precio})$ contra el área de las mil viviendas, cada punto del color de su barrio, con las seis rectas del modelo sin interacción: la misma pendiente, $0{,}00783$ por m², y alturas que van del Centro ($0{,}254$ sobre Los Pinos) a El Puerto ($-0{,}154$). La distancia vertical entre dos rectas no depende del área.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-5))

«Las pendientes son iguales» es la hipótesis lineal general $H_0:\eta_b=0$ para los cinco barrios, con $q=5$ restricciones. Con las viviendas, solo con área y barrio, la SCE pasa de $36{,}383$ (rectas paralelas, 993 grados de libertad) a $36{,}321$ (una pendiente por barrio, 988), y

$$
F=\frac{(36{,}383-36{,}321)/5}{36{,}321/988}=0{,}334,\qquad p=0{,}893 .
$$

Las pendientes por barrio van de $0{,}00745$ (La Colina) a $0{,}00800$ (San Rafael): las diferencias son del tamaño del ruido.

*Diagrama: **Cuatro situaciones para dos grupos.** Cuatro paneles, de lo más simple a lo más general: una sola recta, $\beta_0+\beta_1x$; rectas paralelas, $\beta_0+\delta_0D+\beta_1x$; mismo intercepto y distinta pendiente, $\beta_0+\beta_1x+\delta_1Dx$; y rectas libres, $\beta_0+\delta_0D+\beta_1x+\delta_1Dx$. Las flechas unen los modelos anidados que compara una prueba F; la prueba de Chow va de la primera a la última, con dos restricciones.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-6))

Dos cuidados. El primero es el **principio de jerarquía** (*hierarchy* o *marginality principle*): si entra la interacción, entran también el área y las indicadoras. El modelo de «mismo intercepto y distinta pendiente» del panel 3 es raro: supone que los barrios son iguales justo en área cero. Con la interacción, $\delta_b$ es la diferencia entre barrios **en área cero**, una vivienda que no existe: en el Centro, $0{,}2745$ en área cero y $0{,}2555$ a 100 m². Por eso conviene centrar el área en un valor típico: el [cap. 13](https://aaramirez.github.io/mate-modelos-lineales/13-superficies-de-regresion.html) hace lo mismo con las superficies.

El segundo es la **escala**. En dólares, la misma prueba da $F=7{,}06$ con $p=1{,}7\cdot10^{-6}$: hay interacción. No es una contradicción. Si $\log y=\alpha_b+\gamma\,x$, entonces la mediana del precio es $e^{\alpha_b}e^{\gamma x}$ y su derivada respecto del área es $\gamma\,e^{\alpha_b}e^{\gamma x}$: proporcional al nivel del barrio. Un barrio que multiplica el precio por $1{,}30$ multiplica también lo que vale cada metro cuadrado. En dólares, las pendientes por barrio van de $0{,}88$ mil por m² (El Puerto) a $1{,}50$ (El Parque), y las rectas se abren en abanico. «No hay interacción» siempre es «no hay interacción en esta escala».

> **Laboratorio interactivo: Rectas paralelas o que se cruzan: activa la interacción barrio × área y mira cómo cambian las rectas de cada barrio**
>
> Con las mil viviendas, elige la respuesta ($\log(\text{precio})$ o el precio en miles) y los barrios a la vista, y activa o desactiva la interacción. La gráfica dibuja la nube y la recta de cada barrio: paralelas sin la interacción, una pendiente por barrio con ella. La lectura da la F de la interacción con 5 y 988 grados de libertad, las dos SCE, la pendiente común y la de cada barrio. Compara las dos escalas.
>
> Sin la interacción el modelo es respuesta ~ área + barrio (7 parámetros); con ella, respuesta ~ área × barrio (12). La prueba F compara los dos: 5 restricciones, las cinco diferencias de pendiente iguales a cero.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-1

### Práctica (en la terminal): La interacción área × barrio como prueba F

Vas a ajustar el modelo de rectas paralelas y el de una pendiente por barrio, en la escala del logaritmo y en dólares, y a compararlos con `anova_lm`. Trabaja en la carpeta `modelos-lineales` del [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html), con el entorno activado:

```
# Windows
cd $HOME\modelos-lineales
.venv\Scripts\activate

# macOS y Linux
cd ~/modelos-lineales
source .venv/bin/activate
```

1. Guarda este programa como `interaccion_barrio.py` dentro de `modelos-lineales`.

```
"""Rectas paralelas o con pendientes distintas por barrio: la prueba F de la interacción área × barrio.

Uso: python interaccion_barrio.py
"""
import matplotlib.pyplot as plt
import numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

from viviendas import cargar

d = cargar()
d["log_precio"] = np.log(d["precio"])
barrio = 'C(barrio, Treatment("Los Pinos"))'

for respuesta in ["log_precio", "precio"]:
    paralelas = smf.ols(f"{respuesta} ~ area + {barrio}", d).fit()
    cruzadas = smf.ols(f"{respuesta} ~ area * {barrio}", d).fit()
    print(f"\n{respuesta}: paralelas contra pendientes distintas")
    print(anova_lm(paralelas, cruzadas).to_string(float_format=lambda v: f"{v:.4g}"))

# La pendiente de cada barrio en el modelo con interacción (escala logarítmica)
cruzadas = smf.ols(f"log_precio ~ area * {barrio}", d).fit()
base = cruzadas.params["area"]
print("\nPendiente del log precio por m² en cada barrio:")
for nombre in ["Los Pinos", "Centro", "El Parque", "La Colina", "San Rafael", "El Puerto"]:
    extra = cruzadas.params.get(f"area:{barrio}[T.{nombre}]", 0.0)
    print(f"  {nombre:11s} {base + extra:.5f}")

fig, ejes = plt.subplots(1, 2, figsize=(11, 4.2))
malla = np.linspace(40, 300, 50)
for eje, formula, titulo in zip(ejes, [f"log_precio ~ area + {barrio}", f"log_precio ~ area * {barrio}"],
                                ["sin interacción", "con interacción"]):
    m = smf.ols(formula, d).fit()
    eje.scatter(d["area"], d["log_precio"], s=4, color="0.75")
    for nombre in d["barrio"].unique():
        nuevo = d.iloc[:50].assign(area=malla, barrio=nombre, habitaciones=3, edad=10)
        eje.plot(malla, m.predict(nuevo), label=nombre)
    eje.set_title(titulo)
    eje.set_xlabel("área (m²)")
ejes[0].set_ylabel("log(precio)")
ejes[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig("interaccion_barrio.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python interaccion_barrio.py
```

3. Mira la tabla y la figura `interaccion_barrio.png`. La fórmula `area * C(barrio)` es una abreviatura de `area + C(barrio) + area:C(barrio)`: el principio de jerarquía viene incluido.

**Qué observar:** en el logaritmo, `anova_lm` da 993 y 988 grados de libertad, SCE $36{,}38$ y $36{,}32$, una diferencia de $0{,}06135$ con 5 grados de libertad, $F=0{,}3338$ y $p=0{,}8927$: es exactamente la F de la hipótesis lineal general $\eta_b=0$ para los cinco barrios. En dólares, $F=7{,}062$ y $p=1{,}69\cdot10^{-6}$: la interacción aparece al cambiar de escala. Las pendientes del logaritmo por barrio van de $0{,}00745$ a $0{,}00800$, y en la figura las rectas de los dos paneles casi no se distinguen.

## El análisis de la covarianza

Los barrios no tienen las mismas viviendas: las de San Rafael miden en promedio $117{,}3$ m² y las de El Puerto, $99{,}7$. Comparar los precios medios de los barrios mezcla el efecto del barrio con el del tamaño. El **análisis de la covarianza** (*analysis of covariance*, ANCOVA), que Ronald Fisher introdujo en 1932, compara los grupos **a igual valor de una covariable** continua. Es el modelo de rectas paralelas:

$$
y_{ij}=\alpha_i+\beta\,x_{ij}+\varepsilon_{ij},\qquad i=1,\dots,K,\quad j=1,\dots,n_i .\tag{10.3}
$$

**Proposición 10.6** (la pendiente común y las medias ajustadas). En [(10.3)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-ancova), con $S_{xx,i}=\sum_j(x_{ij}-\bar x_i)^2$ y $S_{xy,i}=\sum_j(x_{ij}-\bar x_i)(y_{ij}-\bar y_i)$,

$$
\hat\beta=\frac{\sum_iS_{xy,i}}{\sum_iS_{xx,i}},\qquad\hat\alpha_i=\bar y_i-\hat\beta\,\bar x_i,\qquad\hat\alpha_i-\hat\alpha_k=(\bar y_i-\bar y_k)-\hat\beta\,(\bar x_i-\bar x_k).
$$

La **media ajustada** del grupo $i$ en $x_0$ es $\hat\alpha_i+\hat\beta x_0=\bar y_i-\hat\beta(\bar x_i-x_0)$.

La idea: dentro de cada grupo, la pendiente se mide con las desviaciones respecto de la media del grupo, y se combinan los grupos con pesos $S_{xx,i}$.

**Demostración · [Proposición 10.6](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-ancova).** Las columnas del modelo son las $K$ indicadoras y $x$. Por Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)), $\hat\beta$ es la pendiente de la regresión del residuo de $y$ contra el residuo de $x$, ambos respecto de las indicadoras. Proyectar sobre $\operatorname{col}(Z)$ reemplaza cada valor por la media de su grupo, así que los residuos son $x_{ij}-\bar x_i$ y $y_{ij}-\bar y_i$, y la pendiente sin intercepto entre ellos es $\sum_{i,j}(x_{ij}-\bar x_i)(y_{ij}-\bar y_i)/\sum_{i,j}(x_{ij}-\bar x_i)^2$. La ecuación normal de la indicadora del grupo $i$ es $\sum_j(y_{ij}-\hat\alpha_i-\hat\beta x_{ij})=0$, es decir, $\hat\alpha_i=\bar y_i-\hat\beta\bar x_i$. La diferencia y la media ajustada salen de restar y de evaluar. $\blacksquare$

∎

La diferencia ajustada corrige la diferencia cruda por lo que se esperaría solo por la diferencia de tamaños. Con el área como única covariable, $\hat\beta=0{,}00783$; San Rafael tiene un $\log$ precio medio $0{,}0419$ menor que Los Pinos, pero sus viviendas son $6{,}4$ m² más grandes, así que a igual área la diferencia es $-0{,}0419-0{,}00783\cdot6{,}4=-0{,}092$, más del doble.

**Ejemplo 10.7** (las medias ajustadas de los barrios). Con el modelo de referencia, que ajusta por área, habitaciones y edad, las medias ajustadas del $\log(\text{precio})$, evaluadas en la vivienda promedio de la ciudad ($109{,}14$ m², $2{,}891$ habitaciones, $22{,}52$ años), son: Centro $5{,}0811$, El Parque $4{,}9817$, La Colina $4{,}8765$, Los Pinos $4{,}8205$, San Rafael $4{,}7250$ y El Puerto $4{,}6678$. En dólares, la vivienda promedio vale $e^{5{,}0811}=161{,}0$ mil en el Centro y $e^{4{,}6678}=106{,}5$ mil en El Puerto. San Rafael baja (de $4{,}7965$ crudo a $4{,}7250$) porque sus viviendas son grandes; El Puerto sube (de $4{,}5962$ a $4{,}6678$) porque son chicas. La diferencia entre el Centro y El Parque, que sin covariables era $0{,}041$ y no significativa en la comparación de Tukey del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), es $0{,}0995$ a igual vivienda (EE $0{,}017$, $t=5{,}86$): el Centro tiene viviendas más chicas ($105{,}1$ m² contra $112{,}8$) y eso escondía su prima.

*Diagrama: **Medias crudas y ajustadas.** Para cada barrio, con su área media al lado, un círculo hueco en la media cruda del $\log(\text{precio})$ y uno lleno en la media ajustada por el análisis de la covarianza, unidos por una flecha. El Centro y La Colina suben un poco, El Parque y Los Pinos bajan, San Rafael baja de $4{,}797$ a $4{,}725$ y El Puerto sube de $4{,}596$ a $4{,}668$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-7))

Ajustar tiene un segundo efecto: la varianza del error baja. Con solo el barrio, $\text{SCE}=127{,}0$; con el área, $36{,}4$; con el modelo de referencia, $31{,}2$. La F de «los barrios valen lo mismo» pasa de $25{,}5$ (sin covariables) a $94{,}0$ (con el área) y a $114{,}75$ (con las tres): la covariable quita ruido y la comparación gana potencia. Es la idea de **CUPED** (*controlled-experiment using pre-experiment data*), que Deng, Xu, Kohavi y Walker publicaron en 2013 para las pruebas A/B: ajustar la métrica del experimento por la misma métrica medida antes, una covariable que el tratamiento no pudo afectar.

Los supuestos son los del modelo lineal más dos propios: las pendientes son iguales en todos los grupos (la prueba de la interacción de la sección anterior lo revisa) y la covariable no es consecuencia del grupo. Si el tratamiento cambia la covariable, ajustar por ella le quita al tratamiento parte de su efecto. Para comparar pares de medias ajustadas se usan Tukey o Scheffé del [cap. 6](https://aaramirez.github.io/mate-modelos-lineales/06-comparaciones-multiples.html), sobre los contrastes $\alpha_i-\alpha_k$.

## La prueba de Chow: ¿la misma ecuación para dos grupos?

Gregory Chow propuso en 1960 una prueba para la pregunta: ¿los dos grupos siguen la misma ecuación? En las viviendas, ¿cambió la relación entre el precio y el área de 2023 a 2024? Cada grupo tiene su propio modelo con $k$ parámetros, $Y_g=X_g\beta^{(g)}+\varepsilon_g$, con la misma varianza $\sigma^2$, y la nula es $\beta^{(1)}=\beta^{(2)}$.

**Proposición 10.8** (la prueba de Chow es una hipótesis lineal general). Sean $\text{SCE}_c$ la de la recta común ajustada a las $n=n_1+n_2$ observaciones, y $\text{SCE}_1$, $\text{SCE}_2$ las de los ajustes separados. Bajo $H_0$, con errores normales independientes de varianza común,

$$
F=\frac{\bigl(\text{SCE}_c-\text{SCE}_1-\text{SCE}_2\bigr)/k}{(\text{SCE}_1+\text{SCE}_2)/(n-2k)}\sim F_{k,\,n-2k},\tag{10.4}
$$

y $F$ es la prueba de $H_0:\delta=0$ en el modelo $Y=X\beta+(DX)\delta+\varepsilon$, donde $D$ es la indicadora del grupo 2 y $DX$ multiplica cada fila de $X$ por $D$.

**Demostración · [Proposición 10.8](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-chow).** Ordena las filas por grupo. El modelo con $\delta$ tiene matriz $\begin{pmatrix}X_1&0\\X_2&X_2\end{pmatrix}$, que por la transformación invertible $(\beta,\delta)\mapsto(\beta,\beta+\delta)$ genera el mismo espacio columna que $M=\begin{pmatrix}X_1&0\\0&X_2\end{pmatrix}$. Las dos columnas de bloques de $M$ son ortogonales, porque se apoyan en filas distintas, así que la proyección sobre $\operatorname{col}(M)$ es la suma de las proyecciones de cada grupo sobre su propio espacio, y la SCE del modelo completo es $\text{SCE}_1+\text{SCE}_2$, con $n-2k$ grados de libertad. Con $\delta=0$ queda $\operatorname{col}(X)$, la recta común, con $\text{SCE}_c$. La nula $\delta=0$ es $C\theta=0$ con $q=k$ restricciones, y la prueba F del [cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html), por diferencia de sumas de cuadrados, es [(10.4)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-chow) con distribución $F_{k,n-2k}$. $\blacksquare$

∎

**Ejemplo 10.9** (2023 contra 2024). Con el día 365 como corte hay 518 ventas en 2023 y 482 en 2024. Para $\log(\text{precio})$ contra el área ($k=2$), las rectas son $4{,}030+0{,}00772\,\text{área}$ en 2023 y $4{,}099+0{,}00766\,\text{área}$ en 2024. Las sumas de cuadrados son $\text{SCE}_c=53{,}594$, $\text{SCE}_1=26{,}405$ y $\text{SCE}_2=26{,}203$, y

$$
F=\frac{(53{,}594-52{,}608)/2}{52{,}608/996}=9{,}33,\qquad p=9{,}6\cdot10^{-5}.
$$

La ecuación cambió. ¿En qué? Las dos pruebas anidadas lo separan: con pendiente común, la diferencia de altura es $0{,}0628$ con $F=18{,}64$ ($p=1{,}7\cdot10^{-5}$); con alturas distintas, la diferencia de pendientes da $F=0{,}023$ ($p=0{,}88$). A igual área, las ventas de 2024 valen un $6{,}5\,\%$ más: el mercado subió y el valor del metro cuadrado, en proporción, se mantuvo.

*Diagrama: **Chow con las ventas de 2023 y 2024.** La nube del logaritmo del precio contra el área, en azul las 518 ventas de 2023 y en rojo las 482 de 2024, con una recta por año y la recta común punteada. Las rectas de los dos años son casi paralelas, la de 2024 unos $0{,}069$ más arriba. A la derecha, las sumas de cuadrados y $F=9{,}33$ con 2 y 996 grados de libertad.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-8))

*Diagrama: **Chow como dos modelos anidados.** Dos barras: la SCE de la recta común, $53{,}594$ con 998 grados de libertad, y la del modelo con una recta por año, apilada como $26{,}405+26{,}203=52{,}608$ con 996. Entre las dos, la diferencia $0{,}986$ con 2 grados de libertad y la cuenta $F=(0{,}986/2)/(52{,}608/996)=9{,}33$.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-9))

La prueba tiene dos supuestos que se olvidan. Pide la misma varianza en los dos grupos; si no, la F no tiene su distribución y conviene una versión de Wald con errores robustos ([cap. 8](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html)). Y pide que el corte se haya fijado **antes** de mirar los datos. Si se busca el día con la F más grande, aparece el problema del [cap. 9](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html): con las viviendas, el máximo está en el día 404, con $F=15{,}06$, y su valor p ingenuo, $3{,}6\cdot10^{-7}$, es falso, porque es el máximo de cientos de F. Para un corte desconocido, Richard Quandt (1960) propuso usar el máximo de la F, y Donald Andrews (1993) obtuvo su distribución asintótica.

> **Laboratorio interactivo: La prueba de Chow: separa las ventas antes y después de una fecha, ajusta una recta por grupo y una común, y mira la F que compara las dos situaciones**
>
> Mueve el día de corte entre el 60 y el 670. Arriba, la nube de $\log(\text{precio})$ contra el área de las mil viviendas, coloreada por grupo, con la recta de cada grupo y la común. Abajo, la F de Chow para todos los cortes posibles, con el valor crítico al 5 % y el corte elegido marcado. La lectura da las dos rectas, las sumas de cuadrados, la F, el valor p y la separación en altura y pendiente. Prueba el botón del corte con la F más grande y lee la advertencia.
>
> El modelo es log(precio) ~ área. La prueba de Chow compara una recta para todas las ventas (2 parámetros) con una recta por grupo (4): F con 2 y n − 4 grados de libertad, válida si el día de corte se fijó antes de mirar los datos.
>
> Se usa en la página: https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-lab-4

*Diagrama: **¿Cómo comparar grupos dentro de una regresión?** Un diagrama de decisión. Si la pregunta es si los grupos difieren a igual covariable, primero la F de la interacción grupo × covariable: con pendientes distintas, se informa una pendiente por grupo y la diferencia depende de $x$; con rectas paralelas, el análisis de la covarianza da la F del grupo ajustada y las medias ajustadas, y Tukey o Scheffé comparan pares. Si la pregunta es si toda la ecuación cambió, ¿el corte se fijó de antemano? Si sí, Chow con $k$ y $n-2k$ grados de libertad, y luego pruebas anidadas para ver si cambió la altura o la pendiente; si no, el máximo de la F con la distribución de Andrews. Todas son F de la hipótesis lineal general.* ([ver el diagrama](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#10-diagrama-10))

> **En la práctica.** **Factores en el software y en los datos.** Las fórmulas de `statsmodels` y de R crean las indicadoras solas: `C(barrio)` o `factor(barrio)`, y `area * C(barrio)` agrega la interacción. En `pandas`, `get_dummies(drop_first=True)` evita la trampa; en `scikit-learn`, `OneHotEncoder` crea las $K$ indicadoras por omisión, cosa que no estorba en sus modelos regularizados pero sí en una regresión sin castigo con intercepto. Con factores de miles de niveles (códigos postales, productos), las indicadoras no alcanzan y se usan efectos aleatorios ([cap. 12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html)) o codificaciones por la media de la respuesta. Los modelos hedónicos de precios de vivienda usan el barrio como indicadoras y prueban con Chow o con interacciones si el valor del metro cuadrado cambió entre períodos. En economía laboral, la descomposición de Oaxaca-Blinder usa las interacciones con un grupo para separar una brecha salarial en una parte explicada por las características y otra no explicada.

## Ejercicios

**Ejercicio 10.1** ★☆☆. Con los coeficientes del modelo de referencia, ¿cuánto más cara es una vivienda del Centro que una igual de El Puerto, en porcentaje? Compara con el coeficiente de El Puerto cuando la referencia es el Centro.

**Pista.** La diferencia de log precio es $\hat\delta_{\text{Centro}}-\hat\delta_{\text{El Puerto}}$.

**Solución.** $0{,}2606-(-0{,}1528)=0{,}4134$, y $e^{0{,}4134}-1=51{,}2\,\%$. Con el Centro de referencia, el coeficiente de El Puerto es $-0{,}4134$: la misma función estimable con el signo cambiado.

**Ejercicio 10.2** ★☆☆. Comprueba la F de Chow de las viviendas a partir de las tres sumas de cuadrados del ejemplo y di cuántos grados de libertad tiene si se usa el modelo de referencia completo ($k=9$) en lugar de la recta.

**Pista.** $n-2k$ en el denominador y $k$ en el numerador.

**Solución.** $(53{,}594-52{,}608)/2=0{,}4930$ y $52{,}608/996=0{,}05282$; $F=9{,}33$. Con $k=9$, la F tendría 9 y $1000-18=982$ grados de libertad.

**Ejercicio 10.3** ★★☆. En el modelo $\log y\sim$ barrio, con intercepto y cinco indicadoras (Los Pinos de referencia) y sin otras variables, demuestra que $\hat\beta_0=\bar y_{\text{Los Pinos}}$ y $\hat\delta_b=\bar y_b-\bar y_{\text{Los Pinos}}$.

**Pista.** $\operatorname{col}(X)=\operatorname{col}(Z)$ por la [Proposición 10.4](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-codificaciones), y la proyección sobre $\operatorname{col}(Z)$ reemplaza cada valor por la media de su grupo.

**Solución.** $\hat Y$ vale $\bar y_b$ en cada vivienda del barrio $b$. En Los Pinos todas las indicadoras valen 0 y $\hat Y=\hat\beta_0$, así que $\hat\beta_0=\bar y_{\text{Los Pinos}}$. En el barrio $b$, $\hat Y=\hat\beta_0+\hat\delta_b=\bar y_b$. Con las viviendas: $\hat\beta_0=4{,}8384$ y $\hat\delta_{\text{Centro}}=5{,}0470-4{,}8384=0{,}2086$.

**Ejercicio 10.4** ★★☆. En el modelo con intercepto y las seis indicadoras, ¿es estimable $\beta_0+\delta_{\text{Centro}}$? ¿Y $\delta_{\text{Centro}}$ sola? Interpreta.

**Pista.** $\lambda^\top\beta$ es estimable si $\lambda^\top v=0$, con $v=(1,-1,\dots,-1)$.

**Solución.** Para $\beta_0+\delta_{\text{Centro}}$, $\lambda^\top v=1-1=0$: es estimable, y es la media del Centro. Para $\delta_{\text{Centro}}$, $\lambda^\top v=-1\neq0$: no lo es, porque su valor depende de cuánto se le asigne al intercepto.

**Ejercicio 10.5** ★★☆. En el modelo de análisis de la covarianza [(10.3)](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#eq:glm10-ancova), demuestra que $\operatorname{Var}(\hat\alpha_i-\hat\alpha_k)=\sigma^2\Bigl[\frac1{n_i}+\frac1{n_k}+\frac{(\bar x_i-\bar x_k)^2}{\sum_lS_{xx,l}}\Bigr]$.

**Pista.** $\bar y_i-\bar y_k$ y $\hat\beta$ no están correlacionados: $\hat\beta$ es una combinación de desviaciones dentro de los grupos.

**Solución.** $\operatorname{Var}(\bar y_i-\bar y_k)=\sigma^2(1/n_i+1/n_k)$ y $\operatorname{Var}\hat\beta=\sigma^2/\sum_lS_{xx,l}$. La covarianza de $\bar y_i$ con $\sum_jc_{ij}y_{ij}$, donde $c_{ij}=(x_{ij}-\bar x_i)/\sum_lS_{xx,l}$, es $\sigma^2\sum_jc_{ij}/n_i=0$, porque las desviaciones suman cero. Por la proposición, $\hat\alpha_i-\hat\alpha_k=(\bar y_i-\bar y_k)-\hat\beta(\bar x_i-\bar x_k)$, y su varianza es la suma de las dos. El término extra crece con la diferencia de las covariables: comparar grupos con viviendas muy distintas cuesta precisión.

**Ejercicio 10.6** ★★★. Generaliza la [Proposición 10.8](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html#glm10-chow) a $K$ grupos y demuestra que la prueba de la interacción área × barrio, con $K=6$ y una recta por barrio, compara $\sum_b\text{SCE}_b$ con la SCE de las rectas paralelas. ¿Cuántos grados de libertad tiene?

**Pista.** El modelo $\log y\sim\text{área}\times\text{barrio}$ genera el mismo espacio columna que la matriz diagonal por bloques con $[\mathbf 1\;\text{área}]$ de cada barrio.

**Solución.** Con las indicadoras $D_b$, las columnas $\{D_b,\ D_b\cdot\text{área}\}_{b}$ generan lo mismo que $\{\mathbf 1,\text{área},D_b,D_b\cdot\text{área}\}_{b\neq\text{ref}}$, porque $\sum_bD_b=\mathbf 1$. Los bloques de cada barrio se apoyan en filas distintas, así que la SCE es $\sum_b\text{SCE}_b$ con $n-2K=988$ grados de libertad. El modelo de rectas paralelas impone $K-1=5$ restricciones (pendientes iguales), y la F tiene 5 y 988 grados de libertad: $0{,}334$ con las viviendas.

**Ejercicio 10.7** ★★★. Supón que $\log y=\alpha_b+\gamma x+\varepsilon$ exactamente, con $\varepsilon\sim N(0,\sigma^2)$. Demuestra que en la escala original la media de $y$ tiene, en cada barrio, pendiente local $\gamma\,E(y\mid x,b)$, y calcula la razón entre las pendientes del Centro y de Los Pinos a igual área con $\alpha_{\text{Centro}}-\alpha_{\text{Los Pinos}}=0{,}2536$.

**Pista.** $E(y\mid x,b)=e^{\alpha_b+\gamma x+\sigma^2/2}$, la media de una lognormal.

**Solución.** $\frac{d}{dx}E(y\mid x,b)=\gamma\,e^{\alpha_b+\gamma x+\sigma^2/2}=\gamma\,E(y\mid x,b)$. A igual área, la razón de pendientes es $e^{\alpha_{\text{Centro}}-\alpha_{\text{Los Pinos}}}=e^{0{,}2536}=1{,}29$: en dólares, cada m² del Centro vale un 29 % más, y un modelo lineal en dólares sin interacción no puede representarlo.

## Con la IA

### Prompt para la IA: ¿Qué pregunta este coeficiente?

```
Dame cinco salidas de regresión con un factor de tres o cuatro niveles, cada una con una codificación distinta (tratamiento con distintas referencias, suma, Helmert, con y sin interacción con una variable continua). Para cada coeficiente yo diré qué compara y en qué valor de la variable continua. Corrígeme cuando olvide que con interacción el coeficiente del factor es la diferencia en cero.
```

### Prompt para la IA: Revisa mi prueba de Chow

```
Te voy a contar cómo usé la prueba de Chow con mis datos: cómo elegí la fecha de corte, cuántos parámetros tiene cada ecuación y qué supuse de las varianzas. Señala si la F que informé tiene la distribución que creo y qué cambiaría, sin hacer el análisis por mí.
```

## La idea clave

Una variable cualitativa con $K$ niveles entra al modelo como $K-1$ indicadoras más el intercepto; con las $K$ y el intercepto, las columnas son dependientes y los coeficientes no son únicos, aunque el ajuste sí. Cualquier codificación genera el mismo espacio columna, así que ajusta y predice lo mismo, y solo cambia la pregunta que responde cada coeficiente. Las interacciones dan una pendiente por grupo, el análisis de la covarianza compara grupos a igual covariable, y la prueba de Chow pregunta si dos grupos siguen la misma ecuación: las tres son pruebas F de la hipótesis lineal general. **Una categoría entra al modelo como un conjunto de indicadoras, y su efecto se prueba en bloque.**

## Pruébate

### Pruébate

- **¿Por qué no se pueden poner las seis indicadoras de barrio junto con el intercepto?**
  Respuesta: Porque suman la columna de unos: $X$ pierde rango y $X^\top X$ no tiene inversa.
- **¿Qué no cambia al cambiar el barrio de referencia?**
  Respuesta: El ajuste, la SCE, las predicciones, la F del barrio y los coeficientes de las demás variables.
- **¿Qué mide el coeficiente de un barrio con la codificación de suma?**
  Respuesta: La diferencia entre ese barrio y el promedio simple de los seis.
- **Con interacción área × barrio, ¿qué mide el coeficiente de la indicadora?**
  Respuesta: La diferencia entre el barrio y la referencia en área cero; por eso conviene centrar el área.
- **¿Para qué sirve ajustar por una covariable en el análisis de la covarianza?**
  Respuesta: Para comparar los grupos a igual covariable, sin el sesgo de que tengan viviendas distintas, y para bajar la varianza del error.
- **¿Por qué no vale elegir la fecha de corte de Chow mirando la F más grande?**
  Respuesta: Porque el máximo de muchas F no tiene distribución $F_{k,n-2k}$: su valor p ingenuo es demasiado chico.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se calculan los valores críticos de la prueba sup-F de Quandt y Andrews para un corte desconocido, y qué papel tiene el recorte de los extremos?
   Pista: busca «Andrews 1993 sup Wald test structural change unknown breakpoint».
2. ¿Qué es la prueba de Chow predictiva y cuándo se usa en lugar de la de dos regresiones?
   Pista: busca «Chow predictive failure test n2 smaller than k».
3. ¿Qué son los contrastes polinomiales ortogonales para un factor ordenado y cómo se leen sus coeficientes lineal y cuadrático?
   Pista: busca «orthogonal polynomial contrasts ordered factor contr.poly».
4. ¿Qué es la codificación por la media de la respuesta (*target encoding*) para factores con muchos niveles y por qué puede filtrar información si no se hace con validación cruzada?
   Pista: busca «target encoding leakage high cardinality categorical».
5. ¿Cómo separa la descomposición de Oaxaca-Blinder una brecha entre dos grupos en una parte explicada y otra no explicada?
   Pista: busca «Oaxaca Blinder decomposition explained unexplained».

## Para saber más

### Para saber más

- [Dummy variable (statistics)](https://en.wikipedia.org/wiki/Dummy_variable_%28statistics%29) · indicadoras y la trampa de las indicadoras, en inglés
- [Chow test](https://en.wikipedia.org/wiki/Chow_test) · el estadístico, sus supuestos y su relación con la F, en inglés
- [Analysis of covariance](https://en.wikipedia.org/wiki/Analysis_of_covariance) · el modelo de rectas paralelas, las medias ajustadas y sus supuestos, en inglés
- [statsmodels: Contrast coding systems for categorical variables](https://www.statsmodels.org/stable/examples/notebooks/generated/contrasts.html) · tratamiento, suma, Helmert y polinomios en Python, en inglés
- [R: contrasts](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/contrast.html) · las codificaciones de R, en inglés
- [Interaction (statistics)](https://en.wikipedia.org/wiki/Interaction_%28statistics%29) · qué es una interacción y cómo depende de la escala, en inglés
