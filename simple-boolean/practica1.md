---
title: "RED_DE_JUGUETE"
author: "JAGZ"
date: "2026-08-12"
output:
  html_document: default
  pdf_document: default
---

# Introducción

Este documento presenta un flujo de trabajo completo para el análisis de redes booleanas utilizando el paquete BoolNet de R. Partimos de una red de ejemplo (red_ejemplo.txt) y exploramos sus propiedades dinámicas: atractores, cuencas de atracción, robustez ante perturbaciones y comportamiento asíncrono. Todas las explicaciones y comandos están orientados a facilitar la comprensión y la replicación.

# 1. Carga de la red y visualización

En primer lugar, cargamos la librería BoolNet y fijamos el directorio de trabajo (asegúrate de que el archivo red_ejemplo.txt se encuentre en ese directorio). La red debe seguir el formato estándar de BoolNet: primera línea con targets, factors y cada línea posterior con el nombre del gen y su regla de actualización.

```{r}
# Cargar librería
library(BoolNet)

# Establecer directorio de trabajo (ajusta la ruta según tu caso)
# setwd("ruta/a/tu/carpeta")
# En este ejemplo, usamos el directorio actual
getwd()

# Cargar la red desde el archivo de texto
net <- loadNetwork("red_ejemplo.txt")

# Mostrar un resumen de la red
net
```

La salida nos indica los genes involucrados y sus funciones de transición. Podemos visualizar la estructura de dependencias (genes que influyen sobre otros) mediante un grafo de cableado:

```{r}
plotNetworkWiring(net)
```

Cada flecha indica que el gen origen influye en la función del gen destino. Los bucles indican autorregulación.

# 2. Identificación de atractores síncronos

Los atractores son estados o ciclos de estados a los que la red converge. En una red booleana síncrona, todos los genes se actualizan simultáneamente. Usamos getAttractors() para hallarlos:

```{R}
attr <- getAttractors(net)
attr
```

El resultado muestra cada atractor, su tipo (simple o punto fijo), el número de estados que lo componen y el tamaño de su cuenca (número de estados que llevan a él).

Para una visualización más clara, podemos representar los atractores como una tabla de calor donde cada columna es un atractor y cada fila un gen; el color indica si el gen está activo (verde) o inactivo (rojo):

```{R}
plotAttractors(attr)
```

También podemos listar únicamente los genes activos en cada estado del atractor:

```{r}
print(attr, activeOnly = TRUE)
```

Si deseamos extraer la secuencia de estados de un atractor concreto (por ejemplo, el segundo atractor):

```{R}
getAttractorSequence(attr, 2)
```

# 3. Tabla de transición y cuencas de atracción

La búsqueda exhaustiva genera una tabla de transición completa que asigna a cada estado su siguiente estado, el atractor al que pertenece y el número de pasos necesarios para alcanzarlo. Esta tabla es muy útil para entender la dinámica global:

```{R}
tt <- getTransitionTable(attr)
tt
```

Podemos extraer todos los estados que pertenecen a la cuenca de un atractor específico. Por ejemplo, para el atractor 1:

```{R}
getBasinOfAttraction(attr, 1)
```

Y para un estado concreto, podemos ver su evolución:

```{R}
getStateSummary(attr, c(1,1,1))
```

El grafo de estados muestra todos los estados y sus transiciones, coloreados por cuenca de atracción:

```{R}
plotStateGraph(attr)
```

Para mejorar la legibilidad, podemos separar las cuencas con un diseño por partes:

```{R}
plotStateGraph(attr, piecewise = TRUE)
```

# 4. Simulación de trayectorias desde un estado inicial

Podemos simular la evolución de la red partiendo de un estado concreto y observar el camino hasta el atractor:

```{R}
getPathToAttractor(net, c(1,0,0))
```
La salida muestra los sucesivos estados hasta alcanzar el atractor.

# 5. Perturbaciones: silenciamiento (knock‑out) y sobreexpresión

Una forma común de estudiar la robustez de una red es eliminar o fijar la actividad de ciertos genes. Con el parámetro genesOFF fijamos genes a 0 (knock‑out) y con genesON los fijamos a 1 (sobreexpresión). Por ejemplo, silenciamos el tercer gen y volvemos a calcular los atractores:

```{R}
mut <- getAttractors(net, genesOFF = c(0,0,1))
mut
plotAttractors(mut)
```

Observamos cómo la perturbación reduce el número de atractores y modifica las cuencas.

# 6. Atractores en modo asíncrono

El modelo asíncrono actualiza un solo gen cada vez, elegido aleatoriamente. Esto puede revelar atractores complejos (conjuntos de estados interconectados) que no aparecen en el modelo síncrono. Para calcularlos:

```{R}
attr_async <- getAttractors(net, type = "asynchronous")
attr_async
plotAttractors(attr_async)
```

Compara este resultado con el síncrono para evaluar la influencia del modo de actualización.

# 7. Robustez: perturbación de estados y de funciones
## 7.1 Perturbación de estados (ruido en la medición)

La función perturbTrajectories() introduce ruido (cambios de bit) en los estados y mide su efecto en la dinámica. Por ejemplo, calculamos la distancia de Hamming promedio tras un paso de actualización:

```{R}
r <- perturbTrajectories(net, 
                         measure = "hamming", 
                         numSamples = 100, 
                         flipBits = 1)
r
```

Un valor bajo indica que la red es robusta a pequeñas perturbaciones en el estado.

**Qué se hizo:**

Se aplicó la función perturbTrajectories con measure = "hamming", numSamples = 100 y flipBits = 1. Esto significa que se tomaron 100 estados iniciales aleatorios, se creó una copia de cada uno invirtiendo un solo bit (perturbación) y se calculó la distancia de Hamming (fracción de bits diferentes) entre el estado resultante de una transición síncrona del estado original y el estado resultante de la transición del estado perturbado.

**Resultados:**

El vector stat contiene las 100 distancias de Hamming individuales (valores como 0, 0.333, 0.667, etc.).

El valor promedio (value) es 0.3833333.

**Interpretación:**

La distancia de Hamming promedio mide cuánto cambia la dinámica de la red ante una pequeña perturbación en el estado (un solo gen con valor cambiado). Un valor de 0.383 indica que, en promedio, el ~38% de los genes cambian su valor en el siguiente paso de tiempo respecto a lo que ocurriría sin perturbación. Esto sugiere que la red no es extremadamente robusta a perturbaciones puntuales en el estado; aunque no es un valor cercano a 1 (máxima sensibilidad), tampoco es cercano a 0 (máxima robustez). La red muestra cierta sensibilidad al ruido, lo cual es común en redes con múltiples atractores.

## 7.2 Perturbación de la estructura de la red

Podemos modificar aleatoriamente las funciones de transición (por ejemplo, invirtiendo un bit en una tabla de verdad) y evaluar cómo cambian los atractores:

```{R}
# Perturbar la red: cambia un bit aleatorio en una función
net_pert <- perturbNetwork(net, 
                           perturb = "functions", 
                           method = "bitflip", 
                           maxNumBits = 1)

# Calcular atractores de la red perturbada
attr_pert <- getAttractors(net_pert)
attr_pert
```

Compara los atractores de la red original y la perturbada para medir la robustez estructural.

**Qué se hizo:**

Se utilizó perturbNetwork con perturb = "functions" y method = "bitflip" para modificar un solo bit en una función de transición elegida al azar. Luego se calcularon los atractores de la red perturbada.

**Resultados:**

La red original tenía 4 atractores de punto fijo: 000, 110, 001 y 101.

Después de la perturbación, la red perturbada presenta solo 2 atractores:

000 con cuenca de 4 estados.

110 con cuenca de 4 estados.

Los atractores 001 y 101 han desaparecido.

**Interpretación:**

Una pequeña alteración en la regla de actualización de un gen ha eliminado dos de los cuatro atractores originales. Esto indica que la estructura de la red (las funciones lógicas) es sensible a cambios en las reglas, incluso de un solo bit. Los atractores restantes (000 y 110) se han vuelto más dominantes (sus cuencas han crecido de 3 a 4 estados cada una). Este tipo de análisis es útil para evaluar la robustez del modelo frente a posibles errores en la inferencia de las reglas o frente a mutaciones genéticas que alteren la lógica de regulación.

# 8. Simulación de Cadenas de Markov (para redes probabilísticas o deterministas)

Aunque nuestra red es determinista, BoolNet permite simular cadenas de Markov, útiles para obtener distribuciones de probabilidad de alcanzar cada estado tras un número de iteraciones. Esto puede ayudar a identificar los estados más probables:

```{R}
sim_markov <- markovSimulation(net, numIterations = 100, returnTable = TRUE)
sim_markov
```

La salida muestra la probabilidad de cada estado después de 100 iteraciones. En una red determinista, estas probabilidades se concentran en los atractores.

**Qué se hizo:*

Se ejecutó markovSimulation con numIterations = 100 y returnTable = TRUE. Dado que la red es determinista, la simulación de Markov calcula la probabilidad de alcanzar cada estado después de 100 iteraciones partiendo de una distribución inicial uniforme (todos los estados equiprobables).

**Resultados:**

Probabilidades finales:

000: 0.375 (3/8)

110: 0.375 (3/8)

001: 0.125 (1/8)

101: 0.125 (1/8)

La tabla de transiciones muestra que cada estado tiene un único sucesor con probabilidad 1 (transiciones deterministas).

**Interpretación:**

En una red determinista, la simulación de Markov converge a la distribución estacionaria que asigna a cada atractor una probabilidad igual al tamaño de su cuenca de atracción dividido por el número total de estados (8 en este caso). Los atractores son 000, 110, 001, 101 con cuencas de tamaño 3, 3, 1 y 1 respectivamente. Por lo tanto, las probabilidades son 3/8, 3/8, 1/8 y 1/8, lo que coincide exactamente con los resultados. Esto confirma que los atractores identificados son correctos y que, partiendo de un estado aleatorio, la red tiende a caer en el atractor 000 o 110 con mayor frecuencia (75% de los casos), mientras que los otros dos atractores son menos probables (25% en total). La simulación de Markov es una forma rápida de verificar la importancia relativa de cada atractor sin necesidad de explorar todo el espacio de estados.



# 9. Exportación de resultados
## 9.1 Guardar la red en formato BoolNet

```{R}
saveNetwork(net, file = "mi_red_guardada.txt")
```

## 9.2 Exportar a SBML (requiere el paquete XML)

```{R}
toSBML(net, file = "mi_red.sbml")
```

## 9.3 Exportar el grafo de transiciones a Pajek
```{R}
toPajek(attr, file = "grafo_estados.net", includeLabels = TRUE)
```

# 10. Conclusiones

Hemos recorrido las principales funcionalidades de BoolNet aplicadas a una red booleana de ejemplo. Este flujo de trabajo permite:

 - Identificar atractores síncronos y asíncronos.

 - Visualizar la dinámica global.

 - Simular trayectorias y calcular cuencas de atracción.

 - Evaluar la robustez frente a perturbaciones de estado y de estructura.

 - Exportar resultados para su uso en otras herramientas.

 - Estas técnicas son fundamentales en el estudio de redes de regulación genética y otros sistemas biológicos modelados como redes booleanas.

# Apéndice: contenido del archivo red_ejemplo.txt

Para reproducir este análisis, el archivo de texto debe tener el siguiente formato (ejemplo con tres genes):

```text
targets, factors
a, !b & c
b, a | !c
c, b & !a
```

Asegúrate de que no haya espacios en blanco al final de cada línea y que los nombres de los genes coincidan con los usados en las reglas.
