---
title: "bool_microbiota"
author: "JAGZ"
date: "2026-08-12"
output: html_document
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```

# **1. Introducción**

El artículo original de Adrian y colaboradores (2023) se sumerge en el complejo ecosistema de la microbiota intestinal humana, un conjunto de microorganismos que desempeña un papel fundamental en nuestra salud. Su objetivo principal es desentrañar cómo interactúan diferentes especies bacterianas dentro de este entorno, un aspecto que, a pesar de su importancia, aún no se comprende del todo.

Para ello, los autores centran su estudio en tres microorganismos representativos de los filos dominantes en el intestino: ***Bacteroides thetaiotaomicron***, ***Eubacterium rectale*** y ***Methanobrevibacter smithii***. La elección no es casual, ya que estas especies están interconectadas en una red metabólica que culmina en la producción de butirato. El butirato es un ácido graso de cadena corta de gran interés por sus beneficios para la salud, ya que ayuda a mantener la barrera intestinal y tiene efectos positivos en el metabolismo energético.

La investigación parte de la hipótesis de que, mediante un enfoque computacional, es posible capturar la dinámica de las interacciones entre estas especies, así como su competencia por los nutrientes. El equipo de investigación busca ir más allá de las técnicas de análisis genético convencionales, que ofrecen una "foto fija" de la composición microbiana pero no explican cómo se relacionan los microorganismos entre sí o con su hospedador. Su intención es construir un modelo que sirva como una "simulación" de estas interacciones, permitiendo formular y poner a prueba hipótesis sobre los mecanismos que gobiernan el ecosistema intestinal.

Con este modelo, los autores pretenden comprender mejor las reglas de convivencia entre las bacterias: cómo compiten por el sustrato, cómo algunos productos de desecho de una especie se convierten en el alimento de otra, y cómo estas relaciones de cooperación y competencia afectan a la producción final de butirato. Al simular diferentes escenarios, como la eliminación o el aumento de una de las especies, el modelo permite explorar preguntas como: ¿qué ocurre con la producción de butirato si desaparece ***B. thetaiotaomicron***? ¿Cómo afecta el exceso de metanógenos al equilibrio del sistema?

 - El flujo de trabajo incluye:

 - Carga y visualización de la red.

 - Cálculo de atractores síncronos y asíncronos.

 - Análisis de cuencas de atracción.

 - Simulación de trayectorias.

 - Perturbaciones genéticas (knock‑out y sobreexpresión).

 - Análisis de robustez (perturbación de estados y de funciones).

 - Simulación de cadena de Markov.

 - Exportación de resultados.

# 1. Preparación del entorno y carga de la red

Cargamos la librería BoolNet y creamos el archivo de texto con las reglas de la red. El archivo se escribirá automáticamente en el directorio de trabajo.

```{r}
# Cargar librería
library(BoolNet)

# Definir el contenido del archivo de red
network_text <- "
targets, factors
B, p
E, a | (!B & p)
M, a | h
a, (B & p) & !E & !M
h, ((E & a) | (B & p)) & !M
p, !(B | E) & !a & !h
"

# Escribir el archivo en el directorio actual
cat(network_text, file = "red_microbiota.txt", sep = "\n")

# Cargar la red
net <- loadNetwork("red_microbiota.txt")
net
```

La salida muestra los 6 genes y sus funciones de transición.

**Red booleana:** Se definen variables booleanas para cada especie y metabolito, y se escriben funciones lógicas que representan las interacciones cualitativas (activación/inhibición). Esto es análogo a definir las ecuaciones diferenciales, pero en lugar de tasas continuas se usan valores binarios.

**Correlación:** La carga de la red es el primer paso para traducir el conocimiento biológico (interacciones) a un modelo computacional, similar a la construcción del modelo ODE.

# 2. Visualización del grafo de cableado
Las flechas indican qué genes influyen directamente en la regla de actualización de cada gen.

```{r}
plotNetworkWiring(net)
```
**Interpretación:**

p influye sobre B, E, a y h.

B influye sobre E, a y h.

E influye sobre a, h y p.

M influye sobre a y h.

a influye sobre E y M.

h influye sobre M.

# 3. Identificación de atractores síncronos

Calculamos todos los atractores en modo síncrono (actualización simultánea de todos los genes).

```{r}
attr <- getAttractors(net)
attr
```

El objeto attr contiene la lista de atractores. Mostramos un resumen con el tipo (punto fijo o ciclo) y el número de estados de cada uno.

**ODEs:** El modelo ODE se resuelve numéricamente y muestra oscilaciones periódicas (Figs. 2‑5) y puntos fijos. Se observa que las especies coexisten en un ciclo límite.

**Red booleana:** Se encuentra un atractor cíclico de 4 estados, que representa la oscilación cualitativa. Los estados del ciclo (M, p, B+E+p, B+h) corresponden a las fases de la oscilación: M activo, luego entrada de polisacáridos, luego B y E activos, luego B y gases.

**Correlación:** El ciclo booleano es el análogo cualitativo del ciclo límite del ODE. La existencia de un único atractor cíclico sugiere que la red tiende a oscilar, similar a la convergencia a la oscilación en el ODE.

Para visualizar los atractores como mapa de calor (verde = activo, rojo = inactivo):

```{r}
plotAttractors(attr)
```

Podemos listar los genes activos en cada estado de los atractores:

```{r}
print(attr, activeOnly = TRUE)
```

**Observación:** Si la red tiene al menos un ciclo, este representará la dinámica oscilatoria análoga a las soluciones periódicas del modelo ODE. Los puntos fijos corresponden a estados estacionarios.

# 4. Tabla de transición y cuencas de atracción

La tabla de transición completa asigna a cada uno de los 2⁶ = 64 estados su siguiente estado, el atractor al que pertenece y el número de pasos para alcanzarlo.

```{r}
tt <- getTransitionTable(attr)
head(tt)
```

**ODEs:** No se calculan cuencas de atracción explícitamente, pero el modelo ODE converge a la oscilación desde diferentes condiciones iniciales (implícitamente, la cuenca es grande).

**Red booleana:** La cuenca del ciclo tiene 14 estados (de 64), lo que indica que desde muchos estados iniciales el sistema llega al ciclo. Esto es análogo a la estabilidad de la oscilación en el ODE.

**Correlación:** La cuenca de atracción en la red booleana refleja la región de convergencia del modelo ODE.

Podemos obtener el tamaño de la cuenca de cada atractor:

```{r}
# Calcular tamaños de cuenca
basin_sizes <- sapply(attr$attractors, function(x) length(x$basin))
names(basin_sizes) <- paste("Atractor", 1:length(attr$attractors))
basin_sizes
```

Para extraer los estados que confluyen a un atractor concreto, usamos getBasinOfAttraction(). Como no sabemos de antemano el número de atractores, lo hacemos de forma dinámica:

```{r}
# Número total de atractores
num_attr <- length(attr$attractors)
cat("Número total de atractores:", num_attr, "\n")

# Recorremos cada atractor para mostrar su tipo y longitud
for (i in 1:num_attr) {
  # Número de estados en el atractor
  num_states <- length(attr$attractors[[i]]$involvedStates)
  # Intentamos obtener el tipo (puede llamarse type, kind, etc.)
  tipo <- attr$attractors[[i]]$type  # o $kind, dependiendo de la versión
  if (is.null(tipo)) {
    # Si no existe el campo, lo deducimos de la longitud
    tipo <- if (num_states == 1) "fixed" else "cycle"
  }
  cat("Atractor", i, ":", tipo, "- número de estados:", num_states, "\n")
}

# Buscar el primer atractor que sea un ciclo (basado en longitud > 1)
idx_cycle <- which(sapply(attr$attractors, function(x) length(x$involvedStates) > 1))

if (length(idx_cycle) > 0) {
  cat("\nEl atractor cíclico es el número", idx_cycle[1], "\n")
  basin_cycle <- getBasinOfAttraction(attr, idx_cycle[1])
  cat("Tamaño de la cuenca del ciclo:", length(basin_cycle), "estados\n")
  # Si quieres ver los estados, descomenta:
  # print(basin_cycle)
} else {
  cat("\nNo se encontró ningún atractor cíclico (todos son puntos fijos).\n")
}
```

# 5. Trayectoria desde un estado inicial

```{r}
estado_inicial <- c(0,0,0,0,0,1)  # p=1, todo lo demás 0
getPathToAttractor(net, estado_inicial)
```

**ODEs:** Se simulan las ODE desde condiciones iniciales para mostrar la evolución temporal.

**Red booleana:** Se simula una trayectoria desde un estado con polisacáridos (p=1). La trayectoria muestra la secuencia de estados hasta alcanzar el ciclo.

**Correlación:** La trayectoria booleana es una versión discreta de la simulación temporal del ODE, mostrando cómo el sistema evoluciona hacia la oscilación.

# 6. Perturbaciones (knock‑out y sobreexpresión)

```{r}
# Knock-out de B
mut_B_off <- getAttractors(net, genesOFF = c(1,0,0,0,0,0))
mut_B_off
plotAttractors(mut_B_off)

# Knock-out de E
mut_E_off <- getAttractors(net, genesOFF = c(0,1,0,0,0,0))
mut_E_off

# Sobreexpresión de M
mut_M_on <- getAttractors(net, genesON = c(0,0,1,0,0,0))
mut_M_on
```
**ODEs:** Se menciona que B. thetaiotaomicron es esencial para la producción de acetato y la oscilación. La sobreexpresión de M suprime la producción de butirato y altera la dinámica. El análisis de sensibilidad identifica β y q como parámetros clave.

**Red booleana:**

 - Knock‑out de B: el ciclo persiste (contradice la esencialidad de B en el ODE).

 - Knock‑out de E: similar.

 - Sobreexpresión de M: colapso a punto fijo (consistente).

**Correlación:** La red booleana captura el efecto de M, pero falla en la esencialidad de B. Esto indica que la abstracción booleana simplifica en exceso las dependencias de B, posiblemente porque en el ODE B es necesario para la producción de acetato, mientras que en la red booleana la producción de acetato puede ser suplida por otras vías (aunque en la red no las hay). Esto resalta una limitación de la red booleana y sugiere que se necesita un modelo más detallado para capturar todas las interacciones.

# 7. Modo asíncrono

```{r}
attr_async <- getAttractors(net, type = "asynchronous")
attr_async
plotAttractors(attr_async)
```

# 8. Robustez
## 8.1 Perturbación de estados

```{r}
r_state <- perturbTrajectories(net, measure = "hamming", numSamples = 100, flipBits = 1)
r_state$value
```

**ODEs:** El modelo ODE es determinista y continuo; no hay un modo asíncrono equivalente.

**Red booleana:** El modo asíncrono revela un atractor complejo con 52 estados, indicando que la oscilación es robusta incluso si los genes se actualizan de forma aleatoria.

**Correlación:** La robustez del ciclo en modo asíncrono sugiere que la dinámica oscilatoria es estable, similar a la estabilidad del ciclo límite en el ODE frente a pequeñas perturbaciones..

# 8.2 Perturbación de estructura

```{r}
net_pert <- perturbNetwork(net, perturb = "functions", method = "bitflip", maxNumBits = 1)
attr_pert <- getAttractors(net_pert)
attr_pert
```
**ODEs:** Se realiza un análisis de sensibilidad global (Sobol) para identificar parámetros clave (β, q). La robustez se evalúa en términos de sensibilidad a parámetros.

**Red booleana:**

 - Perturbación de estados: distancia de Hamming promedio 0.158, lo que indica que la red es bastante robusta a cambios en un solo gen.

 - Perturbación de estructura: un solo bitflip en una función puede eliminar el ciclo y llevar a un punto fijo, lo que indica que la estructura lógica es sensible.

**Correlación:**La robustez a estados en la red booleana es análoga a la insensibilidad del ODE a pequeñas variaciones en las condiciones iniciales. La sensibilidad estructural se asemeja a la sensibilidad a parámetros en el ODE: cambios en los parámetros pueden alterar la dinámica. Esto refuerza la idea de que el modelo es sensible a la forma en que se definen las interacciones.


# 9. Cadena de Markov

```{r}
sim_markov <- markovSimulation(net, numIterations = 100, returnTable = TRUE)
head(sim_markov$table)
```
**Red booleana:** La simulación de Markov muestra que el ciclo es el atractor más probable (probabilidad 1 en la distribución estacionaria, ya que la red es determinista y el ciclo es el único atractor).

**Correlación:** La cadena de Markov confirma que el ciclo es el comportamiento dominante, similar a la convergencia del ODE a la oscilación desde casi cualquier condición inicial.


# 10. Exportación

```{r}
saveNetwork(net, file = "mi_red_microbiota.txt")
toSBML(net, file = "mi_red_microbiota.sbml")
toPajek(attr, file = "grafo_estados_microbiota.net", includeLabels = TRUE)
```

# **Conclusiones**

## **Oscilaciones sostenidas (ciclo límite):**

**ODE:** Las soluciones numéricas muestran oscilaciones periódicas regulares en la biomasa de las tres especies y en las concentraciones de metabolitos (Figs. 2‑5 del artículo).

**Booleano:** La red presenta un atractor cíclico de 4 estados (M → p → B+E+p → B+h → M). Este ciclo refleja fielmente la secuencia cualitativa de activación de las especies y producción/consumo de metabolitos, validando la estructura lógica de las interacciones.

## **Coexistencia de especies:**

**ODE:** Las tres especies coexisten a largo plazo en el ciclo límite.

**Booleano:** El ciclo involucra a las tres especies en diferentes fases, demostrando que la estructura booleana permite la coexistencia dinámica.

## **Efecto de la sobreexpresión de M. smithii:**

**ODE:** Un exceso de metanógenos altera la fermentación y suprime la producción de butirato, llevando a un estado estacionario.

**Booleano:** Al fijar M = 1, la red colapsa a un punto fijo (estado estable), reproduciendo cualitativamente el efecto inhibidor de M sobre la oscilación.

## **Robustez a perturbaciones de estado:**

**ODE:** El sistema converge a la oscilación desde diferentes condiciones iniciales.

**Booleano:** La cuenca del ciclo abarca 14 de 64 estados, y la distancia de Hamming promedio (0.158) indica una alta robustez a cambios en un solo gen, similar a la estabilidad del ciclo límite.







