library(BoolNet)

net<-loadNetwork("/Users/usuario/Documents/biologia_de_sistemas_posgrado/Taller_Introducción_Biologia_de_Sistemas_CCM_UNAM/mas_cursos/sysbio_eliza_dominguez/practicas_computacionales/2_Comunidades_ecologicas_con_redes_booleanas_Campbell/comunidades/Red_planta_polinizador.txt")
net
plotNetworkWiring(net)

attr <- getAttractors(net)
attr

plotAttractors(attr)

# esta función de trazado se aplica por separado a cada cuenca de atracción, 
# y las cuencas se dibujan una al lado de la otra.

#plotStateGraph(attr)
plotStateGraph(attr, piecewise=TRUE)

#Para calcular todas las transiciones de estado en un estado hasta alcanzar un atractor, puede llamar a

# configuraciones iniciales
path <- getPathToAttractor(net, c(0,1,1,1,1))
path
# La función getAttractorSequence() puede utilizarse para obtener la secuencia de estados que constituyen 
plotSequence(sequence=path)


path <- getPathToAttractor(net, c(1,1,1,1,0))
path
plotSequence(sequence=path)

# Visualización de una secuencia de estados en la red de la polinizador planta. 
# Las columnas de la tabla representan estados consecutivos de la serie temporal. 
# El último estado(s) es el atractor(s) de estado estacionario de la red.

getAttractorSequence(attr, 2)
plotAttractors(attr, 2)


mut= getAttractors(net, genesOFF=c(1,0,0,1,0))
mut


#att_asymchrom=getAttractors(net, type="asynchronous")
#plotAttractors(att_asymchrom)


