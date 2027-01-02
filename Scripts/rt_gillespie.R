# Script del codigo determinista y Gillespie para el modelo de rafagas transcripcionales. Diego Morales
#------------------------------------------------------------------------------
# Analisis determinista del modelo RT
#------------------------------------------------------------------------------
# librerias utilizadas:
library(tidyverse) # Graficar
library(phaseR) # Plano fase
library(deSolve) # EDOs
library(vegan) # Distancia Hellinger
library(plotly)       # Graficos en 3D
library(randtoolbox)  # Secuencias de Sobol

#------------------------------------------------------------------------------Generacion de secuencias de Sobol
#------------------------------------------------------------------------------
p20 <- 1048576 # la 20va potencia de 2, ya que Sobol funciona mejor con potencias de 2
p10 <- 1024 # potencia de prueba

# Secuencias unitarias de Sobol, entre 0 y 1. Con p19 filas y 5 columnas, que corresponden a las dimensiones, i.e. mis parametros
sobol_rt <- sobol(n = p20, dim = 4, scrambling = 0, seed = 4980)
sobol_rt <- as.matrix(sobol_rt)
colnames(sobol_rt) <- c("a", "b", "d", "m")

# Mis parametros estan en el espacio unitario, ahora las transformare a la escala real, tomando en consideracion que b, k y m estan en escala logaritmica 
# a
a <- 0.25 * sobol_rt[,1]

# b
b <- 10^(log10(0.1) + sobol_rt[,2] * (log10(200) - log10(0.1)))

# d
d <- 10^(log10(0.01) + sobol_rt[,3] * (log10(0.1) - log10(0.01)))

# Parametro fijo
g <- 1

# m
m <- 10^(log10(0.01) + sobol_rt[,4] * (log10(0.1) - log10(0.01)))

# Matriz con los parametros muestreados con Sobol
muestreo_rt <- data.frame(a = a, b = b, d = d, m = m)
head(muestreo_rt)
summary(muestreo_rt)

# Matriz de parametros con algunos en escala logaritmica
l_rt  <- matrix(c(0, 0.25, # Limite Alpha
                  0.1, 200, # Limite Beta
                  0.01, 0.1, # Limite Delta
                  0.01, 0.1 # Limite Mu
), ncol = 2, byrow = TRUE)

# Evaluando la matriz Jacobiana en un amplio rango de valores. El rango de valores es el mismo que en el modelo estocastico
eigen_rt <- list()

 for (i in seq_len(nI)) {
 a <- muestreo_rt[i, 1]
 b <- muestreo_rt[i, 2]
 d <- muestreo_rt[i, 3]
 g <- 1
 m <- muestreo_rt[i, 4]
  
 jaco_rt <- matrix(c(-g, b * (1 - a), 0, - m - d), nrow = 2, byrow = TRUE)
 eigen_rt <- c(eigen_TB, eigen(Jacobian_TB)) 
# Algo que destaca es que siempre el segundo eigenvalor es igual -1
 }

# Clasificando los estados estacionarios, ahora solo puede ser monoestable el modelo, por lo que se esperaria que una gran mayoria fueran atractores
es_g_rt <- vector("character")

 for (i in seq_along(eigen_rt)) {
  for (j in 1:2) {
    if (is.vector(eigen_rt[[i]]) & j == 1 & eigen_rt[[i]][j] < 0 &                 eigen_rt[[i]][j+1] < 0) {
    es_g_rt <- c(es_g_rt, "Atractor") 
    } else if(is.vector(eigen_rt[[i]]) & j == 1 & eigen_rt[[i]][j] > 0 &           eigen_rt[[i]][j+1] > 0) {
    es_g_rt <- c(es_g_rt, "Repulsor")   
    } else if(is.vector(eigen_rt[[i]]) & j == 1 & eigen_rt[[i]][j] *               eigen_rt[[i]][j+1] < 0) {
    es_g_rt <- c(es_g_rt, "Punto silla") 
    } else {
    next }   
  }
 }  

ggpairs(muestreo_rt, columns = 1:4,  # Matriz con todos los parametros
        diag = list(continuous = wrap("barDiag")), # Histogramas en la diagonal
        title = "Modelo de Ráfagas Transcripcionales ", switch = "both") # Cambia de posicion las etiquetas, asi se ve mejor

#------------------------------------------------------------------------------
# Plano fase del modelo rt
#------------------------------------------------------------------------------
# Asigno valores aleatorios a los parametros, en el rango ya definido
ib <- sample(1:p20,1)
a <- muestreo_rt[ib, 1]
b <- muestreo_rt[ib, 2]
d <- muestreo_rt[ib, 3]
g <- 1
m <- muestreo_rt[ib, 4]
# En forma de lista para DeSolve
parms <- list(a = a, b = b, d = d, g = g, m = m)

# Aqui cambie el nombre de las variables x == A; y == S
ode_rt_pp <- function(t,S,parms){
# Parametros    
  a <- parms[1]
  b <- parms[2]
  d <- parms[3]
  g <- parms[4]
  m <- parms[5]
  # Variables  
  A <- S[1]
  S <- S[2]
  # Funcion a evaluar  
  dS <- c(b * (a + (1 - a) * S) - g * A,   m * (1 - S) - d * S)
  list (c(dS))
  }
a_max <- (b/g) * 2  

# Plano fase, xlim viene los limites de A (arbitrario), ylim = limites de S (0,1)
flowField(ode_rt_pp, xlim = c(0, a_max), ylim = c(0, 1), parameters = c(a,b,d,g,m), system = "two.dim", points = 21, col = "gray", arrow.type = "equal", arrow.head = 0.05, frac = 1, add = FALSE, xlab = "A", ylab = "S")

# Tamaño de nullclines y mainfolds
par(lwd = 2)

nullclines(ode_rt_pp, xlim = c(0,a_max), ylim = c(0,1), parameters = c(a,b,d,g,m), points = 101, col = c("blue", "cyan"), add = TRUE, add.legend = FALSE) 

# Comprobacion del plano fase con las nullclines
s_null <- m/(m + d)
a_null <- (b * (a * d + m)) / (g * (m + d)) 

#------------------------------------------------------------------------------
# Validacion de un caso monoestable con simulacion de EDOs
#------------------------------------------------------------------------------
# Condiciones iniciales (sistemas de tres raíces), teniendo 2  condiciones iniciales por raiz, excepto en el primer caso. Las condiciones iniciales son  arbitrarias
r_i <- m/(m + d)
xi <- c(r_i[1]/2, r_i[1], r_i[1]*1.5)

# Parametros para deSolve y tiempo, length.out te divide el tiempo en n cantidades, aqui p.ej. va de 0 a 20 y ese intervalo lo divide simetricamente en 500 partes. Por lo que length(times) =  500
parms <- list(a = a, b = b, d = d, g = g, m = m)
times <- seq(0, 20, 0.1)

# Definimos la función de las EDOs
ode_rt <- function(t, state, parms) {
  with(as.list(c(state, parms)), {# Las funciones son como vienen en el documento de Reporte_Modelos, X1 = A & X2 = S 
    dx1 <- b * (a + (1 - a)*x2)  - g * x1
    dx2 <- m * (1 - x2) - d * x2
    list(c(dx1, dx2))
    })
  }

# Preparamos grafico
plot(NA, xlim = c(0,20), ylim = range(c(xi, r_i)), xlab = "Time", ylab = "Concentration", main = "Simulación de un caso monoestable")

# Simulamos para cada condición inicial
 for(x0_val in xi) {
 y0 <- c(x1 = ((b * (a + (1 - a)) * x0_val)/g), x2 = x0_val)                   # X1 sale de despejar a A en la eq. 1 del reporte modelos, mis ecuaciones que  # siempre uso. X2 solo se iguala a S, pero se pone con otra variable porque en # el codigo S es un vector    
 out <- ode(y = y0, times = times, func = ode_rt, parms = parms)
 lines(out[,"time"], out[,"x2"], lwd = 2)
 }

# Añadimos lineas horizontales en las raíces
abline(h = r_i, lty = 2, col = "red") 

# Guardando datos
saveRDS(muestreo_rt, file = "Data/rt/muestreo_rt.rds")

#------------------------------------------------------------------------------
# Analisis estocastico del modelo RT
#------------------------------------------------------------------------------
# Algoritmo:
# Guardar el resultado de los ciclos for en varias list
igualdad_tb <- c()
f2_tb <- list()
f1_tb <- list()
list_gi_a_tb <- list()
list_gi_a_tb2 <- list()
list_gi_s_tb <- list()
list_gi_s_tb2 <- list()
vector_igual_tb <- c()

# Vectores de caracteres para saber si se empienza desde el minimo "min" o el maximo "max" ya sea para A o S. Igual variable conteo para ir alternando entre min-max (ver mas abajo). Ademas, la variable_for2 indica cuantas veces se correra el ciclo for 2 para el mismo set de parametros, alternado entre min y max. Igualmente la variable_for2 indica cuantas veces se correra el ciclo for3 para el mismo valor min o max, alternando entre tiempo 1(t1) y tiempo 2(t2)
minymaxa_tb <- c()
minymaxs_tb <- c()
conteo_tb_for2 <- c(0)
conteo_tb_for3 <- c(0)
variable_for2 <- 1:2
variable_for3 <- 1:2

# Parametro fijo
gamma_tb <- 1
# Numero de semilla
set.seed(73503)

# Cargando la matriz de parametros del modelo rt, todos los casos son monoestables
muestreo_rt <- readRDS("~/Rstudio projects/Tesis_maestria_diegoMM/Data/rt/muestreo_rt.rds")
# Tardaria cerca de un mes en correr todos los casos, por eso solo voy a correr 60 000 caminatas, i.e., 20 000 por cada modelo. Donde para el modelo de rafagas transcripcionales son todos los casos monoestables
rand_mono <- sample(1:nrow(muestreo_rt), 20000, replace = FALSE)
rt_subset <- muestreo_rt[rand_mono,]
saveRDS(rt_subset, file = "Data/rt/rt_subset.rds")
rt_subset <- readRDS("~/Rstudio projects/Tesis_maestria_diegoMM/Data/rt/rt_subset.rds")

# Vector que va a tener los bins, de acuerdo al numero minimo / maximo posible de A
a_rt_max <- round((max(rt_subset$b)) / gamma_tb, 0)
# Poniendo el valor que indicara cuantas veces se corre el ciclo for1 sin contar las iteraciones debidas al ciclo for2
variablefor <- 1:nrow(rt_subset)
sum_a <- c()
sum_s <- c()
s_h_b <- 0
suma_revision_a <- c()
suma_revision_s <- c()

#------------------------------------------------------------------------------# IMPORTANTE!!!!
# ME FALTA REVISAR TODO EL CODIGO DE ABAJO Y HACER UNA PRUEBA DE 100 CAMINATAS ANTES DE CORRER LAS 20 000, PERO MAS IMPORTANTE VOY A IR AL LIIGH Y DEJAR MI COMPUTADORA AHI, YA SE POR QUE
#------------------------------------------------------------------------------

# Inicia el ciclo for 1, para dar n corridas iguales a la longitud de la variablefor. Otra diferencia es que ahora no comparare t1 y t2 para saber si se llego a la distribucion estacionaria, sino el numero de eventos, e.g comparar la distribucion cuando se llegue a 10 000 eventos Vs cuando se llegue a 12 000 eventos    
 for (a in seq_along(variablefor)) {
   if (a==50 | a==100 | a==200 | a==500 | a==1000 | a==2000 | a==4000|            a==6000 | a==8000 | a==10000 | a==13000 | a==16000 | a==19000 | a==19500) {
   print(a)
   }  
  
# Empienza el ciclo for 2, que hara que para el mismo set de parametros se grafique dos veces, una para Amin/Smin y otra para Amax/Smax. Esto con el fin de encontrar la distribucion estacionaria mas rapido             
  for (d in seq_along(variable_for2)) {
# Variable que se utilizara para poner el numero total de ciclos(X) e.g. X = for1 * for2
    conteo_tb_for2 <- conteo_tb_for2 + 1
#  S puede tener como valores solo O y 1    
    if (d == 1) 
    {a_tb <- round((alpha_tb * beta_tb)/gamma_tb, 0)
    minymaxa_tb[conteo_tb_for2] <- "min"
    s_tb <- 0
    minymaxs_tb[conteo_tb_for2] <- "min"
    } else {
    a_tb <- round((beta_tb/gamma_tb), 0)
    minymaxa_tb[conteo_tb_for2] <- "max"
    s_tb <- 1
    minymaxs_tb[conteo_tb_for2] <- "max"}
    
# Ciclo for3 para que tanto el valor min y max de A/S se grafique 2 veces una en x1 y otra en x2, siendo x2 > x1. xi es el # de eventos (arbitrariamente) para decir que se llego a la distribucion estacionaria. Este valor se podra ajustar de acuerdo a lo que se observe. Por lo que se correra 4 veces para los mismos parametros.Se comparara la distribucion x1 y x2 de min buscando que sean lo suficientemente parecidas, para decir que se alcanzo la distribucion estacionaria. Lo mismo para max  
    
# Como mi algoritmo tarda mucho, tendre que optimizarlo de modo que para x2 (1200) no tenga que correr desde el inicio, sino que tome los primeros 1000 valores de x1, parta de ahi y corra solo x = 200 para llegar a x2. LO HARE DESPUES CUANDO TENGA EL CODIGO FUNCIONAL
    
# Ciclo for3    
    for (e in seq_along(variable_for2)) {
# Similar a la otra variable conteo, me dira el numero total de ciclos. Si corro con 10 sets de parametros distintos en total sera: 10(for1) * 2(for2) * 2(for3) = 40 ciclos     
      conteo_tb_for3 <- conteo_tb_for3 + 1
      c_g <- c(0)
      
# Definir tiempo inicial (tn = 0) de las reacciones, cambiar este valor con un if...else de modo que para x2 no empienzes desde 0 sino desde el valor ultimo de x1, valor que te dio la primera vez que corriste el ciclo for3
      tn <- 0
      
# if else para correr la mitad de los casos,e.g., en x_max_tb = 1000 y la otra mitad en 1200. Que corresponderia respectivamente a x1 y x2
      if (e == 1) {x_max_tb <- 270000
      } else {x_max_tb <- 300000}
      
# El # de reacciones (Ri) son 4: R1 (S → A), R2 (A → Ø), R3(A → S) R4 (S → Ø) Cada una da una ganancia / perdida de una molecula 
# Expandiendo el modelo incorporando los parametros del mismo, a traves de la propensidad asociada a cada ecuacion
#  R1: beta * (alpha + (1 - alpha) * S)             [sintesis de A]
#  R2: gamma * A                                    [Dilucion de A]
#  R3: mu * (1 - S)                                 [Sintesis de S]
#  R4: delta * S                             [Disociacion de X a P]
   vector_a_gi_tb <- vector(mode = "integer", length = a_tb_max+100)
   vector_s_gi_tb <- vector(mode = "integer", length = 2)
      
# Inicio del ciclo while interno
# Para cada paso de la caminata de Gillespie:
# Calcular cada propensidad (ai) de cada Ri con la formula = C * Xi, donde C representa la ecuacion diferencial, con sus parametros asociados a cada reaccion y Xi las variables de la ecuacion
      
    while (c_g < x_max_tb) {
# Calculando las ai propensidades; Aqui supongo que los parametros ya los eleve a la potencia 10, para quitar la escala logaritmica
    a1_tb <- beta_tb * (alpha_tb + (1 - alpha_tb) * s_tb)
    a2_tb <- gamma_tb * a_tb
    a3_tb <- mu_tb * (1 - s_tb)
    a4_tb <- delta_tb * s_tb
        
# Calcular la propensidad total (at); at =  ∑ ai
    at_tb <- sum(a1_tb, a2_tb, a3_tb, a4_tb)
        
# Elegir 2 números aleatorios entre 0 y 1 (alea1 y alea2), de una distribucion uniforme
    alea1_tb <- runif(1, min = 0, max = 1)
    alea2_tb <- runif(1, min = 0, max = 1)
        
# Encontrar tau; tau = 1/at * ln(1/alea1). Tau nos dira cuando sera la siguiente reaccion. log(x) indica logaritmo natural y no log10
    tau_tb <- (1/at_tb) * log(1/alea1_tb)
# Encontrar la reacción que ocurrirá. Esto hallando el numero mas pequeño q tal que se cumpla esto Σ ai >= at * alea2, es decir sumar cada ai desde la primera hasta que sea mayor que el lado derecho(propensidad total * alea2) Donde caiga sera la reaccion que se llevara a cabo. Como A es el gen regulado, no se consume para producir S. Igualmente S no se consume para producir A
# Al mismo tiempo sumo las diferencias entre tn - tm, i.e., el tiempo que paso el sistema en el estado N antes de pasar al estado N + 1, a los bins correspondientes dependiendo de si ocurrio una suma o resta de A/S. P.ej. si el sistema empienza con A = 0, S = 0 y con t0, cuando se de un paso en la caminata de Gillespie en el tiempo t1 = t0 + tau, el sistema se actualiza a A = 1, S = 0 | A = 0, S = 1,  i.e., no pueden ocurrir dos reacciones al mismo tiempo Si paso la sintesis de una molecula de A: A = 1, S = 0, entonces tomo la diferencia t1 - t0 y la asigna al bin correspondiente, en este caso el sistema permanecio con A = 0 hasta el tiempo t1, por lo que la diferencia t1 - t0 se asigna al bin 0 del vector_a_gi (primer elemento). Cuando hay una sintesis de una molecula el valor de a_pf es igual al # de bin que se le asignara la diferencia. Si hay una degradacion entonces el # de bin = a_pf + 2. Lo mismo para S. Al final obtengo la sumatoria de las diferencias tn - (tn-1) para cada bin de A y S. tn es el tiempo actual y tm el tiempo previo a que se sumara tau      
        
       if (a1_tb >= alea2_tb * at_tb) {# +1A
       a_tb <- a_tb + 1
       que_reaccion <- "+a"
       c_g <- c_g + 1
       } else if (a1_tb + a2_tb >= alea2_tb * at_tb) {# -1A
       a_tb <- a_tb - 1
       que_reaccion <- "-a"
       c_g <- c_g + 1 
       a_tb_b <- a_tb + 2
       } else if (a1_tb + a2_tb + a3_tb >= alea2_tb * at_tb) {# +S
       s_tb <- s_tb + 1
       que_reaccion <- "+s"
       c_g <- c_g + 1
       } else {# Degradacion de S 
       s_tb <- s_tb - 1
       que_reaccion <- "+s"
       c_g <- c_g + 1 
       s_tb_b <- s_tb + 2
       }
        
     tau_tb <- (1/at_tb) * log(1/alea1_tb) 
     tn <- tn + tau_tb
        
       if(que_reaccion == "+a") {# Sintesis de A
       vector_a_gi_tb[a_tb] <- vector_a_gi_tb[a_tb] + tau_tb  
       vector_s_gi_tb[s_tb + 1] <- vector_s_gi_tb[s_tb + 1] + tau_tb
       } else if (que_reaccion == "-a") {# Degradacion de A
       vector_a_gi_tb[a_tb_b] <- vector_a_gi_tb[a_tb_b] + tau_tb  
       vector_s_gi_tb[s_tb + 1] <- vector_s_gi_tb[s_tb + 1] + tau_tb
       } else if (que_reaccion == "+s") {# Sintesis de S
       vector_a_gi_tb[a_tb + 1] <- vector_a_gi_tb[a_tb + 1] + tau_tb
       vector_s_gi_tb[s_tb] <- vector_s_gi_tb[s_tb] + tau_tb  
       } else {# Degradacion de S
       vector_a_gi_tb[a_tb + 1] <- vector_a_gi_tb[a_tb + 1] + tau_tb
       vector_s_gi_tb[s_tb_b] <- vector_s_gi_tb[s_tb_b] + tau_tb  
       }         
      } # END while 
      
# Normalizo los valores S y A, para poder despues comparar
    suma_a <- sum(vector_a_gi_tb)
    vector_a_gi_tb <- vector_a_gi_tb/suma_a
    suma_s <- sum(vector_s_gi_tb)
    vector_s_gi_tb <- vector_s_gi_tb/suma_s
      
    list_gi_a_tb[[conteo_tb_for3]] <- vector_a_gi_tb       
    list_gi_s_tb[[conteo_tb_for3]] <- vector_s_gi_tb
    } # END for3
    
# Ya tengo x1 y x2, ahora comparo si las distribuciones cambian. Si x1 == x2 guardo las cadenas (se llego a la distribucion estacionaria), si x1 != x2 ahora corro en x3 y comparo ¿x2 == x3? Sigo un proceso similar hasta llegar a que xn == xn+1 o hasta llegar a un limite de pasos (para evitar que el codigo tarde mucho en un caso)
# Primero saco la sumatoria de las diferencias tanto para el vector A como para S, entre x1 y x2 para cada bin. Si esta sumatoria no sobrepasan cierto valor dire que las distribuciones son semejantes 
  resta_gi_a_tb <- c()
  resta_gi_s_tb <- c()
    
    for (f in seq_along(list_gi_a_tb[[1]])) {
    resta_gi_a_tb[f] <- abs(list_gi_a_tb[[conteo_tb_for3-1]][[f]] -                list_gi_a_tb[[conteo_tb_for3]][[f]])}
    
     for (h in seq_along(list_gi_s_tb[[1]])) {
     resta_gi_s_tb[h] <- abs(list_gi_s_tb[[conteo_tb_for3-1]][[h]] -                list_gi_s_tb[[conteo_tb_for3]][[h]]) }
# Sumatoria
    sum_a <- sum(resta_gi_a_tb)
    sum_s <- sum(resta_gi_s_tb)
    suma_revision_a <- c(suma_revision_a, sum_a)
    suma_revision_s <- c(suma_revision_s, sum_s)
    
      if(sum_a < 0.3 & sum_s < 0.3) {
      igual <- "OK"   
      vector_igual_tb <- c(vector_igual_tb, igual)
      } else{
      igual <- "NO"
      vector_igual_tb <- c(vector_igual_tb, igual)
      }           
# Codigo para comparar distribuciones, lo que me indicaria que se llego a la distribuccion estacionaria
    
   } # END for2
  
   if(vector_igual_tb[conteo_tb_for2-1]=="OK" & vector_igual_tb[conteo_tb_for2]    =="OK") {
   list_gi_a_tb2[[conteo_tb_for3-3]] <- list_gi_a_tb[[conteo_tb_for3-3]] 
   list_gi_a_tb2[[conteo_tb_for3-2]] <- list_gi_a_tb[[conteo_tb_for3-2]] 
   list_gi_a_tb2[[conteo_tb_for3-1]] <- list_gi_a_tb[[conteo_tb_for3-1]] 
   list_gi_a_tb2[[conteo_tb_for3]] <- list_gi_a_tb[[conteo_tb_for3]]
    
   list_gi_s_tb2[[conteo_tb_for3-3]] <- list_gi_s_tb[[conteo_tb_for3-3]] 
   list_gi_s_tb2[[conteo_tb_for3-2]] <- list_gi_s_tb[[conteo_tb_for3-2]] 
   list_gi_s_tb2[[conteo_tb_for3-1]] <- list_gi_s_tb[[conteo_tb_for3-1]] 
  list_gi_s_tb2[[conteo_tb_for3]] <- list_gi_s_tb[[conteo_tb_for3]]
  }
  
 } # END for1

# No se llego a una distribucion estacionaria, al comparar t1 y t2. Me indica el numero de corrida donde paso esto
indice_h <- which(vector_igual=="NO")
max(suma_revision_a)

# Poniendo nombres a mi lista
# Tengo que volver a mi lista_gi_a_h2 igual a mi list_gi_s_h en longitud
va <- max(seq_along(list_gi_a_h))
name1 <- rep("H", times = va)
name2 <- rep(c("Mon","Bis"), each = va/2)
set_name <- rep(1:(va/4), each = 4)
name3 <- rep(c("Min", "Max"), each = 2, times = va/4)
name4 <- rep(c("t1", "t2"), times = va/2)
nombre <- c()

 for (i in 1:80000) {
 nombre[i] <- paste0(name1[i],"_",name2[i],"_",set_name[i],"_",name3[i],"_",    name4[i])
 }

names(list_gi_a_h) <- nombre
names(list_gi_s_h) <- nombre
names(list_gi_a_h2) <- nombre
names(list_gi_s_h2) <- nombre

# Guardando mi lista con todas mis caminatas, ya sea que alcanzaron la distribucion estacionaria o no
saveRDS(list_gi_a_h, file = "Data/h/list_gi_a_h.rds")
saveRDS(list_gi_s_h, file = "Data/h/list_gi_s_h.rds")
saveRDS(vector_igual, file = "Data/h/vector_igual_h.rds")
saveRDS(suma_revision_a, file = "Data/h/suma_revision_a.rds")
saveRDS(suma_revision_s, file = "Data/h/suma_revision_s.rds")

# Eliminando los elementos vacios de las listas, i.e., las caminatas que no llegaron a la distribucion estacionaria
list_gi_a_h2 <- Filter(Negate(is.null), list_gi_a_h2)
list_gi_s_h2 <- Filter(Negate(is.null), list_gi_s_h2)

# Guardo los casos donde se llego a la distribucion estacionaria
saveRDS(list_gi_a_h2, file = "Data/h/list_gi_a_h2.rds")
saveRDS(list_gi_s_h2, file = "Data/h/list_gi_s_h2.rds")

#------------------------------------------------------------------------------A
#------------------------------------------------------------------------------
# Poniendo los resultados como una matriz
va2 <- max(seq_along(list_gi_a_h2))
matriz_a_h <- matrix(ncol = va2, nrow = length(list_gi_a_h2[[1]]))
colnames(matriz_a_h) <- names(list_gi_a_h2)
rownames(matriz_a_h) <- c(0:299)

# Pasando todo a una matriz
for (f in seq_along(list_gi_a_h2)) {
  matriz_a_h[,f] <- list_gi_a_h2[[f]]   
} 
matriz_a_h <- as.data.frame(matriz_a_h)

# Me quedo solo con las columnas t2
matriz_a_h <- matriz_a_h %>% select(contains("t2"))

# Pero solo aplicare la distancia de Hellinger, si las caminatas son Min y Max para el mismo conjunto de parametros, esto se cumple si Min y Max siempre se alternan
ab <- colnames(matriz_a_h)
# Extraer Min o Max de cada elemento
tipo <- sub(".*_(Min|Max)_.*", "\\1", ab)
# Comprobar que todos alternan, si da TRUE todos los elementos alternan
resultado <- all(tipo[-1] != tipo[-length(tipo)])

# Hago la distancia de Hellinger para comparar los valores entre min_t2 y max_t2, esto a sugerencia de Moises que cuestiono si no fabrico bimodalidad al juntar dos graficas unimodales. Las columnas ya suman 1, asi que puedo aplicar la distancia directamente. Solo me quedare con las caminatas que no den, e.g. un valor de Hellinger de 0 (lo que significa que no comparten regiones en comun y son dos distribuciones unimodales). 
# Distancia de Hellinger
hellinger <- function(p, q) {
  sqrt(sum((sqrt(p) - sqrt(q))^2)) / sqrt(2)
}

# Sacando la distancia de Hellinger por pares de matriz_a_h, i.e., entre las caminatas min y max del mismo set de parametros
matriz_a_h <- as.data.frame(matriz_a_h)
matriz_a_h2 <- matriz_a_h
long <- ncol(matriz_a_h2)/2
helli_v <- c()

for (i in 1:long) {
  pares <- matriz_a_h2[,1:2]
  indicesf <- c()
  # Elimino los ceros que pone mi algoritmo  
  for (i in 1:ncol(pares)) {
    col <- pares[,i]
    indices <- which(col != 0)
    ultimo_indice <- tail(indices, 1)
    ultimo_valor <- col[ultimo_indice]
    indicesf <- c(indicesf, ultimo_indice)
  }
  # Corto el dataset en el renglon que me de la siguiente linea menos 1
  corte <- max(indicesf)-1
  pares <- pares[1:corte,]
  # Calculo la distancia de Hellinger   
  par1 <- pares[,1]
  par2 <- pares[,2]
  helli <- hellinger(par1,par2)
  helli_v <- c(helli_v, helli)
  # Quitando las dos primeras columnas para que se recorran las comparaciones
  matriz_a_h2 <- matriz_a_h2[,-c(1,2)]
}

# Escogi el criterio de que solo se eliminaran las caminatas cuya distancia de Hellinger es mayor a 0.25
indice_h_h <- which(helli_v >= 0.25)
# Ninguna distancia fue mayor a 0.25
# Solo multiplico indice_h_h * 2 y obtengo la columna Max_t2, para Min_t2 solo resto 1 a indice_h_h * 2
plot(matriz_a_h[,9], type = "l", col = "red", xlab = "Bin", ylab = "A")
lines(matriz_a_h[,10],type = "l", col = "blue")

# Calculo la media entre Min y Max para cada set de parametros solo para los casos donde el comportamiento en el valor min fue similar en el max (helli menor a 0.25). Por lo que de 4 corridas para un mismo set de parametros, solo conservo 1
matriz_a_h_f <- matrix(data = NA,nrow = nrow(matriz_a_h), ncol = (max(seq_along(matriz_a_h)))/2)
ab <- 1:nrow(matriz_a_h)
matriz_a_h2 <- matriz_a_h

for (j in seq_along(matriz_a_h_f)) {
  for (i in seq_along(ab)) {
    matriz_a_h_f[i,j] <- (matriz_a_h2[i,1] + matriz_a_h2[i,2])/2
  }
  matriz_a_h2 <- matriz_a_h2[,-c(1,2)] 
}
matriz_a_h_f <- as.data.frame(matriz_a_h_f)

# Saco cuantas columnas de matriz_a_rp son monoestables o biestables
n_mon <- sum(grepl("Mon", names(matriz_a_h), ignore.case = TRUE))
n_bis <- sum(grepl("Bis", names(matriz_a_h), ignore.case = TRUE))
# Como matriz_a_h_f tiene la mitad de columnas, solo divido este numero por 2 y obtengo cuantas columnas son monoestables o biestables
n_mon2 <- n_mon/2
n_bis2 <- n_bis/2
modelo1 <- ncol(matriz_a_h_f)
modelo <- rep("H", modelo1)
mon_cases <- rep("Mon", n_mon2)
bis_cases <- rep("Bis", n_bis2)
names_h <- c(mon_cases,bis_cases)
numero_c <- 1:ncol(matriz_a_h_f)
names_h_f <- c()

for (i in seq_along(numero_c)) {
  names_h_f[i] <- paste0(modelo[i],"_",names_h[i],"_",numero_c[i]) 
}

colnames(matriz_a_h_f) <- names_h_f
rownames(matriz_a_h_f) <- 0:299
# Guardando la matriz_a_h
saveRDS(matriz_a_h_f, file = "~/Rstudio projects/Tesis_maestria_diegoMM/Data/h/matriz_a_h_f.rds")

#------------------------------------------------------------------------------S
#------------------------------------------------------------------------------
matriz_s_h <- matrix(ncol = va2, nrow = length(list_gi_s_h2[[1]]))
colnames(matriz_s_h) <- names(list_gi_s_h2)
rownames(matriz_s_h) <- c(0:119)

# Pasando todo a una matriz
for (f in seq_along(list_gi_s_h2)) {
  matriz_s_h[,f] <- list_gi_s_h2[[f]]   
} 
matriz_s_h <- as.data.frame(matriz_s_h)

# Me quedo solo con las columnas t2
matriz_s_h <- matriz_s_h %>% select(contains("t2"))

# Pero solo aplicare la distancia de Hellinger, si las caminatas son Min y Max para el mismo conjunto de parametros, esto se cumple si Min y Max siempre se alternan
ab <- colnames(matriz_s_h)
# Extraer Min o Max de cada elemento
tipo <- sub(".*_(Min|Max)_.*", "\\1", ab)
# Comprobar que todos alternan, si da TRUE todos los elementos alternan
resultado <- all(tipo[-1] != tipo[-length(tipo)])

# Sacando la distancia de Hellinger por pares de matriz_s_h, i.e., entre las caminatas min y max del mismo set de parametros
matriz_s_h2 <- matriz_s_h
long <- ncol(matriz_s_h2)/2
helli_v <- c()

for (i in 1:long) {
  pares <- matriz_s_h2[,1:2]
  indicesf <- c()
  # Elimino los ceros que pone mi algoritmo  
  for (i in 1:ncol(pares)) {
    col <- pares[,i]
    indices <- which(col != 0)
    ultimo_indice <- tail(indices, 1)
    ultimo_valor <- col[ultimo_indice]
    indicesf <- c(indicesf, ultimo_indice)
  }
  # Corto el dataset en el renglon que me de la siguiente linea menos 1
  corte <- max(indicesf)-1
  pares <- pares[1:corte,]
  # Calculo la distancia de Hellinger   
  par1 <- pares[,1]
  par2 <- pares[,2]
  helli <- hellinger(par1,par2)
  helli_v <- c(helli_v, helli)
  # Quitando las dos primeras columnas para que se recorran las comparaciones
  matriz_s_h2 <- matriz_s_h2[,-c(1,2)]
}

# Escogi el criterio de que solo se eliminaran las caminatas cuya distancia de Hellinger es mayor a 0.25
indice_h_h <- which(helli_v >= 0.25)
#------------------------------------------------------------------------------
# TENDRE QUE MODIFICAR ESTO DE ACUERDO A LO QUE ME RESULTE
#------------------------------------------------------------------------------
# Solo multiplico indice_h_h * 2 y obtengo la columna Max_t2, para Min_t2 solo resto 1 a indice_h_h * 2
plot(matriz_s_h[,], type = "l", col = "red", xlab = "Bin", ylab = "S")
lines(matriz_s_h[,],type = "l", col = "blue")
# Quitando los elementos
no1 <- indice_h_h[1]*2
no2 <- no1 - 1
matriz_s_h <- matriz_s_h[,-c(no1,no2)]

# Calculo la media entre Min y Max para cada set de parametros solo para los casos donde el comportamiento en el valor min fue similar en el max (helli menor a 0.25). Por lo que de 4 corridas para un mismo set de parametros, solo conservo
matriz_s_h_f <- matrix(data = NA,nrow = nrow(matriz_s_h), ncol = (max(seq_along(matriz_s_h)))/2)
ab <- 1:nrow(matriz_s_h)
matriz_s_h2 <- matriz_s_h

for (j in seq_along(matriz_s_h_f)) {
  for (i in seq_along(ab)) {
    matriz_s_h_f[i,j] <- (matriz_s_h2[i,1] + matriz_s_h2[i,2])/2
  }
  matriz_s_h2 <- matriz_s_h2[,-c(1,2)] 
}
matriz_s_h_f <- as.data.frame(matriz_s_h_f)

# Saco cuantas columnas de matriz_a_rp son monoestables o biestables
n_mon <- sum(grepl("Mon", names(matriz_s_h), ignore.case = TRUE))
n_bis <- sum(grepl("Bis", names(matriz_s_h), ignore.case = TRUE))
# Como matriz_a_rp_f tiene la mitad de columnas, solo divido este numero por 2 y obtengo cuantas columnas son monoestables o biestables
n_mon2 <- n_mon/2
n_bis2 <- n_bis/2
modelo1 <- ncol(matriz_s_h_f)
modelo <- rep("H", modelo1)
mon_cases <- rep("Mon", n_mon2)
bis_cases <- rep("Bis", n_bis2)
names_h <- c(mon_cases,bis_cases)
numero_c <- 1:ncol(matriz_s_h_f)
names_h_f <- c()

for (i in seq_along(numero_c)) {
  names_h_f[i] <- paste0(modelo[i],"_",names_h[i],"_",numero_c[i]) 
}

colnames(matriz_s_h_f) <- names_h_f
rownames(matriz_s_h_f) <- 0:119
# Guardando la matriz_s_h
saveRDS(matriz_s_h_f, file = "~/Rstudio projects/Tesis_maestria_diegoMM/Data/h/matriz_s_h_f.rds")

plot(list_gi_s_h[[26]], type = "l", col = "red", xlab = "Bin", ylab = "S")
lines(list_gi_s_h[[25]], type = "l", col = "blue")

plot(list_gi_s_h[[27]], type = "l", col = "red", xlab = "Bin", ylab = "S")
lines(list_gi_s_h[[28]], type = "l", col = "blue")

max(suma_revision_a)

