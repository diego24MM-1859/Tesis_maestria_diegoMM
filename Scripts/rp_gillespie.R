# Script del codigo Gillespie para el modelo de Retroalimentacion Positiva     # Diego Morales
# librerias utilizadas:
library(tidyverse) # Para graficar
# Algoritmo:
# Guardar el resultado de los ciclos for en varias list
igualdad_pf <- c()
f2_pf <- list()
f1_pf <- list()
list_gi_a_pf <- list()
list_gi_a_pf2 <- list()
list_gi_s_pf <- list()
list_gi_s_pf2 <- list()
vector_igual_pf <- c()

# Vectores de caracteres para saber si se empienza desde el minimo "min" o el maximo "max" ya sea para A o S. Igual variable conteo para ir alternando entre min-max (ver mas abajo). Ademas, la variable_for2 indica cuantas veces se correra el ciclo for 2 para el mismo set de parametros, alternado entre min y max. Igualmente la variable_for2 indica cuantas veces se correra el ciclo for3 para el mismo valor min o max, alternando entre tiempo 1(t1) y tiempo 2(t2)
minymaxa_pf <- c()
minymaxs_pf <- c()
conteo_pf_for2 <- c(0)
conteo_pf_for3 <- c(0)
variable_for2 <- 1:2
variable_for3 <- 1:2

# Parametro fijo
gamma_pf <- 1

# Numero de semilla
set.seed(73503)

# Cargando la matriz de parametros que utilize para el PCA, esta tiene la mitad de casos monoestables y la mitad biestables
p_rp_pca <- readRDS("~/Rstudio projects/Tesis_maestria_diegoMM/Data/rp/p_rp_pca.rds")
# Dataset con los parametros sin escala logaritmica
p_rp_pca$`β Log10` <- 10^(p_rp_pca$`β Log10`)
p_rp_pca$`K Log10` <- 10^(p_rp_pca$`K Log10`)
p_rp_pca$`μ Log10` <- 10^(p_rp_pca$`μ Log10`)
colnames(p_rp_pca) <- c("Alpha", "Beta", "K", "Mu", "n", "Estabilidad")

# Primero correre los casos biestables y luego los monoestables, para no sobrecargar mi computadora
bis_rp_g <- dplyr::filter(p_rp_pca, Estabilidad == "Biestable")
mono_rp_g <- dplyr::filter(p_rp_pca, Estabilidad == "Monoestable")

# Poniendo el valor que indicara cuantas veces se corre el ciclo for1 sin contar las iteraciones debidas al ciclo for2. Igualmente  para ponerle el nombre a las graficas y guardarlas
variablefor <- 1:nrow(bis_rp_g)
sum_a <- c()
sum_s <- c()
s_pf_b <- 0
gamma_pf <- 1

a_pf_max <- round((max(bis_rp_g$Beta)) / gamma_pf, 0)
s_pf_max <- round((max(bis_rp_g$Mu) * max(bis_rp_g$Beta)) / gamma_pf)

suma_revision_a <- c()
suma_revision_s <- c()

# Antes de comenzar con el ciclo for tengo que correr el script con las funciones comp_cadenas_pf
# Inicia el ciclo for 1, para dar n corridas iguales a la longitud de la variablefor
 for (a in seq_along(variablefor)) {
# Otra diferencia es que ahora no comparare t1 y t2 para saber si se llego a la distribucion estacionaria, sino el numero de eventos, e.g comparar la distribucion cuando se llegue a 10 000 eventos Vs cuando se llegue a 12 000 eventos
   if (a==100 | a==500 | a==1000 | a==1500 | a==2000 | a==4000 | a==6000|         a==8000 | a==10000 | a==15000 | a==20000 | a==25000 | a==30000 | a==35000 |    a== 40000 | a==45000 | a==48000) {
   print(a)
   }  
# Parametros:
# Ciclo for donde escojo los parametros que dieron casos biestables en el script rp_analisis_num
  for (b in 1) {
  alpha_pf <- bis_rp_g[a, b]
  beta_pf <- bis_rp_g[a, b+1]
  k_pf <- bis_rp_g[a, b+2]
  mu_pf <- bis_rp_g[a, b+3]
  n_pf <- bis_rp_g[a, b+4]
  }

# Empienza el ciclo for 2, que hara que para el mismo set de parametros se grafique dos veces, una para Amin/Smin y otra para Amax/Smax. Esto con el fin de encontrar la distribucion estacionaria mas rapido             
   for (d in seq_along(variable_for2)) {
# Variable que se utilizara para poner el numero total de ciclos(x) e.g. x = for1 * for2
   conteo_pf_for2 <- conteo_pf_for2 + 1
    
     if (d == 1) 
     {a_pf <- round((alpha_pf * beta_pf)/gamma_pf, 0)
     minymaxa_pf[conteo_pf_for2] <- "min"
     s_pf <- round((mu_pf * alpha_pf * beta_pf)/(gamma_pf^2), 0)
     minymaxs_pf[conteo_pf_for2] <- "min"
     } else {
     a_pf <- round((beta_pf/gamma_pf), 0)
     minymaxa_pf[conteo_pf_for2] <- "max"
     s_pf <- round((mu_pf * beta_pf)/(gamma_pf^2), 0)
     minymaxs_pf[conteo_pf_for2] <- "max"}
    
# Ciclo for3 para que tanto el valor min y max de A/S se grafique 2 veces una en x1 y otra en x2, siendo x2 > x1. x es el # de eventos (arbitrariamente), para decir que se llego a la distribucion estacionaria. Este valor se podra ajustar de acuerdo a lo que se observe. Por lo que se correra 4 veces para los mismos parametros.Se comparara la distribucion x1 y x2 de min buscando que sean lo suficientemente parecidas, para decir que se alcanzo la distribucion estacionaria. Lo mismo para max  
# Ciclo for3    
     for (e in seq_along(variable_for3)) {
# Similar a la otra variable conteo, me dira el numero total de ciclos. Si corro con 10 sets de parametros distintos en total sera: 10(for1) * 2(for2) * 2(for3) = 40 ciclos     
     conteo_pf_for3 <- conteo_pf_for3 + 1
     c_g <- c(0)
      
# Definir tiempo inicial (tn = 0) de las reacciones, cambiar este valor con un if...else de modo que para x2 no empienzes desde 0 sino desde el valor ultimo de x1, valor que te dio la primera vez que corriste el ciclo for3
     tn <- 0
      
# if else para correr la mitad de los casos,e.g., en x_max_pf = 200000 y la otra mitad en 22000. Que corresponderia respectivamente a x1 y x2
       if (e %% 2 != 0){x_max_pf <- 200000
       } else {x_max_pf <- 240000
       }
      
# El # de reacciones (Ri) son 4: R1 (S → A), R2 (A → Ø), R3(A → S) R4 (S → Ø). Cada una da una ganancia / perdida de una molecula 
# Expandiendo el modelo incorporando los parametros del mismo, a traves de la propensidad asociada a cada ecuacion
# R1: beta*(alpha+((1 - alpha)* (S^n/(S^n + k^n))))[sintesis de A]
# R2: gamma * A                                    [Dilucion de A]
# R3: mu * A                              [Retroalimentacion de S]
# R4: gamma * S                                    [Dilucion de S]
     vector_a_gi_pf <- vector(mode = "integer", length = a_pf_max+100)
     vector_s_gi_pf <- vector(mode = "integer", length = s_pf_max+100)   
# Inicio del ciclo while interno                                             Para cada paso de la caminata de Gillespie: Calcular cada propensidad (ai) de cada reaccion con la formula: C * Xi donde C representa la ecuacion diferencial, con sus parametros asociados a cada reaccion y Xi las variables de la ecuacion
      
    while (c_g < x_max_pf) {
# Calculando las ai propensidades
    a1_pf <- beta_pf * (alpha_pf + ((1 - alpha_pf)*((s_pf^n_pf) / ((s_pf^n_pf)     + ((k_pf)^n_pf))) ))
    a2_pf <- gamma_pf * a_pf
    a3_pf <- mu_pf * a_pf
    a4_pf <- gamma_pf * s_pf
        
# Calcular la propensidad total (at); at =  ∑ ai
    at_pf <- sum(a1_pf, a2_pf, a3_pf, a4_pf)
        
# Elegir 2 numeros pseudoaleatorios entre 0 y 1 (alea1 y alea2), de una distribucion uniforme
    alea1_pf <- runif(1, min = 0, max = 1)
    alea2_pf <- runif(1, min = 0, max = 1)
        
# Simulo que reaccion ocurrira. Esto hallando el numero mas pequeño q tal que se cumpla esto Σ ai >= at * alea2, i.e., sumar cada ai (propensidad) desde la primera hasta que sea mayor el lado derecho(propensidad total * alea2). Donde caiga sera la reaccion que se llevara a cabo. Como A es el gen regulado, no se consume para producir S. Igualmente S no se consume para producir A. Cada reaccion produce/elimina una molecula de A/S 
        
# Con "c_g", registro cuantos pasos de la caminata de Gillespie han ocurrio. Con las variables "que_reaccion" y "que_paso" registro, cual reaccion de las 4 ocurrio. Estas variables junto a "a/s_pf_b" me servira para asignar el tiempo que el sistema paso en cada estado de A/S 
        
      if (a1_pf >= alea2_pf * at_pf) { # +1A
      a_pf <- a_pf + 1
      que_reaccion <- "+a"
      c_g <- c_g + 1
      } else if (a1_pf + a2_pf >= alea2_pf * at_pf) { # -1A
      a_pf <- a_pf - 1
      que_reaccion <- "-a"
      c_g <- c_g + 1 
      a_pf_b <- a_pf + 2
      } else if (a1_pf + a2_pf + a3_pf >= alea2_pf * at_pf) {# +1S
      s_pf <- s_pf + 1
      que_reaccion <- "+s"
      c_g <- c_g + 1
# Degradacion de S     
      } else {# -1S
      s_pf <- s_pf - 1
      que_reaccion <- "-s"
      c_g <- c_g + 1 
      s_pf_b <- s_pf + 2
      }
        
# Ya sabiendo que reaccion ocurrira, encontrar en que tiempo pasara Para esto encontrare tau; tau = 1/at * ln(1/alea1). Tau nos dira cuando sera la siguiente reaccion. Log(x) indica logaritmo natural y no log10. Despues de cada paso actualizo el tiempo, t = tn + tau
        
# Me interesa conocer el tiempo que paso el sistema en el estado "n" antes de pasar al estado "n + 1". Este tiempo es de nuevo tau Si el sistema empienza con A = 0, S = 0 y con t0 = 0 (estado n), cuando se de un paso en la caminata de Gillespie en el tiempo t1 = t0+tau, el sistema se actualiza a A = 1, S = 0 | A = 0 S = 1, i.e., no pueden ocurrir dos reacciones al mismo tiempo (en cualquier caso el sistema pasa al sistema n + 1). Si paso la sintesis de una molecula de A: A = 1, S = 0, entonces tomo la resta t1 - t0, que equivale a tau y asigno el tiempo al valor A = 0. Esto debido a que durante todo este tiempo, A se mantuvo en A = 0 y dio un salto a A = 1 en t = 1. El elemento del "vector_a_gi" que guardara esta diferencia es el primero, i.e., se puede saber a que elemento del vector se le debe asignar la resta, solo viendo que a/s_pf == "numero de elemento del vector", esto debido a que se cuenta desde 0. En este caso el elemento 1 del vector, guarda la resta para el estado A = 0. Si hay una degradacion de A/S, e.g., tenemos al sistema en el tiempo tn: A = 2 y S = 3 y en tn+1: A = 2 y S = 2, tau se guardara en S para el estado S = 3, que corresponde al elemento cuatro del "vector_s_gi" (se cuenta desde el 0), i.e. se puede saber a que elemento del vector se le debe asignar la resta solo sumandole + 2 a "a/s_pf", que es lo que se guarda en la variable "a/s_pf_b". Al final hago una sumatoria de las diferencias para a/s
        
# Ciclos if...else donde el if externo es TRUE para un cambio de A y FALSE un cambio de S. Dentro de cada if..else externo para A y S hay otro if...else, donde es TRUE si hay una sintesis de A/S o es FALSE si hay una degradacion de A/S. El if..else mas externo indica si es el primer paso de la caminata de Gillespie (TRUE) o ya se ha dado un paso (FALSE) 
    tau_pf <- (1/at_pf) * log(1/alea1_pf) 
    tn <- tn + tau_pf
        
      if(que_reaccion == "+a") {# Sintesis de A
      vector_a_gi_pf[a_pf] <- vector_a_gi_pf[a_pf] + tau_pf  
      vector_s_gi_pf[s_pf + 1] <- vector_s_gi_pf[s_pf + 1] + tau_pf
      } else if (que_reaccion == "+a") {# Degradacion de A
      vector_a_gi_pf[a_pf_b] <- vector_a_gi_pf[a_pf_b] + tau_pf  
      vector_s_gi_pf[s_pf + 1] <- vector_s_gi_pf[s_pf + 1] + tau_pf
      } else if (que_reaccion == "+s") {# Sintesis de S
      vector_a_gi_pf[a_pf + 1] <- vector_a_gi_pf[a_pf + 1] + tau_pf
      vector_s_gi_pf[s_pf] <- vector_s_gi_pf[s_pf] + tau_pf   
      } else {# Degradacion de S
      vector_a_gi_pf[a_pf + 1] <- vector_a_gi_pf[a_pf + 1] + tau_pf
      vector_s_gi_pf[s_pf_b] <- vector_s_gi_pf[s_pf_b] + tau_pf  
      }
    } # END while 
      
# Normalizo los valores S y A, para poder despues comparar. Voy a optar por diferentes formas de normalizar, por lo que guardare los datos de la caminata sin normalizar y despues los normalizo aparte
  suma_a <- sum(vector_a_gi_pf)
  vector_a_gi_pf <- vector_a_gi_pf/suma_a
      
  suma_s <- sum(vector_s_gi_pf)
  vector_s_gi_pf <- vector_s_gi_pf/suma_s
      
  list_gi_a_pf[[conteo_pf_for3]] <- vector_a_gi_pf       
  list_gi_s_pf[[conteo_pf_for3]] <- vector_s_gi_pf
      
  } # END for3
    
# Ya tengo x1 y x2 (obtenidas con el ciclo for3), ahora comparare si las distribuciones cambian, tomando en cuenta que x1 y x2 parten de los mismos parametros y del mismo valor min/max. Si x1 == x2 guardo las cadenas (se llego a la distribucion estacionaria). si x1 != x2, comparare con sucesivas xn > x2, con las funciones comp_cadenas / comp_cadenas2
# Primero saco la sumatoria de las diferencias tanto para el vector A como para S, entre x1 y x2 para cada bin. Si esta sumatoria no sobrepasan cierto valor, dire que las distribuciones son semejantes
  resta_gi_a_pf <- c()
  resta_gi_s_pf <- c()
    
    for (f in seq_along(list_gi_a_pf[[1]] )) {
    resta_gi_a_pf[f] <- abs(list_gi_a_pf[[conteo_pf_for3-1]][[f]] -                list_gi_a_pf[[conteo_pf_for3]][[f]]) 
    }
    for (h in seq_along(list_gi_s_pf[[1]])) {
    resta_gi_s_pf[h] <- abs(list_gi_s_pf[[conteo_pf_for3-1]][[h]] -                list_gi_s_pf[[conteo_pf_for3]][[h]]) 
    }
# Sumatoria
  sum_a <- sum(resta_gi_a_pf)
  sum_s <- sum(resta_gi_s_pf)
  suma_revision_a <- c(suma_revision_a, sum_a)
  suma_revision_s <- c(suma_revision_s, sum_s)
    
    if (sum_a < 0.2 & sum_s < 0.2) {
    igual <- "OK"   
    vector_igual_pf <- c(vector_igual_pf, igual)
    } else {
    igual <- "NO"
    vector_igual_pf <- c(vector_igual_pf, igual)
    }
  } # END for2
  
# Guardando en list_gi_a_h2 y list_gi_a_h2, solo los valores donde sum_a y sum_s son menores a 0.2 (se alcanzo la distribucion estacionaria)  
  if(vector_igual_pf[conteo_pf_for2-1]=="OK" & vector_igual_pf[conteo_pf_for2]   =="OK") {
  list_gi_a_pf2[[conteo_pf_for3-3]] <- list_gi_a_pf[[conteo_pf_for3-3]] 
  list_gi_a_pf2[[conteo_pf_for3-2]] <- list_gi_a_pf[[conteo_pf_for3-2]] 
  list_gi_a_pf2[[conteo_pf_for3-1]] <- list_gi_a_pf[[conteo_pf_for3-1]] 
  list_gi_a_pf2[[conteo_pf_for3]] <- list_gi_a_pf[[conteo_pf_for3]]
    
  list_gi_s_pf2[[conteo_pf_for3-3]] <- list_gi_s_pf[[conteo_pf_for3-3]] 
  list_gi_s_pf2[[conteo_pf_for3-2]] <- list_gi_s_pf[[conteo_pf_for3-2]] 
  list_gi_s_pf2[[conteo_pf_for3-1]] <- list_gi_s_pf[[conteo_pf_for3-1]] 
  list_gi_s_pf2[[conteo_pf_for3]] <- list_gi_s_pf[[conteo_pf_for3]]
  }
 } # END for1

# Solo falta eliminar los elementos vacios
# FALTA GILLESPIE CON LOS CASOS MONOESTABLES
# Guardando los datos que me interesan
saveRDS(a_rp_bis_g, file = "Data/rp/a_rp_bis_g.rds")
saveRDS(s_rp_bis_g, file = "Data/rp/s_rp_bis_g.rds")
saveRDS(a_rp_bis_g2, file = "Data/rp/a_rp_bis_g2.rds")
saveRDS(s_rp_bis_g2, file = "Data/rp/s_rp_bis_g2.rds")
saveRDS(igual_rp_bis, file = "Data/rp/igual_rp_bis.rds")

saveRDS(a_rp_mon_g, file = "Data/rp/a_rp_mon_g.rds")
saveRDS(s_rp_mon_g, file = "Data/rp/s_rp_mon_g.rds")
saveRDS(a_rp_mon_g2, file = "Data/rp/a_rp_mon_g2.rds")
saveRDS(s_rp_mon_g2, file = "Data/rp/s_rp_mon_g2.rds")
saveRDS(igual_rp_mon, file = "Data/rp/igual_rp_mon.rds")

# No se llego a una distribucion estacionaria, al comparar t1 y t2. Me indica el numero de corrida donde paso esto
indice_pf <- which(vector_igual_pf=="NO")
vector_igual_pf[22]
suma_revision_a[21]
max(suma_revision_s)

m <- modetest(mean_x1_x2_pf$`150`, mod0 = 1, method = "HH", B = 500)
m <- modetest(z, mod0 = 1, method = "HH", B = 500)

# For para evaluar si una distribucion es unimodal o multimodal (el caso que me interesa mas es bimodal)
nmodes2 <- c()
 for (i in seq_along(mean_x1_x2_pf)) {
 nmodes1 <- nmodes(mean_x1_x2_pf[,i], bw = bwRT)
 nmodes2 <- c(nmodes2, nmodes1[[1]])
 }