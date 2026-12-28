# Script del codigo Gillespie para el modelo de Retroalimentacion Positiva     # Diego Morales
# librerias utilizadas:
library(tidyverse) # Para graficar
library(vegan) # Distancia Hellinger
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

# Separando los casos biestables de los monoestables 
bis_rp_g <- dplyr::filter(p_rp_pca, Estabilidad == "Biestable")
mono_rp_g <- dplyr::filter(p_rp_pca, Estabilidad == "Monoestable")

# Tardaria cerca de un mes en correr todos los casos, por eso solo voy a correr 60 000 caminatas, i.e., 20 000 por cada modelo. Donde para el modelo de retroalimentacion positiva e hibrido, seran 10 000 caminatas monoestables y   10 000 biestables
rand_mono <- sample(1:nrow(mono_rp_g), 10000, replace = FALSE)
rand_bis <- sample(1:nrow(bis_rp_g), 10000, replace = FALSE)
mono_rp_g2 <- mono_rp_g[rand_mono,]
bis_rp_g2 <- bis_rp_g[rand_bis,]
rp_subset <- rbind(mono_rp_g2,bis_rp_g2)
saveRDS(rp_subset, file = "Data/rp/rp_subset.rds")
rp_subset <- readRDS("~/Rstudio projects/Tesis_maestria_diegoMM/Data/rp/rp_subset.rds")

# Poniendo el valor que indicara cuantas veces se corre el ciclo for1 sin contar las iteraciones debidas al ciclo for2. Igualmente  para ponerle el nombre a las graficas y guardarlas
variablefor <- 1:nrow(rp_subset)
sum_a <- c()
sum_s <- c()
s_pf_b <- 0
gamma_pf <- 1

# Valores maximos de A y S
a_pf_max <- round((max(rp_subset$Beta)) / gamma_pf, 0)
s_pf_max <- round((max(rp_subset$Mu) * max(rp_subset$Beta)) / gamma_pf)
suma_revision_a <- c()
suma_revision_s <- c()

# Inicia el ciclo for 1, para dar n corridas iguales a la longitud de la variablefor
# Otra diferencia es que ahora no comparare t1 y t2 para saber si se llego a la distribucion estacionaria, sino el numero de eventos, e.g comparar la distribucion cuando se llegue a 10 000 eventos Vs cuando se llegue a 12 000 eventos
 for (a in seq_along(variablefor)) {
   if (a==50 | a==100 | a==200 | a==500 | a==1000 | a==2000 | a==4000|            a==6000 | a==8000 | a==10000 | a==13000 | a==16000 | a==19000 | a==19500) {
   print(a)
   }  
   
# Ciclo for donde escojo los parametros que dieron casos biestables en el script rp_analisis_num
  for (b in 1) {
  alpha_pf <- rp_subset[a,b]
  beta_pf <- rp_subset[a,b+1]
  k_pf <- rp_subset[a,b+2]
  mu_pf <- rp_subset[a,b+3]
  n_pf <- rp_subset[a,b+4]
  }
#------------------------------------------------------------------------------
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
      
# if else para correr la mitad de los casos, e.g., en x_max_pf = 270 000 y la otra mitad en 300 000. Que corresponderia respectivamente a x1 y x2
       if (e %% 2 != 0){x_max_pf <- 270000
       } else {x_max_pf <- 300000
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
    
# Ya tengo x1 y x2 (obtenidas con el ciclo for3), ahora comparare si las distribuciones cambian, tomando en cuenta que x1 y x2 parten de los mismos parametros y del mismo valor min/max. Si x1 == x2 guardo las cadenas (se llego a la distribucion estacionaria)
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
    
    if (sum_a < 0.25 & sum_s < 0.25) {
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

# No se llego a una distribucion estacionaria, al comparar t1 y t2. Me indica el numero de corrida donde paso esto
indice_pf <- which(vector_igual_pf=="NO")
max(suma_revision_s)

# Poniendo nombres a mi lista
va <- max(seq_along(list_gi_a_pf))
name1 <- rep("RP", times = va)
name2 <- rep(c("Mon","Bis"), each = va/2)
set_name <- rep(1:(va/4), each = 4)
name3 <- rep(c("Min", "Max"), each = 2, times = va/4)
name4 <- rep(c("t1", "t2"), times = va/2)
nombre <- c()

 for (i in seq_along(set_names)) {
 nombre[i] <- paste0(name1[i],"_",name2[i],"_",set_name[i],"_",name3[i],"_",    name4[i])
 }

names(list_gi_a_pf) <- nombre
names(list_gi_s_pf) <- nombre
names(list_gi_a_pf2) <- nombre
names(list_gi_s_pf2) <- nombre

# Guardando mi lista con todas mis caminatas, ya sea que alcanzaron la distribucion estacionaria o no
saveRDS(list_gi_a_pf, file = "Data/rp/list_gi_a_rp.rds")
saveRDS(list_gi_s_pf, file = "Data/rp/list_gi_s_rp.rds")
saveRDS(vector_igual_pf, file = "Data/rp/vector_igual_rp.rds")

# Eliminando los elementos vacios de las listas, i.e., las caminatas que no llegaron a la distribucion estacionaria
list_gi_a_pf2 <- Filter(Negate(is.null), list_gi_a_pf2)
list_gi_s_pf2 <- Filter(Negate(is.null), list_gi_s_pf2)

# Guardo los casos donde se llego a la distribucion estacionaria
saveRDS(list_gi_a_pf2, file = "Data/rp/list_gi_a_rp2.rds")
saveRDS(list_gi_s_pf2, file = "Data/rp/list_gi_s_rp2.rds")

#------------------------------------------------------------------------------A
#------------------------------------------------------------------------------
# Poniendo los resultados como una matriz
va2 <- max(seq_along(list_gi_a_pf2))
matriz_a_rp <- matrix(ncol = va2, nrow = length(list_gi_a_pf2[[1]]))
colnames(matriz_a_rp) <- names(list_gi_a_pf2)
rownames(matriz_a_rp) <- c(0:299)

# Pasando todo a una matriz
 for (f in seq_along(list_gi_a_pf2)) {
 matriz_a_rp[,f] <- list_gi_a_pf2[[f]]   
 } 
matriz_a_rp <- as.data.frame(matriz_a_rp)

# Me quedo solo con las columnas t2
matriz_a_rp <- matriz_a_rp %>% select(contains("t2"))

# Pero solo aplicare la distancia de Hellinger, si las caminatas son Min y Max para el mismo conjunto de parametros, esto se cumple si Min y Max siempre se alternan
ab <- colnames(matriz_a_rp)
# Extraer Min o Max de cada elemento
tipo <- sub(".*_(Min|Max)_.*", "\\1", ab)
# Comprobar que todos alternan, si da TRUE todos los elementos alternan
resultado <- all(tipo[-1] != tipo[-length(tipo)])

# Hago la distancia de Hellinger para comparar los valores entre min_t2 y max_t2, esto a sugerencia de Moises que cuestiono si no fabrico bimodalidad al juntar dos graficas unimodales. Las columnas ya suman 1, asi que puedo aplicar la distancia directamente. Solo me quedare con las caminatas que no den, e.g. un valor de Hellinger de 0 (lo que significa que no comparten regiones en comun y son dos distribuciones unimodales). 
# Distancia de Hellinger
hellinger <- function(p, q) {
  sqrt(sum((sqrt(p) - sqrt(q))^2)) / sqrt(2)
}

# Sacando la distancia de Hellinger por pares de matriz_a_rp, i.e., entre las caminatas min y max del mismo set de parametros
matriz_a_rp <- as.data.frame(matriz_a_rp)
matriz_a_rp2 <- matriz_a_rp
long <- ncol(matriz_a_rp2)/2
helli_v <- c()
 
 for (i in 1:long) {
 pares <- matriz_a_rp2[,1:2]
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
 matriz_a_rp2 <- matriz_a_rp2[,-c(1,2)]
 }

# Escogi el criterio de que solo se eliminaran las caminatas cuya distancia de Hellinger es mayor a 0.25
indice_h_rp <- which(helli_v >= 0.25)
# Solo multiplico indice_h_rp * 2 y obtengo la columna Max_t2, para Min_t2 solo resto 1 a indice_h_rp * 2
plot(matriz_a_rp[,33674], type = "l", col = "red", xlab = "Bin", ylab = "A")
lines(matriz_a_rp[,33673],type = "l", col = "blue")
# Quitando los elementos
no1 <- indice_h_rp[1]*2
no2 <- no1 - 1
no3 <- indice_h_rp[2]*2
no4 <- no3 - 1
matriz_a_rp <- matriz_a_rp[,-c(no1,no2,no3,no4)]

# Calculo la media entre Min y Max para cada set de parametros solo para los casos donde el comportamiento en el valor min fue similar en el max (helli menor a 0.25). Por lo que de 4 corridas para un mismo set de parametros, solo conservo 1
matriz_a_rp_f <- matrix(data = NA,nrow = nrow(matriz_a_rp), ncol = (max(seq_along(matriz_a_rp)))/2)
ab <- 1:nrow(matriz_a_rp)
matriz_a_rp2 <- matriz_a_rp
 
 for (j in seq_along(matriz_a_rp_f)) {
   for (i in seq_along(ab)) {
   matriz_a_rp_f[i,j] <- (matriz_a_rp2[i,1] + matriz_a_rp2[i,2])/2
   }
 matriz_a_rp2 <- matriz_a_rp2[,-c(1,2)] 
 }
matriz_a_rp_f <- as.data.frame(matriz_a_rp_f)

# Saco cuantas columnas de matriz_a_rp son monoestables o biestables
n_mon <- sum(grepl("Mon", names(matriz_a_rp), ignore.case = TRUE))
n_bis <- sum(grepl("Bis", names(matriz_a_rp), ignore.case = TRUE))
# Como matriz_a_rp_f tiene la mitad de columnas, solo divido este numero por 2 y obtengo cuantas columnas son monoestables o biestables
n_mon2 <- n_mon/2
n_bis2 <- n_bis/2
modelo1 <- ncol(matriz_a_rp_f)
modelo <- rep("RP", modelo1)
mon_cases <- rep("Mon", n_mon2)
bis_cases <- rep("Bis", n_bis2)
names_rp <- c(mon_cases,bis_cases)
numero_c <- 1:ncol(matriz_a_rp_f)
names_rp_f <- c()
 
 for (i in seq_along(numero_c)) {
 names_rp_f[i] <- paste0(modelo[i],"_",names_rp[i],"_",numero_c[i]) 
 }

colnames(matriz_a_rp_f) <- names_rp_f
rownames(matriz_a_rp_f) <- 0:299
# Guardando la matriz_a_rp
saveRDS(matriz_a_rp_f, file = "~/Rstudio projects/Tesis_maestria_diegoMM/Data/rp/matriz_a_rp_f.rds")

#------------------------------------------------------------------------------S
#------------------------------------------------------------------------------
matriz_s_rp <- matrix(ncol = va2, nrow = length(list_gi_s_pf2[[1]]))
colnames(matriz_s_rp) <- names(list_gi_s_pf2)
rownames(matriz_s_rp) <- c(0:119)

# Pasando todo a una matriz
 for (f in seq_along(list_gi_s_pf2)) {
 matriz_s_rp[,f] <- list_gi_s_pf2[[f]]   
 } 
matriz_s_rp <- as.data.frame(matriz_s_rp)

# Me quedo solo con las columnas t2
matriz_s_rp <- matriz_s_rp %>% select(contains("t2"))

# Pero solo aplicare la distancia de Hellinger, si las caminatas son Min y Max para el mismo conjunto de parametros, esto se cumple si Min y Max siempre se alternan
ab <- colnames(matriz_s_rp)
# Extraer Min o Max de cada elemento
tipo <- sub(".*_(Min|Max)_.*", "\\1", ab)
# Comprobar que todos alternan, si da TRUE todos los elementos alternan
resultado <- all(tipo[-1] != tipo[-length(tipo)])

# Sacando la distancia de Hellinger por pares de matriz_a_rp, i.e., entre las caminatas min y max del mismo set de parametros
matriz_s_rp2 <- matriz_s_rp
long <- ncol(matriz_s_rp2)/2
helli_v <- c()

 for (i in 1:long) {
 pares <- matriz_s_rp2[,1:2]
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
 matriz_s_rp2 <- matriz_s_rp2[,-c(1,2)]
 }

# Escogi el criterio de que solo se eliminaran las caminatas cuya distancia de Hellinger es mayor a 0.25
indice_h_rp <- which(helli_v >= 0.25)
# Solo multiplico indice_h_rp * 2 y obtengo la columna Max_t2, para Min_t2 solo resto 1 a indice_h_rp * 2
plot(matriz_s_rp[,23507], type = "l", col = "red", xlab = "Bin", ylab = "S")
lines(matriz_s_rp[,23508],type = "l", col = "blue")
# Quitando los elementos
no1 <- indice_h_rp[1]*2
no2 <- no1 - 1
matriz_s_rp <- matriz_s_rp[,-c(no1,no2)]

# Calculo la media entre Min y Max para cada set de parametros solo para los casos donde el comportamiento en el valor min fue similar en el max (helli menor a 0.25). Por lo que de 4 corridas para un mismo set de parametros, solo conservo 1
matriz_s_rp_f <- matrix(data = NA,nrow = nrow(matriz_s_rp), ncol = (max(seq_along(matriz_s_rp)))/2)
ab <- 1:nrow(matriz_s_rp)
matriz_s_rp2 <- matriz_s_rp

 for (j in seq_along(matriz_s_rp_f)) {
   for (i in seq_along(ab)) {
   matriz_s_rp_f[i,j] <- (matriz_s_rp2[i,1] + matriz_s_rp2[i,2])/2
   }
 matriz_s_rp2 <- matriz_s_rp2[,-c(1,2)] 
 }
matriz_s_rp_f <- as.data.frame(matriz_s_rp_f)

# Saco cuantas columnas de matriz_a_rp son monoestables o biestables
n_mon <- sum(grepl("Mon", names(matriz_s_rp), ignore.case = TRUE))
n_bis <- sum(grepl("Bis", names(matriz_s_rp), ignore.case = TRUE))
# Como matriz_a_rp_f tiene la mitad de columnas, solo divido este numero por 2 y obtengo cuantas columnas son monoestables o biestables
n_mon2 <- n_mon/2
n_bis2 <- n_bis/2
modelo1 <- ncol(matriz_s_rp_f)
modelo <- rep("RP", modelo1)
mon_cases <- rep("Mon", n_mon2)
bis_cases <- rep("Bis", n_bis2)
names_rp <- c(mon_cases,bis_cases)
numero_c <- 1:ncol(matriz_s_rp_f)
names_rp_f <- c()

 for (i in seq_along(numero_c)) {
 names_rp_f[i] <- paste0(modelo[i],"_",names_rp[i],"_",numero_c[i]) 
 }

colnames(matriz_s_rp_f) <- names_rp_f
rownames(matriz_s_rp_f) <- 0:119
# Guardando la matriz_a_rp
saveRDS(matriz_s_rp_f, file = "~/Rstudio projects/Tesis_maestria_diegoMM/Data/rp/matriz_s_rp_f.rds")
