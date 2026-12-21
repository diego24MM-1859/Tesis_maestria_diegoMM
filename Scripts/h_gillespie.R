# Script alternativo del codigo Gillespie para el modelo Hibrido. Diego Morales
# librerias utilizadas:
library(tidyverse) # Para graficar
# Algoritmo:
# Guardar el resultado de los ciclos for en varias list
igualdad_h <- c()
f2_h <- list()
f1_h <- list()
list_gi_a_h <- list()
list_gi_s_h <- list()
list_gi_a_h2 <- list()
list_gi_s_h2 <- list()
vector_igual <- c()

# Donde guardare los valores de los parametros de cada corrida, si hago el muestreo aleatorio: 
parms_alpha_h <- c()
parms_beta_h <- c()
parms_delta_h <- c()
parms_k_h <- c()
parms_mu_h <- c()
parms_n_h <- c()

# Vectores de caracteres para saber si se empienza desde el minimo "min" o el maximo "max" ya sea para A o S. Igual variable conteo para ir alternando entre min-max (ver mas abajo). Ademas, la variable_for2 indica cuantas veces se correra el ciclo for 2 para el mismo set de parametros, alternado entre min y max. Igualmente la variable_for2 indica cuantas veces se correra el ciclo for3 para el mismo valor min o max, alternando entre tiempo 1(t1) y tiempo 2(t2)
minymaxa_h <- c()
minymaxs_h <- c()
conteo_h_for2 <- c(0)
conteo_h_for3 <- c(0)
variable_for2 <- 1:2
variable_for3 <- 1:2

# Parametro fijo
gamma_h <- 1

# Numero de semilla
set.seed(73503)

# Cargando la matriz de parametros que utilize para el PCA, esta tiene la mitad de casos monoestables y la mitad biestables
p_h_pca <- readRDS("~/Rstudio projects/Tesis_maestria_diegoMM/Data/h/p_h_pca.rds")

# Vector que va a tener los bins, de acuerdo al numero minimo / maximo posible de A
a_h_max <- round((max(p_bis_h$beta_bis)) / gamma_h, 0)

# Poniendo el valor que indicara cuantas veces se corre el ciclo for1 sin contar las iteraciones debidas al ciclo for2. Igualmente  para ponerle el nombre a las graficas y guardarlas
variablefor <- 1:nrow(p_bis_h)
sum_a <- c()
sum_s <- c()
s_h_b <- 0

suma_revision_a <- c()
suma_revision_s <- c()
variablefor <- 1:100
# Antes de comenzar con el ciclo for tengo que correr el script con las funciones comp_cadenas_h
# Inicia el ciclo for 1, para dar n corridas iguales a la longitud de la variablefor
 for (a in seq_along(variablefor)) {
# Para conocer en que ciclo for esta:   
    if (a==100 | a==500 | a==1000 | a==1500 | a==2000 | a==4000 | a==6000|         a==8000 | a==9000 | a==9500) {
    print(a)
    }  
  
# Otra diferencia es que ahora no comparare t1 y t2 para saber si se llego a la distribucion estacionaria, sino el numero de eventos, e.g, comparar la distribucion cuando se llegue a 10 000 eventos Vs cuando se llegue a 12 000 eventos    
  
# Parametros:
# Ciclo for donde escojo los parametros que me dieron casos biestables en el script PF_numerical_analysis
   for (b in 1) {
   alpha_h <- p_bis_h[a, b]
   beta_h <- p_bis_h[a, b+1]
   delta_h <- p_bis_h[a, b+2]
   k_h <- p_bis_h[a, b+3]
   mu_h <- p_bis_h[a, b+4]
   n_h <- p_bis_h[a, b+5]
   }
  
# Guardando los parametros solo para saber si son los mismos de p_bis_h
  parms_alpha_h <- c(parms_alpha_h, alpha_h)
  parms_beta_h <- c(parms_beta_h, beta_h)
  parms_delta_h <- c(parms_delta_h, delta_h)
  parms_k_h <- c(parms_k_h, k_h)
  parms_mu_h <- c(parms_mu_h, mu_h)
  parms_n_h <- c(parms_n_h, n_h)
  
# Empienza el ciclo for 2, que hara que para el mismo set de parametros se grafique dos veces, una para Amin/Smin y otra para Amax/Smax. Esto con el fin de encontrar la distribucion estacionaria mas rapido             
   for (d in seq_along(variable_for2)) {
# Variable que se utilizara para poner el numero total de ciclos(x) e.g. x = for1 * for2
   conteo_h_for2 <- conteo_h_for2 + 1
    
# S puede tener como valores solo O y 1
      if (d == 1) {a_h <- round((alpha_h * beta_h)/gamma_h, 0)
      minymaxa_h[conteo_h_for2] <- "min"
      s_h <- 0
      minymaxs_h[conteo_h_for2] <- "min"
      } else {
      a_h <- round((beta_h/gamma_h), 0)
      minymaxa_h[conteo_h_for2] <- "max"
      s_h <- 1
      minymaxs_h[conteo_h_for2] <- "max"
      }
    
# Ciclo for3 para que tanto el valor min y max de A/S se grafique 2 veces una en x1 y otra en x2, siendo x2 > x1. x es el # de eventos (arbitrariamente) para decir que se llego a la distribucion estacionaria. Este valor se podra ajustar de acuerdo a lo que se observe. Por lo que se correra 4 veces para los mismos parametros. Se comparara la distribucion x1 y x2 de min buscando que sean lo suficientemente parecidas, para decir que se alcanzo la distribucion estacionaria. Lo mismo para max  

# Ciclo for3    
    for (e in seq_along(variable_for2)) {
# Similar a la otra variable conteo, me dira el numero total de ciclos. Si corro con 10 sets de parametros distintos en total sera: 10(for1) * 2(for2) * 2(for3) = 40 ciclos     
    conteo_h_for3 <- conteo_h_for3 + 1
    c_g <- c(0)
      
# Definir tiempo inicial (tn = 0) de las reacciones, cambiar este valor con un if...else de modo que para x2 no empienzes desde 0 sino desde el valor ultimo de x1, valor que te dio la primera vez que corriste el ciclo for3
    tn <- 0
      
# if else para correr la mitad de los casos,e.g., en x_max_h = 1000 y la otra mitad en 1200. Que corresponderia respectivamente a x1 y x2
       if (e == 1){x_max_h <- 200000
       } else {x_max_h <- 220000
       }
      
# El # de reacciones (Ri) son 4: R1 (S → A), R2 (A → Ø), R3(A → S) R4 (S → Ø) Cada una da una ganancia / perdida de una molecula 
      
# Expandiendo el modelo incorporando los parametros del mismo, a traves de la propensidad asociada a cada ecuacion
#  R1: beta * (alpha + (1 - alpha) * S)             [sintesis de A]
#  R2: gamma * A                                    [Dilucion de A]
#  R3: mu*((A^n)/((A^n) + (k^n)))*(1 - S)  [Retroalimentacion de S]
#  R4: delta * S                             [Disociacion de X a P]
   vector_a_gi_h <- vector(mode = "integer", length = a_h_max+100)
   vector_s_gi_h <- vector(mode = "integer", length = 2)   
      
# Inicio del ciclo while interno                                             Para cada paso de la caminata de Gillespie:Calcular cada propensidad (ai) de cada Ri con la formula: C * Xi donde C representa la ecuacion diferencial, con sus parametros asociados a cada reaccion y Xi las variables de la ecuacion
      while (c_g < x_max_h) {
# Calculando las ai propensidades
      a1_h <- beta_h * (alpha_h + (1 - alpha_h) * s_h)
      a2_h <- gamma_h * a_h
      a3_h <- (mu_h*((a_h^n_h)/((a_h^n_h) + ((k_h)^n_h))))*(1 - s_h)
      a4_h <- delta_h * s_h
# Calcular la propensidad total (at); at =  ∑ ai
      at_h <- sum(a1_h, a2_h, a3_h, a4_h)
        
# Elegir 2 números aleatorios entre 0 y 1 (alea1 y alea2), de una distribucion uniforme
      alea1_h <- runif(1, min = 0, max = 1)
      alea2_h <- runif(1, min = 0, max = 1)
        
# Encontrar la reacción que ocurrirá. Esto hallando el numero mas pequeño q tal que se cumpla esto Σ ai >= at * alea2, es decir sumar cada ai desde la primera hasta que sea mayor que el lado derecho(propensidad total * alea2) Donde caiga sera la reaccion que se llevara a cabo. Como A es el gen regulado, no se consume para producir S. Igualmente S no se consume para producir A
# Al mismo tiempo sumo las diferencias entre tn - tm, i.e., el tiempo que paso el sistema en el estado N antes de pasar al estado N + 1, a los bins correspondientes dependiendo de si ocurrio una suma o resta de A/S. P.ej. si el sistema empienza con A = 0, S = 0 y con t0, cuando se de un paso en la caminata de Gillespie en el tiempo t1 = t0 + tau, el sistema se actualiza a A = 1, S = 0 | A = 0, S = 1,  i.e., no pueden ocurrir dos reacciones al mismo tiempo Si paso la sintesis de una molecula de A: A = 1, S = 0, entonces toma la diferencia t1 - t0 y la asigna al bin correspondiente, en este caso el sistema permanecio con A = 0 hasta el tiempo t1, por lo que la diferencia t1 - t0 se asigna al bin 0 del vector_a_gi (primer elemento). Cuando hay una sintesis de una molecula el valor de a_pf es igual al # de bin que se le asignara la diferencia. Si hay una degradacion entonces el # de bin = a_pf + 2. Lo mismo para S. Al final obtengo la sumatoria de las diferencias tn - (tn-1) para cada bin de A y S. tn es el tiempo actual y tm el tiempo previo a que se sumara tau      
        
        if (a1_h >= alea2_h * at_h) {# +1A
        a_h <- a_h + 1
        que_reaccion <- "+a"
        c_g <- c_g + 1
        } else if (a1_h + a2_h >= alea2_h * at_h) {# -1A
        a_h <- a_h - 1
        que_reaccion <- "-a"
        c_g <- c_g + 1 
        a_h_b <- a_h + 2
        } else if (a1_h + a2_h + a3_h >= alea2_h * at_h) {# +S
        s_h <- s_h + 1
        que_reaccion <- "+s"
        c_g <- c_g + 1
        } else {# Degradacion de S 
        s_h <- s_h - 1
        que_reaccion <- "+s"
        c_g <- c_g + 1 
        s_h_b <- s_h + 2
        }
        
# Ya sabiendo que reaccion ocurrira, encontrar en que tiempo pasara Para esto encontrare tau; tau = 1/at * ln(1/alea1). Tau nos dira cuando sera la siguiente reaccion. Log(x) indica logaritmo natural y no log10. Despues de cada paso actualizo el tiempo, t = tn + tau
# Me interesa conocer el tiempo que paso el sistema en el estado "n" antes de pasar al estado "n + 1". Este tiempo es de nuevo tau Si el sistema empienza con A = 0, S = 0 y con t0 = 0 (estado n), cuando se de un paso en la caminata de Gillespie en el tiempo t1 = t0+tau, el sistema se actualiza a A = 1, S = 0 | A = 0 S = 1, i.e., no pueden ocurrir dos reacciones al mismo tiempo (en cualquier caso el sistema pasa al sistema n + 1). Si paso la sintesis de una molecula de A: A = 1, S = 0, entonces tomo la resta t1 - t0, que equivale a tau y asigno el tiempo al valor A = 0. Esto debido a que durante todo este tiempo, A se mantuvo en A = 0 y dio un salto a A = 1 en t = 1. El elemento del "vector_a_gi" que guardara esta diferencia es el primero, i.e., se puede saber a que elemento del vector se le debe asignar la resta, solo viendo que a/s_pf == "numero de elemento del vector", esto debido a que se cuenta desde 0. En este caso el elemento 1 del vector, guarda la resta para el estado A = 0. Si hay una degradacion de A/S, e.g., tenemos al sistema en el tiempo tn: A = 2 y S = 3 y en tn+1: A = 2 y S = 2, tau se guardara en S para el estado S = 3, que corresponde al elemento cuatro del "vector_s_gi" (se cuenta desde el 0), i.e. se puede saber a que elemento del vector se le debe asignar la resta solo sumandole + 2 a "a/s_h", que es lo que se guarda en la variable "a/s_h_b". Al final hago una sumatoria de las diferencias para a/s
# Ciclos if...else donde el if externo es TRUE para un cambio de A y FALSE un cambio de S. Dentro de cada if..else externo para A y S hay otro if...else donde es TRUE si hay una sintesis de A/S o es FALSE si hay una degradacion de A/S. El if..else mas externo indica si es el primer paso de la caminata de Gillespie (TRUE) o ya se ha dado un paso (FALSE)         
      tau_h <- (1/at_h) * log(1/alea1_h) 
      tn <- tn + tau_h
        
         if(que_reaccion == "+a") {# Sintesis de A
         vector_a_gi_h[a_h] <- vector_a_gi_h[a_h] + tau_h  
         vector_s_gi_h[s_h + 1] <- vector_s_gi_h[s_h + 1] + tau_h
         } else if (que_reaccion == "-a") {# Degradacion de A
         vector_a_gi_h[a_h_b] <- vector_a_gi_h[a_h_b] + tau_h  
         vector_s_gi_h[s_h + 1] <- vector_s_gi_h[s_h + 1] + tau_h
         } else if (que_reaccion == "+s") {# Sintesis de S
         vector_a_gi_h[a_h + 1] <- vector_a_gi_h[a_h + 1] + tau_h
         vector_s_gi_h[s_h] <- vector_s_gi_h[s_h] + tau_h  
         } else {# Degradacion de S
         vector_a_gi_h[a_h + 1] <- vector_a_gi_h[a_h + 1] + tau_h
         vector_s_gi_h[s_h_b] <- vector_s_gi_h[s_h_b] + tau_h  
         }     
       } # END while 
      
# Normalizo los valores S y A, para poder despues comparar. Voy a optar por diferentes formas de normalizar, por lo que guardare los datos de la caminata sin normalizar y despues los normalizo aparte
    suma_a <- sum(vector_a_gi_h)
    vector_a_gi_h <- vector_a_gi_h/suma_a
      
    suma_s <- sum(vector_s_gi_h)
    vector_s_gi_h <- vector_a_gi_h/suma_s
      
    list_gi_a_h[[conteo_h_for3]] <- vector_a_gi_h       
    list_gi_s_h[[conteo_h_for3]] <- vector_s_gi_h
    } # END for3
    
# Ya tengo x1 y x2, ahora comparo si las distribuciones cambian. Si x1 == x2 guardo las cadenas (se llego a la distribucion estacionaria), si x1 != x2 ahora corro en x3 y comparo ¿x2 == x3? Sigo un proceso similar hasta llegar a que xn == xn + 1 o hasta llegar a un limite de pasos (para evitar que el codigo tarde mucho en un caso)
    
# Primero saco la sumatoria de las diferencias tanto para el vector A como para S, entre x1 y x2 para cada bin. Si esta sumatoria no sobrepasan cierto valor dire que las distribuciones son semejantes 
  resta_gi_a_h <- c()
  resta_gi_s_h <- c()
    
   for (f in seq_along(list_gi_a_h[[1]])) {
   resta_gi_a_h[f] <- abs(list_gi_a_h[[conteo_h_for3-1]][[f]] -                   list_gi_a_h[[conteo_h_for3]][[f]])
   }
   for (h in seq_along(list_gi_s_h[[1]])) {
   resta_gi_s_h[h] <- abs(list_gi_s_h[[conteo_h_for3-1]][[h]] -                   list_gi_s_h[[conteo_h_for3]][[h]]) 
   }
    
# Sumatoria
  sum_a <- sum(resta_gi_a_h)
  sum_s <- sum(resta_gi_s_h)
  suma_revision_a <- c(suma_revision_a, sum_a)
  suma_revision_s <- c(suma_revision_s, sum_s)
    
      if(sum_a < 0.20 & sum_s < 0.20) {
      igual <- "OK"   
      vector_igual <- c(vector_igual, igual)
      } else{
      igual <- "NO"
      vector_igual <- c(vector_igual, igual)
      }      
  } # END for2
  
# Guardando en list_gi_a_h2 y list_gi_a_h2, solo los valores donde sum_a y sum_s son menores a 0.2 (se alcanzo la distribucion estacionaria)
    if(vector_igual[conteo_h_for2-1] == "OK" & vector_igual[conteo_h_for2] ==      "OK") {
    list_gi_a_h2[[conteo_h_for3-3]] <- list_gi_a_h[[conteo_h_for3-3]] 
    list_gi_a_h2[[conteo_h_for3-2]] <- list_gi_a_h[[conteo_h_for3-2]] 
    list_gi_a_h2[[conteo_h_for3-1]] <- list_gi_a_h[[conteo_h_for3-1]] 
    list_gi_a_h2[[conteo_h_for3]] <- list_gi_a_h[[conteo_h_for3]]
    
    list_gi_s_h2[[conteo_h_for3-3]] <- list_gi_s_h[[conteo_h_for3-3]] 
    list_gi_s_h2[[conteo_h_for3-2]] <- list_gi_s_h[[conteo_h_for3-2]] 
    list_gi_s_h2[[conteo_h_for3-1]] <- list_gi_s_h[[conteo_h_for3-1]] 
    list_gi_s_h2[[conteo_h_for3]] <- list_gi_s_h[[conteo_h_for3]]
    }
  
 } # END for1

# Solo falta eliminar los elementos vacios en list_gi_a_h2 y agregar los ultimos 4 elementos de list_gi_a_h a list_gi_a_h2
# Guardando los datos que me interesan
saveRDS(list_gi_a_h, file = "Data/H/list_gi_a_h.rds")
saveRDS(list_gi_s_h, file = "Data/H/list_gi_s_h.rds")
saveRDS(list_gi_a_h2, file = "Data/H/list_gi_a_h2.rds")
saveRDS(list_gi_s_h2, file = "Data/H/list_gi_s_h2.rds")
saveRDS(vector_igual, file = "Data/H/vector_igual.rds")

# No se llego a una distribucion estacionaria, al comparar t1 y t2. Me indica el numero de corrida donde paso esto
indice_h <- which(vector_igual=="NO")