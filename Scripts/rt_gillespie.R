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
# Parametro fijo
g  <- 1

#------------------------------------------------------------------------------Generacion de secuencias de Sobol
#------------------------------------------------------------------------------
p20 <- 1048576 # la 20va potencia de 2, ya que Sobol funciona mejor con potencias de 2
p10 <- 1024 # potencia de prueba

# Secuencias unitarias de Sobol, entre 0 y 1. Con p19 filas y 5 columnas, que corresponden a las dimensiones, i.e. mis parametros
sobol_rt <- sobol(n = p20, dim = 6, scrambling = 0, seed = 4980)
sobol_rt <- as.matrix(sobol_rt)
colnames(sobol_rt) <- c("a", "b", "d", "m")

# Mis parametros estan en el espacio unitario, ahora las transformare a la escala real, tomando en consideracion que b, k y m estan en escala logaritmica 
# a
a <- 0.25 * sobol_h[,1]

# b
b <- 10^(log10(0.1) + sobol_h[,2] * (log10(200) - log10(0.1)))

# d
d <- 10^(log10(0.01) + sobol_h[,5] * (log10(0.1) - log10(0.01)))

# Parametro fijo
g <- 1

# k
k <- 10^(log10(0.1) + uni_h[,4] * (log10(200) - log10(0.1)))

# m
m <- 10^(log10(0.01) + sobol_h[,5] * (log10(0.1) - log10(0.01)))

# n
n <- 1 + 9 * sobol_h[,3]

# Matriz con los parametros muestreados con Sobol
muestreo_h <- data.frame(a = a, b = b, d = d, k = k, m = m, n = n)
head(muestreo_h)
summary(muestreo_h)

# Matriz de parametros con algunos en escala logaritmica
l_rt  <- matrix(c(0, 0.25, # Limite Alpha
                  log10(0.01),log10(10), # Limite Beta
                  1, 10, # Limite Delta
                  log10(0.01),log10(10) # Limite Mu
), ncol = 2, byrow = TRUE)

# Numero de iteracciones
ni <- 100

# Seed para reproducibilidad
numero_semilla <- sample(1:10000,1)
set.seed(numero_semilla)

# Matriz con x numeros aleatorios
x_TB  <- matrix(runif(nI*4), ncol = 4)

# Matriz con la que se llenara valores de los parametros con base en los numeros pseudorandom
p_TB  <- matrix(NA, nrow = nI, ncol = 4)

# Llenado de la matriz P con los parametros (algunos en escala logaritmica)
for(i in 1:4) {
  p_TB[,i] <- x_TB[,i] * (l_TB[i,2] - l_TB[i,1]) + l_TB[i,1]
}

param_names_TB <- c("Alpha", "Log10_Beta", "Delta", "Log10_Mu")
colnames(p_TB) <- param_names_TB
# Evaluando la matriz Jacobiana en un amplio rango de valores

# El rango de valores es el mismo que en el modelo estocastico
eigen_TB <- list()

for (i in seq_len(nI)) {
  alpha_TB <- p_TB[i, 1]
  beta_TB <- 10^p_TB[i, 2]
  delta_TB <- p_TB[i, 3]
  gamma_TB <- 1
  mu_TB <- 10^p_TB[i, 4]
  
  Jacobian_TB <- matrix(c(-gamma_TB, beta_TB * (1 - alpha_TB), 0, - mu_TB -      delta_TB), nrow = 2, byrow = TRUE)
  eigen_TB <- c(eigen_TB, eigen(Jacobian_TB)) # Algo que destaca es que siempre el segundo eigenvalor es igual -1
}

# Clasificando los estados estacionarios, ahora solo puede ser monoestable el modelo, por lo que se esperaria que una gran mayoria fueran atractores
estabilidad_general_TB <- vector("character")

for (i in seq_along(eigen_TB)) {
  
  for (j in 1:2) {
    
    if (is.vector(eigen_TB[[i]]) & j == 1 & eigen_TB[[i]][j] < 0 &                 eigen_TB[[i]][j+1] < 0) {
      estabilidad_general_TB <- c(estabilidad_general_TB, "Atractor") 
      
    } else if(is.vector(eigen_TB[[i]]) & j == 1 & eigen_TB[[i]][j] > 0 &           eigen_TB[[i]][j+1] > 0) {
      estabilidad_general_TB <- c(estabilidad_general_TB, "Repulsor")   
      
    } else if(is.vector(eigen_TB[[i]]) & j == 1 & eigen_TB[[i]][j] *               eigen_TB[[i]][j+1] < 0) {
      estabilidad_general_TB <- c(estabilidad_general_TB, "Punto silla") 
      
    } else{
      next}   
    
  }
}  
p_TB <- as.data.frame(p_TB)

ggpairs(p_TB, columns = 1:4,  # Matriz con todos los parametros
        diag = list(continuous = wrap("barDiag")), # Histogramas en la diagonal
        # upper = list(continuous = "points", combo = "dot_no_facet"), Si quito esto me da las correlaciones 
        title = "Casos monoestables", switch = "both") # Cambia de posicion las etiquetas, asi se ve mejor

#------------------------------------------------------------------------------
# Plano fase del modelo TB
#------------------------------------------------------------------------------

# Asigno valores aleatorios a los parametros, en el rango ya definido
ib <- sample(1:9705,1)
alpha <- p_tb[ib, 1]
beta <- 10^p_tb[ib, 2]
delta <- 10^p_tb[ib, 3]
mu <- 10^p_tb[ib, 4]
gamma <- 1

# En forma de lista para DeSolve
parms <- list(alpha = alpha, beta = beta, delta = delta, gamma = gamma, mu = mu)

# Aqui cambie el nombre de las variables x == A; y == S
ode_tb <- function(t,S,parms){
  # Parametros    
  alpha <- parms[1]
  beta <- parms[2]
  delta <- parms[3]
  gamma <- parms[4]
  mu <- parms[5]
  # Variables  
  A <- S[1]
  S <- S[2]
  # Funcion a evaluar  
  dS <- c(beta * (alpha + (1 - alpha) * S) - gamma * A,   mu * (1 - S) - delta   * S)
  list (c(dS))
}

# Ajusto estetica general
par(
  bg = "black",        # fondo
  col.axis = "white",  # ejes
  col.lab  = "white",  # etiquetas
  col.main = "white",  # título
  fg = "white"        # marco
)

a_max <- (beta / gamma) * 2  

# Plano fase, xlim viene los limites de A (arbitrario), ylim = limites de S (0,1), tend = The value of the independent variable to end any subsequent numerical integrations at.
flowField(ode_tb, xlim = c(0, a_max), ylim = c(0, 1), parameters = c(alpha, beta, delta, gamma, mu), system = "two.dim", points = 21, col = "black", arrow.type = "proportional", arrow.head = 0.07, frac = 1.5, add = FALSE, xlab = "A", ylab = "S")

# Tamaño de nullclines y mainfolds
par(lwd = 4)

nullclines(ode_tb, xlim = c(0,a_max), ylim = c(0,1), parameters = c(alpha, beta, delta, gamma, mu), points = 101, col = c("blue", "cyan"), add = TRUE, add.legend = FALSE) 


# Comprobacion del plano fase con las nullclines
s_null <- mu/(mu + delta)
a_null <- (beta * (alpha * delta + mu)) / (gamma * (mu + delta)) 

# Para ver la estabilidad de los puntos de equilibrio, ystar = coordernadas del punto de equilibrio, como ya lo eso analiticamente lo puse aqui
stability(ode_tb, ystar = c(A_x,S_y), parameters = c(alpha,beta,delta,gamma,mu))

#------------------------------------------------------------------------------
# Validacion de un caso monoestable con simulacion de EDOs
#------------------------------------------------------------------------------
# Parametros y raices asociados a ib
a_tb <- p_tb[1,1] 
b_tb <- 10^p_tb[1,2]
d_tb <- p_tb[1,3]
m_tb <- 10^p_tb[1,4]
r_i <- m_tb/(m_tb + d_tb)
g_tb <- 1

# Condiciones iniciales (sistemas de tres raíces), teniendo 2  condiciones iniciales por raiz, excepto en el primer caso. Las condiciones iniciales son  arbitrarias
xI <- c(r_i[1]/2, r_i[1], r_i[1]*1.5)

# Parametros para deSolve y tiempo, length.out te divide el tiempo en n cantidades, aqui p.ej. va de 0 a 20 y ese intervalo lo divide simetricamente en 500 partes. Por lo que length(times) =  500
parms <- list(a_tb = a_tb, b_tb = b_tb, d_tb = d_tb, g_tb = g_tb, m_tb = m_tb)
times <- seq(0, 20, 0.1)

# Definimos la función de las EDOs
odeTB <- function(t, state, parms) {
  with(as.list(c(state, parms)), {# Las funciones son como vienen en el documento de Reporte_Modelos, X1 = A & X2 = S 
    dx1 <- b_tb * (a_tb + (1 - a_tb)*x2)  - g_tb * x1
    dx2 <- m_tb * (1 - x2) - d_tb * x2
    list(c(dx1, dx2))
  })
}

# Preparamos grafico
plot(NA, xlim = c(0,20), ylim = range(c(xI, r_i)), xlab = "Time", ylab = "Concentration", main = "Simulación de caso bistable")

# Simulamos para cada condición inicial
for(x0_val in xI) {
  y0 <- c(x1 = ((b_tb * (a_tb + (1 - a_tb)) * x0_val)/g_tb), x2 = x0_val)      # X1 sale de despejar a A en la eq. 1 del reporte modelos, mis ecuaciones que  # siempre uso. X2 solo se iguala a S, pero se pone con otra variable porque en # el codigo S es un vector y ya cuenta # con elementos. X1 = A; X2 y X0_val =  #(en el enunciado de arriba), # entonces y0 es un vector cuyos componetes son  # y0 = (X1,X2) = (A,S) ¿Entonces igual se aplica lo de alternancia entre estados estables e inestables?     
  out <- ode(y = y0, times = times, func = ode_tb, parms = parms)
  lines(out[,"time"], out[,"x2"], lwd = 2)
}

# Añadimos lineas horizontales en las raíces
abline(h = r_i, lty = 2, col = "gray") 

save.image("nombre_archivo2.RData")
load("nombre_archivo2.RData")

sessionInfo()