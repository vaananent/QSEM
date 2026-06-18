# An attempt at a Quantitative Spatial Equilibrium Model based on 
# Stephen J. Redding, "Evaluating Transport Improvements in Spatial Equilibrium,"
# NBER Working Paper 33532 (2025). The model explores the impact of transport improvements
# on the spatial equilibrium within cities.

# Load necessary libraries for data manipulation and visualization
library(dplyr)    # Data manipulation
library(tidyr)    # Tidy data management
library(ggplot2)  # Plotting graphs
library(sf)       # Spatial data management
library(reshape2) # Reshaping data
library(igraph)   # Construct the city and travel times

# ---- Calibrating the model to reach equilibrium ----
run_model <- function(city = NULL, # City production fundamentals and residential amenities
                      tau_ni = NULL, # Travel times
                      open_city = F, # Is the city open?
                      U_bar = NULL, #The reservation utility for open city
                      H_n = 100, # Total amount of floorspace
                      delta_B = 0.08, # Decay rate for residential externalities ([10])
                      nu_B = 0., # Elasticity of agglomeration forces on residential amenities ([7])
                      alpha = 0.75, # Share of income spent on consumption ([1])
                      epsilon = 5,   # Fréchet shape parameter for preference shocks ([5])
                      beta = 0.8,    # Labor's share in production ([1],[9])
                      delta_A = 0.08, # Decay rate for production externalities ([8])
                      nu_A = 0., # Elasticity of agglomeration forces on production ([8])
                      kappa = 0.2,   # Commuting cost parameter ([3])
                      psi = 0.25, # Land share in construction expenditure
                      P_n = 1, # Normalized price for the final good ([3],[5]))
                      l_i = rep(100, size*size), # Amount of developable land (required for construction sector)
                      H_limit = rep(150, size*size), # Floorspace limit for the areas
                      H_n_R = rep(50, size*size), # Residential floor space
                      H_n_L = rep(50, size*size), # Commercial floor space
                      w_i = rep(10, size*size), # Initial wage values ([4])
                      v_n = rep(10, size*size), # Initial residential income
                      R_n = rep(6000, size*size), # Initial number of residents
                      L_i = rep(6000, size*size), # Initial number of workers
                      Q_n = (1-alpha)*v_n*R_n/H_n_R, # Initial residential floor space price
                      q_n = ((1-beta)/beta)*w_i*L_i/H_n_L # Initial commercial floor space price
)
                      {
  # Set up the stopping criterion
  U_prev <- 0
  U <- 100
  R_n_prev <- 0
  w_i_prev <- 0
  change <- U - U_prev # Stopping criterion
  change_prev <- 10
  t <- 0
  
  if (open_city == T & is.null(U_bar)){
    return(print("Open city needs a reservation utility U_bar."))
  }
  if (open_city == F & !is.null(U_bar)){
    return(print("City has reservation utility U_bar but it is not marked as open."))
  }
  
  L_sum = sum(L_i) # Total city population
  
  # Setup iceberg commuting costs using travel times ([3])
  kappa_ni <- exp(kappa*tau_ni)
  
  # Calculate production externalities ([8])
  A_ext_n <- rowSums(exp(-delta_A*kappa_ni)*rv2m(L_i))
  
  # Compute initial production amenities ([8],[10])
  A_n <- city$A_bar_n * A_ext_n^nu_A
  
  # Calculate residential externalities ([7],[10])
  B_ext_n <- rowSums(exp(-delta_B*kappa_ni)*rv2m(R_n))
  B_n <- city$B_bar_n * B_ext_n^nu_B
  
  # Commuting probabilities based on equation (4) ([5])
  lambda_ni <- (B_n%*%t(w_i))^epsilon*((kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon) / 
    sum((B_n%*%t(w_i))^epsilon*((kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon))
  
  # Initial fraction of floor space allocated
  theta_i <- H_n_R/H_n_L
  
  # Iterative loop to determine equilibrium values of endogenous variables ([6])
  while (abs(change) > 10^-6 & t < 1000) {
    
    # Update residential amenities based on current residents ([7],[10])
    B_ext_n <- rowSums(exp(-delta_B*kappa_ni)*rv2m(R_n))
    B_n <- city$B_bar_n * B_ext_n^nu_B
    
    # Update production amenities ([8])
    A_ext_n <-  rowSums(exp(-delta_A*kappa_ni)*rv2m(L_i))
    A_n <- city$A_bar_n*A_ext_n^nu_A
    
    # Calculate wages and incomes ([10])
    lambda_ni_given_n <- lambda_ni / rowSums(lambda_ni)
    v_t <- colSums(t(lambda_ni_given_n) * w_i)
    
    # Update number of workers in each area ([5],[6],[10])
    sigma_i_L <- colSums(B_n^epsilon * (kappa_ni * P_n^alpha * Q_n^(1-alpha))^(-epsilon))
    lambda_i_L <- (w_i^epsilon) * sigma_i_L / sum(w_i^epsilon * sigma_i_L)
    L_t <- exp(log(lambda_i_L) + log(L_sum))
    
    # Update number of residents in each area ([5],[7])
    sigma_n_R <- rowSums((rv2m(w_i) / kappa_ni)^epsilon)
    #sigma_n_R_t <- colSums(array_operator(w_i, t(kappa_ni), "/")^epsilon)
    lambda_n_R <- B_n^epsilon * sigma_n_R * (P_n^alpha * Q_n^(1-alpha))^-epsilon / 
      sum(B_n^epsilon * sigma_n_R * (P_n^alpha * Q_n^(1-alpha))^-epsilon)
    R_t <- exp(log(lambda_n_R) + log(L_sum))
    
    # Calculate production
    Y_n <- A_n*(L_i^beta+H_n_L^(1-beta))
    
    # Market clearing for floor space ([1],[3])
    theta_t <- beta/(1-beta)*(1-alpha)*(v_n*R_n)/(w_i*L_i)
    Q_t <- (1-alpha) * (v_n * R_n) / ((theta_t/(theta_t+1))*H_n)
    q_t <- ((1-beta) / beta) * (w_i * L_i) / ((1/(theta_t+1))*H_n)
    #Q_t <- ((1-alpha) * (v_n * R_n) + ((1-beta) * Y_n)) / H_n
    #q_t <- ((1-alpha) * (v_n * R_n) + ((1-beta) * Y_n)) / H_n
    #theta_t <- (1-alpha)*(v_n * R_n) / (Q_t*H_n_L)
    
    
    # Calculate the total provided floorspace (from Hörcher and Graham (2026))
    H_t = ((1-psi)*Q_t)^((1-psi)/psi)*l_i / (1+((1-psi)*Q_t)^((1-psi)/psi)*l_i/H_limit)
    
    # Update wages ([5],[6])
    w_t <- (P_n * A_n / q_n^(1-beta))^(1/beta)
    
    # Expected utility
    U <- gamma((epsilon-1)/epsilon) * sum((B_n%*%t(w_i)^epsilon*(kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon))^(1/epsilon)
    
    
    # Speed of updating parameter
    phi <- ifelse((change-change_prev) > 0, 0.05, 0.25)
    # Implementing an updating scheme ([6])
    w_i <- (1-phi) * w_i + phi * w_t
    v_n <- (1-phi) * v_n + phi * v_t
    R_n <- (1-phi) * R_n + phi * R_t
    L_i <- (1-phi) * L_i + phi * L_t
    Q_n <- (1-phi) * Q_n + phi * Q_t
    q_n <- (1-phi) * q_n + phi * q_t
    theta_i <- (1-phi)* theta_i + phi * theta_t
    H_n <- (1-phi) * H_n + 0.25 * H_t
    H_n_R <- theta_i/(1+theta_i)*H_n
    H_n_L <- 1/(1+theta_i)*H_n
    
    # Update the number of people in the city if we have an open city
    if (open_city == T){
      L_sum_t <- (U/U_bar)*L_sum
      
      phi2 <- ifelse((change-change_prev) > 0, 0.01, 0.05)
      L_sum <- (1-phi2)*L_sum + phi2*L_sum_t
    }
    
    
    # Update commuting probabilities
    lambda_ni <- (B_n %*% t(w_i))^epsilon * ((kappa_ni * P_n^alpha * Q_n^(1-alpha))^-epsilon) / 
      sum((B_n %*% t(w_i))^epsilon * ((kappa_ni * P_n^alpha * Q_n^(1-alpha))^-epsilon))
    
    # No arbitrage condition for floor space ([1])
    # i <- 0
    # while (max(abs(Q_n-q_n))>0.001 & i < 1000){
    #   theta_t <- (1-alpha)*v_n*R_n / ((1-alpha)*v_n*R_n + ((1-beta)/beta)*w_i*L_i)
    #   theta_i <- 0.75*theta_i + 0.25*theta_t
    #   H_n_R <- theta_i*H_n
    #   H_n_L <- (1-theta_i)*H_n
    #   Q_t <- (1-alpha)*v_n*R_n/H_n_R
    #   q_t <- ((1-beta)/beta)*w_i*L_i/H_n_L
    #   Q_n <- 0.75*Q_n + 0.25*Q_t
    #   q_n <- 0.75*q_n + 0.25*q_t
    #   i <- i+1
    # }
    
    
    
    #change <- max(R_n-R_n_prev)
    change <- max(abs(w_i-w_i_prev))
    #change <- max(change_R, change_w)
    #change <- U-U_prev
    t <- t+1
    
    #U_prev <- U
    R_n_prev <- R_n
    w_i_prev <- w_i
    
    if (t %% 10 == 0){
      print(paste0("Iteration: ", t, ". Largest change: ", change ,"."))
    }
      
  }
  print(t)
  output <- list(x = city$x,
                 y = city$y,
                 R_n = R_n,
                 L_i = L_i,
                 Q_n = Q_n,
                 q_n = q_n,
                 v_n = v_n,
                 w_i = w_i,
                 H_n_R = H_n_R,
                 H_n_L = H_n_L,
                 theta_i = theta_i,
                 A_n = A_n,
                 B_n = B_n,
                 lambda_ni = lambda_ni,
                 kappa_ni = kappa_ni,
                 U = U)
}


# ---- Invert the model to find fundamentals when data is known ----

invert_wages <- function(tau_ni = NULL, # Commuting costs
                         L_i = NULL, #Number of workers in each area
                         R_n = NULL, # Number of residents in each area
                         w_init = NULL, # Initial guess for wages
                         epsilon = 5, # Fréchet shape parameter for preference shocks ([5])
                         kappa = 0.2 # Commuting cost parameter ([3])
                         ){
  library(IGC.CSM)
  kappa_ni <- exp(kappa*tau_ni)
  # Calculate the commuting probabilities given the guess of wages w_init
  w_i <- w_init
  iter <- 1
  err_max <- 1
  cat("Inverting wages...\n")
  while (err_max > 10^-10 & iter < 1000){
    # Calculate labor supply given wages
    lambda_ni_test <- array_operator(t(w_i), kappa_ni, "/")^epsilon/rowSums(array_operator(t(w_i), kappa_ni, "/")^epsilon)
    L_ni_test <- array_operator(R_n,lambda_ni_test, "*")
    L_test <- colSums(L_ni_test)
    # Update wages so that labor supply will go to right direction
    w_test <- L_i*w_i/ L_test
    # Update guess of wages based on the difference
    w_i <- 0.95*w_i + 0.05*w_test
    w_mean <- exp(mean(log(w_i)))
    
    # Calculate the difference between the guess and real commuting probabilities
    err <- w_i - w_test
    err_max <- max(abs(err))
    w_i <- w_i/w_mean
    iter <- iter + 1
    if(iter %% 10 == 0){
      cat(paste0("Iteration: ", iter, ", error: ", round(err_max, 10), ".\n"))
  }
  
  }
  return(w_i)
}

invert_productivities <- function(w_i = NULL,
                                  q_n = NULL,
                                  beta = 0.8,
                                  nu_A = NULL,
                                  delta_A = NULL,
                                  tau_ni = NULL,
                                  kappa = NULL,
                                  L_i = NULL
                                  ){
  cat("Inverting productivities...\n")
  if (is.null(nu_A)){
    a_i <- w_i^beta*q_n^(1-beta)
  }
  else {
    kappa_ni <- exp(kappa*tau_ni)
    A_i <- w_i^beta*q_n^(1-beta)
    A_ext_n <- colSums(exp(-delta_A*t(kappa_ni))*L_i)
    a_i <- A_i*A_ext_n^(-nu_A)
  }
  return(a_i)
}

invert_amenities <- function(tau_ni = NULL, # Commuting costs
                             R_n = NULL, # Number of residents in each area
                             w_i = NULL, # Wages in each area
                             Q_n = NULL, # Housing prices in each area
                             B_init = NULL, # Initial guess for amenities
                             alpha = 0.75, # Share of income spent on consumption ([1])
                             epsilon = 5, # Fréchet shape parameter for preference shocks ([5])
                             kappa = 0.2,
                             P_n = 1){ # Commuting cost parameter ([3])
  library(IGC.CSM)
  kappa_ni <- exp(kappa*tau_ni)
  B_test <- B_init
  L <- sum(R_n)
  err_max <- 1
  iter <- 1
  cat("Inverting amenities...\n")
  while (err_max > 10^-10 & iter < 1000){
    # Calculate the number of residents in each area
    sigma_n_R <- colSums((w_i / t(kappa_ni))^epsilon)
    sigma_n_R_t <- colSums(array_operator(w_i, t(kappa_ni), "/")^epsilon)
    lambda_n_R <- B_test^epsilon * sigma_n_R * (P_n^alpha * Q_n^(1-alpha))^-epsilon / 
      sum(B_test^epsilon * sigma_n_R * (P_n^alpha * Q_n^(1-alpha))^-epsilon)
    R_t <- exp(log(lambda_n_R) + log(L))
    
    # Update amenities so that they move in the right direction
    B_update <- R_n*B_test/R_t
    # Update amenities
    B_test <- 0.95*B_test + 0.05*B_update
    
    # Calculate the change
    err <- B_test-B_update
    err_max <- max(abs(err))
    iter <- iter+1
    if(iter %% 10 == 0){
      cat(paste0("Iteration: ", iter, ", error: ", round(err_max, 10), ".\n"))
    }
  }
  return(B_test)
}

invert_housing_restrictions <- function(L_i, H_n_R, H_n_L, psi, Q_n){
  # From Hörcher and Graham (2026)
  cat("Inverting housing restrictions...\n")
  omega_i <- ((1-psi)*Q_n)^((1-psi)/psi)*L_i
  H_limit <- omega_i/(omega_i*(H_n_R +H_n_L)^(-1)-1)
  return(H_limit)
}


invert_model <- function(w_init = NULL, # Initial guess for wages 
                         B_init = NULL, # Initial guess for residential fundamentals
                         tau_ni = NULL, # Travel times
                         R_n = NULL, #  Number of residents in equilibrium
                         L_i = NULL, #  Number of workers in equilibrium
                         Q_n = NULL, #  Residential floor space price in equilibrium
                         q_n = NULL, # Commercial floor space price in equilibrium
                         H_n_R = NULL, # Residential floorspace in equilibrium
                         H_n_L = NULL, # Commercial floorspace in equilibrium
                      delta_B = 0.08, # Decay rate for residential externalities ([10])
                      nu_B = 0., # Elasticity of agglomeration forces on residential amenities ([7])
                      alpha = 0.75, # Share of income spent on consumption ([1])
                      epsilon = 5,   # Fréchet shape parameter for preference shocks ([5])
                      beta = 0.8,    # Labor's share in production ([1],[9])
                      delta_A = 0.08, # Decay rate for production externalities ([8])
                      nu_A = 0., # Elasticity of agglomeration forces on production ([8])
                      kappa = 0.2,   # Commuting cost parameter ([3])
                      psi = 0.25, # Cost share of land in construction
                      P_n = 1 # Normalized price for the final good ([3],[5]))
)
{
  # Invert wages
  w_i <- invert_wages(tau_ni = tau_ni, L_i = L_i, R_n = R_n, w_init = w_init, epsilon = epsilon, kappa = kappa)
  
  # Invert productivities
  if (nu_A == 0){
    A_i <- invert_productivities(w_i = w_i, q_n = q_n, beta = beta)
  }
  else {
    A_i <- invert_productivities(w_i = w_i, q_n = q_n, beta = beta, nu_A = nu_A, delta_A = delta_A, tau_ni = tau_ni, kappa = kappa, L_i = L_i)
  }
  
  # Invert amenities
  B_n <- invert_amenities(tau_ni = tau_ni, R_n = R_n, w_i = w_i, Q_n = Q_n, B_init = B_init, alpha = alpha, epsilon = epsilon, kappa = kappa, P_n = P_n)
  
  # Invert the construction limits
  H_limit <- invert_housing_restrictions(L_i = L_i, H_n_R = H_n_R, H_n_L = H_n_L, psi = psi, Q_n = Q_n)
  
  # Gather results and return
  inversion <- list(w_i = w_i, A_i = A_i, B_n = B_n, H_limit = H_limit)
  cat("Inversion complete.")
  return(inversion)
  
}

##############################
rv2m <- function(vec) {
  # Read in a vector, interpret as row, return square matrix of row replicates
  matrix(vec,nrow=length(vec),ncol=length(vec),byrow=TRUE)
}            

##############################
cv2m <- function(vec) {
  # Read in a vector, interpret as column, return square matrix of column replicates
  matrix(vec,nrow=length(vec),ncol=length(vec))
}     


# city_r <- run_model(city = city, tau_ni = tau_ni)
# city_r <- as.data.frame(city_r)
# 
# # Visualize the city grid with different production fundamentals
# ggplot(city, aes(x = x, y = y, color = as.factor(A_bar_n))) +
#   geom_point()
# 
# # ---- Exogenous parameters ----
# H_n <- 100   # Total available floor space per location
# delta_B <- 0.08 # Decay rate for residential externalities ([10])
# nu_B <- 0. # Elasticity of agglomeration forces on residential amenities ([7])
# alpha <- 0.75 # Share of income spent on consumption ([1])
# epsilon <- 5   # Fréchet shape parameter for preference shocks ([5])
# beta <- 0.8    # Labor's share in production ([1],[9])
# delta_A <- 0.08 # Decay rate for production externalities ([8])
# nu_A <- 0. # Elasticity of agglomeration forces on production ([8])
# kappa <- 0.2   # Commuting cost parameter ([3])
# P_n <- 1 # Normalized price for the final good ([3],[5])
# 
# # ---- Exogenous location characteristics ----
# H_n_R <- rep(50, size*size) # Residential floor space
# H_n_L <- rep(50, size*size) # Commercial floor space
# L <- 50*size*size # Total city population
# 
# 
# 
# # Setup iceberg commuting costs using travel times ([3])
# kappa_ni <- exp(kappa*tau_ni)
# 
# # ---- Initial values of endogenous variables ----
# w_i <- rep(10, size*size) # Initial wage values ([4])
# v_n <- rep(10, size*size) # Initial residential income
# R_n <- rep(50, size*size) # Initial number of residents
# L_i <- rep(50, size*size) # Initial number of workers
# 
# # Calculate production externalities ([8])
# A_ext_n <- colSums(exp(-delta_A*t(kappa_ni))*L_i)
# 
# # Compute initial production amenities ([8],[10])
# A_n <- city$A_bar_n * A_ext_n^nu_A
# 
# # Calculate residential externalities ([7],[10])
# B_ext_n <- colSums(exp(-delta_B*t(kappa_ni))*R_n)
# B_n <- city$B_bar_n * B_ext_n^nu_B
# 
# # Price of floor space ([1])
# Q_n <- (1-alpha)*v_n*R_n/H_n_R
# q_n <- ((1-beta)/beta)*w_i*L_i/H_n_L
# 
# theta_i <- 0.5 # Initial fraction of floor space allocated
# 
# # Commuting probabilities based on equation (4) ([5])
# lambda_ni <- (B_n%*%t(w_i))^epsilon*((kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon) / 
#   sum((B_n%*%t(w_i))^epsilon*((kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon))
# 
# 
# city_r <- city %>% cbind(R_n) %>%
#   cbind(L_i) %>%
#   cbind(Q_n) %>%
#   cbind(q_n) %>%
#   cbind(B_ext_n) %>%
#   cbind(B_n) %>%
#   cbind(A_ext_n) %>%
#   cbind(A_n) %>%
#   cbind(v_n) %>%
#   cbind(w_i) %>%
#   cbind(sigma_n_R) %>%
#   cbind(sigma_i_L) %>%
#   cbind(lambda_ni[231, ]) %>%
#   cbind(lambda_ni_given_n[231, ]) %>%
#   rename("commute" = `lambda_ni[231, ]`,
#          "commute_given_n" = `lambda_ni_given_n[231, ]`)
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(R_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(L_i))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(L_i/R_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(Q_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(q_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(w_i))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(v_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = sigma_i_L)) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# ggplot(city_r, aes(x = x, y = y, fill = sigma_n_R)) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(B_ext_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(B_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(A_ext_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()
# 
# ggplot(city_r, aes(x = x, y = y, fill = log(A_n))) +
#   geom_point(shape = 22, size = 4) +
#   scale_fill_viridis_c()










array_operator = function(array1, array2, operation){
  if(is.array(array1) == FALSE){
    array1 = array(array1, dim=dim(array2))
  } else if(is.array(array2) == FALSE){
    array2 = array(array2, dim=dim(array1))
  }
  dim1 = dim(array1)
  dim2 = dim(array2)
  if(length(dim1) < length(dim2)){
    array1 = kronecker(array1, array(1, dim = array(1, dim=length(dim2))))
    dim1 = dim(array1)
  } else if(length(dim1) > length(dim2)){
    array2 = kronecker(array2, array(1, dim = array(1, dim=length(dim1))))
    dim2 = dim(array2)
  }
  
  if(min(dim1-dim2) < 0){
    array1_reshaped = kronecker(array1, array(1, dim=dim2-dim1+1))
    array2_reshaped = array2
  } else if(max(dim1-dim2) > 0){
    array1_reshaped = array1
    array2_reshaped = kronecker(array2, array(1, dim=dim1-dim2+1))
  } else{
    array1_reshaped = array1
    array2_reshaped = array2
  }
  if(operation == '*'){
    array_output = array1_reshaped*array2_reshaped
  } else if(operation == '/'){
    array_output = array1_reshaped/array2_reshaped
  } else if(operation == '+'){
    array_output = array1_reshaped+array2_reshaped
  } else if(operation == '-'){
    array_output = array1_reshaped-array2_reshaped
  } else if(operation == '^'){
    array_output = array1_reshaped^array2_reshaped
  }
  return(array_output)
}







