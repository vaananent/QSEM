# Clear the workspace to ensure a clean run of the model
rm(list = ls())

# Load the model and necessary packages
source("model.R")

# An attempt at a Quantitative Spatial Equilibrium Model based on 
# Stephen J. Redding, "Evaluating Transport Improvements in Spatial Equilibrium,"
# NBER Working Paper 33532 (2025), https://doi.org/10.3386/w33532.

# Counterfactual travel times
g_cf <- g
E(g_cf)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight <- E(g)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight/5
E(g_cf)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight <- E(g)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight/5
E(g_cf)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight <- E(g)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight/5
E(g_cf)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight <- E(g)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight/5

tau_ni_cf <- distances(g_cf, algorithm = "dijkstra")

# Exact hat algebra

tau_ni_hat <- tau_ni_cf/tau_ni
# Set up the stopping criterion
U_hat_prev <- 0
U_hat <- 100
change <- U_hat - U_hat_prev # Stopping criterion
t <- 0

L = sum(L_i) # Total city population

# Setup iceberg commuting costs using travel times ([3])
kappa_ni_hat <- exp(kappa*tau_ni_hat)
diag(kappa_ni_hat) <- 1

# Calculate production externalities ([8])
A_ext_n_hat <- colSums(exp(-delta_A*t(kappa_ni_hat))*L_i)

# Compute initial production amenities ([8],[10])
A_n_hat <- city$A_bar_n * A_ext_n_hat^nu_A

# Calculate residential externalities ([7],[10])
B_ext_n_hat <- colSums(exp(-delta_B*t(kappa_ni_hat))*R_n)
B_n_hat <- city$B_bar_n * B_ext_n_hat^nu_B

# Commuting probabilities based on equation (4) ([5])
lambda_ni_hat <- (B_n_hat%*%t(city_r$w_i))^epsilon*((kappa_ni_hat*P_n^alpha*city_r$Q_n^(1-alpha))^-epsilon) / 
  sum((B_n_hat%*%t(city_r$w_i))^epsilon*((kappa_ni_hat*P_n^alpha*city_r$Q_n^(1-alpha))^-epsilon))

# Calculate wages and incomes ([10])
lambda_ni_given_n_hat <- lambda_ni_hat / rowSums(lambda_ni_hat)
v_n_hat <- colSums(t(lambda_ni_given_n_hat) * city_r$w_i)

# Update number of workers in each area ([5],[6],[10])
sigma_i_L_hat <- rowSums(B_n_hat^epsilon * (kappa_ni_hat * P_n^alpha * city_r$Q_n^(1-alpha))^(-epsilon))
lambda_i_L_hat <- (city_r$w_i^epsilon) * sigma_i_L_hat / sum(city_r$w_i^epsilon * sigma_i_L_hat)
L_i_hat <- exp(log(lambda_i_L_hat) + log(L))

# Update number of residents in each area ([5],[7])
sigma_n_R_hat <- colSums((w_i / t(kappa_ni_hat))^epsilon)
lambda_n_R_hat <- B_n_hat^epsilon * sigma_n_R_hat * (P_n^alpha * Q_n^(1-alpha))^-epsilon / 
  sum(B_n_hat^epsilon * sigma_n_R_hat * (P_n^alpha * Q_n^(1-alpha))^-epsilon)
R_n_hat <- exp(log(lambda_n_R_hat) + log(L))

# Initial fraction of floor space allocated
theta_i_hat <- H_n_R/H_n_L

# Market clearing for floor space ([1],[3])
Q_n_hat <- (1-alpha) * v_n_hat * R_n_hat / H_n_R
q_n_hat <- ((1-beta) / beta) * w_i * L_i_hat / H_n_L

# Update wages ([5],[6])
w_i_hat <- (P_n * A_n_hat / q_n_hat^(1-beta))^(1/beta)

# No arbitrage condition for floor space ([1])
i <- 0
while (max(abs(Q_n_hat-q_n_hat))>0.001 & i < 1000){
  theta_t_hat <- (1-alpha)*v_n_hat*R_n_hat / ((1-alpha)*v_n_hat*R_n_hat + ((1-beta)/beta)*w_i_hat*L_i_hat)
  theta_i_hat <- 0.75*theta_i_hat + 0.25*theta_t_hat
  H_n_R_hat <- theta_i_hat*H_n
  H_n_L_hat <- (1-theta_i_hat)*H_n
  Q_t_hat <- (1-alpha)*v_n_hat*R_n_hat/H_n_R_hat
  q_t_hat <- ((1-beta)/beta)*w_i_hat*L_i_hat/H_n_L_hat
  Q_n_hat <- 0.75*Q_n_hat + 0.25*Q_t_hat
  q_n_hat <- 0.75*q_n_hat + 0.25*q_t_hat
  i <- i+1
}

# Iterative loop to determine equilibrium values of endogenous variables ([6])
while (abs(change) > 10^-6 & t < 1000) {
  
  # Update residential amenities based on current residents ([7],[10])
  B_ext_n_hat <- colSums(exp(-delta_B*t(kappa_ni_hat))*R_n_hat)
  B_n_hat <- city$B_bar_n * B_ext_n_hat^nu_B
  
  # Update production amenities ([8])
  A_ext_n <- colSums(exp(-delta_A*t(kappa_ni_hat))*L_i)
  A_n <- city$A_bar_n*A_ext_n^nu_A
  
  # Calculate wages and incomes ([10])
  lambda_ni_given_n_hat <- lambda_ni_hat / rowSums(lambda_ni_hat)
  v_t_hat <- colSums(t(lambda_ni_given_n_hat) * w_i_hat)
  
  # Update number of workers in each area ([5],[6],[10])
  sigma_i_L_hat <- rowSums(B_n_hat^epsilon * (kappa_ni_hat * P_n^alpha * Q_n_hat^(1-alpha))^(-epsilon))
  lambda_i_L_hat <- (w_i_hat^epsilon) * sigma_i_L_hat / sum(w_i_hat^epsilon * sigma_i_L_hat)
  L_t_hat <- exp(log(lambda_i_L_hat) + log(L))
  
  # Update number of residents in each area ([5],[7])
  sigma_n_R_hat <- colSums((w_i_hat / t(kappa_ni_hat))^epsilon)
  lambda_n_R_hat <- B_n_hat^epsilon * sigma_n_R_hat * (P_n^alpha * Q_n_hat^(1-alpha))^-epsilon / 
    sum(B_n_hat^epsilon * sigma_n_R_hat * (P_n^alpha * Q_n_hat^(1-alpha))^-epsilon)
  R_t_hat <- exp(log(lambda_n_R_hat) + log(L))
  
  # Market clearing for floor space ([1],[3])
  Q_t_hat <- (1-alpha) * v_n_hat * R_n_hat / H_n_R_hat
  lambda_ni_hat <- (B_n_hat %*% t(w_i_hat))^epsilon * ((kappa_ni_hat * P_n^alpha * Q_n_hat^(1-alpha))^-epsilon) / 
    sum((B_n_hat %*% t(w_i_hat))^epsilon * ((kappa_ni_hat * P_n^alpha * Q_n_hat^(1-alpha))^-epsilon))
  q_t_hat <- ((1-beta) / beta) * w_i_hat * L_i_hat / H_n_L_hat
  
  # Update wages ([5],[6])
  w_t_hat <- (P_n * A_n_hat / q_n_hat^(1-beta))^(1/beta)
  
  # Implementing a updating scheme ([6])
  w_i_hat <- 0.75 * w_i_hat + 0.25 * w_t_hat
  v_n_hat <- 0.75 * v_n_hat + 0.25 * v_t_hat
  R_n_hat <- 0.75 * R_n_hat + 0.25 * R_t_hat
  L_i_hat <- 0.75 * L_i_hat + 0.25 * L_t_hat
  Q_n_hat <- 0.75 * Q_n_hat + 0.25 * Q_t_hat
  q_n_hat <- 0.75 * q_n_hat + 0.25 * q_t_hat
  
  # No arbitrage condition for floor space ([1])
  i <- 0
  while (max(abs(Q_n_hat-q_n_hat))>0.001 & i < 1000){
    theta_t_hat <- (1-alpha)*v_n_hat*R_n_hat / ((1-alpha)*v_n_hat*R_n_hat + ((1-beta)/beta)*w_i_hat*L_i_hat)
    theta_i_hat <- 0.75*theta_i_hat + 0.25*theta_t_hat
    H_n_R_hat <- theta_i_hat*H_n
    H_n_L_hat <- (1-theta_i_hat)*H_n
    Q_t_hat <- (1-alpha)*v_n_hat*R_n_hat/H_n_R_hat
    q_t_hat <- ((1-beta)/beta)*w_i_hat*L_i_hat/H_n_L_hat
    Q_n_hat <- 0.75*Q_n_hat + 0.25*Q_t_hat
    q_n_hat <- 0.75*q_n_hat + 0.25*q_t_hat
    i <- i+1
  }
  
  # Expected utility
  U_hat <- gamma((epsilon-1)/epsilon) * sum((B_n_hat%*%t(w_i_hat)^epsilon*(kappa_ni_hat*P_n^alpha*Q_n_hat^(1-alpha))^-epsilon))^(1/epsilon)
  
  #change <- max(R_n-R_n_prev)
  change <- U_hat-U_hat_prev
  t <- t+1
  
  U_hat_prev <- U_hat
  #R_n_prev <- R_n
}

# Run the model and visualise results

city_cf <- run_model(city = city, tau_ni = tau_ni_cf)

city_cf <- as.data.frame(city_cf)

ggplot(city_cf, aes(x = x, y = y, fill = log(R_n_hat))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(L_i))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(L_i/R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(Q_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(q_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(w_i))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

ggplot(city_cf, aes(x = x, y = y, fill = log(v_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
