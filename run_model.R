# Clear the workspace to ensure a clean run of the model
rm(list = ls())

# Load the model and necessary packages
source("model.R")

# Data setup: Create a grid to represent the city structure

# ----Reproduce the results in Redding (2025) ----
size <- 21 # Define the size of the city as a 21x21 grid
city <- data.frame(
  origin = 1:(size*size), # Create a unique identifier for each cell in the grid
  x = rep(1:size, each = size), # x-coordinates for grid locations
  y = rep(1:size, times = size), # y-coordinates for grid locations
  B_bar_n = c(rep(1, size*size)) # Set residential fundamentals to 1 across all locations
) %>%
  # Set production fundamentals, with higher values at the city center ([2],[8])
  mutate(A_bar_n = case_when(x == ceiling(size/2) & y == ceiling(size/2) ~ 4,
                             x <= ceiling(size/2)+2 & y <= ceiling(size/2)+2 & x >= ceiling(size/2)-2 & y >= ceiling(size/2)-2 ~ 2,
                             TRUE ~ 1))


#Visualise the residential amenities
ggplot(city, aes(x = x, y = y, fill = B_bar_n)) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

#Visualise the production fundamentals
ggplot(city, aes(x = x, y = y, fill = A_bar_n)) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

# Transport network setup ([9])
g <- make_lattice(length = size, dim = 2)
g <- set_edge_attr(g, "weight", value = 1)
es <- matrix(nrow = 0, ncol = 2)
for(i in 1:(size*size)){
  e <- matrix(c(i, i+size+1, i, i-size+1), ncol = 2, byrow = T)
  es <- rbind(es, e)
}
out <- (es[ , 2] > size*size | es[ , 2] <= 1 )
es <- es[!out, ]
limit <- (es[ , 2] %% size) == 0
es <- es[!limit, ]
es <- as.vector(t(es))
g <- add_edges(g, es, attr = list(weight = rep(sqrt(2), length(es)/2)))

# Compute travel times using Dijkstra's algorithm ([9])
tau_ni <- distances(g, algorithm = "dijkstra")

# Counterfactual travel times
g_cf <- g
E(g_cf)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight <- E(g)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight/5
E(g_cf)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight <- E(g)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight/5
E(g_cf)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight <- E(g)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight/5
E(g_cf)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight <- E(g)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight/5

tau_ni_cf <- distances(g_cf, algorithm = "dijkstra")


# Run the model and visualise results

 city_r <- run_model(city = city, tau_ni = tau_ni)
 city_open <- run_model_open_city(city = city, tau_ni = tau_ni, U_bar = city_r$U, R_n = city_r$R_n, L_i = city_r$L_i)
 gamma((epsilon-1)/epsilon) * sum((B_n%*%t(w_i)^epsilon*(kappa_ni*P_n^alpha*Q_n^(1-alpha))^-epsilon))^(1/epsilon)
 u <- log(gamma((5-1)/5) *sum(((city_r$B_n %*% t(city_r$w_i))^5*(city_r$kappa_ni*city_r$Q_n^(1-0.75))^-5)^(1/5)) )
 
 
 u_t <- gamma((5-1)/5) * ((cv2m(city_r$B_n)*rv2m(city_r$w_i))^5*(city_r$kappa_ni*cv2m(city_r$Q_n)^(1-0.75))^-5)^(1/5)/(city_r$lambda_ni/rowSums(city_r$lambda_ni))
 gammaf <- gamma((5-1)/5)
 d_ij_eps <- (city_r$kappa_ni)^-5
 EQQ <- (cv2m(city_r$Q_n)^(-(1-0.75)*5))
 EBB <- (cv2m(city_r$B_n))^5
 EWW <- (rv2m(city_r$w_i))^5
 Ephi_ij <- d_ij_eps*EBB*EQQ*EWW
 Ephi <- sum(sum(Ephi_ij))
 Ubar <- gammaf*(Ephi^(1/5))
 
 hist(u)
# Invert the model
 inversion <- invert_model(w_init = city_r$w_i, B_init = 0.5, tau_ni = tau_ni, R_n = city_r$R_n, L_i = city_r$L_i, Q_n = city_r$Q_n, q_n = city_r$q_n,
                           H_n_R = city_r$H_n_R, H_n_L = city_r$H_n_L, psi = 0.25)

 city_cf <- run_model(city = city, tau_ni = tau_ni_cf)
 city_open_cf2 <- run_model(city = city, tau_ni = tau_ni_cf, open_city = T, U_bar = city_r$U, R_n = city_open$R_n, L_i = city_open$L_i)
 u_cf <- gamma((5-1)/5) * ((city_cf$B_n %*% t(city_cf$w_i))^5*(city_cf$kappa_ni*city_cf$Q_n^(1-0.75))^-5)^(1/5)
 
 hist(u/u_cf)
 # # # Utility change
 epsilon <- 5
 alpha <- 0.75
 B_hat <- (city_cf$B_n/city_r$B_n)
 w_hat <- city_cf$w_i /city_r$w_i
 kappa_hat <- as.matrix(city_cf$kappa_ni / city_r$kappa_ni)
 Q_hat <- city_cf$Q_n /city_r$Q_n
 U_hat <- (city_r$lambda_ni*((B_hat) %*% t(w_hat))^(epsilon) * (kappa_hat * (Q_hat)^(1-alpha))^-epsilon)^(1/epsilon)
 
 U_r <- city_r$U
 U_cf <- city_cf$U
 U_cf/U_r
 # Relative change in value of floorspace
 sum(city_cf$H_n_R*city_cf$Q_n + city_cf$H_n_L*city_cf$q_n)/sum(city_r$H_n_R * city_r$Q_n+ city_r$H_n_L * city_r$q_n)
 
 # Relative change in value of land
 (city_cf$H_n_R*city_cf$Q_n + city_cf$H_n_L*city_cf$q_n)/(city_r$H_n_R * city_r$Q_n+ city_r$H_n_L * city_r$q_n)
 
 # Relative gains in commuting costs
 t_hat <- sum(city_r$lambda_ni*city_r$kappa_ni/city_cf$kappa_ni)
 
 
 # Commuting lengths, baseline
 commuting_r <- as.data.frame(city_r$lambda_ni)
 
 commute_lengths_r <- data.frame(length = seq(from = 0, to = 26, by = 0.2), p = NA)
 t <- 1
 for (l in commute_lengths_r$length){
   commute_lengths_r$p[t] <- sum(commuting_r[tau_ni<=l])
   t <- t+1
 }
 city_r <- as.data.frame(city_r[1:10])
 
 # Commuting lengths, counterfactual
 commuting_cf <- as.data.frame(city_cf$lambda_ni)
 
 commute_lengths_cf <- data.frame(length = seq(from = 0, to = 26, by = 0.2), p = NA)
 t <- 1
 for (l in commute_lengths_cf$length){
   commute_lengths_cf$p[t] <- sum(commuting_cf[tau_ni<=l])
   t <- t+1
 }
 # Commuting travel time, counterfactual
 commute_tt_cf <- data.frame(length = seq(from = 0, to = 26, by = 0.2), p = NA)
 t <- 1
 for (l in commute_tt_cf$length){
   commute_tt_cf$p[t] <- sum(commuting_cf[tau_ni_cf<=l])
   t <- t+1
 }
 city_cf <- as.data.frame(city_cf[1:8])
 
 commute_lengths <- commute_lengths_r %>% rbind(commute_lengths_cf) %>%
   mutate(scenario = c(rep("baseline", nrow(commute_lengths_r)), rep("counterfactual", nrow(commute_lengths_cf))))
 
 commute_lengths_tt <- commute_lengths_r %>% rbind(commute_tt_cf) %>%
   mutate(scenario = c(rep("baseline", nrow(commute_lengths_r)), rep("counterfactual", nrow(commute_tt_cf))))
 

 
 
 ggplot(commute_lengths , aes(x = length, y = p, color = scenario)) +
   geom_step() +
   geom_vline(xintercept = 5)
 
 ggplot(commute_lengths_tt , aes(x = length, y = p, color = scenario)) +
   geom_step() +
   geom_vline(xintercept = 5)

 ggplot(city_r, aes(x = x, y = y, fill = log(R_n))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(L_i))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(L_i/R_n))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(Q_n))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(q_n))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(w_i))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = log(v_n))) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()

 ggplot(city_r, aes(x = x, y = y, fill = H_n_R/R_n)) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()
 
 ggplot(city_r, aes(x = x, y = y, fill = H_n_L/L_i)) +
   geom_point(shape = 22, size = 4) +
   scale_fill_viridis_c()
 
 
 
 H_n = 100 # Total amount of floorspace
 delta_B = 0.08 # Decay rate for residential externalities ([10])
 nu_B = 0. # Elasticity of agglomeration forces on residential amenities ([7])
 alpha = 0.75 # Share of income spent on consumption ([1])
 epsilon = 5   # Fréchet shape parameter for preference shocks ([5])
 beta = 0.8    # Labor's share in production ([1],[9])
 delta_A = 0.08 # Decay rate for production externalities ([8])
 nu_A = 0. # Elasticity of agglomeration forces on production ([8])
 kappa = 0.2   # Commuting cost parameter ([3])
 psi = 0.25 # Land share in construction expenditure
 P_n = 1 # Normalized price for the final good ([3],[5]))
 U_bar = 1.5217 # The reservation utility of the city
 l_i = rep(100, size*size) # Amount of developable land (required for construction sector)
 H_limit = rep(150, size*size) # Floorspace limit for the areas
 H_n_R = rep(50, size*size) # Residential floor space
 H_n_L = rep(50, size*size) # Commercial floor space
 w_i = rep(10, size*size) # Initial wage values ([4])
 v_n = rep(10, size*size) # Initial residential income
 R_n = rep(6000, size*size) # Initial number of residents
 L_i = rep(6000, size*size) # Initial number of workers
 Q_n = (1-alpha)*v_n*R_n/H_n_R # Initial residential floor space price
 q_n = ((1-beta)/beta)*w_i*L_i/H_n_L # Initial commercial floor space price
