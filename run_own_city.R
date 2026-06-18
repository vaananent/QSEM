# Clear the workspace to ensure a clean run of the model
rm(list = ls())

# Load the model and necessary packages
source("model.R")

# Data setup: Create a grid to represent the city structure

size <- 21 # Define the size of the city as a 21x21 grid
city_new <- data.frame(
  origin = 1:(size*size), # Create a unique identifier for each cell in the grid
  x = rep(1:size, each = size), # x-coordinates for grid locations
  y = rep(1:size, times = size), # y-coordinates for grid locations
  B_bar_n = c(rep(1, size*size)) # Set residential fundamentals to 1 across all locations
) %>%
  # Set production fundamentals, with higher values at the city center ([2],[8])
  mutate(A_bar_n = case_when(x == ceiling(size/2) & y == ceiling(size/2) ~ 4,
                             x <= ceiling(size/2)+2 & y <= ceiling(size/2)+2 & x >= ceiling(size/2)-2 & y >= ceiling(size/2)-2 ~ 2,
                             y <= ceiling(size/2)+1 & y >= ceiling(size/2)-1 & x <= ceiling(size/6)+1 & x >= ceiling(size/6)-1 ~ 2,
                             y <= ceiling(size/2)+1 & y >= ceiling(size/2)-1 & x <= size-ceiling(size/6)+2 & x >= size-ceiling(size/6) ~ 2,
                             TRUE ~ 1),
         B_bar_n = case_when(x <= ceiling(size/6)+1 & x >= ceiling(size/6)-1 & y <= ceiling(size/6)+1 & y >= ceiling(size/6)-1 ~ 2,
                             x <= size-ceiling(size/6)+2 & x >= size-ceiling(size/6) & y <= size-ceiling(size/6)+2 & y >= size-ceiling(size/6) ~ 2,
                             x <= ceiling(size/6)+1 & x >= ceiling(size/6)-1 & y <= size-ceiling(size/6)+2 & y >= size-ceiling(size/6) ~ 2,
                             x <= size-ceiling(size/6)+2 & x >= size-ceiling(size/6) & y <= ceiling(size/6)+1 & y >= ceiling(size/6)-1 ~ 2,
                             TRUE ~ 1))
#Visualise the residential amenities
ggplot(city_new, aes(x = x, y = y, fill = B_bar_n)) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

#Visualise the production fundamentals
ggplot(city_new, aes(x = x, y = y, fill = A_bar_n)) +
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

# Union Jack railway
g_union_jack <- g
#E(g_union_jack)[seq(ceiling(size/6)-1, size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight <- E(g)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight/5
E(g_union_jack)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight <- E(g)[seq(ceiling(size/2), size^2, by = size)%--%seq(ceiling(size/2), size^2, by = size)]$weight/5
E(g_union_jack)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight <- E(g)[seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)%--%seq((ceiling(size/2)-1)*size+1, (ceiling(size/2)-1)*size+size, by = 1)]$weight/5
E(g_union_jack)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight <- E(g)[seq(1, size^2, by = size+1)%--%seq(1, size^2, by = size+1)]$weight/5
E(g_union_jack)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight <- E(g)[seq(size, size^2, by = size-1)%--%seq(size, size^2, by = size-1)]$weight/5

tau_ni_union_jack <- distances(g_union_jack, algorithm = "dijkstra")

# Connect work areas
g_work <- g
E(g_work)[seq((ceiling(size/2)-1)*size+4, (ceiling(size/2)-1)*size+size-3, by = 1)%--%seq((ceiling(size/2)-1)*size+4, (ceiling(size/2)-1)*size+size-3, by = 1)]$weight <- E(g)[seq((ceiling(size/2)-1)*size+4, (ceiling(size/2)-1)*size+size-3, by = 1)%--%seq((ceiling(size/2)-1)*size+4, (ceiling(size/2)-1)*size+size-3, by = 1)]$weight/5

tau_ni_work <- distances(g_work, algorithm = "dijkstra")

# Connect residential areas
g_residential <- g
E(g_residential)[seq((ceiling(size/6)-1)*size+4, (ceiling(size/6)-1)*size+size-3, by = 1)%--%seq((ceiling(size/6)-1)*size+4, (ceiling(size/6)-1)*size+size-3, by = 1)]$weight <- E(g)[seq((ceiling(size/6)-1)*size+4, (ceiling(size/6)-1)*size+size-3, by = 1)%--%seq((ceiling(size/6)-1)*size+4, (ceiling(size/6)-1)*size+size-3, by = 1)]$weight/5

tau_ni_residential <- distances(g_residential, algorithm = "dijkstra")

# Connect residential areas and downtown with a diagonal line
g_diag <- g
E(g_diag)[seq(67, size^2-3*size, by = size+1)%--%seq(67, size^2-3*size, by = size+1)]$weight <- E(g)[seq(67, size^2-3*size, by = size+1)%--%seq(67, size^2-3*size, by = size+1)]$weight/5
tau_ni_diag <- distances(g_diag, algorithm = "dijkstra")

# Connect residential areas and downtown with a diagonal line
g_rev_diag <- g
E(g_rev_diag)[seq(4*size-3, size^2-3*size, by = size-1)%--%seq(4*size-3, size^2-3*size, by = size-1)]$weight <- E(g)[seq(4*size-3, size^2-3*size, by = size-1)%--%seq(4*size-3, size^2-3*size, by = size-1)]$weight/5
tau_ni_rev_diag <- distances(g_rev_diag, algorithm = "dijkstra")

# Two diagonal lines
g_double_diag <- g
E(g_double_diag)[seq(67, size^2-3*size, by = size+1)%--%seq(67, size^2-3*size, by = size+1)]$weight <- E(g)[seq(67, size^2-3*size, by = size+1)%--%seq(67, size^2-3*size, by = size+1)]$weight/5
E(g_double_diag)[seq(4*size-3, size^2-3*size, by = size-1)%--%seq(4*size-3, size^2-3*size, by = size-1)]$weight <- E(g)[seq(4*size-3, size^2-3*size, by = size-1)%--%seq(4*size-3, size^2-3*size, by = size-1)]$weight/5
tau_ni_double_diag <- distances(g_double_diag, algorithm = "dijkstra")



# Run the model and visualise results

city_r <- run_model(city = city_new, tau_ni = tau_ni)
city_union_jack <- run_model(city = city_new, tau_ni = tau_ni_union_jack)
city_work <- run_model(city = city_new, tau_ni = tau_ni_work)
city_residential <- run_model(city = city_new, tau_ni = tau_ni_residential)
city_diag <- run_model(city = city_new, tau_ni = tau_ni_diag)
city_rev_diag <- run_model(city = city_new, tau_ni = tau_ni_rev_diag)
city_double_diag <- run_model(city = city_new, tau_ni = tau_ni_double_diag)

# Change in utility
U_r <- city_r$U
U_union_jack <- city_union_jack$U
U_work <- city_work$U
U_residential <- city_residential$U
U_diag <- city_diag$U
U_rev_diag <- city_rev_diag$U
U_double_diag <- city_double_diag$U
  
U_union_jack/U_r
U_work/U_r
U_residential/U_r
U_diag/U_r
U_rev_diag/U_r
U_double_diag/U_r

# Relative change in value of floorspace
sum(city_union_jack$Q_n + city_union_jack$q_n)/sum(city_r$Q_n + city_r$q_n)
sum(city_work$Q_n + city_work$q_n)/sum(city_r$Q_n + city_r$q_n)
sum(city_residential$Q_n + city_residential$q_n)/sum(city_r$Q_n + city_r$q_n)
sum(city_diag$Q_n + city_diag$q_n)/sum(city_r$Q_n + city_r$q_n)
sum(city_double_diag$Q_n + city_double_diag$q_n)/sum(city_r$Q_n + city_r$q_n)

# Relative gains in commuting costs
sum(city_r$lambda_ni*city_r$kappa_ni/city_union_jack$kappa_ni)
sum(city_r$lambda_ni*city_r$kappa_ni/city_work$kappa_ni)
sum(city_r$lambda_ni*city_r$kappa_ni/city_residential$kappa_ni)
sum(city_r$lambda_ni*city_r$kappa_ni/city_diag$kappa_ni)
sum(city_r$lambda_ni*city_r$kappa_ni/city_double_diag$kappa_ni)

#Visualizations
city_r_vis <- as.data.frame(city_r[1:10])
# Original residents
ggplot(city_r_vis, aes(x = x, y = y, fill = log(R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original workplaces
ggplot(city_r_vis, aes(x = x, y = y, fill = log(L_i))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original Workplaces per residents
ggplot(city_r_vis, aes(x = x, y = y, fill = log(L_i/R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original residential density
ggplot(city_r_vis, aes(x = x, y = y, fill = H_n_R/R_n)) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()


# Diagonal and double diagonal cities

city_diag_vis <- as.data.frame(city_diag[1:8])
# Original residents
ggplot(city_diag_vis, aes(x = x, y = y, fill = log(R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original workplaces
ggplot(city_diag_vis, aes(x = x, y = y, fill = log(L_i))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original Workplaces per residents
ggplot(city_diag_vis, aes(x = x, y = y, fill = log(L_i/R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

city_double_diag_vis <- as.data.frame(city_double_diag[1:8])
# Original residents
ggplot(city_double_diag_vis, aes(x = x, y = y, fill = log(R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original workplaces
ggplot(city_double_diag_vis, aes(x = x, y = y, fill = log(L_i))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
# Original Workplaces per residents
ggplot(city_double_diag_vis, aes(x = x, y = y, fill = log(L_i/R_n))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

# Residential floorspace price in different scenarios
ggplot(city_r_vis %>% left_join(city_double_diag_vis, by = c("x", "y")), aes(x = x, y = y, fill = log(Q_n.y/Q_n.x))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()
city_residential_vis <- as.data.frame(city_residential[1:8])
ggplot(city_r_vis %>% left_join(city_residential_vis, by = c("x", "y")), aes(x = x, y = y, fill = log(Q_n.y/Q_n.x))) +
  geom_point(shape = 22, size = 4) +
  scale_fill_viridis_c()

# ---- Invert the model ----
inversion <- invert_model(w_init = rep(1, 441), B_init = rep(1.5, 441), tau_ni = tau_ni, L_i = city_r$L_i, R_n = city_r$R_n, Q_n = city_r$Q_n, q_n = city_r$q_n)

# ---- Run counterfactual with inverted model ----
city_inverted <- data.frame(origin = 1:441, x = rep(1:21, each = 21), y = rep(1:21, 21),
                            A_bar_n = inversion$A_i, B_bar_n = inversion$B_n)
city_r_inv <- run_model(city = city_inverted, tau_ni = tau_ni)
u <- gamma((5-1)/5) * ((city_r_inv$B_n %*% t(city_r_inv$w_i))^5*(city_r_inv$kappa_ni*city_r_inv$Q_n^(1-0.75))^-5)^(1/5)

city_union_jack <- run_model(city = city_inverted, tau_ni = tau_ni_union_jack)

U_r <- city_r$U
U_union_jack <- city_union_jack$U
U_union_jack_dir <- city_union_jack$U

w_r <- city_r$w_i
w_r_inv <- city_r_inv$w_i
w_r/w_r_inv
plot(city_r$w_i, city_r_inv$w_i)
plot(city_r$L_i, city_r_inv$L_i)
plot(city_r$R_n, city_r_inv$R_n)
plot(city_r$H_n_R+city_r$H_n_L, city_r_inv$H_n_R+city_r_inv$H_n_L)

w_union_jack <- city_union_jack$w_i
w_union_jack_dir <- city_union_jack_dir$w_i


# Kilometrin rakennuskustannus
sum(city_r$w_i*city_r$L_i)*0.0084

sum(city_diag$w_i*city_diag$L_i)
sum(city_double_diag$w_i*city_double_diag$L_i)



