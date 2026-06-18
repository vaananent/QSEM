library(dplyr)
library(tidyr)
library(stringr)
library(lfe)
library(cragg)
library(ivreg)
# Construct the Bartik IV

nat_emp <- read.csv("data/national_employment_2013-2023_clean.csv")
nat_emp_change <- nat_emp %>% pivot_wider(values_from = N, names_from = alue) %>%
  mutate(nat_emp = `KOKO MAA`-Helsinki-Espoo-Vantaa-Kauniainen) %>% group_by(toimiala) %>%
  mutate(lag = lag(nat_emp, n = 1, default = NA),
         change = nat_emp/lag) %>%
  filter(!is.na(change)) %>%
  select(vuosi, toimiala, change)
reg_emp_2015 <- read.csv("data/pks_pnro_tilastot_2015.csv") %>%
  select(posti_alue, starts_with("tp"), -c("tp_alku_a", "tp_jalo_bf","tp_palv_gu")) %>%
  rename("tyopy" = "tp_tyopy")
reg_emp_2015_share <- reg_emp_2015 %>%
  mutate(across(starts_with("tp"), function(x){x/tyopy})) %>%
  select(-tyopy, -tp_x_tunt)
reg_emp_2015_long <- reg_emp_2015 %>% pivot_longer(cols = !posti_alue, names_to = "toimiala") %>%
  filter(!(toimiala %in%c("tyopy", "tp_x_tunt"))) %>%
  mutate(toimiala = substr(toimiala, 4,4),
         toimiala = str_to_upper(toimiala))

dist <- read.csv("data/pks_pnro_distances.csv")
zero_cols <- which(dist == 0, arr.ind = T)
o <- order(zero_cols[ ,"row"])
zero_cols <- zero_cols[o, ]-1
colnames(dist) <- c("ID", dist$ID[zero_cols[ ,"col"]])
dist_long <- dist %>% pivot_longer(cols = !ID, values_to = "distance") %>%
  mutate(distance = ifelse(distance == 0, 1, distance),
         ID = str_pad(ID, 5, pad = "0"),
         name = str_pad(name, 5, pad = "0"))

bartik_own_region_share <- reg_emp_2015_share %>%
  mutate(tp_a_maat*nat_emp_change$change[1],
         tp_b_kaiv*nat_emp_change$change[2],
         tp_c_teol*nat_emp_change$change[3],
         tp_d_ener*nat_emp_change$change[4],
         tp_e_vesi*nat_emp_change$change[5],
         tp_f_rake*nat_emp_change$change[6],
         tp_g_kaup*nat_emp_change$change[7],
         tp_h_kulj*nat_emp_change$change[8],
         tp_i_majo*nat_emp_change$change[9],
         tp_j_info*nat_emp_change$change[10],
         tp_k_raho*nat_emp_change$change[11],
         tp_l_kiin*nat_emp_change$change[12],
         tp_m_erik*nat_emp_change$change[13],
         tp_n_hall*nat_emp_change$change[14],
         tp_o_julk*nat_emp_change$change[15],
         tp_p_koul*nat_emp_change$change[16],
         tp_q_terv*nat_emp_change$change[17],
         tp_r_taid*nat_emp_change$change[18],
         tp_s_muup*nat_emp_change$change[19],
         tp_t_koti*nat_emp_change$change[20],
         tp_u_kans*nat_emp_change$change[21]
         ) %>%
  mutate(bartik_own = select(., starts_with("tp")) %>% rowSums(na.rm = T),
         posti_alue = str_pad(posti_alue, width = 5, pad = "0")) %>%
  select(posti_alue, bartik_own)

bartik_share <- dist_long %>%
  left_join(bartik_own_region_share, by = c("name" = "posti_alue")) %>%
  mutate(bartik_dist = bartik_own/distance^0.23) %>%
  group_by(ID) %>%
  summarise(bartik = sum(bartik_dist))

bartik_own_region <- reg_emp_2015_long %>%
  left_join(nat_emp_change) %>%
  mutate(pred_emp = value*change) %>%
  group_by(vuosi, posti_alue) %>%
  summarise(bartik_own = sum(pred_emp)) %>%
  ungroup() %>%
  mutate(posti_alue = str_pad(posti_alue, width = 5, pad = "0"))


# Floorspace data
files <- list.files(path = "data", pattern="pks_pnro_tilastot", full.names = T)
myfiles <- lapply(files, read.csv)
floorspace <- bind_rows(myfiles)%>%
  select(vuosi, posti_alue, ra_asunn) %>% group_by(posti_alue) %>%
  mutate(lag = lag(ra_asunn, n = 1, default = NA),
         delta_floorspace = ra_asunn/lag) %>%
  filter(!is.na(delta_floorspace)) %>%
  select(vuosi, posti_alue, delta_floorspace)

# Price data
pks_hinnat <- read.csv("data/pks_asuntojen_hinta_2015_2023.csv") %>% group_by(zip_code) %>%
  mutate(lag = lag(price, n = 1, default = NA),
         delta_price = price/lag) %>%
  filter(!is.na(delta_price)) %>%
  select(year, zip_code, delta_price)

# Test different distance parameters
deltas <- seq(0.001, 0.1, by = 0.005)
result <- data.frame(delta = deltas, estimate = NA, std_err = NA, fstat =NA)
i <- 1
for (delta in deltas){
  bartik <- dist_long %>%
    left_join(bartik_own_region, by = c("name" = "posti_alue")) %>%
    mutate(bartik_dist = bartik_own*exp(-delta*distance/1000),
           dist_sum = ifelse(distance < 30000, exp(-delta*distance/1000), 0)) %>%
    group_by(vuosi, ID) %>%
    summarise(bartik = sum(bartik_dist)/sum(dist_sum))
  
  # Collect required data
  estimation_data <- pks_hinnat %>%
    left_join(floorspace, by = c("year" = "vuosi", "zip_code" = "posti_alue")) %>%
    mutate(zip_code = str_pad(zip_code, width = 5, pad = "0")) %>%
    left_join(bartik, by = c("year" = "vuosi", "zip_code" = "ID")) %>%
    filter(!is.na(delta_floorspace))
  
  # Estimate inverse housing supply elasticity
  first_stage <- lm(delta_price ~ log(bartik), data = estimation_data)
  summary(first_stage)
  inv_housing_e <- ivreg(delta_floorspace ~ delta_price + as.factor(zip_code) | bartik + as.factor(zip_code), data = estimation_data)
  inv_housing_e_fe <- felm(delta_floorspace ~ 1 | as.factor(zip_code) |( delta_price~ bartik), data = estimation_data)
  summary(inv_housing_e, robust = T)
  summary(inv_housing_e_fe, robust = T)
  result$estimate[i] <- summary(inv_housing_e, robust = T)$coefficients["delta_price", "Estimate"]
  result$std_err[i] <- sqrt(summary(inv_housing_e, robust = T)$vcov[2,2])
  result$fstat[i] <- summary(inv_housing_e, robust = T)$diagnostics["Weak instruments", "statistic"]
  i <- i+1
}
result
plot(log(estimation_data$delta_floorspace), log(estimation_data$delta_price))
plot(estimation_data$delta_floorspace, estimation_data$delta_price)
plot(log(estimation_data$bartik), estimation_data$delta_floorspace)
# No IV
summary(lm(delta_floorspace ~ delta_price, data = estimation_data))




