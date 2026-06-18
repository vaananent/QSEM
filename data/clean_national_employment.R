library(dplyr)
#Read data
t <- read.csv2("data/national_employment_2013-2023.csv")

# Calculate observations for each year
n_toimialat <- length(unique(t$toimiala[t$toimiala!=""]))
n_alueet <- length(unique(t$alue))
n_obs_vuosi <- n_toimialat*n_alueet

vuodet <- rep(unique(t$vuosi[!is.na(t$vuosi)], na.rm = T), each = n_obs_vuosi)
toimialat <- rep(unique(t$toimiala[t$toimiala!=""]), each = n_alueet, times = length(unique(vuodet)))
t$vuosi <- vuodet
t$toimiala <- toimialat

write.csv(t, "data/national_employment_2013-2023_clean.csv", row.names = F)
