# Load packages
library(readr)
library(dplyr)
library(stringr)

# 1) Read the raw data
# - The sample shows semicolon-separated fields with quotes.
# - Treat "." and "..." as missing; these appear in the source.
# - Adjust the file path as needed.
raw <- read_delim(
  file = "data/pks_asuntojen_hinta_2015-2023_raaka.csv",     # <-- change to your file
  delim = ";",
  na = c(".", "..."),
  trim_ws = TRUE,
  locale = locale(encoding = "UTF-8")
)

# 2) Standardize column names (adjust if your file uses slightly different headers)
# From the sample:
#   "Vuosi" (year)
#   "Postinumero" (ZIP + area name)
#   "Talotyyppi" (dwelling type)
#   "Neliöhinta (EUR/m2)" (price per m2)
# [1]
data <- raw %>%
  rename(
    year = `Vuosi`,
    postinumero_text = `Postinumero`,
    dwelling_type = `Talotyyppi`,
    price_eur_m2 = `Hinta`
  )

# 3) Extract the 5-digit ZIP code from the 'Postinumero' text
#    e.g., "00100 Helsinki keskusta - Etu-Töölö (Helsinki)" -> "00100"
data <- data %>%
  mutate(zip_code = str_extract(postinumero_text, "\\b\\d{5}\\b"))

# 4) Compute the average price per ZIP–year across dwelling types
#    (unweighted mean across all available dwelling types for that ZIP–year)
avg_by_zip_year <- data %>%
  group_by(zip_code, year) %>%
  summarise(
    price = mean(price_eur_m2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(price = ifelse(is.nan(price), NA_real_, price))

# 5) Keep only the requested columns
result <- avg_by_zip_year %>%
  select(zip_code, year, price) %>%
  filter(!is.na(price)) %>%
  group_by(zip_code) %>%
  mutate(n = n()) %>%
  filter(n == 9) %>%
  ungroup()

# 6) Write out if needed
write_csv(result, "data/pks_asuntojen_hinta_2015_2023.csv")

