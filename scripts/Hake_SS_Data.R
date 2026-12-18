######## WGBIE24 southern hake data from ICES ##########

rm( list=ls())

library(dplyr)


# Assessment info ------------------

assessment <- icesSAG::getSAG( 'hke.27.8c9a', 2024)

ss_stk <- r4ss::SSgetoutput( dirvec = "./data/WGBIE24", getcovar = F, verbose = FALSE)[[1]]

ss_stk_ts <- ss_stk$timeseries

biomass <- ss_stk_ts$Bio_all[ which(ss_stk_ts$Yr%in%assessment$Year & ss_stk_ts$Seas == 1)]

assessment <- assessment[,-c(14:ncol(assessment))]

for ( i in 1:nrow(assessment)) 
  assessment$catches[i] <- assessment$landings[i] + ifelse(is.na(assessment$discards[i]),0,assessment$discards[i])

assessment$biomass <- biomass

save( assessment, file = './input/Hake_SS_Data.RData')


# Size-spectra -----------------------

target_years <- 2015:2023
target_seas  <- 1
a <- ss_stk$Growth_Parameters$WtLen1[1]*1e3
b <- ss_stk$Growth_Parameters$WtLen2[1]


ss_sizespectra <- ss_stk$natlen %>%
  filter(Yr %in% target_years, Era == "TIME", Seas == target_seas, `Beg/Mid` == "B") %>%
  pivot_longer( cols = matches("^[0-9]+$"), names_to = "Length", values_to = "N") %>%
  mutate(Length = as.numeric(Length)) %>%
  mutate( W = a * (Length ^ b), Biomasa = N*1e3 * W) %>%
  group_by(Yr, Length, W) %>%
  summarise(N_anual = sum(N, na.rm = TRUE), B_anual = sum(Biomasa, na.rm = TRUE), .groups = "drop") %>%
  group_by(Length, W) %>%
  summarise( N = mean(N_anual, na.rm = TRUE), B = mean(B_anual, na.rm = TRUE), .groups = "drop") %>%
  arrange(W) %>%
  mutate( Delta_W = c(diff(W), mean(diff(W))), N_density = N / Delta_W, B_density = B / Delta_W)


save( ss_sizespectra, file = './input/SS_sizespectra.RData')
