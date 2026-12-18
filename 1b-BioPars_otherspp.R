# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~   Other spps biological parameters   ~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

rm(list=ls())

library(dplyr)
library(ggplot2)
library(plotly)
library(reshape)
library(sm)
library(mizer)
library(mizerExperimental)
library(rfishbase)
library(tidyr)

source( './scripts/aux_functions.R')


# L-W & vonB pars ------------------------
 
spp_pars <- data.frame( readxl::read_excel( "./data/spp_pars.xlsx"))
spp_pars <- spp_pars %>% mutate( l_max = l_inf)


## Plots --------

LW_df <- spp_pars %>%
  mutate(length = purrr::map(l_max, ~ seq(1, .x, length.out = 200))) %>%
  unnest(length) %>%
  mutate(weight = lwf(length, a, b))


VB_df <- spp_pars %>%
  mutate(age = purrr::map(l_max, ~ seq(0, 10, length.out = 200))) %>% 
  unnest(age) %>%
  mutate(length = alf(age, l_inf, kvb, al0))


lwp <- LW_df %>% ggplot(aes(x = length, y = weight, color = common)) +
  geom_line(linewidth = 1) + theme_bw() + labs( title = "Length–Weight relationship", 
    x = "Length (cm)", y = "Weight (g)", color = "Species")

lwp2 <- ggplotly(lwp)

for(i in seq_along(lwp2$x$data)){ lwp2$x$data[[i]]$visible <- "legendonly"}

lwp2


vbp <- VB_df %>% ggplot(aes(x = age, y = length, color = common)) +
  geom_line(linewidth = 1) + theme_bw() + labs( title = "Von Bertalanffy growth", 
    x = "Age (years)", y = "Length (cm)", color = "Species")

vbp2<- ggplotly(vbp)

for(i in seq_along(vbp2$x$data)){ vbp2$x$data[[i]]$visible <- "legendonly"}

vbp2
  

# ICES SAG --------------

library(icesSAG)

eng_enc_8 <- getSAG(stock="ane.27.8",year = 2025); tibble(eng_enc_8)
eng_enc_9a <- getSAG(stock="ane.27.9a",year = 2025); tibble(eng_enc_9a)
sar_pil_8c9a <- getSAG(stock="pil.27.8c9a",year = 2025); tibble(sar_pil_8c9a)
tra_tra_9a <- getSAG(stock="hom.27.9a",year = 2025); tibble(tra_tra_9a)
mic_pou_191214 <- getSAG(stock="whb.27.1-91214",year = 2025); tibble(mic_pou_191214)
sco_sco <- getSAG(stock="mac.27.nea",year = 2025); tibble(sco_sco)
meg_8c9a <- getSAG("meg.27.8c9a", year = 2025); tibble(meg_8c9a)
ldb_8c9a <- getSAG("ldb.27.8c9a", year = 2025); tibble(ldb_8c9a)
ank_8c9a <- getSAG("ank.27.8c9a", year = 2025); tibble(ank_8c9a)
mon_8c9a <- getSAG("mon.27.8c9a", year = 2025); tibble(mon_8c9a)


## SSB -------------------

engr_enc1 <- tibble(eng_enc_8)|> select(Year, SSB)
engr_enc2 <- tibble(eng_enc_9a)|> select(Year, SSB)

engr_enc <- bind_rows( engr_enc1 |> mutate(stock = "a"), engr_enc2 |> mutate(stock = "b")) |>
  group_by(Year) |> filter(n_distinct(stock) == 2) |>
  summarise(SSB = sum(SSB, na.rm = TRUE), .groups = "drop")


lepi_whi <- tibble(meg_8c9a)|> select(Year, SSB)
lepi_bos <- tibble(ldb_8c9a)|> select(Year, SSB)
sard_pil <- tibble(sar_pil_8c9a)|> select(Year, SSB)
trac_tra <- tibble(tra_tra_9a)|> select(Year, SSB)|> mutate(SSB=SSB*1.6)
micr_pou <- tibble(mic_pou_191214)|> select(Year, SSB)|> mutate(SSB=SSB*0.04)
scom_sco <- tibble(sco_sco)|> select(Year, SSB)|> mutate(SSB=SSB*0.04)
lopi_bud <- tibble(ank_8c9a)|> select(Year, SSB)
lopi_pis <- tibble(mon_8c9a)|> select(Year, SSB)

spp_ssb <- list( Eng_encr = engr_enc, Sar_pilc = sard_pil, Tra_trac = trac_tra,
  Mic_pout = micr_pou, Sco_scom = scom_sco, Lep_bosc = lepi_bos, Lep_whif = lepi_whi,
  Lop_pisc = lopi_pis, Lop_bude = lopi_bud)

spp_ssb_df <- purrr::imap_dfr(spp_ssb, ~ .x %>% filter(Year >= 2015, Year <= 2023) %>%
  summarise(SSB = mean(SSB, na.rm = TRUE)) %>% mutate(species = .y))

spp_ssb_df

full_ssb_df <- purrr::imap_dfr(spp_ssb, ~ .x  %>% mutate(species = .y))


## Catch --------------

lepi_whi2 <- get_catch(meg_8c9a)
lepi_bos2 <- get_catch(ldb_8c9a)
sard_pil2 <- get_catch(sar_pil_8c9a)
trac_tra2 <- get_catch(tra_tra_9a)|> mutate(catch=catch*1.6)
micr_pou2 <- get_catch(mic_pou_191214)|> mutate(catch=catch*0.04)
scom_sco2 <- get_catch(sco_sco)|> mutate(catch=catch*0.04)
lopi_bud2 <- get_catch(ank_8c9a)
lopi_pis2 <- get_catch(mon_8c9a)
engr_enc1 <- get_catch(eng_enc_8)
engr_enc2 <- get_catch(eng_enc_9a)

engr_enc2 <- bind_rows( engr_enc1 |> mutate(stock = "a"), engr_enc2 |> mutate(stock = "b")) |>
  group_by(Year) |> filter(n_distinct(stock) == 2) |>
  summarise(catch = sum(catch, na.rm = TRUE), .groups = "drop")

spp_catch <- list( Eng_encr = engr_enc2, Sar_pilc = sard_pil2, Tra_trac = trac_tra2,
  Mic_pout = micr_pou2, Sco_scom = scom_sco2, Lep_bosc = lepi_bos2, Lep_whif = lepi_whi2,
  Lop_pisc = lopi_pis2, Lop_bude = lopi_bud2)

spp_catch_df <- purrr::imap_dfr(spp_catch, ~ .x %>% filter(Year >= 2015, Year <= 2023) %>%
  summarise(catch = mean(catch, na.rm = TRUE)) %>% mutate(species = .y))

spp_catch_df

full_catch_df <- purrr::imap_dfr(spp_catch, ~ .x  %>% mutate(species = .y))


spp_pars$w_max <- lwf( spp_pars$l_inf, spp_pars$a, spp_pars$b)

save( spp_pars, spp_ssb, spp_ssb_df, spp_catch, spp_catch_df, full_catch_df, full_ssb_df,
      file = './input/Bio_Pars_spp.RData')

