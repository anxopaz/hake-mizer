
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~   Catch data   ~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

rm(list=ls())


# Packages -------------

library(dplyr)
library(ggplot2)
library(plotly)
library(patchwork)
library(reshape)
library(sm)
library(mizer)
library(mizerExperimental)
library(tidyr)

source( './scripts/aux_functions.R')

plotdir <- c( './data/plots/catch/')
dir.create( path = plotdir, showWarnings = TRUE, recursive = TRUE)


# Years for average -------------

aver_y <- 2015:2023

years <- list( aver_y = aver_y,
               tp1 = 1996:2000,
               tp2 = 2008:2012,
               tp3 = 2019:2023)


# Southern Hake -----------------

## Biological parameters ---------------------
# 'Bio_Pars.R' script

load( './input/bio_pars.RData')


## Catch data ----------------------

catch <- read.csv("./data/Catch/Hake/catch 1994-2023.csv", header=T)
LFD3 <- read.csv("./data/Catch/Hake/LFDs 1994-2023.csv", header=T)

LFD3 <- LFD3[,-(4:5)]
names(LFD3)[4] <- "length"
LFD3$length <- as.numeric(gsub("len","",LFD3$length))
LFD3$fleet <- gsub("_fem","",LFD3$fleet)
LFD3$fleet <- gsub("_mal","",LFD3$fleet)
LFD3$fleet <- gsub("_ind","",LFD3$fleet)

LFD3$weight <- lwf(LFD3$length, a, b)


# Ordered gears

gear_names <- c("Art","ptArt","bakka","cdTrw","ptTrw","pair","palangre","vol","disc","PtSurv","SpSurv","cdSurv")
surv <- c( "PtSurv", "SpSurv", "cdSurv")


## Loop for time years ---------------------

catch_list <- catch_plot <- LFD_list <- LFDc_list <- LFD_plot <- LFD_sum <- catch_table <- 
  corLFD_list <- corLFDc_list <- corLFD_plot <- corLFD_sum <- 
  LFD_list_surv <- LFD_plot_surv <- LFD_sum_surv <- LFDc_list_surv <- 
  list()


for( i in 1:length(years)){
  
  iy <- years[[i]]
  cy <- names(years)[i]
  lengthy <- length(iy)
  
  cat(cy,'=', iy[1], '-',iy[lengthy],'\n' )
  
  ### Commercial fleets --------------
  
  #### Catch -------------------
  
  icatch <- catch %>% filter(year %in% iy)
  
  icatch <- icatch %>% mutate( fleet = recode( fleet, "baka" = "bakka", "volanta" = "vol", "pairTrw" = "pair")) %>% 
    arrange( factor( fleet, levels = gear_names)) 
  
  icatch_summary <- icatch %>% group_by(year, fleet) %>%
    summarise(total_amount = sum(amount, na.rm = TRUE), .groups = "drop")
  
  catch_list[[cy]] <- icatch_summary %>% group_by(fleet) %>%
    summarise(catch = mean(total_amount, na.rm = TRUE)*1e3, .groups = "drop")
  
 catch_plot[[cy]] <- catch_list[[cy]] %>% ggplot( aes(x = fleet, y = catch/1e+6, fill = fleet)) +
    geom_bar(stat = "identity", position = "stack") + guides(fill="none") +
    labs( title = 'Catch by fleet', y='average yield (t)') + theme_bw(); catch_plot[[cy]]
  
  
  #### LFD -------------
  
  iLFD <- LFD3 %>% filter(year %in% iy, !fleet %in% surv)
  
  iLFD_summary <- iLFD %>% group_by(year, fleet, length, weight) %>%
    summarise(total_number = sum(number, na.rm = TRUE), .groups = "drop")
  
  LFD_list[[cy]] <- iLFD_summary %>% group_by(fleet, length, weight) %>%
    summarise( number = mean(total_number, na.rm = TRUE), .groups = "drop")
  
  LFDc_list[[cy]] <- LFD_list[[cy]] %>% filter(fleet %in% gear_names) %>% 
    pivot_wider( names_from = fleet, values_from = number)
  
  LFD_plot[[cy]] <- LFD_list[[cy]] %>% ggplot( aes( x = length, color = fleet)) + 
    stat_density( aes( weight = number), adjust = 0.2, geom = "line", position = "identity") +
    theme_bw() + scale_x_continuous( n.breaks = 20) + 
    labs(title="Length distribution",x="length (cm)"); LFD_plot[[cy]]
  
  LFD_sum[[cy]] <- LFD_list[[cy]] %>% group_by(fleet) %>%
    summarise(catch = sum(weight * number, na.rm = TRUE), .groups = "drop") %>% 
    filter( !fleet %in% surv)
  
  
  ## Plots
  
  chn <- paste0( iy[1], '-',iy[length(iy)])

  print(catch_plot[[cy]])
  ggsave(paste0( plotdir, "Catch_",chn,".jpg"), width = 9, height = 7)
  
  print(LFD_plot[[cy]])
  ggsave(paste0( plotdir, "LDs_",chn,".jpg"), width = 9, height = 7)
  
  
  ## Check C vs LFD
  
  i_catch_comp <- data.frame( fleet = catch_list[[cy]]$fleet, catch_t = catch_list[[cy]]$catch/1e6, 
    catch_lfd = LFD_sum[[cy]]$catch/1e6, diff = catch_list[[cy]]$catch/LFD_sum[[cy]]$catch)
  
  catch_table[[cy]] <- rbind( i_catch_comp, data.frame( fleet = 'TOTAL (t)', catch_t = sum(catch_list[[cy]]$catch)/1e6, 
    catch_lfd = sum(LFD_sum[[cy]]$catch)/1e6, diff = sum(catch_list[[cy]]$catch)/sum(LFD_sum[[cy]]$catch)))
  
  print(catch_table[[cy]])
  
  
  #### Corrected LFD ---------------------------
  # (N_LFD = N_Catch) 
  
  iLFD <- LFD3 %>% filter(year %in% iy, !fleet %in% surv) %>%
    left_join(i_catch_comp %>% select(fleet, diff), by = "fleet") %>%
    mutate(number = number * diff) %>% select(-diff)
  
  iLFD_summary <- iLFD %>% group_by(year, fleet, length, weight) %>%
    summarise(total_number = sum(number, na.rm = TRUE), .groups = "drop")
  
  corLFD_list[[cy]] <- iLFD_summary %>% group_by(fleet, length, weight) %>%
    summarise( number = mean(total_number, na.rm = TRUE), .groups = "drop")
  
  corLFDc_list[[cy]] <- corLFD_list[[cy]] %>% 
    filter(fleet %in% gear_names) %>% pivot_wider( names_from = fleet, values_from = number)
  
  corLFD_plot[[cy]] <- corLFD_list[[cy]] %>% ggplot( aes( x = length, color = fleet)) + 
    stat_density( aes( weight = number), adjust = 0.2, geom = "line", position = "identity") +
    theme_bw() + scale_x_continuous( n.breaks = 20) + 
    labs(title="Length distribution",x="length (cm)"); LFD_plot[[cy]]
  
  corLFD_sum[[cy]] <- corLFD_list[[cy]] %>% group_by(fleet) %>%
    summarise(catch = sum(weight * number, na.rm = TRUE), .groups = "drop") %>% 
    filter( !fleet %in% surv)
  
  
  ### Surveys --------------- 
  
  #### LFD -------------
  
  iLFD_surv <- LFD3 %>% filter(year %in% iy, fleet %in% surv)
  
  iLFD_summary_surv <- iLFD_surv %>% group_by(year, fleet, length, weight) %>%
    summarise(total_number = sum(number, na.rm = TRUE), .groups = "drop")
  
  LFD_list_surv[[cy]] <- iLFD_summary_surv %>% group_by(fleet, length, weight) %>%
    summarise( number = mean(total_number, na.rm = TRUE), .groups = "drop")
  
  LFDc_list_surv[[cy]] <- LFD_list_surv[[cy]] %>% filter(fleet %in% gear_names) %>% 
    pivot_wider( names_from = fleet, values_from = number)
  
  LFD_plot_surv[[cy]] <- LFD_list_surv[[cy]] %>% ggplot( aes( x = length, color = fleet)) + 
    stat_density( aes( weight = number), adjust = 0.2, geom = "line", position = "identity") +
    theme_bw() + scale_x_continuous( n.breaks = 20) + 
    labs(title="Length distribution",x="length (cm)")
  
  LFD_sum_surv[[cy]] <- LFD_list_surv[[cy]] %>% group_by(fleet) %>%
    summarise(catch = sum(weight * number, na.rm = TRUE), .groups = "drop") %>% 
    filter( fleet %in% surv)
  
  print(LFD_plot_surv[[cy]])
  ggsave(paste0( plotdir, "Surv-Catch-LDs_",chn,".jpg"), width = 9, height = 7)
  
  cat('\n \n')
  
}



## Average years -----------

Catch <- catch_list[['aver_y']]
LFD <- LFD_list[['aver_y']]
LFDc <- LFDc_list[['aver_y']]
LFDs <- LFD_sum[['aver_y']]
corLFD <- corLFD_list[['aver_y']]
corLFDc <- corLFDc_list[['aver_y']]
corLFDs <- corLFD_sum[['aver_y']]


pdf(paste0( plotdir, "Catch.pdf"), width = 10, height = 6, onefile = TRUE)
print(catch_plot[['aver_y']])
dev.off()

print(catch_plot[['aver_y']])


pdf(paste0( plotdir, "LFD.pdf"), width = 10, height = 6, onefile = TRUE)
print(LFD_plot[['aver_y']])
dev.off()

print(LFD_plot[['aver_y']])


pdf(paste0( plotdir, "Surveys-LFD.pdf"), width = 10, height = 6, onefile = TRUE)
print(LFD_plot_surv[['aver_y']])
dev.off()

print(LFD_plot_surv[['aver_y']])


## Comparison (Catch - LFDs) ------------------

catch_table$aver_y

data.frame( fleet = Catch$fleet, catch_t = Catch$catch/1e6, 
            catch_lfd = corLFDs$catch/1e6, diff = Catch$catch/corLFDs$catch)


## Save --------------------

save( aver_y, years, corLFD_list, corLFDc_list, corLFD_sum, corLFD, corLFDc, corLFDs, 
      LFD_list_surv, LFD_sum_surv, LFDc_list_surv, file = './input/Catch.RData')



# Annual LFDs for all years -----------------------------

catch_annual <- catch |>
  mutate( fleet = recode( fleet,
      "baka" = "bakka", "volanta" = "vol", "pairTrw" = "pair")) |>
  group_by(year, fleet) |>
  summarise( catch = sum(amount, na.rm = TRUE) * 1e3, .groups = "drop")


lfd_annual <- LFD3 |>
  filter(!fleet %in% surv) |>
  group_by(year, fleet, length, weight) |>
  summarise( number = sum(number, na.rm = TRUE), .groups = "drop")


correction_factors <- lfd_annual |>
  group_by(year, fleet) |>
  summarise( catch_lfd = sum(weight * number, na.rm = TRUE), .groups = "drop") |>
  full_join( catch_annual, by = c("year", "fleet")) |>
  mutate( correction_factor = case_when( catch_lfd > 0 & !is.na(catch) ~ catch / catch_lfd,
      catch_lfd == 0 & catch == 0 ~ 0, TRUE ~ NA_real_))


full_lfd <- lfd_annual |>
  left_join( correction_factors |>
      select(year, fleet, correction_factor),by = c("year", "fleet")) |>
  mutate( number = number * correction_factor) |>
  select( year, fleet, length, weight, number) |>
  arrange( year, factor(fleet, levels = gear_names), length)


full_lfd_c <- full_lfd |>
  filter(fleet %in% gear_names) |>
  pivot_wider( names_from = fleet, values_from = number, values_fill = 0) |>
  arrange(year, length)


full_lfd_s <- full_lfd |>
  group_by(year, fleet) |>
  summarise( catch = sum(weight * number, na.rm = TRUE), .groups = "drop") |>
  arrange( year, factor(fleet, levels = gear_names))


save( full_lfd, full_lfd_c, full_lfd_s, file = './input/full_hake_catch.RData')
