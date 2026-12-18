
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~   Hake's MIZER model  ~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #


rm(list=ls())

library(dplyr)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(plotly)
library(reshape)
library(sm)
library(mizer)
library(mizerEcopath)
library(TMB)
library(rlang)

source( './scripts/aux_functions.R')
# source( './allometric/new_funs.R')


# Load data ----------------------------

load( './input/Bio_Pars.RData')     # './1-Bio_Pars.R' with Biological Parameters
load( './input/Catch.RData')   # './2-Catch.R' with Catch and LFD data
load( './input/Hake_SS_Data.RData')   # './scripts/WGBIE24.R' WGBIE assessment results


# MIZER model --------------------------------

## Species params

sp <- bio_pars@species_params |>
  select(species, w_mat, age_mat, w_max, a, b, pred_kernel_type, beta, sigma)

# Biomass
quantity <- 'biomass' # 'SSB'
ss_biomass <- assessment[,quantity][assessment$Year %in% aver_y]*1e6  # SS biomass (tonnes to grams)
obs_q <- sum(ss_biomass)/length(aver_y); obs_q/1e6 
b_min <- lwf(4,a,b); b_min   # SS smallest size is 4 cm
sp$biomass_observed <- obs_q
sp$biomass_cutoff <- b_min

# # Max and min size
l_max <- ceiling( Linf_f)  # ceiling( Linf)
# l_max <- 1.001 * max(corLFD$length + 1, na.rm = TRUE)   # from landings
sp$w_max <- lwf(l_max, sp$a, sp$b)

# Mortality exponent (from SS)
sp$d <- -0.1217


## Allometric params

load('./input/Bio_Pars_spp.RData')
maxweight <- 1.001 * max( spp_pars$w_max, sp$w_max)  ## for multispecies weight grid

# We now set up a Hake model with power law encounter rate and power law mortality rate.
hake_model <- newAllometricParams( sp, max_w = maxweight)


## Fishing (1 gear) -------------------------

# # We work with only one "Total" gear
# gp <- data.frame(
#   gear = "Total", species = "Hake", catchability = 1,
#   sel_func = "sigmoid_length",
#   l50 = 30,
#   l25 = 28,
#   yield_observed = sum(corLFDs$catch)
# )
# 
# gear_params(hake_model) <- gp
# initial_effort(hake_model) <- 1
# 
# # Set initial catchability to get the observed yield
# # This will be calibrated properly in `matchCatch()` below.
# yield <- getYield(hake_model)
# gp$catchability <- gp$yield_observed / yield
# gear_params(hake_model) <- gp
# 
# # Transform landings data to required shape, adding landings from
# # all gears to give total landings
# catch_onefleet <- corLFD |> group_by(length) |> summarise(catch = sum(number)) |>
#   mutate( dl = 1, species = 'Hake', gear = "Total")
# 
# 
# ### MatchCatch
# 
# hake_model_onefleet <- matchCatch(hake_model, catch = catch_onefleet)
# plotYieldVsSize(hake_model_onefleet, x_var = "Length", catch = catch_onefleet)


## Fishing (different gears) -------------------------

catch_allfleets <- corLFD |>
  mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
  select( length, catch, dl, species, gear)

catch_allfleets <- catch_allfleets %>%
  mutate(length = pmin(length, l_max - 1)) %>%
  group_by(gear, species, dl, length) %>%
  summarise(catch = sum(catch), .groups = "drop") %>%
  arrange(gear, length)

gear_names <- unique( catch_allfleets$gear)

gp <- data.frame(
  gear = gear_names, 
  species = "Hake",
  sel_func = ifelse( gear_names %in% c('palangre','vol'), 'sigmoid_length', 'double_sigmoid_length'),
  l50 =       c( 28.6, 30.7, 29.8, 14.8, 27.5, 30.3, 51.2, 54.9, 16.1),
  l25 =       c( 23.8, 28.5, 27.4, 13.0, 26.6, 28.1, 47.5, 51.3, 13.5),
  l50_right = c( 38.3, 33.6, 42.0, 20.6, 33.1, NA,   58.0, 54.4, NA  ),
  l25_right = c( 43.3, 45.0, 47.8, 27.0, 38.9, NA,   67.9, 60.8, NA  ),
  yield_observed = corLFDs$catch,
  catchability = corLFDs$catch/sum(corLFDs$catch))

gear_params(hake_model) <- gp

initial_effort(hake_model) <- 1


### MatchCatch

hake_model_fleets <- matchCatch( hake_model, catch = catch_allfleets)

plotYieldVsSizeByGear(hake_model_fleets, catch = catch_allfleets)
plotBiomass( project(hake_model_fleets, t_max=10))


## Surveys ---------------------

# surveys_sum <- LFD_sum_surv$aver_y
# surveys_data <- LFD_list_surv$aver_y
# 
# 
# ### All in one survey
# 
# onesurvey <- surveys_data |> group_by(length) |> summarise(catch = sum(number)) |>
#   mutate( dl = 1, species = 'Hake', gear = "Surveys")
# 
# max_length <- onesurvey %>% filter(catch == max(catch)) %>% ungroup()
# 
# surv_names <- unique( onesurvey$gear)
# 
# gp <- data.frame(
#   gear = surv_names,
#   species = "Hake",
#   sel_func = rep( 'sigmoid_length', length(surv_names)),
#   l50 = max_length$length*0.8,
#   l25 = max_length$length*0.7,
#   l50_right = rep( NA, length(surv_names)),
#   l25_right = rep( NA, length(surv_names)),
#   yield_observed = sum(surveys_sum$catch),
#   catchability = 1)
# 
# gear_params(hake_model) <- gp
# 
# initial_effort(hake_model) <- 1
# 
# 
# ### MatchCatch
# 
# hake_model_onesurvey <- matchCatch(hake_model, catch = onesurvey)
# plotYieldVsSizeByGear(hake_model_onesurvey, catch = onesurvey)


### Separated surveys

# surveys <- surveys_data |>
#   mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
#   select( length, catch, dl, species, gear)
# 
# max_length <- surveys %>% group_by(gear) %>%
#   filter(catch == max(catch)) %>% ungroup()
# 
# surv_names <- unique( surveys$gear)
# 
# gp <- data.frame(
#   gear = surv_names,
#   species = "Hake",
#   sel_func = rep( 'sigmoid_length', length(surv_names)),
#   l50 = max_length$length*0.8,
#   l25 = max_length$length*0.7,
#   l50_right = rep( NA, length(surv_names)),
#   l25_right = rep( NA, length(surv_names)),
#   yield_observed = surveys_sum$catch,
#   catchability = surveys_sum$catch/sum(surveys_sum$catch))
# 
# gear_params(hake_model) <- gp
# 
# initial_effort(hake_model) <- 1
# 
# 
# ### MatchCatch
# 
# hake_model_surveys <- matchCatch(hake_model, catch = surveys)
# plotYieldVsSizeByGear(hake_model_surveys, catch = surveys)


## All catch data ------------

# surveys <- surveys_data |>
#   mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
#   select( length, catch, dl, species, gear) |>
#   mutate( gear = paste0('y_', gear))      # to maintain alphabetical order
# 
# all_c <- rbind( catch_allfleets, surveys); all_c
# 
# gear_names <- c( unique( catch_allfleets$gear), unique( surveys$gear))
# 
# gp <- data.frame(
#   gear = gear_names,
#   species = "Hake",
#   sel_func = ifelse( gear_names %in% c('palangre','vol'), 'sigmoid_length', 'double_sigmoid_length'),
#   l50 =       c( 30, 30, 30, 15, 30, 50, 30, 30, 50, max_length$length*0.7),
#   l25 =       c( 25, 25, 25, 10, 25, 45, 25, 25, 45, max_length$length*0.6),
#   l50_right = c( 35, 35, 35, 20, 35, NA, 35, 35, NA, max_length$length*1.1),
#   l25_right = c( 40, 40, 40, 25, 40, NA, 40, 40, NA , max_length$length*1.2),
#   yield_observed = c(corLFDs$catch,surveys_sum$catch),
#   catchability = c(corLFDs$catch,surveys_sum$catch)/sum(corLFDs$catch,surveys_sum$catch))
# 
# # gp <- data.frame(
# #   gear = gear_names,
# #   species = "Hake",
# #   sel_func = ifelse( gear_names == 'palangre', 'sigmoid_length', 'double_sigmoid_length'),
# #   l50 =       c( 28.6, 30.7, 29.8, 14.8, 27.5, 30.3, 51.2, 54.9, 16.1, max_length$length*0.7),
# #   l25 =       c( 23.8, 28.5, 27.4, 13.0, 26.6, 28.1, 47.5, 51.3, 13.5, max_length$length*0.6),
# #   l50_right = c( 38.3, 33.6, 42.0, 20.6, 33.1, NA,   58.0, 54.4, 60, max_length$length*1.3),
# #   l25_right = c( 43.3, 45.0, 47.8, 27.0, 38.9, NA,   67.9, 60.8, 65 , max_length$length*1.4),
# #   yield_observed = c(corLFDs$catch,surveys_sum$catch),
# #   catchability = c(corLFDs$catch,surveys_sum$catch)/sum(corLFDs$catch,surveys_sum$catch))
# 
# gear_params(hake_model) <- gp
# 
# initial_effort(hake_model) <- 1
# 
# ### MatchCatch
# 
# hake_m <- matchCatch(hake_model, catch = all_c)
# plotYieldVsSizeByGear(hake_m, catch = all_c)
# plotYieldVsSizeByGear(hake_model_fleets, catch = catch_allfleets)





## Save ----------------------

hake_model <- hake_model_fleets
hake_catch <- catch_allfleets

save( hake_model, hake_catch, file = './output/hake_model.RData')


### Check repro_level

hake_model_0 <- setBevertonHolt( hake_model, reproduction_level = 0)
hake_model_0@species_params$erepro

hake_model_99 <- setBevertonHolt( hake_model, reproduction_level = 0.99)
hake_model_99@species_params$erepro

hake_model_erepro05 <- setBevertonHolt( hake_model, erepro = 0.5)
getReproductionLevel( hake_model_erepro05)


## Simulations ---------------

sim12 <- project(hake_model, effort = 1.2, t_max = 12, t_save = 0.2)
plotBiomass(sim12)


## Metabolism -----------

hake_model_d <- metab_and_dens( hake_model, ks = bio_pars@species_params$ks)
plotBiomass( project(hake_model_d, t_max = 8))

yieldf <- plotYieldVsF(hake_model_d, species = 'Hake', F_range = seq(0, 4, 0.2)); yieldf
max(yieldf$data$yield)/1e6; yieldf$data$F[which.max(yieldf$data$yield)]



# Comparison SS - MIZER ---------------------------------

## Size-spectra -----------------

load('./input/SS_sizespectra.RData')

plotSpectra(hake_model, resource = FALSE)
mizer_sizespectra <- plotSpectra(hake_model, resource = FALSE, return_data = TRUE)

mizer_data <- mizer_sizespectra %>%
  select(W = w, Value = value) %>%
  mutate(Model = "Mizer")

ss3_interp <- data.frame(
  W = mizer_data$W, Value = approx( x = ss_sizespectra$W, y = ss_sizespectra$B_density, 
    xout = mizer_data$W, method = "linear", rule = 1)$y, Model = "Stock Synthesis") %>%
  filter(!is.na(Value))

sizespectradf <- rbind(mizer_data, ss3_interp)

ggplot( sizespectradf, aes(x = W, y = Value, color = Model)) +
  geom_line(size = 1.2) +
  scale_x_log10( name = "Weight [g]", labels = scales::trans_format("log10", scales::math_format(10^.x)), limits = c( 10, NA)) +
  scale_y_log10( name = "Biomass density [B / dW]", labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  theme_minimal(base_size = 14) +
  labs( title = "Size-Spectra Comparison") +
  theme( legend.position = "bottom")



## Mortality ----------------

zdf <- data.frame( w = hake_model@w, Z = getZ(hake_model)[1,], FM = getFMort(hake_model)[1,],
                   M = getExtMort(hake_model)[1,])

zdf$Z == zdf$FM + zdf$M

ggplot(zdf, aes(x = w)) +
  geom_ribbon(aes(ymin = 0, ymax = M, fill = "External (M)"), alpha = 0.7) +
  geom_ribbon(aes(ymin = M, ymax = Z, fill = "Fishing Mortality (F)"), alpha = 0.7) +
  geom_line(aes(y = Z, colour = "Total (Z)"), linewidth = 1.2) +
  scale_fill_manual( name = "", values = c("External (M)" = "steelblue", "Fishing Mortality (F)" = "firebrick")) +
  scale_colour_manual( name = "", values = c("Total (Z)" = "black")) +
  scale_x_log10( name = "Weight [g]", labels = scales::trans_format("log10", scales::math_format(10^.x)), limits = c( 10, NA)) + ylim(NA, 2.5) +
  theme_minimal(base_size = 14) +
  labs(x = "Weight [g]", y = "Mortality")


M <- replist$Natural_Mortality_Bmark          # Mean of both sexes
NatM <- ( as.numeric(subset( M, Seas==1 & Settlement==1 & Sex==1)[-(1:4)]) + 
            as.numeric(subset( M, Seas==1 & Settlement==1 & Sex==2)[-(1:4)]))/2    

weights <- lwf( c(4, alf( 0:15, Linf, Kvb, al0)[-1]),a,b)
weights <- lwf( alf( 0:15, Linf, Kvb, al0),a,b)

mscale <- hake_model@species_params$mu_mat/mu0_rel

mdf <- rbind( data.frame( Weight = weights, Type = 'SS (Average)', Mortality = NatM),
  data.frame( Weight = weights, Type = 'SS (Rescaled)', Mortality = NatM*mscale),
  data.frame( Weight = weights, Type = 'SS (Fitted)', Mortality = mu0*mscale*weights^(d)),
  data.frame( Weight = hake_model@w, Type = 'MIZER', Mortality = getExtMort(hake_model)[1,]))

ggplot( mdf, aes( x = Weight, y = Mortality, color = Type)) + theme_bw() + 
  geom_line() + geom_point() + xlim(10, max(weights)) + ylim(NA, 2) + 
  theme(legend.title=element_blank())



## Growth ---------------

mizergrowth <- plotGrowthCurves(hake_model)$data
gage <- mizergrowth$Age

grdf <- data.frame( 
  Age = gage, Mizer = mizergrowth$value, 
  ss_f = lwf( c(4, alf(gage, Linf_f, Kvb, al0_f)[-1]), a, b), 
  # ss_m = lwf( alf(gage, Linf_m, Kvb, al0_m), a, b), 
  # ss_mean = lwf( alf(gage, Linf, Kvb, al0), a, b), 
  ss_l130 = lwf( c(4, alf(gage, wlf(hake_model@species_params$w_max, a, b), Kvb, al0)[-1]), a, b))

head(grdf); tail(grdf)

grdf %>% pivot_longer( cols = -Age) %>% mutate( Weight = value, Model = name) %>%
  ggplot( aes(x = Age, y = Weight, color = Model)) + geom_line() + 
  theme_bw()

grdf %>% pivot_longer( cols = -Age) %>% mutate( Weight = value, Model = name) %>%
  ggplot( aes(x = Age, y = Weight, color = Model)) + geom_line() + 
  xlim(0,5) + ylim(0,2500) + 
  theme_bw()



# # Cannibalism ----------------------
# 
# model <- hake_model
# 
# resource_params(model)$w_pp_cutoff <- 1
# model <- alignResource(model)
# 
# # Set reproduction level
# model <- setBevertonHolt(model, reproduction_level = 0.6)
# 
# # Set feeding level
# model@species_params$p <- model@species_params$n
# model <- setFeedingLevels(model, 0.6, 0.2)
# 
# load( 'data/Diet.RData')
# pcann <- diet_tp$aver_y$Percentage[which(diet_tp$aver_y$Prey == 'Merluccius merluccius')]; pcann
# 
# diet_matrix <- matrix( c(pcann, 1-pcann), ncol = 2,
#                        dimnames = list( predator = "Hake", prey = c("Hake", "other")))
# 
# model <- matchDiet(model, diet_matrix)
# 
# # Set resource level
# model <- setResourceInteraction(model, resource_dynamics = "resource_semichemostat")
# resource_level(model) <- 1/2
# 
# plotDietX(model)
# plotDeath(model)
# model@interaction
# model@species_params$interaction_resource
# 
# cannibal_hake_model <- model
# 
# model2 <- hake_model
# 
# resource_params(model2)$w_pp_cutoff <- 1
# model2 <- alignResource(model2)
# 
# # Set reproduction level
# model2 <- setBevertonHolt(model2, reproduction_level = 0.6)
# 
# # Set feeding level
# model2@species_params$p <- model2@species_params$n
# model2 <- setFeedingLevels(model2, 0.6, 0.2)
# 
# 
# # Set resource level
# model2 <- setResourceInteraction(model2, resource_dynamics = "resource_semichemostat")
# resource_level(model2) <- 1/2
# 
# plotDietX(model)
# plotDeath(model)
# model@interaction
# model@species_params$interaction_resource
# 
# plotDietX(model2)
# plotDeath(model2)
# model@interaction
# model@species_params$interaction_resource
# 
# cannibal_hake_model <- model
# 
# plotSpectra2(model2,model)
# 
# 
# ## Comparison
# 
# # bio12 <- melt(getBiomass(sim12))
# # bio12$Cannibalism <- "Off"
# # bio_cannibal12 <- melt(getBiomass(sim_cannibal12))
# # bio_cannibal12$Cannibalism <- "On"
# # bio <- rbind(bio12, bio_cannibal12)
# # ggplot(bio) + geom_line(aes(x = time, y = value, colour = Cannibalism)) 
# 
# yieldf2 <- plotYieldVsF(cannibal_hake_model, species = 'Hake', F_range = seq(0, 1.2, 0.02)); yieldf2
# max(yieldf2$data$yield); yieldf2$data$F[which.max(yieldf2$data$yield)]





# Time periods --------------------------------

# Loop for time periods

tpdir <- paste0( getwd(), '/output/time_periods/')
dir.create( path = tpdir, showWarnings = TRUE, recursive = TRUE)

for(i in 1:length(years)){
  names(years)[[i]] <- paste0( years[[i]][1],' - ', years[[i]][length(years[[i]])])}

onefleet_mods <- fleets_mods <- onesurvey_mods <- surveys_mods <- cannibal_mods <-
  tp_mods <- list()


for( i in 1:length(years)){

  ny <- names(years)[i]
  vy <- years[[i]]
  ychar <- paste0( vy[1],'-',vy[length(vy)])

  catch_sum <- corLFD_sum[[i]]
  catch_data <- corLFD_list[[i]]

  surveys_sum <- LFD_sum_surv[[i]]
  surveys_data <- LFD_list_surv[[i]]

  sp <- bio_pars@species_params |>
    select(species, w_mat, age_mat, w_max, a, b, n, pred_kernel_type, beta, sigma)

  quantity <- 'biomass' # 'SSB'
  ss_biomass <- sum(assessment[,quantity][assessment$Year %in% vy]*1e6)/length(vy)
  b_min <- lwf(4,a,b)
  sp$biomass_observed <- ss_biomass
  sp$biomass_cutoff <- b_min

  l_max <- 1.001 * max(catch_data$length + 1, na.rm = TRUE)
  sp$w_max = lwf(l_max, sp$a, sp$b)

  sp$d <- -0.1217

  ihake_model <- newAllometricParams(sp)

  gp <- data.frame( gear = "Total", species = "Hake", catchability = 1,
    sel_func = "sigmoid_length", l50 = 30, l25 = 28,
    yield_observed = sum(catch_sum$catch))

  gear_params(ihake_model) <- gp
  initial_effort(ihake_model) <- 1

  yield <- getYield(ihake_model)
  gp$catchability <- gp$yield_observed / yield
  gear_params(ihake_model) <- gp

  catch_onefleet <- catch_data |> group_by(length) |> summarise(catch = sum(number)) |>
    mutate( dl = 1, species = 'Hake', gear = "Total")

  ihake_model_onefleet <- matchCatch(ihake_model, catch = catch_onefleet)
  plotYieldVsSize(ihake_model_onefleet, x_var = "Length", catch = catch_onefleet)


  catch_allfleets <- catch_data |>
    mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
    select( length, catch, dl, species, gear)

  gear_names <- unique( catch_allfleets$gear)

  gp <- data.frame(
    gear = gear_names,
    species = "Hake",
    sel_func = ifelse( gear_names %in% c('palangre','vol'), 'sigmoid_length', 'double_sigmoid_length'),
    l50 =       c( 28.6, 30.7, 29.8, 14.8, 27.5, 30.3, 51.2, 54.9, 16.1),
    l25 =       c( 23.8, 28.5, 27.4, 13.0, 26.6, 28.1, 47.5, 51.3, 13.5),
    l50_right = c( 38.3, 33.6, 42.0, 20.6, 33.1, NA,   58.0, 54.4, NA  ),
    l25_right = c( 43.3, 45.0, 47.8, 27.0, 38.9, NA,   67.9, 60.8, NA  ),
    yield_observed = catch_sum$catch,
    catchability = catch_sum$catch/sum(catch_sum$catch))

  gear_params(ihake_model) <- gp

  initial_effort(ihake_model) <- 1

  ihake_model_fleets <- matchCatch(ihake_model, catch = catch_allfleets)
  plotYieldVsSizeByGear(ihake_model_fleets, catch = catch_allfleets)

  onesurvey <- surveys_data |> group_by(length) |> summarise(catch = sum(number)) |>
    mutate( dl = 1, species = 'Hake', gear = "Surveys")

  max_length <- onesurvey %>% filter(catch == max(catch)) %>% ungroup()

  gear_names <- unique( onesurvey$gear)

  gp <- data.frame(
    gear = gear_names,
    species = "Hake",
    sel_func = rep( 'sigmoid_length', length(gear_names)),
    l50 = max_length$length*0.8,
    l25 = max_length$length*0.7,
    l50_right = rep( NA, length(gear_names)),
    l25_right = rep( NA, length(gear_names)),
    yield_observed = sum(surveys_sum$catch),
    catchability = 1)

  gear_params(ihake_model) <- gp

  initial_effort(ihake_model) <- 1

  ihake_model_onesurvey <- matchCatch(ihake_model, catch = onesurvey)
  plotYieldVsSizeByGear(ihake_model_onesurvey, catch = onesurvey)

  surveys <- surveys_data |>
    mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
    select( length, catch, dl, species, gear)

  max_length <- surveys %>% group_by(gear) %>%
    filter(catch == max(catch)) %>% ungroup()

  gear_names <- unique( surveys$gear)

  gp <- data.frame(
    gear = gear_names,
    species = "Hake",
    sel_func = rep( 'sigmoid_length', length(gear_names)),
    l50 = max_length$length*0.8,
    l25 = max_length$length*0.7,
    l50_right = rep( NA, length(gear_names)),
    l25_right = rep( NA, length(gear_names)),
    yield_observed = surveys_sum$catch,
    catchability = surveys_sum$catch/sum(surveys_sum$catch))

  gear_params(ihake_model) <- gp

  initial_effort(ihake_model) <- 1

  ihake_model_surveys <- matchCatch(ihake_model, catch = surveys)
  plotYieldVsSizeByGear(ihake_model_surveys, catch = surveys)

  ihake_model_onefleet <- metab_and_dens( ihake_model_onefleet)
  ihake_model_fleets <- metab_and_dens( ihake_model_fleets)
  ihake_model_onesurvey <- metab_and_dens( ihake_model_onesurvey)
  ihake_model_surveys <- metab_and_dens( ihake_model_surveys)

  ihake_model <- ihake_model_onefleet

  pcann <- diet_tp[[i+1]]$Percentage[which(diet_tp[[i+1]]$Prey == 'Merluccius merluccius')]

  diet_matrix <- matrix( c(pcann, 1-pcann), ncol = 2,
     dimnames = list( predator = "Hake", prey = c("Hake", "other")))

  cannibal_ihake_model <- matchDiet(ihake_model, diet_matrix)
  plotDietX(cannibal_ihake_model)

  sim <- project(ihake_model, t_max = 8); plotBiomass(sim)
  sim <- project(ihake_model_fleets, t_max = 8); plotBiomass(sim)
  sim <- project(ihake_model_onesurvey, t_max = 8); plotBiomass(sim)
  sim <- project(ihake_model_surveys, t_max = 8); plotBiomass(sim)
  sim <- project(cannibal_ihake_model, t_max = 8); plotBiomass(sim)

  tp_mods[[ny]] <- list( onefleet = ihake_model, fleets = ihake_model_fleets,
    onesurvey = ihake_model_onesurvey, surveys = ihake_model_surveys,
    cannibal = cannibal_ihake_model)

  onefleet_mods[[ny]] = ihake_model
  fleets_mods[[ny]] = ihake_model_fleets
  onesurvey_mods[[ny]] = ihake_model_onesurvey
  surveys_mods[[ny]] = ihake_model_surveys
  cannibal_mods[[ny]] = cannibal_ihake_model

}





# Save all ----------------------

# save.image( './output/alldata.RData')




