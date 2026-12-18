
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


# Data -------------------------

# Hake

load( './input/Bio_Pars.RData')     # './1-Bio_Pars.R' with Biological Parameters
load( './input/Catch.RData')   # './2-Catch.R' with Catch and LFD data
load( './input/Hake_SS_Data.RData')   # './scripts/WGBIE24.R' WGBIE assessment results

# Other spp

load('./input/Catch_spp.RData')
load('./input/Bio_Pars_spp.RData')


outdir <- c( './output/plots/')
dir.create( path = outdir, showWarnings = TRUE, recursive = TRUE)


# HAKE ----------------------------

sp <- bio_pars@species_params |>
  select(species, w_mat, age_mat, w_max, a, b, pred_kernel_type, beta, sigma)

quantity <- 'biomass' # 'SSB'
ss_biomass <- assessment[,quantity][assessment$Year %in% aver_y]*1e6  # SS biomass (tonnes to grams)
obs_q <- sum(ss_biomass)/length(aver_y); obs_q/1e6
b_min <- lwf(4,a,b); b_min   # SS smallest size is 4 cm
sp$biomass_observed <- obs_q
sp$biomass_cutoff <- b_min

l_max <- ceiling( Linf_f)  # ceiling( Linf)
sp$w_max <- lwf(l_max, sp$a, sp$b)

sp$d <- -0.1217

preys <- c( 'Eng_encr', 'Mic_pout', 'Sar_pilc')

spp_pars <- spp_pars[which(spp_pars$red %in% preys),]; spp_pars

maxweight <- 1.001 * max( spp_pars$w_max, sp$w_max)  ## for multispecies weight grid

hake_model <- newAllometricParams( sp, max_w = maxweight)

hake_model0 <- hake_model

catch_allfleets <- corLFD |>
  mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
  select( length, catch, dl, species, gear)

hake_catch <- catch_allfleets %>%
  mutate(length = pmin(length, l_max - 1)) %>%
  group_by(gear, species, dl, length) %>%
  summarise(catch = sum(catch), .groups = "drop") %>%
  arrange(gear, length)

gear_names <- unique( hake_catch$gear)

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

hake_model <- matchCatch( hake_model, catch = hake_catch)

plotYieldVsSizeByGear(hake_model, catch = hake_catch)
plotBiomass( project(hake_model, t_max=10))


# Other spp -------------------

pars <- tibble( spp_pars); pars

spp <- pars$red

ssb <- spp_ssb_df[which(spp_ssb_df$species %in% preys),]; ssb

lfd <- LFD_spp[which(names(LFD_spp) %in% preys)]
lfd_total <- LFDs_spp[which(names(LFD_spp) %in% preys)]

yield <- spp_catch_df[which(spp_catch_df$species %in% preys),]; yield


spp_mods <- catch_mods <- plots_mods <- list()

for(i in 1:length(spp)){

  iname <- spp[i]
  ipars <- pars |> filter( red == iname)
  icom <- ipars$common

  issb <- ssb |> filter( species == iname) |> mutate( SSB = 1e6 * SSB)

  ilmax <- floor( ipars$l_max)

  ilfd <- lfd[[iname]] %>%
    filter( fleet == 'Commercial') %>%   ## comment for surveys
    mutate( catch = number, dl = 1, species = spp, gear = fleet, length = pmin(length, ilmax)-1) %>%
    select(length, catch, dl, species, gear) %>%
    group_by(length, dl, species, gear) %>%
    summarise( catch = sum(catch), .groups = "drop")

  gear_names <- unique( ilfd$gear)

  silfd <- lfd_total[[iname]]

  yobs <- yield$catch[which(yield$species==iname)]*1e6

  igp <- data.frame(
    gear = gear_names,
    species = icom,
    sel_func = 'double_sigmoid_length',
    l50 = ipars$l_mat,
    l25 = ipars$l_mat*0.8,
    l50_right = ipars$l_mat*1.05,
    l25_right = ipars$l_mat*1.2,
    yield_observed = yobs,
      # silfd$catch[[1]]*1e3,    ## silfd$catch for surveys
    catchability = 1)    ## silfd$catch/sum(silfd$catch) for surveys

  isp <- data.frame(
    species = icom,
    w_mat = lwf( ipars$l_mat, ipars$a, ipars$b),
    w_max = ipars$w_max)

  isp$age_mat = laf( ipars$l_mat, ipars$l_inf, ipars$kvb, ipars$al0)
  isp$a = ipars$a
  isp$b = ipars$b

  isp$biomass_observed <- issb$SSB
  isp$biomass_cutoff <- isp$w_mat

  imodel <- newAllometricParams( isp, max_w = maxweight)

  gear_params(imodel) <- igp
  initial_effort(imodel) <- 1

  icatch <- ilfd

  imodel0 <- imodel

  imodel <- suppressWarnings(
    matchCatch( imodel0, catch = icatch, map = list(mu_mat = as.factor(NA))))

  if(imodel@species_params$m>1){
    imodel <- suppressWarnings( matchCatch( imodel0, catch = icatch))}

  spp_mods[[iname]] <- imodel
  catch_mods[[iname]] <- icatch
  plots_mods[[iname]] <- plotYieldVsSize(imodel, x_var = "Length",
                                         catch = icatch %>% group_by(length, dl, species) %>%
                                           summarise(catch = sum(catch, na.rm = TRUE), .groups = "drop"))

  print( data.frame(spp_mods[[iname]]@gear_params)[,(-c(1,2))])

  cat('\n')

  print( data.frame( m = spp_mods[[iname]]@species_params$m,
                     erepro = spp_mods[[iname]]@species_params$erepro,
                     mu_mat = spp_mods[[iname]]@species_params$mu_mat))

  print(paste0('erepro for a reproduction_level=0.5: ',round( setBevertonHolt(imodel, reproduction_level = 0.5)@species_params$erepro,4)))
  cat('\n'); cat('\n')

  print(plotYieldVsSizeByGear( spp_mods[[iname]], catch = catch_mods[[iname]],
                               xlim = c(0,ipars$l_max)))

  print(plots_mods[[iname]])
  print(plotSpectra(imodel))

}


for(i in spp){
  print( data.frame( SSB = getSSB(spp_mods[[i]])/1e6 / ssb$SSB[which(ssb$species==i)],
            Yield = getYield(spp_mods[[i]])/1e6 / yield$catch[which(yield$species==i)],
            SSBvsY = (getYield(spp_mods[[i]])/getSSB(spp_mods[[i]])) /
              (yield$catch[which(yield$species==i)]/ ssb$SSB[which(ssb$species==i)])))
}


# Bind species in MS model -----------

allcatch <- c( list( Hake = hake_catch), catch_mods)
allmods <- c( Hake = hake_model, spp_mods)

catchdf <- bind_rows( allcatch)

msm <- mizerEcopath::bindParams( allmods)

msm@linecolour[1:4] <- NS_params@linecolour[1:4]

plotSpectra( msm, wlim = c(1,NA), ylim = c(8000, NA))

sim <- project(msm, t_max = 10)
plotBiomass(sim)


## Predation ---------------------

# Taking predation kernel parameters from the Celtic Sea model for all species
# except Anchovy and Sardine that are determined from Mariella's data
# and Hake from own data

sp <- msm@species_params

celpars <- mizerEcopath::celtic_params@species_params

anc_sar_kerpars <- readRDS("data/anchovy_sardine_kernel_params.rds")

trcols <- c("pred_kernel_type", "kernel_exp", "kernel_l_l", "kernel_u_l", "kernel_l_r", "kernel_u_r")

for (col in trcols) {if (!col %in% names(sp)) { sp[[col]] <- NA}}

for (i in seq_len(nrow(sp))) {
  sp_name <- sp$species[i]
  if (sp_name %in% celpars$species) {
    row_cel <- celpars[celpars$species == sp_name, trcols]
    sp[i, trcols] <- row_cel
  }
}

sp[which(sp$species=='Hake'), 'pred_kernel_type'] <- 'lognormal'  # comment for using celtic values

anc_sar_kerpars$pred_kernel_type <- anc_sar_kerpars$kernel_type
sp[c('Anchovy','Pilchard'),trcols] <- anc_sar_kerpars[,trcols]

msm@species_params <- sp
msm <- setPredKernel(msm)


## Feeding Levels --------------

msm <- setFeedingLevels(msm, f = 0.6, f_c = 0.2)

sim <- project(msm, t_max = 10)
plotBiomass(sim)


## Interaction -------------

load( 'data/Diet.RData')
load('./input/Bio_Pars_spp.RData')

spp_pars

diet <- diet_tp$aver_y[c(2,3,4,6),]; diet
diet <- rbind( diet, data.frame(Prey='Other',Percentage=1-sum(diet$Percentage)))
abs_bio <- getBiomass(msm,max_w=1000)
getBiomass(msm)/getBiomass(msm)['Hake']

bio_rel <- getBiomass(msm)/getBiomass(msm)["Hake"]

diet2 <- diet %>% filter(Prey != "Other") %>%
  mutate( Bio_rel = c( bio_rel["Anchovy"], bio_rel["Hake"], bio_rel["Blue whiting"],
      bio_rel["Pilchard"]),
    Interaction = Percentage/Bio_rel)

diet2$Interaction <- diet2$Interaction/sum(diet2$Interaction)
diet2

interaction_mat_rel <- interaction_mat <- matrix( 1e-12, length(bio_rel), length(bio_rel),
  dimnames = list(names(bio_rel), names(bio_rel)))

for(i in names(bio_rel)){
  if(i %in% diet2$Prey){ 
    interaction_mat_rel["Hake",i] <- diet2$Interaction[diet2$Prey==i]
    interaction_mat["Hake",i] <- diet2$Percentage[diet2$Prey==i]
  }
}

pelagics <- c("Anchovy", "Pilchard", "Blue whiting")
demersals <- c("Hake")

round( interaction_mat,2)
round( interaction_mat_rel,2)

msmd <- setNotUniformInteraction( msm, interaction_mat = interaction_mat_rel)

int <- interaction_matrix(msmd); int

plotDiet(msmd)
plotDeath(msmd)
plotBiomass( project(msmd, t_max=10))


forced_msm <- force_diet_stable( msmd, species = demersals,
  proportion = 1-diet$Percentage[which(diet$Prey=='Other')])

plotBiomass(project(forced_msm, t_max = 15))
plotDiet(forced_msm)
hakediet <- plotDiet(forced_msm, species = 'Hake', xlim = c(1,NA)); hakediet
hakediet + xlim(c(1,2500))


## Resource ------------

preint <- msm
msm <- forced_msm

msm <- alignResource(msm, w_pp_cutoff = 1)
msm <- setResourceInteraction(msm, "resource_semichemostat")

plotSpectra(msm)

sim <- project(msm, t_max = 10)
plotBiomass(sim)


msm <- setBevertonHolt(msm, reproduction_level = 0.5)

sim <- project(msm, t_max = 10)
plotBiomass(sim)

plotDiet(msm)

hakediet <- plotDiet(msm, species = 'Hake'); hakediet
hakediet + xlim(c(0.01,2500))


# Projections ------------------------

eff0 <- msm@initial_effort

tmax <- 15
tmax_msy <- 30


## Mizer MSY -----------------

mizereff <- mizermsy <- seq( 0.2, 2, by = 0.01)

for(i in 1:length(mizereff)){

  simeff <- eff0
  simeff[1:(length(eff0)-1)] <- eff0[1:(length(eff0)-1)] * mizereff[i]
  sim1 <- project( msm, effort = simeff, t_max = tmax_msy)

  mizermsy[i] <- as.numeric( getYield(sim1)[tmax_msy,'Hake'])

}

mizer_fmsy <- mizereff[which.max(mizermsy)]; mizer_fmsy
mizer_msy <- max(mizermsy); mizer_msy/1e6

ggdf <- data.frame( Yield = mizermsy, Effort = mizereff)

ggplot( ggdf, aes( y = Yield, x = Effort)) + geom_line() +
  geom_vline( xintercept = mizer_fmsy, lty = 'dashed') + 
  geom_hline( yintercept = c( mizer_msy, 0.95 * mizer_msy, 1.05 * mizer_msy), lty = 'dashed')

indlow <- which( mizermsy < 0.95 * mizer_msy & mizereff < mizer_fmsy) 
indlow <- indlow[length(indlow)]
mizer_flow <- (mizereff[indlow] + mizereff[indlow+1]) / 2

indupp <- which( mizermsy < 0.95 * mizer_msy & mizereff > mizer_fmsy) 
indupp <- indupp[1]
mizer_fupp <- (mizereff[indupp] + mizereff[indupp-1]) / 2

ggplot( ggdf, aes( y = Yield, x = Effort)) + geom_line() +
  geom_vline( xintercept = c( mizer_fmsy, mizer_fupp, mizer_flow), lty = 'dashed') + 
  geom_hline( yintercept = c( mizer_msy, 0.95 * mizer_msy, 1.05 * mizer_msy), lty = 'dashed')

mizer_fs <- c( f_msy = mizer_fmsy, f_lower = mizer_flow, f_upper = mizer_fupp, f_0 = 0)
mizer_fs

sims_msy <- mizer_fs
mizer_sims <- list()


for(i in 1:length(mizer_fs)){
  
  iname <- names(mizer_fs)[i]
  
  simeff <- eff0
  simeff[1:(length(eff0)-1)] <- simeff[1:(length(eff0)-1)] * mizer_fs[i]
  mizer_sims[[iname]] <- project( msm, effort = simeff, t_max = tmax)
  
  sims_msy[i] <- getYield(mizer_sims[[iname]])[tmax,'Hake']
  
  p1 <- plotBiomass(mizer_sims[[iname]])
  p1 <- p1 + ggtitle( iname)
  print(p1)
  
  p2 <- plotYield(mizer_sims[[iname]])
  p2 <- p2 + ggtitle( iname)
  print(p2)
  
}


for(i in 1:4){
  
  fmw <- getFMort(mizer_sims[[i]])[1,1,]
  biw <- (msm@initial_n[1,] * msm@w)
  
  fm <- sum(fmw * biw) / sum(biw)
  
  cat(names(mizer_sims)[i],'=', fm, '\n')
  
}

basedf <- getCommunitySlope( mizer_sims[[i]], biomass = T, min_w = 10, max_w = 1e6)[1,]

sldf <- data.frame( Scenario = 'Base', slope = basedf$slope, intercept = basedf$intercept) 


for(i in 1:4){
  
  cat(names(mizer_sims)[i],':', '\n')
  
  slp <- getCommunitySlope( mizer_sims[[i]], biomass = T, min_w = 10, max_w = 1e6)[6,]
  sldf <- rbind( sldf,
                 data.frame( Scenario = names(mizer_sims)[i], 
                             slope = slp$slope, intercept = slp$intercept))
  
  print( round( slp, 3))
  
  cat('\n')
  
}

sldf$Scenario <- c('Base', 'F = F_msy', 'F = F_lower', 'F = F_upper', 'F = 0')
sldf

weight_range <- c(10, 10000)

sldff <- sldf |>
  tidyr::crossing(
    w = exp(seq( log(weight_range[1]), log(weight_range[2]), length.out = 200))) |>
  mutate( biomass_density = exp(intercept + slope * log(w)))

ggplot( sldff, aes( x = w, y = biomass_density, colour = Scenario)) +
  geom_line(linewidth = 1) + scale_x_log10() + scale_y_log10() +
  labs( x = "Weight (g)", y = "Biomass density [g]", colour = "Scenario") +
  theme_bw()


sldfff <- sldf |>
  tidyr::crossing(
    w = exp(seq(log(weight_range[1]), log(weight_range[2]), length.out = 200))) |>
  mutate( biomass_log_size = exp(intercept + slope * log(w)) * w)

slopes <- ggplot( sldfff, aes( x = w, y = biomass_log_size, colour = Scenario)) +
  geom_line(linewidth = 1) + scale_x_log10() + scale_y_log10() +
  labs( x = "Weight (g)", y = "Biomass density [g]", colour = "Scenario") +
  theme_bw()
slopes

ggsave( paste0( outdir, "slopes.png"), plot = slopes, width = 5, height = 4, units = "in", dpi = 1200)



## L50 -----------------------------

load( 'data/L50s.RData')

w50 <- proj |> filter( Year >= 2023, Area == 'ICES.8.c.9.a' , Sex == 'Combined') |> 
  mutate( W50 = lwf(L50, sp$a[1],sp$b[1]))
w50

ggplot( w50, aes( x = Year, y = L50, color = Scenario, fill = Scenario)) + 
  geom_line() + geom_smooth( linetype = 'dashed', alpha = 0.15) +
  theme_bw() + geom_hline( yintercept = L50, linetype = 'dashed')

ggplot( w50, aes( x = Year, y = L50, color = Scenario, fill = Scenario)) + 
  geom_line() + geom_smooth( method = lm, linetype = 'dashed', alpha = 0.15) +
  theme_bw() + geom_hline( yintercept = L50, linetype = 'dashed')


hake_new <- hake_model0


### L50 decissions ------

hake_new@species_params$w_mat
hake_new@species_params$age_mat

gear_params(hake_new) <- gp
initial_effort(hake_new) <- 1

hake_new <- matchCatch( hake_new, catch = hake_catch)
allmods <- c( Hake = hake_new, spp_mods)

msm_new <- mizerEcopath::bindParams( allmods)

msm_new@linecolour[1:4] <- NS_params@linecolour[1:4]

sp <- msm_new@species_params

for (col in trcols) {if (!col %in% names(sp)) { sp[[col]] <- NA}}

for (i in seq_len(nrow(sp))) {
  sp_name <- sp$species[i]
  if (sp_name %in% celpars$species) {
    row_cel <- celpars[celpars$species == sp_name, trcols]
    sp[i, trcols] <- row_cel
}}

sp[which(sp$species=='Hake'), 'pred_kernel_type'] <- 'lognormal'  # comment for using celtic values
sp[c('Anchovy','Pilchard'),trcols] <- anc_sar_kerpars[,trcols]

msm_new@species_params <- sp

msm_new <- setPredKernel(msm_new)
msm_new <- setFeedingLevels(msm_new, f = 0.6, f_c = 0.2)
msm_new <- setNotUniformInteraction( msm_new, interaction_mat = interaction_mat)
msm_new <- force_diet_stable( msm_new, species = demersals, proportion = 1-diet$Percentage[which(diet$Prey=='Other')])
msm_new <- alignResource(msm_new, w_pp_cutoff = 1)
msm_new <- setResourceInteraction(msm_new, "resource_semichemostat")
msm_new <- setBevertonHolt(msm_new, reproduction_level = 0.5)




## HERE ---------------

mizereff <- mizermsy <- seq( 0.2, 2, by = 0.01)

for(i in 1:length(mizereff)){
  
  simeff <- eff0
  simeff[1:(length(eff0)-1)] <- eff0[1:(length(eff0)-1)] * mizereff[i]
  sim1 <- project( msm, effort = simeff, t_max = tmax_msy)
  
  mizermsy[i] <- as.numeric( getYield(sim1)[tmax_msy,'Hake'])
  
}

mizer_fmsy <- mizereff[which.max(mizermsy)]; mizer_fmsy
mizer_msy <- max(mizermsy); mizer_msy/1e6

ggdf <- data.frame( Yield = mizermsy, Effort = mizereff)

ggplot( ggdf, aes( y = Yield, x = Effort)) + geom_line() +
  geom_vline( xintercept = mizer_fmsy, lty = 'dashed') + 
  geom_hline( yintercept = c( mizer_msy, 0.95 * mizer_msy, 1.05 * mizer_msy), lty = 'dashed')

indlow <- which( mizermsy < 0.95 * mizer_msy & mizereff < mizer_fmsy) 
indlow <- indlow[length(indlow)]
mizer_flow <- (mizereff[indlow] + mizereff[indlow+1]) / 2

indupp <- which( mizermsy < 0.95 * mizer_msy & mizereff > mizer_fmsy) 
indupp <- indupp[1]
mizer_fupp <- (mizereff[indupp] + mizereff[indupp-1]) / 2

ggplot( ggdf, aes( y = Yield, x = Effort)) + geom_line() +
  geom_vline( xintercept = c( mizer_fmsy, mizer_fupp, mizer_flow), lty = 'dashed') + 
  geom_hline( yintercept = c( mizer_msy, 0.95 * mizer_msy, 1.05 * mizer_msy), lty = 'dashed')

mizer_fs <- c( f_msy = mizer_fmsy, f_lower = mizer_flow, f_upper = mizer_fupp, f_0 = 0)
mizer_fs

sims_msy <- mizer_fs
mizer_sims <- list()


for(i in 1:length(mizer_fs)){
  
  iname <- names(mizer_fs)[i]
  
  simeff <- eff0
  simeff[1:(length(eff0)-1)] <- simeff[1:(length(eff0)-1)] * mizer_fs[i]
  mizer_sims[[iname]] <- project( msm, effort = simeff, t_max = tmax)
  
  sims_msy[i] <- getYield(mizer_sims[[iname]])[tmax,'Hake']
  
  p1 <- plotBiomass(mizer_sims[[iname]])
  p1 <- p1 + ggtitle( iname)
  print(p1)
  
  p2 <- plotYield(mizer_sims[[iname]])
  p2 <- p2 + ggtitle( iname)
  print(p2)
  
}


for(i in 1:4){
  
  fmw <- getFMort(mizer_sims[[i]])[1,1,]
  biw <- (msm@initial_n[1,] * msm@w)
  
  fm <- sum(fmw * biw) / sum(biw)
  
  cat(names(mizer_sims)[i],'=', fm, '\n')
  
}

basedf <- getCommunitySlope( mizer_sims[[i]], biomass = T, min_w = 10, max_w = 1e6)[1,]

sldf <- data.frame( Scenario = 'Base', slope = basedf$slope, intercept = basedf$intercept) 


for(i in 1:4){
  
  cat(names(mizer_sims)[i],':', '\n')
  
  slp <- getCommunitySlope( mizer_sims[[i]], biomass = T, min_w = 10, max_w = 1e6)[6,]
  sldf <- rbind( sldf,
                 data.frame( Scenario = names(mizer_sims)[i], 
                             slope = slp$slope, intercept = slp$intercept))
  
  print( round( slp, 3))
  
  cat('\n')
  
}

sldf$Scenario <- c('Base', 'F = F_msy', 'F = F_lower', 'F = F_upper', 'F = 0')
sldf

weight_range <- c(10, 10000)

sldff <- sldf |>
  tidyr::crossing(
    w = exp(seq( log(weight_range[1]), log(weight_range[2]), length.out = 200))) |>
  mutate( biomass_density = exp(intercept + slope * log(w)))

ggplot( sldff, aes( x = w, y = biomass_density, colour = Scenario)) +
  geom_line(linewidth = 1) + scale_x_log10() + scale_y_log10() +
  labs( x = "Weight (g)", y = "Biomass density [g]", colour = "Scenario") +
  theme_bw()


sldfff <- sldf |>
  tidyr::crossing(
    w = exp(seq(log(weight_range[1]), log(weight_range[2]), length.out = 200))) |>
  mutate( biomass_log_size = exp(intercept + slope * log(w)) * w)

slopes <- ggplot( sldfff, aes( x = w, y = biomass_log_size, colour = Scenario)) +
  geom_line(linewidth = 1) + scale_x_log10() + scale_y_log10() +
  labs( x = "Weight (g)", y = "Biomass density [g]", colour = "Scenario") +
  theme_bw()
slopes

ggsave( paste0( outdir, "slopes2.png"), plot = slopes, width = 5, height = 4, units = "in", dpi = 1200)



# Plots -------------------------

simulations <- mizer_sims

save.image('./output/output.RData')


## Size-spectra ---------------

spectra1 <- plotSpectra(msm)
spectra1
ggsave( paste0( outdir, "spectra_msm.png"), plot = spectra1, width = 10, height = 8, units = "in", dpi = 1200)

spectrazoom <- plotSpectra( msm, wlim = c(1,NA), ylim = c(8000, NA)) + theme_bw()
spectrazoom
ggsave( paste0( outdir, "spectra_msm_zoom.png"), plot = spectrazoom, width = 6, height = 4, units = "in", dpi = 1200)


spectratotal <- plotSpectra( msm, total = T, wlim = c(1,NA), ylim = c(8000, NA)) + theme_bw()
spectratotal
ggsave( paste0( outdir, "spectra_msm_withtotal.png"), plot = spectrazoom, width = 6, height = 4, units = "in", dpi = 1200)



## Diet ------------------

plotBiomass(sim)

plotDiet(msm)

hakediet <- plotDiet(msm, species = 'Hake'); hakediet
ggsave( paste0( outdir, "diet_msm.png"), plot = hakediet, width = 10, height = 8, units = "in", dpi = 1200)

hakedietzoom <- hakediet + xlim(c(0.01,2500)) + theme_bw() ; hakedietzoom
ggsave( paste0( outdir, "diet_msm_zoom.png"), plot = hakedietzoom, width = 6, height = 4, units = "in", dpi = 1200)


## Metrics -----------------------


biomasa <- extract_metric( simulations, getSSB, NULL)

mp5 <- ggplot( biomasa, aes( x = time, y = value, colour = species, linetype = scenario)) +
  geom_line(linewidth = 1) + theme_bw() +
  labs( x = "Time", y = "SSB [g]", color = 'Species', linetype = 'Scenario',
        title = 'Projections')
mp5

ggsave( paste0( outdir, "bio_forecast.png"), plot = mp5, width = 9, height = 6, units = "in", dpi = 1200)

rendemento <- extract_metric( simulations, getYield, NULL)

mp6 <- ggplot( rendemento, aes( x = time, y = value, colour = species, linetype = scenario)) +
  geom_line(linewidth = 1) + theme_bw() +
  labs( x = "Time", y = "Yield [g]", color = 'Species', linetype = 'Scenario',
        title = 'Projections')
mp6

ggsave( paste0( outdir, "yield_forecast.png"), plot = mp6, width = 9, height = 6, units = "in", dpi = 1200)

biomasa$facet <- 'SSB [g]'
rendemento$facet <- 'Yield [g]'

plotdf <- rbind( biomasa, rendemento)

fullp <- ggplot( plotdf, aes( x = time, y = value, colour = species, linetype = scenario)) +
  geom_line(linewidth = 1) + theme_bw() + facet_wrap( ~facet, scales ='free', ncol = 2) +
  labs( x = "Time", y = '', color = 'Species', linetype = 'Scenario',
        title = '') 
fullp

ggsave( paste0( outdir, "bio_yield_forecast_h.png"), plot = fullp, width = 10, height = 4, units = "in", dpi = 1200)

fullpv <- ggplot( plotdf, aes( x = time, y = value, colour = species, linetype = scenario)) +
  geom_line(linewidth = 1) + theme_bw() + facet_wrap( ~facet, scales ='free', ncol = 1) +
  labs( x = "Time", y = '', color = 'Species', linetype = 'Scenario',
        title = '') 
fullpv

ggsave( paste0( outdir, "bio_yield_forecast_v.png"), plot = fullpv, width = 5, height = 5, units = "in", dpi = 1200)


biochange <- subset(biomasa, time == 2)
biochange$value <- biochange$value/1e6
biochange |> arrange(species)
biochange$value <- ((biochange$value/ (subset(biomasa, time == 1)$value/1e6))-1)*100
biochange |> arrange(species)

cchange <- subset(rendemento, time == 1)
cchange$value <- cchange$value/1e6
cchange |> arrange(species)


# Indicators -------------

# pelagics <- msm@species_params$species[ 
#   -which( msm@species_params$species %in% demersals)]
# 
# 
# for(i in 1:length(simulations)){
#   for(j in 1:3){
#     cat(names(simulations[[i]])[[j]],'\n')
#     cat('  Yield','\n')
#     print( 100*(
#       getYield(simulations[[i]][[j]])[nrow(simulations[[i]][[j]]@effort),]/getYield(simulations[[i]][[j]])[1,]-1))
#     cat('  Biomass','\n')
#     print( 100*(
#       getBiomass(simulations[[i]][[j]])[nrow(simulations[[i]][[j]]@effort),]/getBiomass(simulations[[i]][[j]])[1,]-1))
#     cat('\n\n')
#   }
# }
# 
# 
# i_labels <- c( "SS", "MIZER")
# 
# j_labels <- list( c("MSY", "MSY lower", "MSY upper"), c("Fmsy", "Fmsy + 15 %", "Fmsy - 15 %"))
# 
# plot_list <- vector("list", length(simulations))
# 
# all_results <- list()
# 
# for(i in seq_along(simulations)) {
# 
#   res <- list()
# 
#   for(j in 1:3) {
# 
#     y <- 100 * (
#       getYield(simulations[[i]][[j]])[
#         nrow(simulations[[i]][[j]]@effort), ] /
#         getYield(simulations[[i]][[j]])[1, ] - 1)
# 
#     b <- 100 * (
#       getBiomass(simulations[[i]][[j]])[
#         nrow(simulations[[i]][[j]]@effort), ] /
#         getBiomass(simulations[[i]][[j]])[1, ] - 1)
# 
#     res[[j]] <- bind_rows(
#       data.frame( Group = i_labels[i], Scenario = j_labels[[i]][j],
#         Indicator = "Biomass", Species = names(b), Change = as.numeric(b)),
#       data.frame( Group = i_labels[i], Scenario = j_labels[[i]][j],
#         Indicator = "Yield", Species = names(y), Change = as.numeric(y)))
#   }
# 
#   all_results[[i]] <- bind_rows(res)
# }
# 
# all_results <- bind_rows(all_results)
# 
# global_max <- max(abs(all_results$Change))
# 
# for(i in seq_along(i_labels)) {
# 
#   df <- all_results %>%
#     filter(Group == i_labels[i]) %>%
#     mutate( Scenario = factor( Scenario, levels = j_labels[[i]]),
#       Indicator = factor( Indicator, levels = c("Biomass", "Yield")))
# 
#   plot_list[[i]] <-
#     ggplot( df, aes( x = Species, y = Scenario, fill = Change)) +
#     geom_tile(colour = "white", linewidth = 0.5) +
#     geom_text( aes(label = sprintf("%.1f", Change)), size = 3) +
#     facet_wrap( ~ Indicator, nrow = 1) +
#     scale_fill_gradient2( low = "#d73027", mid = "grey99", high = "#1a9850",
#       midpoint = 0, limits = c(-global_max, global_max), name = "% change") +
#     labs( title = i_labels[i], x = NULL, y = NULL) +
#     theme_minimal(base_size = 12) +
#     scale_y_discrete(position = "right") +
#     theme( panel.grid = element_blank(), strip.text = element_text(face = "bold"),
#            legend.position = "bottom",
#            legend.direction = "horizontal",
#       axis.text.x = element_text( angle = 45, hjust = 1))
# }
# 
# 
# ssch <- plot_list[[1]]; ssch
# 
# ggsave("ASC26/ssch.png", plot = ssch, width = 6, height = 5, units = "in", dpi = 1200)
# 
# 
# mich <- plot_list[[2]]; mich
# 
# ggsave("ASC26/mich.png", plot = mich, width = 6, height = 5, units = "in", dpi = 1200)





