
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~   Other spp MIZER model  ~~~~~~~~~~~~~~ #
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
library(mizerExperimental)
library(TMB)
library(mizerEcopath)
library(rlang)

source( './scripts/aux_functions.R')
# source('./allometric/new_funs.R')



# Other species data ------------------------

load('./input/Catch_spp.RData')
load('./input/Bio_Pars_spp.RData')
load('./output/hake_model.RData')


pars <- tibble( spp_pars); pars
spp <- pars$red

ssb <- spp_ssb_df; ssb

lfd <- LFD_spp
lfd_total <- LFDs_spp

maxweight <- 1.001 * max( spp_pars$w_max, hake_model@species_params$w_max)


## Using hake as a reference for mortality -----------

# load( './output/hake_model.RData')
# 
# herg <- getEReproAndGrowth(hake_model)
# hwmat <- hake_model@species_params$w_mat
# 
# wmatidx <- which( hake_model@w >= hwmat)[1]
# 
# hergmat <- approx( hake_model@w, y= herg, xout=hwmat)$y
# 
# plot( hake_model@w[1:(wmatidx+5)], herg[1:(wmatidx+5)], 
#       type='l', xlab = 'Weight (g)', ylab = 'EReproAndGrowth')
# 
# abline( v = hwmat, col='red', lty = 'dashed')
# abline( h = hergmat, col='red', lty = 'dashed')
# 
# hmu <- hake_model@species_params$mu_mat
# 
# xi <- (hergmat/hmu)/hwmat; xi



## Loop ---------------

spp_mods <- catch_mods <- plots_mods <- list()

for(i in 1:length(spp)){
  
  iname <- spp[i]
  ipars <- pars |> filter( red == iname)
  icom <- ipars$common

  issb <- ssb |> filter( species == iname) |> mutate( SSB = 10^6 * SSB)
  
  ilmax <- floor( ipars$l_max)
  
  ilfd <- lfd[[iname]] %>% 
    filter( fleet == 'Commercial') %>%   ## comment for surveys
    mutate( catch = number, dl = 1, species = spp, gear = fleet, length = pmin(length, ilmax)-1) %>%
    select(length, catch, dl, species, gear) %>%
    group_by(length, dl, species, gear) %>%
    summarise( catch = sum(catch), .groups = "drop")
  
  gear_names <- unique( ilfd$gear)
  
  silfd <- lfd_total[[iname]]
  
  igp <- data.frame(
    gear = gear_names, 
    species = icom,
    sel_func = 'double_sigmoid_length',
    l50 = ipars$l_mat,
    l25 = ipars$l_mat*0.8,
    l50_right = ipars$l_mat*1.05,
    l25_right = ipars$l_mat*1.2,
    yield_observed = silfd$catch[[1]],    ## silfd$catch for surveys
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
  
  # mu_mat_lim <- 4
  # erepro <- 1
  # 
  # while( erepro > 0.8){
  #   
  #   mu_mat_lim <- mu_mat_lim - 0.05
  #   imodel <- suppressWarnings( matchCatch( imodel, catch = icatch, mu_mat_lim = mu_mat_lim, map = NULL))
  #   erepro <- imodel@species_params$erepro
  # 
  # }
  
  # imodel <- suppressWarnings( matchCatch( imodel, catch = icatch, map = list(mu_mat = as.factor(NA))))
  
  # imodel <- suppressWarnings( matchCatch( imodel, catch = icatch, map = NULL))
  
  imodel <- suppressWarnings( matchCatch( imodel, catch = icatch))
  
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
  print(plot(imodel@w, getZ(imodel)[1,], type = 'l', log = 'x'))
  
}


for(i in spp){ 
  
  print(data.frame( SSB_obs = spp_mods[[i]]@species_params$biomass_observed/10^6, 
                    SSB_est = getSSB(spp_mods[[i]])/10^6,
                    SSB_cut = getBiomass(spp_mods[[i]], use_cutoff = T)/10^6))
}


save( spp_mods, catch_mods, plots_mods, file = './output/other_spp.RData')


