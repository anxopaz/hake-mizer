
# Weight - Length - Age ----------------------------

### Von Bertalanffy

alf <- function( a, linf, K, al0)  linf * ( 1 - exp( -K * (a - al0)))
laf <- function( l, linf, K, al0)  al0 - log(1 - l / linf) / K


### Weight - Length

lwf <- function( l, a, b)  a*l^b
wlf <- function( w, a, b) (w/a)^(1/b)


### Logistic function: f(x) = 1 / (1 + exp(-b (x - c)))

logf <- function(x, s, a50)  1 / (1 + exp( -s * (x - a50)))
logf_shift <- function(x, s, a50, shift)  1 / (1 + exp( -s * (x - a50 - shift)))


### Line equation

linef <- function( x, L0, L1, M0, M1)  M0 + (M1-M0)*(x-L0)/(L1-L0)


### Power Low function

powerlow <- lwf


# Selectivities ---------------------------

### Double Normal Selectivity

double_normal_length <- function( w, params, species_params) {
  
  # 'params' vector elements:
  # 1: location of ascending peak
  # 2: logistic scale width of plateau
  # 3: ascending slope log scale value (slope = exp(p[3]))
  # 4: descending slope log scale value (slope = exp(p[4]))
  # 5: sel value at initial bin;
  # 6: sel value at final bin;
  
  # Preemptive checks
  assert_that(is.numeric(w) && is.numeric(params))
  assert_that(params[1] > 0)
  assert_that(params[5]>=0, params[5]<=1, params[6]>=0, params[6]<=1)
  
  # Weight-length conversion
  a <- species_params[["a"]]
  b <- species_params[["b"]]
  # if (is.null(a) || is.null(b)) {
  #   stop("The selectivity function needs the weight-length parameters ", 
  #        "`a` and `b` to be provided in the species_params data frame.")
  # }
  l <- (w/a)^(1/b)
  
  # Extract parameters
  peak1 <- params[1]
  upselex <- exp(params[3])
  downselex <- exp(params[4])
  
  # Compute derived parameters and points
  peak2 <- peak1 + (0.99 * max(l) - peak1) / (1 + exp(-params[2]))
  point1 <- ifelse(params[5] > 0, params[5], NA)
  point2 <- ifelse(params[6] > 0, params[6], NA)
  
  # Precompute initial scaling factors if points are defined
  t1min <- if (!is.na(point1)) exp(-((min(l) - peak1)^2) / upselex) else NA
  t2min <- if (!is.na(point2)) exp(-((max(l) - peak2)^2) / downselex) else NA
  
  # Vectorized computation for asc and dsc selectivity across x
  t1 <- l - peak1
  t2 <- l - peak2
  join1 <- 1 / (1 + exp(-(20 / (1 + abs(t1))) * t1))
  join2 <- 1 / (1 + exp(-(20 / (1 + abs(t2))) * t2))
  
  # Ascending and descending selectivity calculations
  asc <- exp(-t1^2 / upselex)
  dsc <- exp(-t2^2 / downselex)
  
  # Scale asc and dsc selectivity if points are defined
  asc_scl <- if (!is.na(point1)) point1 + (1 - point1) * (asc - t1min) / (1 - t1min) else asc
  dsc_scl <- if (!is.na(point2)) 1 + (point2 - 1) * (dsc - 1) / (t2min - 1) else dsc
  
  # Compute final selectivity using vectorized operations
  sel <- asc_scl * (1 - join1) + join1 * (1 - join2 + dsc_scl * join2)
  
  # Plot and return
  plot(l, sel, col = "red", type = "l", ylab = "Selectivity", xlab = "Length")
  return(sel)
}


double_logistic <- function(w, pars) {
  sel_left  <- 1 / (1 + exp(-log(19) * (w - pars[1]) / (pars[1] - pars[2])))
  sel_right <- 1 / (1 + exp( log(19) * (w - pars[3]) / (pars[4] - pars[3])))
  sel <- sel_left * sel_right
  return(sel)
}


double_normal_sel <- function( w, params) {
  
  assert_that(is.numeric(w) && is.numeric(params))
  assert_that(params[1] > 0)
  assert_that(params[5]>=0, params[5]<=1, params[6]>=0, params[6]<=1)
  
  peak1 <- params[1]
  upselex <- exp(params[3])
  downselex <- exp(params[4])
  
  peak2 <- peak1 + (0.99 * max(w) - peak1) / (1 + exp(-params[2]))
  point1 <- ifelse(params[5] > 0, params[5], NA)
  point2 <- ifelse(params[6] > 0, params[6], NA)
  
  t1min <- if (!is.na(point1)) exp(-((min(w) - peak1)^2) / upselex) else NA
  t2min <- if (!is.na(point2)) exp(-((max(w) - peak2)^2) / downselex) else NA
  
  # Vectorized computation for asc and dsc selectivity across x
  t1 <- w - peak1
  t2 <- w - peak2
  join1 <- 1 / (1 + exp(-(20 / (1 + abs(t1))) * t1))
  join2 <- 1 / (1 + exp(-(20 / (1 + abs(t2))) * t2))
  
  # Ascending and descending selectivity calculations
  asc <- exp(-t1^2 / upselex)
  dsc <- exp(-t2^2 / downselex)
  
  # Scale asc and dsc selectivity if points are defined
  asc_scl <- if (!is.na(point1)) point1 + (1 - point1) * (asc - t1min) / (1 - t1min) else asc
  dsc_scl <- if (!is.na(point2)) 1 + (point2 - 1) * (dsc - 1) / (t2min - 1) else dsc
  
  # Compute final selectivity using vectorized operations
  sel <- asc_scl * (1 - join1) + join1 * (1 - join2 + dsc_scl * join2)
  
  # Plot and return
  plot(w, sel, col = "red", type = "l", ylab = "Selectivity", xlab = "Length")
  return(sel)
}



# Plots -----------------------

plot_lfd <- function( model, catch, return_df = FALSE) {
  
  heights <- aggregate(number ~ length, data = catch, FUN = sum)$number / sum(catch$number)
  
  lengths <- (model@w / model@species_params$a)^(1/model@species_params$b)
  
  model_catch <- model@initial_n * getFMort(model)
  model_catch <- model_catch  / sum(model_catch * model@dw)
  model_catch <- model_catch * model@species_params$b * model@w / lengths
  
  df <- rbind( data.frame( Length = unique(catch$length), Density = heights, Type = 'Observed'),
               data.frame( Length = lengths, Density = as.numeric(model_catch), Type = 'Estimated'))
  
  pl <- ggplot( df, aes(x = Length, y = Density, color = Type, fill = Type)) + 
    geom_bar(data = subset(df, Type != 'Estimated'), stat = "identity", position = "dodge", alpha = 0.6) + 
    geom_line(data = subset(df, Type == 'Estimated'), linewidth = 1) + theme_bw() +
    labs( x = "Size [cm]", y = "Normalised number density [1/cm]", color = NULL, fill = NULL)
  
  print(pl)
  
  if(return_df) return(df)
  
}

plot_lfd_gear <- function( model, catch, return_df = FALSE){
  
  params <- validParams(model)
  
  s <- params@species_params['species']
  a <- as.numeric(params@species_params["a"])
  b <- as.numeric(params@species_params["b"])
  w <- params@w
  l <- wlf(w,a,b)
  gears <- unique(catch$fleet)
  glength <- length(gears)
  
  df <- NULL
  
  for( i in 1:glength){
    
    igear <- gears[i]
    
    f_mort <- getFMortGear(params)[i,1,]
    
    catch_w <- f_mort * params@initial_n[1,]
    catch_w <- catch_w/sum(catch_w * params@dw)
    catch_l <- catch_w * b * w/l
    
    df <- rbind(df, data.frame( Weight=w, Length=l, Catch_w=catch_w, Catch_l=catch_l, 
                                Gear=igear, Type="Estimated"))
    
    cind <- which(catch$fleet==igear)
    
    len <- catch$length[cind]
    catch_l <- catch$number[cind]
    catch_l <- catch_l/sum(catch_l)
    wei <- catch$weight[cind]
    catch_w <- catch_l/b * len/wei
    
    df <- rbind(df, data.frame(Weight=wei, Length=len, Catch_w=catch_w, Catch_l=catch_l, 
                               Gear=igear, Type = "Observed"))
    
  }
  
  pl <-   ggplot( df, aes(x = Length, y = Catch_l, color = Type, fill = Type)) + 
    geom_bar(data = subset(df, Type != 'Estimated'), stat = "identity", position = "dodge", alpha = 0.6) + 
    geom_line(data = subset(df, Type == 'Estimated'), linewidth = 1) + theme_bw() +
    facet_wrap( ~Gear) + 
    labs( x = "Size [cm]", y = "Normalised number density [1/cm]", color = NULL, fill = NULL)
  
  print(pl)
  
  if(return_df) return(df)
  
}



plot_wfd <- function( model, catch, return_df = FALSE) {
  
  Nw <- as.numeric(model@initial_n)
  w <- model@w
  gp <- gear_params(model)
  
  Cw_total <- rep(0, length(w))
  
  for (i in 1:nrow(gp)) {
    Fw <- double_logistic(w, as.numeric(gp[i, c("w50", "w25", "w50_right", "w25_right")]))
    Cw <- Nw * Fw
    Cw_total <- Cw_total + Cw
  }
  
  Cw_total <- Cw_total / sum(Cw_total * model@dw)
  df <- data.frame( Weight = w, Catch_w = Cw_total, Type = "Estimated")
  
  obs_w <- aggregate(number ~ weight, data = catch, FUN = sum)
  obs_w$number <- obs_w$number / sum(obs_w$number)
  
  df <- rbind(df, data.frame( Weight = obs_w$weight, Catch_w = obs_w$number, Type = "Observed"))
  
  pl <- ggplot(df, aes(x = Weight, y = Catch_w, color = Type, fill = Type)) +
    geom_bar(data = subset(df, Type == "Observed"),
             stat = "identity", position = "dodge", alpha = 0.6) +
    geom_line(data = subset(df, Type == "Estimated"), linewidth = 1) +
    theme_bw() + scale_x_log10(limits = c(1,max(w))) + 
    labs(x = "Weight [g]", y = "Normalised number density [1/g]", color = NULL, fill = NULL)
  
  print(pl)
  
  if (return_df) return(df)
  
}

plot_wfd_gear <- function( model, catch, return_df = FALSE){
  
  w <- model@w
  gp <- gear_params(model)
  Nw <- as.numeric(model@initial_n)
  
  df <- NULL
  
  for (i in 1:nrow(gp)) {
    
    Fw <- double_logistic(w, as.numeric(gp[i, c("w50", "w25", "w50_right", "w25_right")]))
    Cw <- Nw * Fw
    Cw <- Cw / sum(Cw * model@dw)
    
    df <- rbind(df, data.frame( Weight = w, Catch_w = Cw, Gear = gp$gear[i], Type = "Estimated"))
    
    cind <- which(catch$fleet == gp$gear[i])
    obs_w <- aggregate(number ~ weight, data = catch[cind, ], FUN = sum)
    obs_w$number <- obs_w$number / sum(obs_w$number)
    
    df <- rbind(df, data.frame( Weight = obs_w$weight, Catch_w = obs_w$number, Gear = gp$gear[i], Type = "Observed"))
  }
  
  pl <- ggplot( df, aes(x = Weight, y = Catch_w, color = Type, fill = Type)) + facet_wrap(~Gear) +
    geom_bar(data = subset(df, Type != 'Estimated'), stat = "identity", position = "dodge", alpha = 0.6) + 
    geom_line(data = subset(df, Type == 'Estimated'), linewidth = 1) + theme_bw() + scale_x_log10(limits = c(1,max(w))) + 
    labs( x = "Weight [g]", y = "Normalised number density [1/cm]", color = NULL, fill = NULL)
  
  print(pl)
  
  if(return_df) return(df)
  
}



# Energy transferences ----------------

getEnergy <- function( model, return_df = FALSE, log = FALSE){
  
  sp <- species_params(model)
  wt <- w(model)
  
  merepro <- as.numeric(getERepro(model))
  mrepp <- as.numeric(getReproductionProportion(model))
  mgrowth <- as.numeric(getEGrowth(model))
  mmetab <- as.numeric(getMetabolicRate(model))
  merg <- as.numeric(getEReproAndGrowth(model))
  
  metab <- sp$ks * wt^sp$p
  activ <- sp$k * wt
  totale <- sp$alpha*sp$f0*(sp$h*wt^sp$n)
  ereproandgrowth <- totale-metab-activ
  repp <- ((wt/sp$w_max)^(1-sp$n))
  phi <- (1/(1+(wt/sp$w_mat)^(-sp$U))) * (wt/sp$w_max)^(1-sp$n)
  
  egrowth <- ereproandgrowth * (1-phi)
  erepro <- ereproandgrowth * (phi)
  
  
  dafr <- rbind( data.frame( ERepro = erepro, ReproProp = repp, EGrowth = egrowth, EReproandGrowth = ereproandgrowth,  
                             Weight = wt, Type = 'By Hand'),
                 data.frame( ERepro = merepro, ReproProp = mrepp, EGrowth = mgrowth, EReproandGrowth = merg, 
                             Weight = wt, Type = 'MIZER'))
  
  dafr_long <- dafr %>% pivot_longer( cols = c(ERepro, ReproProp, EGrowth, EReproandGrowth),
                                      names_to = "Variable", values_to = "Value")
  
  pl <- ggplot( dafr_long, aes(x = Weight, y = Value, color = Type)) +
    geom_line() + facet_wrap(~ Variable, scales = "free_y", ncol = 1) +
    theme_bw() + theme( legend.title = element_blank(), strip.text = element_text(face = "bold")) +
    labs(y = NULL) + guides(color = guide_legend(title = NULL, override.aes = list(alpha = 1)))
  
  if(log) pl <- pl + scale_x_log10()
  
  print(pl)
  
  if( return_df) return(dafr)
  
}




metab_and_dens <- function( model, ks = 1.97, rep_level = 0.6, feed_level = 0.6, res_level = 1/2){
  
  # Set metabolic loss rate
  
  # So far we ran the model without metabolic loss. If we now introduce this loss, we have to increase the encounter rate to make up for this.
  species_params(model)$ks <- ks
  ext_encounter(model) <- ext_encounter(model) + metab(model) / species_params(model)$alpha
  
  # Add density dependencies
  
  # We now have a model whose steady state matches the landings data, but we still need to calibrate its sensitivity to changes away from the steady state, for example its sensitivity to changes in fishing. We don't have a good way to choose the following three parameters yet,  so we'll just make up values for now.
  
  # Set reproduction level
  model <- setBevertonHolt(model, reproduction_level = 0.6)
  
  # Set feeding level
  model <- setFeedingLevel(model, 0.6)
  
  resource_params(model)$w_pp_cutoff <- 1
  
  # Set resource level
  model <- alignResource(model) |>
    setResourceInteraction(resource_dynamics = "resource_semichemostat")
  resource_level(model) <- 1/2
  
  return(model)
  
}


# Interaction --------------------------------


#' Turn on uniform interaction so that preference is solely size-based
#' 
#' Set all entries in the interaction matrix and all resource interactions to 1
#' Then set the search volume so that predation explains as much of the
#' encounter and mortality as possible. The external encounter and mortality
#' rates are reduced so that the total rates are not changed by this function.
#' 
#' @params params MizerParams object
#' @return An updated MizerParams object
setUniformInteraction <- function(params) {
  if (!isNonInteracting(params)) {
    stop("This function should be called with a non-interacting model.")
  }
  if (!isAllometric(params)) {
    stop("This function requires power law encounter and mortality rates.")
  }
  
  old_encounter <- getEncounter(params)
  old_mort <- getMort(params)
  
  params@interaction[] <- 1
  # params@species_params$interaction_resource <- 1
  
  # To get the encounter and mortality from this interaction set external
  # rates to 0 temporarily
  temp_params <- params
  temp_params@ext_encounter[] <- 0
  temp_params@mu_b[] <- 0
  temp_params@initial_effort[] <- 0
  encounter <- getEncounter(temp_params)
  
  # Determine maximum ratio between new encounter rates and external encounter
  # rates for each species so that we can then divide the search volumes by
  # those ratios.
  # We do not have to worry about division by zero because we know that the
  # external rates are given by power laws, hence never zero.
  encounter_ratio <- encounter / params@ext_encounter
  # Calculate the maximum ratio for each species
  max_encounter_ratio <- apply(encounter_ratio, 1, max)
  # Rescale search volume
  temp_params@search_vol <- params@search_vol / max_encounter_ratio
  
  # Determine maximum ration between new mortality rates and external mortality
  # rates. The new mortality rates are the same for all species and depend on
  # all gammas, so we do not need a separate ratio for each species.
  mort <- getMort(temp_params)
  max_mort_ratio <- max(mort / params@mu_b)
  # If this is greater than 1 we need to decrease gamma rescaling factor for 
  # all species
  scaling <- max_encounter_ratio
  names(scaling) <- params@species_params$species
  # scaling["Mackerel"] <- scaling["Mackerel"] * max(1, max_mort_ratio)
  # scaling["Blue whiting"] <- scaling["Blue whiting"] * max(1, max_mort_ratio)
  scaling <- scaling * max(1, max_mort_ratio)
  
  # Now apply the rescaling of search volume to original model
  # If this is less than 1, we need to adjust the search volume
  params@search_vol <- params@search_vol / scaling
  params@species_params$gamma <- params@species_params$gamma / scaling
  
  # This rescaling will have increased the rates
  new_encounter <- getEncounter(params)
  new_mort <- getMort(params)
  
  # Reduce external rates accordingly
  params@ext_encounter <- params@ext_encounter - new_encounter + old_encounter
  params@mu_b <- params@mu_b - new_mort + old_mort
  
  # Check that external rates are positive (up to rounding errors)
  # if (!all((params@ext_encounter / new_encounter) > -1e-13)) {
  #     browser()
  #     stop("Negative external encounter rates detected")
  # }
  # if (!all((params@mu_b / new_mort) > -1e-13)) {
  #     browser()
  #     stop("Negative external mortality rates detected")
  # }
  
  # Rounding errors could lead to negative values
  params@ext_encounter[params@ext_encounter < 0] <- 0
  params@mu_b[params@mu_b < 0] <- 0
  
  return(params)
}

isNonInteracting <- function(params) {
  all(params@interaction == 0) && 
    all(params@species_params$interaction_resource ==0)
}


setNotUniformInteraction <- function(params, interaction_mat = 1) {
  if (!isNonInteracting(params)) {
    stop("This function should be called with a non-interacting model.")
  }
  if (!isAllometric(params)) {
    stop("This function requires power law encounter and mortality rates.")
  }
  
  old_encounter <- getEncounter(params)
  old_mort <- getMort(params)
  
  params@interaction[] <- interaction_mat
  # params@species_params$interaction_resource <- 1
  
  # To get the encounter and mortality from this interaction set external
  # rates to 0 temporarily
  temp_params <- params
  temp_params@ext_encounter[] <- 0
  temp_params@mu_b[] <- 0
  temp_params@initial_effort[] <- 0
  encounter <- getEncounter(temp_params)
  
  # Determine maximum ratio between new encounter rates and external encounter
  # rates for each species so that we can then divide the search volumes by
  # those ratios.
  # We do not have to worry about division by zero because we know that the
  # external rates are given by power laws, hence never zero.
  encounter_ratio <- encounter / params@ext_encounter
  # Calculate the maximum ratio for each species
  max_encounter_ratio <- apply(encounter_ratio, 1, max)
  # Rescale search volume
  temp_params@search_vol <- params@search_vol / max_encounter_ratio
  
  # Determine maximum ration between new mortality rates and external mortality
  # rates. The new mortality rates are the same for all species and depend on
  # all gammas, so we do not need a separate ratio for each species.
  mort <- getMort(temp_params)
  max_mort_ratio <- max(mort / params@mu_b)
  # If this is greater than 1 we need to decrease gamma rescaling factor for 
  # all species
  scaling <- max_encounter_ratio
  names(scaling) <- params@species_params$species
  # scaling["Mackerel"] <- scaling["Mackerel"] * max(1, max_mort_ratio)
  # scaling["Blue whiting"] <- scaling["Blue whiting"] * max(1, max_mort_ratio)
  scaling <- scaling * max(1, max_mort_ratio)
  
  # Now apply the rescaling of search volume to original model
  # If this is less than 1, we need to adjust the search volume
  params@search_vol <- params@search_vol / scaling
  params@species_params$gamma <- params@species_params$gamma / scaling
  
  # This rescaling will have increased the rates
  new_encounter <- getEncounter(params)
  new_mort <- getMort(params)
  
  # Reduce external rates accordingly
  params@ext_encounter <- params@ext_encounter - new_encounter + old_encounter
  params@mu_b <- params@mu_b - new_mort + old_mort
  
  
  # Rounding errors could lead to negative values
  params@ext_encounter[params@ext_encounter < 0] <- 0
  params@mu_b[params@mu_b < 0] <- 0
  
  return(params)
}



# Force diet ---------------------------

force_diet <- function( model, species = NULL, proportion = 0.8){
  
  msm_final <- model
  
  if(is.null(species)){ species <- rownames(model@species_params)}
  
  weights <- w(model)
  
  max_weights <- rep(0, length(species))
  names(max_weights) <- species
  idx_spp <- max_weights
  
  for(i in species){
    idx_wmax <- max( which( weights <=
                              msm@species_params$w_max[which(msm@species_params$species==i)]))
    idx_spp[[i]] <- which.min(getDiet(model)[i,1:idx_wmax,'External'])
    max_weights[[i]] <- weights[idx_spp[[i]]]
  }
  
  temp_params <- msm_final
  temp_params@ext_encounter[] <- 0
  
  if(length(proportion) == 1){ proportion <- rep(proportion, length(species))}
  names(proportion) <- species
  
  for(i in species){
    
    internal_enc <- getEncounter(temp_params)[i,]
    external_enc <- msm_final@ext_encounter[i,]
    
    total_enc <- internal_enc + external_enc
    
    internal_enc_obj <- proportion[i] * total_enc[idx_spp[[i]]]
    external_enc_obj <- (1-proportion[i]) * total_enc[idx_spp[[i]]]
    
    multiplier <- internal_enc_obj / internal_enc[idx_spp[[i]]]
    
    msm_final@species_params$gamma[msm_final@species_params$species == i] <-
      msm_final@species_params$gamma[msm_final@species_params$species == i] * multiplier
    
    msm_final@search_vol[i, ] <- msm_final@search_vol[i, ] * multiplier
    
    temp_params2 <- msm_final
    temp_params2@ext_encounter[] <- 0
    internal_enc_new <- getEncounter(temp_params2)[i, ]
    
    external_enc_new <- total_enc - internal_enc_new
    
    external_enc_new[external_enc_new < 0] <- 0
    
    msm_final@ext_encounter[i, ] <- external_enc_new
    
    diet_test <- getDiet(msm_final)[i, idx_spp[[i]]-1, ]
    propos <- diet_test / sum(diet_test)
    print(paste0("--- DIET CONTENT FOR A ", round(max_weights[[i]],2), " g ", i))
    print(round(propos, 4))
    int_tot <- sum(propos[names(propos) != "External"])
    print(paste("Total intern percentages (Other spp):", round(int_tot * 100, 2), "%"))
    print(paste("External percentage (External):", round(propos["External"] * 100, 2), "%"))
    
  }
  
  return(msm_final)
  
}


force_diet_stable <- function(model, species = NULL, proportion = 0.8){
  
  msm_final <- force_diet(model, species = species, proportion = proportion)
  msm_final <- steady(msm_final, preserve = "reproduction_level", t_max = 100, tol = 1e-2)
  
  return(msm_final)
}


ForcedDiet <- function(params,
                       interaction_mat = 1,
                       species = NULL,
                       target = NULL) {
  
  if (!isNonInteracting(params)) {
    stop("This function should be called with a non-interacting model.")
  }
  if (!isAllometric(params)) {
    stop("This function requires power law encounter and mortality rates.")
  }
  
  old_encounter <- getEncounter(params)
  old_mort <- getMort(params)
  
  params@interaction[] <- interaction_mat
  
  temp_params <- params
  temp_params@ext_encounter[] <- 0
  temp_params@mu_b[] <- 0
  temp_params@initial_effort[] <- 0
  
  encounter <- getEncounter(temp_params)
  
  encounter_ratio <- encounter / params@ext_encounter
  max_encounter_ratio <- apply(encounter_ratio, 1, max)
  
  temp_params@search_vol <- params@search_vol / max_encounter_ratio
  
  mort <- getMort(temp_params)
  max_mort_ratio <- max(mort / params@mu_b)
  
  scaling <- max_encounter_ratio * max(1, max_mort_ratio)
  names(scaling) <- params@species_params$species
  
  params@search_vol <- params@search_vol / scaling
  params@species_params$gamma <- params@species_params$gamma / scaling
  
  new_encounter <- getEncounter(params)
  new_mort <- getMort(params)
  
  params@ext_encounter <- params@ext_encounter - new_encounter + old_encounter
  params@mu_b <- params@mu_b - new_mort + old_mort
  
  params@ext_encounter[params@ext_encounter < 0] <- 0
  params@mu_b[params@mu_b < 0] <- 0
  
  if (!is.null(target)) {
    
    if (is.null(species)) {
      stop("Debes especificar 'species' si usas target.")
    }
    
    for (sp in species) {
      
      if (length(target) == 1) {
        f <- target
      } else {
        if (!(sp %in% names(target))) {
          next
        }
        f <- target[sp]
      }
      
      internal <- new_encounter[sp, ]
      
      ext_new <- ((1 - f) / f) * internal
      
      params@ext_encounter[sp, ] <- ext_new
    }
  }
  
  return(params)
}



# Other -------------------


get_catch <- function(df) { tibble(df) %>%
    mutate( catch = coalesce( catches, rowSums(across(c(landings, discards)), na.rm = TRUE))) %>%
    select(Year, catch)}


N_to_year <- function(x) { 
  n <- as.integer(sub("^N", "", x))
  ifelse(n >= 90, 1900 + n, 2000 + n)
}












spf <- function( model, name = 'Hake Model'){
  lwt <- length(model@w)
  wt <- model@w[-lwt]
  return( data.frame( w = wt, value = wt*model@initial_n[-lwt], value2 = wt*wt*model@initial_n[-lwt], Model = name))
}


parsf <- function( model, nofixed = c('gamma','q','n','ks','p','k','alpha'), res_pars = c('kappa','lambda')){ 
  all_pars <- c( 'inc_SSB', 'inc_Y', nofixed, res_pars)
  parsv <- c( 
    signif( getBiomass( model)/model@species_params$biomass_observed,3),
    signif( getYield( model)/sum( model@gear_params$yield_observed),3),
    signif( as.numeric(species_params(model)[nofixed]),3),
    signif( as.numeric(resource_params(model)[res_pars]),3))
  names(parsv) <- all_pars
  return(parsv)
}


newAllometricPars <- function (species_params, no_w = 200, max_w = species_params$w_max) {
  sp <- validGivenSpeciesParams(species_params)
  sp <- set_species_param_default(sp, "n", 0.7)
  sp <- set_species_param_default(sp, "p", 0.7)
  sp <- set_species_param_default(sp, "d", sp$n - 1)
  sp <- set_species_param_default(sp, "alpha", 0.8)
  sp$ks <- 0
  sp$z0 <- 0
  max_w <- max(max_w,sp$w_max)
  p <- newMultispeciesParams(sp, no_w = no_w, info_level = 0, n = 0.7,
      max_w = max_w, w_pp_cutoff = max_w * (1 + 1e-09), 
      resource_dynamics = "resource_constant")
  sp <- p@species_params
  interaction_matrix(p)[] <- 0
  sp$interaction_resource <- 0
  sp$h <- Inf
  intake_max(p)[] <- Inf
  species_params(p) <- sp
  ext_encounter(p) <- t(outer(p@w, sp$n, "^"))
  sp <- set_species_param_default(sp, "age_mat", age_mat_vB(sp))
  factor <- age_mat(p)/sp$age_mat
  ext_encounter(p) <- sweep(ext_encounter(p), 1, factor, "*")
  e0 <- getEGrowth(p)[, 1]/w(p)[1]^sp$n[1]
  mu0 <- e0 * (1 + 0.2 - sp$n)
  ext_mort(p) <- sweep(t(outer(p@w, sp$d, "^")), 1, mu0, "*")
  p <- matchBiomasses(p)
  p <- steadySingleSpecies(p, keep = "biomass")
  p <- setBevertonHolt(p, reproduction_level = 0)
  return(p)
}

age_mat_vB <- function(object) {
  if (is(object, "MizerParams")) {
    sp <- object@species_params
  } else {
    if (!is.data.frame(object)) {
      stop("The first argument must be either a MizerParams object or a species_params data frame.")
    }
    sp <- validSpeciesParams(object)
  }
  sp <- set_species_param_default(sp, "t0", 0)
  sp <- set_species_param_default(sp, "b", 3)
  sp <- set_species_param_default(sp, "k_vb", NA)
  sp <- set_species_param_default(sp, "w_inf", sp$w_max)
  
  a_mat <- -log(1 - (sp$w_mat / sp$w_inf) ^ (1/sp$b)) / sp$k_vb + sp$t0
  names(a_mat) <- sp$species
  a_mat
}



plotYieldVsSizeByGear <- function( model, catch, species = 1, xlim = NULL, return_df = FALSE){
  
  params <- validParams(model)
  
  spname <- valid_species_arg(params, species, error_on_empty = TRUE)
  
  idx <- which(params@species_params$species==spname)
  
  s <- params@species_params[idx,'species']
  a <- as.numeric(params@species_params[idx,"a"])
  b <- as.numeric(params@species_params[idx,"b"])
  w <- params@w
  l <- wlf(w,a,b)
  
  icatch <- catch |> filter( species == spname)
  
  gears <- unique(icatch$gear)
  glength <- length(gears)
  
  fmortal <- getFMortGear(params)
  
  df <- NULL
  
  for( i in gears){
    
    idx2 <- which(rownames(fmortal)==i)
    
    f_mort <- fmortal[idx2,idx,]
    
    catch_w <- f_mort * params@initial_n[idx,]
    catch_w <- catch_w/sum(catch_w * params@dw)
    catch_l <- catch_w * b * w/l
    
    df <- rbind(df, data.frame( Length=l, Catch_l=catch_l, 
                                Gear=i, Type="Estimated"))
    
    cind <- which(catch$gear==i)
    
    len <- catch$length[cind]
    catch_l <- catch$catch[cind]
    catch_l <- catch_l/sum(catch_l)
    
    df <- rbind(df, data.frame(Length=len, Catch_l=catch_l, 
                               Gear=i, Type = "Observed"))
    
  }
  
  pl <-   ggplot( df, aes(x = Length, y = Catch_l, color = Type, fill = Type)) + 
    geom_bar(data = subset(df, Type != 'Estimated'), stat = "identity", position = "dodge", alpha = 0.6) + 
    geom_line(data = subset(df, Type == 'Estimated'), linewidth = 1) + theme_bw() +
    facet_wrap( ~Gear) + 
    labs( x = "Size [cm]", y = "Normalised number density [1/cm]", color = NULL, fill = NULL)
  
  if (!is.null(xlim) && length(xlim) == 2) { pl <- pl + coord_cartesian(xlim = xlim)}
  
  print(pl)
  
  if(return_df) return(df)
  
}


extract_metric <- function(sim_list, fun, labels = NULL) {
  
  purrr::imap_dfr(sim_list, function(obj, nm) {
    
    x <- fun(obj)
    
    scenario <- if (is.null(labels)) nm else labels[nm]
    
    as.data.frame(as.table(x)) |>
      dplyr::rename( time = 1, species = 2, value = 3) |>
      dplyr::mutate( time = as.numeric(as.character(time)),
                     scenario = scenario)
  })
}

