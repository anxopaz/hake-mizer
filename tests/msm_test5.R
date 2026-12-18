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

load( 'tests/msm_test2.RData')

msm@species_params


# Multispecies interaction functions ----------------------------

project_to_equilibrium <- function(
    params, projection_time = 100, dt = 0.1, max_iterations = 50,
    tolerance = 1e-4, relative_floor = 1e-10) {
  
  current_n <- params@initial_n
  current_n_pp <- params@initial_n_pp
  
  species_change <- Inf
  resource_change <- Inf
  residual <- Inf
  
  for (iteration in seq_len(max_iterations)) {
    
    sim <- mizer::project( params, effort = params@initial_effort,
                           t_max = projection_time, dt = dt, t_save = projection_time,
                           progress_bar = FALSE)
    
    last_time <- dim(sim@n)[1]
    new_n_values <- sim@n[last_time,,,drop = TRUE]
    
    new_n <- matrix( as.numeric(new_n_values), nrow = nrow(current_n),
                     ncol = ncol(current_n), byrow = FALSE, dimnames = dimnames(current_n))
    
    new_n_pp <- as.numeric( sim@n_pp[last_time,,drop = TRUE])
    names(new_n_pp) <- names(current_n_pp)
    
    if (!all(dim(new_n) == dim(current_n))) {
      stop( "`new_n` and `current_n` have incompatible dimensions.")}
    
    if (length(new_n_pp) != length(current_n_pp)) {
      stop( "`new_n_pp` and `current_n_pp` have incompatible lengths.")}
    
    if ( any(!is.finite(new_n)) || any(new_n < 0)) {
      stop( "The projected species abundance contains invalid values.")}
    
    if ( any(!is.finite(new_n_pp)) || any(new_n_pp < 0)) {
      stop( "The projected resource abundance contains invalid values.")}
    
    species_scale <- max( c(current_n, new_n), na.rm = TRUE)
    resource_scale <- max( c(current_n_pp, new_n_pp), na.rm = TRUE)
    
    valid_species <- is.finite(current_n) & is.finite(new_n) &
      pmax(current_n, new_n) > species_scale * relative_floor
    
    valid_resource <- is.finite(current_n_pp) & is.finite(new_n_pp) &
      pmax(current_n_pp, new_n_pp) > resource_scale * relative_floor
    
    species_change <- if (any(valid_species)) {
      max( abs( log( (new_n[valid_species] + 1e-30) /
                       (current_n[valid_species] + 1e-30))), na.rm = TRUE)
    } else {0}
    
    resource_change <- if (any(valid_resource)) {
      max( abs( log( (new_n_pp[valid_resource] + 1e-30) /
                       (current_n_pp[valid_resource] + 1e-30))), na.rm = TRUE)
    } else {0}
    
    residual <- max( species_change, resource_change)
    
    params@initial_n[] <- new_n
    params@initial_n_pp[] <- new_n_pp
    
    current_n <- new_n
    current_n_pp <- new_n_pp
    
    if ( is.finite(residual) && residual < tolerance) { break}
  }
  
  attr(params, "equilibrium_iterations") <- iteration
  attr(params, "species_equilibrium_residual") <- species_change
  attr(params, "resource_equilibrium_residual") <- resource_change
  attr(params, "equilibrium_residual") <- residual
  attr(params, "equilibrium_converged") <- is.finite(residual) && residual < tolerance
  
  params
  
}


get_default_predator_weights <- function( params, predators = NULL) {
  
  species <- params@species_params$species
  
  if (is.null(predators)) { predators <- species}
  
  if (any(!predators %in% species)) {
    stop( "All `predators` must be present in `params`.")}
  
  model_weights <- as.numeric( mizer::w(params))
  
  vapply( predators, function(predator) {
    
    predator_index <- species == predator
    w_mat <- params@species_params$w_mat[predator_index]
    w_max <- params@species_params$w_max[predator_index]
    
    if ( !is.finite(w_mat) || w_mat <= 0 ||
         !is.finite(w_max) || w_max <= w_mat) {
      stop( "`w_mat` and `w_max` must be finite, positive and ordered for ",
            predator, ".")}
    
    target_weight <- sqrt( w_mat * w_max)
    
    model_weights[which.min(abs(log(model_weights) - log(target_weight)))]
    
  }, numeric(1))
  
}


prepare_interaction_target <- function(
    interaction_target, zero_threshold = 1e-10, normalise_rows = TRUE) {
  
  interaction_target <- as.matrix(interaction_target)
  
  if ( is.null(rownames(interaction_target)) ||
       is.null(colnames(interaction_target))) {
    stop( "`interaction_target` must have row and column names.")}
  
  interaction_target[
    is.finite(interaction_target) &
      interaction_target <= zero_threshold] <- NA_real_
  
  if (any(is.finite(interaction_target) & interaction_target < 0)) {
    stop( "Finite interaction targets must be non-negative.")}
  
  if (normalise_rows) {
    
    for (predator in rownames(interaction_target)) {
      
      valid <- is.finite(interaction_target[predator,])
      
      if (!any(valid)) { next}
      
      row_total <- sum(interaction_target[predator,valid])
      
      if ( !is.finite(row_total) || row_total <= 0) {
        stop( "Each observed interaction row must have a positive sum.")}
      
      interaction_target[predator,valid] <-
        interaction_target[predator,valid] / row_total
    }
  }
  
  interaction_target
  
}


get_sampled_interactions <- function(
    params, interaction_target, predator_weight_min,
    predator_weight_max = Inf, conditional = TRUE) {
  
  diet <- mizer::getDiet( params, proportion = TRUE)
  
  predators <- rownames(interaction_target)[
    rowSums(is.finite(interaction_target)) > 0]
  
  if (any(!predators %in% dimnames(diet)[[1]])) {
    stop( "Some predators are absent from `getDiet()`.")}
  
  if (is.null(names(predator_weight_min))) {
    
    if (length(predator_weight_min) == 1L) {
      predator_weight_min <- rep(predator_weight_min, length(predators))
      names(predator_weight_min) <- predators
    } else {
      stop( "`predator_weight_min` must be a scalar or named vector.")}
  }
  
  if (length(predator_weight_max) == 1L) {
    predator_weight_max <- rep(predator_weight_max, length(predators))
    names(predator_weight_max) <- predators
  }
  
  predator_weight_min <- predator_weight_min[predators]
  predator_weight_max <- predator_weight_max[predators]
  
  model_weights <- as.numeric( mizer::w(params))
  bin_width <- as.numeric( mizer::dw(params))
  
  output <- matrix( NA_real_, nrow = nrow(interaction_target),
                    ncol = ncol(interaction_target), dimnames = dimnames(interaction_target))
  
  for (predator in predators) {
    
    preys <- colnames(interaction_target)[
      is.finite(interaction_target[predator,])]
    
    if (any(!preys %in% dimnames(diet)[[3]])) {
      stop( "Some prey species are absent from `getDiet()`.")}
    
    abundance <- as.numeric(
      params@initial_n[predator,,drop = TRUE]) * bin_width
    
    valid <- is.finite(abundance) & abundance > 0 &
      model_weights >= predator_weight_min[predator] &
      model_weights <= predator_weight_max[predator]
    
    diet_subset <- vapply( preys, function(prey) {
      as.numeric(diet[predator,,prey,drop = TRUE])
    }, numeric(length(model_weights)))
    
    if (is.null(dim(diet_subset))) {
      diet_subset <- matrix(diet_subset, ncol = 1)}
    
    colnames(diet_subset) <- preys
    
    if (conditional) {
      
      diet_total <- rowSums(diet_subset, na.rm = TRUE)
      valid <- valid & is.finite(diet_total) & diet_total > 0
      
      if (!any(valid)) { next}
      
      diet_subset[valid,] <- diet_subset[valid,,drop = FALSE] /
        diet_total[valid]
    }
    
    for (prey in preys) {
      
      valid_diet <- valid & is.finite(diet_subset[,prey])
      
      if (!any(valid_diet)) { next}
      
      output[predator,prey] <- weighted.mean(
        diet_subset[valid_diet,prey], abundance[valid_diet])
    }
  }
  
  output
  
}


make_multispecies_parameter_map <- function(
    model, interaction_target, recruitment_species = NULL) {
  
  species <- model@species_params$species
  
  interaction_index <- which(
    is.finite(interaction_target), arr.ind = TRUE)
  
  if (nrow(interaction_index) == 0L) {
    stop( "`interaction_target` has no finite cells.")}
  
  target_map <- tibble::tibble(
    predator = rownames(interaction_target)[interaction_index[,"row"]],
    prey = colnames(interaction_target)[interaction_index[,"col"]],
    target = interaction_target[interaction_index]) |>
    group_by(predator) |>
    mutate(
      reference_prey = prey[which.max(target)],
      is_reference = prey == reference_prey) |>
    ungroup()
  
  interaction_map <- target_map |>
    filter(!is_reference) |>
    mutate(parameter = paste0("interaction_", seq_len(n())))
  
  reference_map <- target_map |>
    filter(is_reference) |>
    mutate(
      fixed_value = mapply( function(predator_i, prey_i) {
        
        value <- model@interaction[predator_i,prey_i]
        
        if ( is.finite(value) && value > 0) value else 1
        
      }, predator, prey))
  
  calibrated_species <- union(
    target_map$predator, target_map$prey)
  
  if (is.null(recruitment_species)) {
    recruitment_species <- calibrated_species}
  
  recruitment_species <- unique(recruitment_species)
  
  if (any(!recruitment_species %in% species)) {
    stop( "Some `recruitment_species` are absent from `model`.")}
  
  recruitment_map <- tibble::tibble(
    parameter = paste0("recruitment_", seq_along(recruitment_species)),
    species = recruitment_species)
  
  list(
    target = target_map,
    interaction = interaction_map,
    reference = reference_map,
    recruitment = recruitment_map,
    species = calibrated_species)
  
}


build_multispecies_model <- function(
    par, base_params, parameter_map, projection_time = 100, dt = 0.1,
    max_iterations = 50, equilibrium_tolerance = 1e-4,
    relative_floor = 1e-10) {
  
  required_parameters <- c(
    parameter_map$interaction$parameter,
    parameter_map$recruitment$parameter)
  
  if ( is.null(names(par)) ||
       !all(required_parameters %in% names(par))) {
    stop( "`par` does not contain all required parameters.")}
  
  par <- par[required_parameters]
  parameters <- exp(par)
  
  if (any(!is.finite(parameters)) || any(parameters <= 0)) {
    stop( "All transformed parameters must be finite and positive.")}
  
  params <- base_params
  
  for (i in seq_len(nrow(parameter_map$reference))) {
    params@interaction[
      parameter_map$reference$predator[i],
      parameter_map$reference$prey[i]
    ] <- parameter_map$reference$fixed_value[i]
  }
  
  for (i in seq_len(nrow(parameter_map$interaction))) {
    params@interaction[
      parameter_map$interaction$predator[i],
      parameter_map$interaction$prey[i]
    ] <- unname(parameters[parameter_map$interaction$parameter[i]])
  }
  
  for (i in seq_len(nrow(parameter_map$recruitment))) {
    
    species_i <- parameter_map$recruitment$species[i]
    species_index <- params@species_params$species == species_i
    
    params@species_params$R_max[species_index] <-
      base_params@species_params$R_max[species_index] *
      unname(parameters[parameter_map$recruitment$parameter[i]])
  }
  
  params@initial_effort[] <- base_params@initial_effort
  
  params <- project_to_equilibrium(
    params = params, projection_time = projection_time, dt = dt,
    max_iterations = max_iterations, tolerance = equilibrium_tolerance,
    relative_floor = relative_floor)
  
  attr(params, "calibration_parameters") <- parameters
  
  params
  
}


get_compositional_residuals <- function(
    fitted_interactions, parameter_map, pseudocount = 1e-12) {
  
  unlist(lapply(
    unique(parameter_map$target$predator), function(predator) {
      
      predator_map <- parameter_map$target |>
        filter(.data$predator == predator)
      
      reference_prey <- unique(predator_map$reference_prey)
      non_reference <- predator_map |> filter(!is_reference)
      
      if (nrow(non_reference) == 0L) {
        return(numeric(0))}
      
      fitted_reference <- fitted_interactions[predator,reference_prey]
      target_reference <- predator_map$target[
        predator_map$prey == reference_prey]
      
      residual <- log(
        (fitted_interactions[predator,non_reference$prey] + pseudocount) /
          (fitted_reference + pseudocount)) -
        log(
          (non_reference$target + pseudocount) /
            (target_reference + pseudocount))
      
      names(residual) <- paste(predator, non_reference$prey, sep = " -> ")
      
      residual
      
    }))
  
}


evaluate_multispecies_model <- function(
    par, base_params, parameter_map, interaction_target,
    biomass_target, yield_target, predator_weight_min,
    predator_weight_max = Inf, conditional_diet = TRUE,
    projection_time = 100, dt = 0.1, max_iterations = 50,
    equilibrium_tolerance = 1e-4, relative_floor = 1e-10,
    diet_tolerance = 0.10, biomass_tolerance = 0.02,
    yield_tolerance = 0.02, equilibrium_penalty = 100,
    parameter_penalty = 0.1, diet_only = FALSE) {
  
  params <- build_multispecies_model(
    par = par, base_params = base_params, parameter_map = parameter_map,
    projection_time = projection_time, dt = dt,
    max_iterations = max_iterations,
    equilibrium_tolerance = equilibrium_tolerance,
    relative_floor = relative_floor)
  
  parameters <- attr(params, "calibration_parameters")
  
  fitted_interactions <- get_sampled_interactions(
    params = params, interaction_target = interaction_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional = conditional_diet)
  
  fitted_biomass <- unname(
    mizer::getBiomass(params)[parameter_map$species])
  names(fitted_biomass) <- parameter_map$species
  
  fitted_yield <- unname(
    mizer::getYield(params)[parameter_map$species])
  names(fitted_yield) <- parameter_map$species
  
  interaction_residuals <- get_compositional_residuals(
    fitted_interactions, parameter_map)
  
  biomass_residuals <- log(
    fitted_biomass / biomass_target[parameter_map$species])
  
  yield_residuals <- log(
    fitted_yield / yield_target[parameter_map$species])
  
  equilibrium_residual <- attr(params, "equilibrium_residual")
  
  if ( any(!is.finite(interaction_residuals)) ||
       any(!is.finite(biomass_residuals)) ||
       any(!is.finite(yield_residuals)) ||
       !is.finite(equilibrium_residual)) {
    stop( "The model produced invalid calibration outputs.")}
  
  scaled_interaction_residuals <- interaction_residuals / diet_tolerance
  scaled_biomass_residuals <- biomass_residuals / biomass_tolerance
  scaled_yield_residuals <- yield_residuals / yield_tolerance
  
  equilibrium_excess <- if (equilibrium_residual > equilibrium_tolerance) {
    log(equilibrium_residual / equilibrium_tolerance)
  } else {0}
  
  equilibrium_component <- equilibrium_penalty * equilibrium_excess^2
  
  recruitment_parameters <- parameters[
    parameter_map$recruitment$parameter]
  
  recruitment_penalty <- parameter_penalty *
    sum(log(recruitment_parameters)^2)
  
  objective <- sum(scaled_interaction_residuals^2)
  
  if (!diet_only) {
    objective <- objective +
      sum(scaled_biomass_residuals^2) +
      sum(scaled_yield_residuals^2) +
      equilibrium_component +
      recruitment_penalty
  }
  
  list(
    params = params, parameters = parameters,
    fitted_interactions = fitted_interactions,
    fitted_biomass = fitted_biomass,
    fitted_yield = fitted_yield,
    interaction_residuals = interaction_residuals,
    biomass_residuals = biomass_residuals,
    yield_residuals = yield_residuals,
    scaled_interaction_residuals = scaled_interaction_residuals,
    scaled_biomass_residuals = scaled_biomass_residuals,
    scaled_yield_residuals = scaled_yield_residuals,
    equilibrium_residual = equilibrium_residual,
    equilibrium_converged = isTRUE(attr(params, "equilibrium_converged")),
    equilibrium_component = equilibrium_component,
    recruitment_penalty = recruitment_penalty,
    objective = objective)
  
}


multispecies_objective <- function(
    par, model, parameter_map, interaction_target,
    biomass_target, yield_target, predator_weight_min,
    predator_weight_max = Inf, conditional_diet = TRUE,
    projection_time = 100, projection_dt = 0.1,
    max_equilibrium_iterations = 50, equilibrium_tolerance = 1e-4,
    relative_floor = 1e-10, diet_tolerance = 0.10,
    biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1,
    diet_only = FALSE, invalid_objective = 1e20) {
  
  evaluation <- tryCatch(
    evaluate_multispecies_model(
      par = par, base_params = model, parameter_map = parameter_map,
      interaction_target = interaction_target,
      biomass_target = biomass_target, yield_target = yield_target,
      predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      conditional_diet = conditional_diet,
      projection_time = projection_time, dt = projection_dt,
      max_iterations = max_equilibrium_iterations,
      equilibrium_tolerance = equilibrium_tolerance,
      relative_floor = relative_floor, diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance,
      yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty,
      diet_only = diet_only),
    error = function(e) {NULL})
  
  if ( is.null(evaluation) || !is.finite(evaluation$objective)) {
    return(invalid_objective)}
  
  evaluation$objective
  
}


set_multispecies_interactions <- function(
    model, interaction, predator_weight_min = NULL,
    predator_weight_max = Inf, biomass_target = NULL,
    yield_target = NULL, recruitment_species = NULL,
    zero_threshold = 1e-10, conditional_diet = TRUE,
    fast_projection_time = 10, fast_projection_dt = 0.25,
    fast_equilibrium_iterations = 1,
    fast_equilibrium_tolerance = 5e-3,
    projection_time = 30, projection_dt = 0.2,
    max_equilibrium_iterations = 10,
    equilibrium_tolerance = 1e-3,
    final_projection_time = 100, final_projection_dt = 0.1,
    final_equilibrium_iterations = 30,
    final_equilibrium_tolerance = 1e-4,
    relative_floor = 1e-10, diet_tolerance = 0.10,
    biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1,
    interaction_min = 1e-5, interaction_max = 1e4,
    recruitment_multiplier_min = 0.1,
    recruitment_multiplier_max = 100,
    diet_maxit = 30, joint_maxit = 40, final_maxit = 10,
    factr = 1e8, pgtol = 1e-5, progress = TRUE) {
  
  if (!inherits(model, "MizerParams")) {
    stop( "`model` must be a `MizerParams` object.")}
  
  interaction <- prepare_interaction_target(
    interaction, zero_threshold, conditional_diet)
  
  parameter_map <- make_multispecies_parameter_map(
    model, interaction, recruitment_species)
  
  calibrated_species <- parameter_map$species
  predators <- unique(parameter_map$target$predator)
  
  if (is.null(predator_weight_min)) {
    predator_weight_min <- get_default_predator_weights(
      model, predators)}
  
  if (length(predator_weight_min) == 1L) {
    predator_weight_min <- setNames(
      rep(predator_weight_min, length(predators)), predators)}
  
  if (length(predator_weight_max) == 1L) {
    predator_weight_max <- setNames(
      rep(predator_weight_max, length(predators)), predators)}
  
  predator_weight_min <- predator_weight_min[predators]
  predator_weight_max <- predator_weight_max[predators]
  
  if (is.null(biomass_target)) {
    biomass_target <- mizer::getBiomass(model)[calibrated_species]}
  
  if (is.null(yield_target)) {
    yield_target <- mizer::getYield(model)[calibrated_species]}
  
  biomass_target <- biomass_target[calibrated_species]
  yield_target <- yield_target[calibrated_species]
  
  base_interactions <- get_sampled_interactions(
    params = model, interaction_target = interaction,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional = conditional_diet)
  
  interaction_start <- vapply(
    seq_len(nrow(parameter_map$interaction)), function(i) {
      
      predator <- parameter_map$interaction$predator[i]
      prey <- parameter_map$interaction$prey[i]
      target <- parameter_map$interaction$target[i]
      reference_prey <- parameter_map$interaction$reference_prey[i]
      
      base_coefficient <- model@interaction[predator,prey]
      reference_coefficient <- model@interaction[predator,reference_prey]
      base_proportion <- base_interactions[predator,prey]
      reference_proportion <- base_interactions[predator,reference_prey]
      target_reference <- interaction[predator,reference_prey]
      
      if ( !is.finite(base_coefficient) || base_coefficient <= 0) {
        base_coefficient <- 1}
      
      if ( !is.finite(reference_coefficient) ||
           reference_coefficient <= 0) {
        reference_coefficient <- 1}
      
      if ( !is.finite(base_proportion) || base_proportion <= 0 ||
           !is.finite(reference_proportion) || reference_proportion <= 0) {
        return(base_coefficient)}
      
      corrected <- reference_coefficient *
        (target / target_reference) /
        (base_proportion / reference_proportion)
      
      pmin(pmax(corrected, interaction_min), interaction_max)
      
    }, numeric(1))
  
  names(interaction_start) <- parameter_map$interaction$parameter
  
  recruitment_start <- setNames(
    rep(1, nrow(parameter_map$recruitment)),
    parameter_map$recruitment$parameter)
  
  initial_par <- log(c(interaction_start, recruitment_start))
  
  lower_bounds <- c(
    setNames(rep(log(interaction_min), nrow(parameter_map$interaction)),
             parameter_map$interaction$parameter),
    setNames(rep(log(recruitment_multiplier_min),
                 nrow(parameter_map$recruitment)),
             parameter_map$recruitment$parameter))
  
  upper_bounds <- c(
    setNames(rep(log(interaction_max), nrow(parameter_map$interaction)),
             parameter_map$interaction$parameter),
    setNames(rep(log(recruitment_multiplier_max),
                 nrow(parameter_map$recruitment)),
             parameter_map$recruitment$parameter))
  
  base_effort <- model@initial_effort
  
  
  # Diet calibration ---------------------
  
  if (progress) {
    message( "\nDiet calibration\n")}
  
  diet_fit <- stats::optim(
    par = initial_par, fn = multispecies_objective,
    method = "L-BFGS-B", lower = lower_bounds, upper = upper_bounds,
    model = model, parameter_map = parameter_map,
    interaction_target = interaction,
    biomass_target = biomass_target, yield_target = yield_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional_diet = conditional_diet,
    projection_time = fast_projection_time,
    projection_dt = fast_projection_dt,
    max_equilibrium_iterations = fast_equilibrium_iterations,
    equilibrium_tolerance = fast_equilibrium_tolerance,
    relative_floor = relative_floor, diet_tolerance = diet_tolerance,
    biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance,
    equilibrium_penalty = 0, parameter_penalty = 0,
    diet_only = TRUE,
    control = list(
      maxit = diet_maxit, factr = factr, pgtol = pgtol))
  
  
  # Joint calibration --------------------
  
  if (progress) {
    message( "\nJoint diet-population calibration\n")}
  
  joint_fit <- stats::optim(
    par = diet_fit$par, fn = multispecies_objective,
    method = "L-BFGS-B", lower = lower_bounds, upper = upper_bounds,
    model = model, parameter_map = parameter_map,
    interaction_target = interaction,
    biomass_target = biomass_target, yield_target = yield_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional_diet = conditional_diet,
    projection_time = projection_time, projection_dt = projection_dt,
    max_equilibrium_iterations = max_equilibrium_iterations,
    equilibrium_tolerance = equilibrium_tolerance,
    relative_floor = relative_floor, diet_tolerance = diet_tolerance,
    biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance,
    equilibrium_penalty = equilibrium_penalty,
    parameter_penalty = parameter_penalty,
    diet_only = FALSE,
    control = list(
      maxit = joint_maxit, factr = factr, pgtol = pgtol))
  
  
  # Final equilibrium calibration --------
  
  if (progress) {
    message( "\nFinal equilibrium calibration\n")}
  
  final_fit <- stats::optim(
    par = joint_fit$par, fn = multispecies_objective,
    method = "L-BFGS-B", lower = lower_bounds, upper = upper_bounds,
    model = model, parameter_map = parameter_map,
    interaction_target = interaction,
    biomass_target = biomass_target, yield_target = yield_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional_diet = conditional_diet,
    projection_time = final_projection_time,
    projection_dt = final_projection_dt,
    max_equilibrium_iterations = final_equilibrium_iterations,
    equilibrium_tolerance = final_equilibrium_tolerance,
    relative_floor = relative_floor, diet_tolerance = diet_tolerance,
    biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance,
    equilibrium_penalty = equilibrium_penalty,
    parameter_penalty = parameter_penalty,
    diet_only = FALSE,
    control = list(
      maxit = final_maxit, factr = 1e7, pgtol = 1e-6))
  
  optimiser <- final_fit
  
  final_evaluation <- evaluate_multispecies_model(
    par = optimiser$par, base_params = model,
    parameter_map = parameter_map,
    interaction_target = interaction,
    biomass_target = biomass_target, yield_target = yield_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    conditional_diet = conditional_diet,
    projection_time = final_projection_time,
    dt = final_projection_dt,
    max_iterations = final_equilibrium_iterations,
    equilibrium_tolerance = final_equilibrium_tolerance,
    relative_floor = relative_floor, diet_tolerance = diet_tolerance,
    biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance,
    equilibrium_penalty = equilibrium_penalty,
    parameter_penalty = parameter_penalty,
    diet_only = FALSE)
  
  fitted_model <- final_evaluation$params
  
  if (!isTRUE(all.equal(fitted_model@initial_effort, base_effort))) {
    stop( "The fitted model does not preserve the original fishing effort.")}
  
  
  # Validation ---------------------------
  
  interaction_validation <- parameter_map$target
  
  interaction_validation$fitted <- vapply(
    seq_len(nrow(interaction_validation)), function(i) {
      final_evaluation$fitted_interactions[
        interaction_validation$predator[i],
        interaction_validation$prey[i]]
    }, numeric(1))
  
  interaction_validation <- interaction_validation |>
    mutate(
      absolute_difference = fitted - target,
      relative_difference = fitted / target - 1,
      within_absolute_tolerance =
        abs(absolute_difference) <= diet_tolerance)
  
  population_validation <- tibble::tibble(
    species = calibrated_species,
    biomass_target = biomass_target,
    biomass_fitted = final_evaluation$fitted_biomass,
    yield_target = yield_target,
    yield_fitted = final_evaluation$fitted_yield) |>
    mutate(
      biomass_relative_difference =
        biomass_fitted / biomass_target - 1,
      yield_relative_difference =
        yield_fitted / yield_target - 1,
      biomass_within_tolerance =
        abs(log(biomass_fitted / biomass_target)) <= biomass_tolerance,
      yield_within_tolerance =
        abs(log(yield_fitted / yield_target)) <= yield_tolerance)
  
  interaction_parameters <- parameter_map$interaction |>
    mutate(
      type = "interaction",
      species = NA_character_,
      base_value = mapply( function(predator_i, prey_i) {
        model@interaction[predator_i,prey_i]
      }, predator, prey),
      fitted_value = mapply( function(predator_i, prey_i) {
        fitted_model@interaction[predator_i,prey_i]
      }, predator, prey)) |>
    select(
      parameter, type, predator, prey,
      species, base_value, fitted_value)
  
  reference_parameters <- parameter_map$reference |>
    transmute(
      parameter = paste0("reference_", predator, "_", prey),
      type = "interaction_reference",
      predator, prey, species = NA_character_,
      base_value = mapply( function(predator_i, prey_i) {
        model@interaction[predator_i,prey_i]
      }, predator, prey),
      fitted_value = mapply( function(predator_i, prey_i) {
        fitted_model@interaction[predator_i,prey_i]
      }, predator, prey))
  
  recruitment_parameters <- parameter_map$recruitment |>
    mutate(
      type = "R_max",
      predator = NA_character_,
      prey = NA_character_,
      base_value = model@species_params$R_max[
        match(species, model@species_params$species)],
      fitted_value = fitted_model@species_params$R_max[
        match(species, fitted_model@species_params$species)]) |>
    select(
      parameter, type, predator, prey,
      species, base_value, fitted_value)
  
  parameter_summary <- bind_rows(
    interaction_parameters,
    reference_parameters,
    recruitment_parameters) |>
    mutate(
      difference = fitted_value - base_value,
      ratio = if_else(
        base_value == 0, NA_real_,
        fitted_value / base_value))
  
  quality_checks <- c(
    diet_optimiser_converged = diet_fit$convergence == 0,
    joint_optimiser_converged = joint_fit$convergence == 0,
    final_optimiser_converged = final_fit$convergence == 0,
    equilibrium_converged =
      isTRUE(final_evaluation$equilibrium_converged),
    all_interactions_within_absolute_tolerance =
      all(interaction_validation$within_absolute_tolerance),
    all_biomasses_within_tolerance =
      all(population_validation$biomass_within_tolerance),
    all_yields_within_tolerance =
      all(population_validation$yield_within_tolerance),
    effort_unchanged =
      isTRUE(all.equal(fitted_model@initial_effort, base_effort)))
  
  list(
    fit = fitted_model,
    diagnostics = list(
      interaction_validation = interaction_validation,
      population_validation = population_validation,
      parameters = parameter_summary,
      quality_checks = quality_checks,
      objective = final_evaluation$objective,
      interaction_residuals =
        final_evaluation$interaction_residuals,
      biomass_residuals =
        final_evaluation$biomass_residuals,
      yield_residuals =
        final_evaluation$yield_residuals,
      equilibrium = list(
        converged = final_evaluation$equilibrium_converged,
        iterations = attr(fitted_model, "equilibrium_iterations"),
        species_residual =
          attr(fitted_model, "species_equilibrium_residual"),
        resource_residual =
          attr(fitted_model, "resource_equilibrium_residual"),
        residual = final_evaluation$equilibrium_residual,
        tolerance = final_equilibrium_tolerance),
      optimisation = list(
        diet = diet_fit,
        joint = joint_fit,
        final = final_fit,
        parameters = final_evaluation$parameters),
      targets = list(
        interaction = interaction,
        biomass = biomass_target,
        yield = yield_target),
      predator_weight_range = list(
        minimum = predator_weight_min,
        maximum = predator_weight_max),
      parameter_map = parameter_map))
  
}


# Interaction target ---------------------

interaction_target <- prepare_interaction_target(
  interaction_target = interaction_mat,
  zero_threshold = 1e-10,
  normalise_rows = TRUE)

interaction_target


# Fit multispecies model -----------------

multispecies_results <- set_multispecies_interactions(
  model = msm,
  interaction = interaction_target,
  recruitment_species = c(
    "Hake", "Anchovy", "Blue whiting", "Pilchard"),
  zero_threshold = 1e-10,
  conditional_diet = TRUE,
  fast_projection_time = 10,
  fast_projection_dt = 0.25,
  fast_equilibrium_iterations = 1,
  fast_equilibrium_tolerance = 5e-3,
  projection_time = 30,
  projection_dt = 0.2,
  max_equilibrium_iterations = 10,
  equilibrium_tolerance = 1e-3,
  final_projection_time = 100,
  final_projection_dt = 0.1,
  final_equilibrium_iterations = 30,
  final_equilibrium_tolerance = 1e-4,
  diet_tolerance = 0.10,
  biomass_tolerance = 0.02,
  yield_tolerance = 0.02,
  interaction_max = 1e4,
  diet_maxit = 30,
  joint_maxit = 40,
  final_maxit = 10,
  factr = 1e8,
  pgtol = 1e-5)

multispecies_fit <- multispecies_results$fit

multispecies_results$diagnostics$interaction_validation
multispecies_results$diagnostics$population_validation
multispecies_results$diagnostics$parameters
multispecies_results$diagnostics$quality_checks
multispecies_results$diagnostics$equilibrium

plotBiomass( project( multispecies_fit, t_max = 10))
plotDiet( multispecies_fit, species = 'Hake') + xlim(c(0.01,2500)) + theme_bw()

save.image('tests/test_msm5-2.RData')
