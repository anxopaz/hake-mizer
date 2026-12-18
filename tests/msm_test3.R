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

load( 'tests/msm_test.RData')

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
  
  predator_weights <- vapply( predators, function(predator) {
    
    predator_index <- params@species_params$species == predator
    w_mat <- params@species_params$w_mat[predator_index]
    w_max <- params@species_params$w_max[predator_index]
    
    if ( !is.finite(w_mat) || w_mat <= 0 ||
         !is.finite(w_max) || w_max <= w_mat) {
      stop( "`w_mat` and `w_max` must be finite, positive and ordered for ",
            predator, ".")}
    
    target_weight <- sqrt( w_mat * w_max)
    
    model_weights[which.min(abs(log(model_weights) - log(target_weight)))]
    
  }, numeric(1))
  
  predator_weights
  
}


get_sampled_interactions <- function(
    params, predators, preys, predator_weight_min,
    predator_weight_max = Inf) {
  
  diet <- mizer::getDiet( params, proportion = TRUE)
  
  predator_names <- dimnames(diet)[[1]]
  prey_names <- dimnames(diet)[[3]]
  
  if (any(!predators %in% predator_names)) {
    stop( "Some predators are absent from `getDiet()`.")}
  
  if (any(!preys %in% prey_names)) {
    stop( "Some prey species are absent from `getDiet()`.")}
  
  if (is.null(names(predator_weight_min))) {
    
    if (length(predator_weight_min) == 1L) {
      predator_weight_min <- rep( predator_weight_min, length(predators))
      names(predator_weight_min) <- predators
    } else {
      stop( "`predator_weight_min` must be a scalar or named vector.")}
  }
  
  if (length(predator_weight_max) == 1L) {
    predator_weight_max <- rep( predator_weight_max, length(predators))
    names(predator_weight_max) <- predators
  }
  
  if (is.null(names(predator_weight_max))) {
    stop( "`predator_weight_max` must be a scalar or named vector.")}
  
  predator_weight_min <- predator_weight_min[predators]
  predator_weight_max <- predator_weight_max[predators]
  
  if ( any(!is.finite(predator_weight_min)) ||
       any(predator_weight_min <= 0)) {
    stop( "All minimum predator weights must be finite and positive.")}
  
  if ( any(is.na(predator_weight_max)) ||
       any(predator_weight_max <= predator_weight_min)) {
    stop( "All maximum predator weights must exceed the corresponding minima.")}
  
  model_weights <- as.numeric( mizer::w(params))
  bin_width <- as.numeric( mizer::dw(params))
  
  sampled_interactions <- matrix( NA_real_,
                                  nrow = length(predators), ncol = length(preys),
                                  dimnames = list( predator = predators, prey = preys))
  
  for (predator in predators) {
    
    abundance_density <- as.numeric(
      params@initial_n[predator,,drop = TRUE])
    
    abundance <- abundance_density * bin_width
    
    valid <- is.finite(abundance) & is.finite(model_weights) &
      abundance > 0 &
      model_weights >= predator_weight_min[predator] &
      model_weights <= predator_weight_max[predator]
    
    if (!any(valid)) { next}
    
    for (prey in preys) {
      
      diet_at_size <- as.numeric(
        diet[predator,,prey,drop = TRUE])
      
      valid_diet <- valid & is.finite(diet_at_size)
      
      if (!any(valid_diet)) { next}
      
      sampled_interactions[predator,prey] <- weighted.mean(
        x = diet_at_size[valid_diet],
        w = abundance[valid_diet])
    }
  }
  
  sampled_interactions
  
}


make_multispecies_parameter_map <- function(
    model, interaction_target, recruitment_species = NULL) {
  
  species <- model@species_params$species
  
  if (!is.matrix(interaction_target)) {
    stop( "`interaction_target` must be a matrix.")}
  
  if ( is.null(rownames(interaction_target)) ||
       is.null(colnames(interaction_target))) {
    stop( "`interaction_target` must have row and column names.")}
  
  if (any(!rownames(interaction_target) %in% species)) {
    stop( "Some predator names are absent from `model`.")}
  
  if (any(!colnames(interaction_target) %in% species)) {
    stop( "Some prey names are absent from `model`.")}
  
  interaction_index <- which(
    is.finite(interaction_target),
    arr.ind = TRUE)
  
  if (nrow(interaction_index) == 0L) {
    stop( "`interaction_target` has no finite cells.")}
  
  interaction_map <- tibble::tibble(
    parameter = paste0( "interaction_", seq_len(nrow(interaction_index))),
    predator = rownames(interaction_target)[interaction_index[,"row"]],
    prey = colnames(interaction_target)[interaction_index[,"col"]],
    target = interaction_target[interaction_index])
  
  if ( any(interaction_map$target < 0) ||
       any(interaction_map$target >= 1)) {
    stop( "Finite interaction targets must be in [0, 1).")}
  
  calibrated_species <- union(
    interaction_map$predator,
    interaction_map$prey)
  
  if (is.null(recruitment_species)) {
    recruitment_species <- calibrated_species}
  
  recruitment_species <- unique(recruitment_species)
  
  if (any(!recruitment_species %in% species)) {
    stop( "Some `recruitment_species` are absent from `model`.")}
  
  recruitment_map <- tibble::tibble(
    parameter = paste0( "recruitment_", seq_along(recruitment_species)),
    species = recruitment_species)
  
  list(
    interaction = interaction_map,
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
  
  if (any(!is.finite(par))) {
    stop( "All optimisation parameters must be finite.")}
  
  parameters <- exp(par)
  
  if ( any(!is.finite(parameters)) || any(parameters <= 0)) {
    stop( "All transformed parameters must be finite and positive.")}
  
  params <- base_params
  
  for (i in seq_len(nrow(parameter_map$interaction))) {
    
    predator <- parameter_map$interaction$predator[i]
    prey <- parameter_map$interaction$prey[i]
    parameter <- parameter_map$interaction$parameter[i]
    
    params@interaction[predator,prey] <- unname(parameters[parameter])
  }
  
  for (i in seq_len(nrow(parameter_map$recruitment))) {
    
    species_i <- parameter_map$recruitment$species[i]
    parameter <- parameter_map$recruitment$parameter[i]
    species_index <- params@species_params$species == species_i
    
    params@species_params$R_max[species_index] <-
      base_params@species_params$R_max[species_index] *
      unname(parameters[parameter])
  }
  
  params@initial_effort[] <- base_params@initial_effort
  
  params <- project_to_equilibrium(
    params = params, projection_time = projection_time, dt = dt,
    max_iterations = max_iterations, tolerance = equilibrium_tolerance,
    relative_floor = relative_floor)
  
  attr(params, "calibration_parameters") <- parameters
  
  params
  
}


evaluate_multispecies_model <- function(
    par, base_params, parameter_map, interaction_target, biomass_target,
    yield_target, predator_weight_min, predator_weight_max = Inf,
    projection_time = 100, dt = 0.1, max_iterations = 50,
    equilibrium_tolerance = 1e-4, relative_floor = 1e-10,
    diet_tolerance = 0.05, biomass_tolerance = 0.02,
    yield_tolerance = 0.02, equilibrium_penalty = 100,
    parameter_penalty = 0.1, require_equilibrium = FALSE) {
  
  params <- build_multispecies_model(
    par = par, base_params = base_params, parameter_map = parameter_map,
    projection_time = projection_time, dt = dt, max_iterations = max_iterations,
    equilibrium_tolerance = equilibrium_tolerance,
    relative_floor = relative_floor)
  
  parameters <- attr(params, "calibration_parameters")
  equilibrium_residual <- attr(params, "equilibrium_residual")
  equilibrium_converged <- isTRUE(attr(params, "equilibrium_converged"))
  
  if ( require_equilibrium && !equilibrium_converged) {
    stop( "The model did not reach the requested equilibrium tolerance.")}
  
  predators <- unique(parameter_map$interaction$predator)
  preys <- unique(parameter_map$interaction$prey)
  
  fitted_interactions <- get_sampled_interactions(
    params = params, predators = predators, preys = preys,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max)
  
  fitted_biomass <- unname(
    mizer::getBiomass(params)[parameter_map$species])
  names(fitted_biomass) <- parameter_map$species
  
  fitted_yield <- unname(
    mizer::getYield(params)[parameter_map$species])
  names(fitted_yield) <- parameter_map$species
  
  fitted_interaction_vector <- vapply(
    seq_len(nrow(parameter_map$interaction)),
    function(i) {
      fitted_interactions[
        parameter_map$interaction$predator[i],
        parameter_map$interaction$prey[i]]
    }, numeric(1))
  
  target_interaction_vector <- parameter_map$interaction$target
  
  valid <- all(is.finite(fitted_interaction_vector)) &&
    all(fitted_interaction_vector >= 0) &&
    all(fitted_interaction_vector < 1) &&
    all(is.finite(fitted_biomass)) &&
    all(fitted_biomass > 0) &&
    all(is.finite(fitted_yield)) &&
    all(fitted_yield > 0) &&
    is.finite(equilibrium_residual)
  
  if (!valid) {
    stop( "The model produced invalid calibration outputs.")}
  
  interaction_residuals <- qlogis(
    pmin(pmax(fitted_interaction_vector, 1e-12), 1 - 1e-12)) -
    qlogis(pmin(pmax(target_interaction_vector, 1e-12), 1 - 1e-12))
  
  names(interaction_residuals) <- parameter_map$interaction$parameter
  
  biomass_residuals <- log(
    fitted_biomass / biomass_target[parameter_map$species])
  
  yield_residuals <- log(
    fitted_yield / yield_target[parameter_map$species])
  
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
  
  objective <- sum(scaled_interaction_residuals^2) +
    sum(scaled_biomass_residuals^2) +
    sum(scaled_yield_residuals^2) +
    equilibrium_component +
    recruitment_penalty
  
  list(
    params = params,
    parameters = parameters,
    fitted_interactions = fitted_interactions,
    fitted_interaction_vector = fitted_interaction_vector,
    fitted_biomass = fitted_biomass,
    fitted_yield = fitted_yield,
    interaction_residuals = interaction_residuals,
    biomass_residuals = biomass_residuals,
    yield_residuals = yield_residuals,
    scaled_interaction_residuals = scaled_interaction_residuals,
    scaled_biomass_residuals = scaled_biomass_residuals,
    scaled_yield_residuals = scaled_yield_residuals,
    equilibrium_residual = equilibrium_residual,
    equilibrium_converged = equilibrium_converged,
    equilibrium_component = equilibrium_component,
    recruitment_penalty = recruitment_penalty,
    objective = objective)
  
}


evaluate_multispecies <- function(
    par, model, parameter_map, interaction_target, biomass_target,
    yield_target, predator_weight_min, predator_weight_max = Inf,
    fast = FALSE, projection_time = 100, projection_dt = 0.1,
    max_equilibrium_iterations = 50, equilibrium_tolerance = 1e-4,
    fast_projection_time = 10, fast_projection_dt = 0.25,
    fast_equilibrium_iterations = 1, fast_equilibrium_tolerance = 5e-3,
    relative_floor = 1e-10, diet_tolerance = 0.05,
    biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1,
    require_equilibrium = FALSE) {
  
  if (fast) {
    
    evaluate_multispecies_model(
      par = par, base_params = model, parameter_map = parameter_map,
      interaction_target = interaction_target, biomass_target = biomass_target,
      yield_target = yield_target, predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      projection_time = fast_projection_time, dt = fast_projection_dt,
      max_iterations = fast_equilibrium_iterations,
      equilibrium_tolerance = fast_equilibrium_tolerance,
      relative_floor = relative_floor, diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance, yield_tolerance = yield_tolerance,
      equilibrium_penalty = 0, parameter_penalty = parameter_penalty,
      require_equilibrium = FALSE)
    
  } else {
    
    evaluate_multispecies_model(
      par = par, base_params = model, parameter_map = parameter_map,
      interaction_target = interaction_target, biomass_target = biomass_target,
      yield_target = yield_target, predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      projection_time = projection_time, dt = projection_dt,
      max_iterations = max_equilibrium_iterations,
      equilibrium_tolerance = equilibrium_tolerance,
      relative_floor = relative_floor, diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance, yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty,
      require_equilibrium = require_equilibrium)
  }
  
}


multispecies_objective <- function(
    par, model, parameter_map, interaction_target, biomass_target,
    yield_target, predator_weight_min, predator_weight_max = Inf,
    fast = FALSE, projection_time = 100, projection_dt = 0.1,
    max_equilibrium_iterations = 50, equilibrium_tolerance = 1e-4,
    fast_projection_time = 10, fast_projection_dt = 0.25,
    fast_equilibrium_iterations = 1, fast_equilibrium_tolerance = 5e-3,
    relative_floor = 1e-10, diet_tolerance = 0.05,
    biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1,
    invalid_objective = 1e20, require_equilibrium = FALSE) {
  
  evaluation <- tryCatch(
    evaluate_multispecies(
      par = par, model = model, parameter_map = parameter_map,
      interaction_target = interaction_target, biomass_target = biomass_target,
      yield_target = yield_target, predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max, fast = fast,
      projection_time = projection_time, projection_dt = projection_dt,
      max_equilibrium_iterations = max_equilibrium_iterations,
      equilibrium_tolerance = equilibrium_tolerance,
      fast_projection_time = fast_projection_time,
      fast_projection_dt = fast_projection_dt,
      fast_equilibrium_iterations = fast_equilibrium_iterations,
      fast_equilibrium_tolerance = fast_equilibrium_tolerance,
      relative_floor = relative_floor, diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance, yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty,
      require_equilibrium = require_equilibrium),
    error = function(e) {NULL})
  
  if ( is.null(evaluation) || !is.finite(evaluation$objective)) {
    return(invalid_objective)}
  
  evaluation$objective
  
}


set_multispecies_interactions <- function(
    model, interaction, predator_weight_min = NULL, predator_weight_max = Inf,
    biomass_target = NULL, yield_target = NULL, recruitment_species = NULL,
    projection_time = 40, projection_dt = 0.2,
    max_equilibrium_iterations = 10, equilibrium_tolerance = 1e-3,
    relative_floor = 1e-10, fast_projection_time = 10,
    fast_projection_dt = 0.25, fast_equilibrium_iterations = 1,
    fast_equilibrium_tolerance = 5e-3, diet_tolerance = 0.05,
    biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1,
    invalid_objective = 1e20, interaction_min = 1e-5,
    interaction_max = 1e3, recruitment_multiplier_min = 0.1,
    recruitment_multiplier_max = 100, n_starts = 1,
    start_sd = 0.5, seed = 123, calibration_maxit = 30,
    refinement_maxit = 50, factr = 1e8, pgtol = 1e-5,
    equilibrium_check_time = 100, equilibrium_check_dt = 0.1,
    equilibrium_check_iterations = 50, equilibrium_check_tolerance = 1e-4,
    equilibrium_recalibration_maxit = 30, progress = TRUE) {
  
  if (!inherits(model, "MizerParams")) {
    stop( "`model` must be a `MizerParams` object.")}
  
  parameter_map <- make_multispecies_parameter_map(
    model = model, interaction_target = interaction,
    recruitment_species = recruitment_species)
  
  calibrated_species <- parameter_map$species
  predators <- unique(parameter_map$interaction$predator)
  preys <- unique(parameter_map$interaction$prey)
  
  if (is.null(predator_weight_min)) {
    predator_weight_min <- get_default_predator_weights(
      params = model, predators = predators)}
  
  if (length(predator_weight_min) == 1L) {
    predator_weight_min <- rep(predator_weight_min, length(predators))
    names(predator_weight_min) <- predators
  }
  
  if (is.null(names(predator_weight_min))) {
    stop( "`predator_weight_min` must be a scalar or named vector.")}
  
  predator_weight_min <- predator_weight_min[predators]
  
  if ( any(!is.finite(predator_weight_min)) ||
       any(predator_weight_min <= 0)) {
    stop( "All minimum predator weights must be finite and positive.")}
  
  if (length(predator_weight_max) == 1L) {
    predator_weight_max <- rep(predator_weight_max, length(predators))
    names(predator_weight_max) <- predators
  }
  
  if (is.null(names(predator_weight_max))) {
    stop( "`predator_weight_max` must be a scalar or named vector.")}
  
  predator_weight_max <- predator_weight_max[predators]
  
  if ( any(is.na(predator_weight_max)) ||
       any(predator_weight_max <= predator_weight_min)) {
    stop( "All maximum predator weights must exceed their corresponding minima.")}
  
  if (is.null(biomass_target)) {
    biomass_target <- unname(
      mizer::getBiomass(model)[calibrated_species])
    names(biomass_target) <- calibrated_species
  }
  
  if (is.null(names(biomass_target))) {
    if (length(biomass_target) != length(calibrated_species)) {
      stop( "`biomass_target` has an incompatible length.")}
    names(biomass_target) <- calibrated_species
  }
  
  biomass_target <- biomass_target[calibrated_species]
  
  if (is.null(yield_target)) {
    yield_target <- unname(
      mizer::getYield(model)[calibrated_species])
    names(yield_target) <- calibrated_species
  }
  
  if (is.null(names(yield_target))) {
    if (length(yield_target) != length(calibrated_species)) {
      stop( "`yield_target` has an incompatible length.")}
    names(yield_target) <- calibrated_species
  }
  
  yield_target <- yield_target[calibrated_species]
  
  if ( any(!is.finite(biomass_target)) || any(biomass_target <= 0) ||
       any(!is.finite(yield_target)) || any(yield_target <= 0)) {
    stop( "Biomass and yield targets must be finite and positive.")}
  
  if ( interaction_min <= 0 || interaction_max <= interaction_min) {
    stop( "The interaction bounds are invalid.")}
  
  if ( recruitment_multiplier_min <= 0 ||
       recruitment_multiplier_max <= recruitment_multiplier_min) {
    stop( "The recruitment bounds are invalid.")}
  
  if ( n_starts < 1 || !is.finite(n_starts)) {
    stop( "`n_starts` must be a positive integer.")}
  
  n_starts <- as.integer(n_starts)
  
  interaction_start <- vapply(
    seq_len(nrow(parameter_map$interaction)),
    function(i) {
      predator <- parameter_map$interaction$predator[i]
      prey <- parameter_map$interaction$prey[i]
      base_value <- model@interaction[predator,prey]
      if ( is.finite(base_value) && base_value > 0) {
        base_value
      } else {
        1
      }
    }, numeric(1))
  
  names(interaction_start) <- parameter_map$interaction$parameter
  
  recruitment_start <- rep(1, nrow(parameter_map$recruitment))
  names(recruitment_start) <- parameter_map$recruitment$parameter
  
  initial_par <- log(c(interaction_start, recruitment_start))
  
  lower_bounds <- c(
    setNames(rep(log(interaction_min), nrow(parameter_map$interaction)),
             parameter_map$interaction$parameter),
    setNames(rep(log(recruitment_multiplier_min),
                 nrow(parameter_map$recruitment)), parameter_map$recruitment$parameter))
  
  upper_bounds <- c(
    setNames(rep(log(interaction_max), nrow(parameter_map$interaction)),
             parameter_map$interaction$parameter),
    setNames(rep(log(recruitment_multiplier_max),
                 nrow(parameter_map$recruitment)), parameter_map$recruitment$parameter))
  
  set.seed(seed)
  
  start_values <- matrix( NA_real_, nrow = n_starts, ncol = length(initial_par),
                          dimnames = list( start = seq_len(n_starts), parameter = names(initial_par)))
  
  start_values[1,] <- initial_par
  
  if (n_starts > 1L) {
    for (i in 2:n_starts) {
      start_values[i,] <- initial_par +
        stats::rnorm(length(initial_par), mean = 0, sd = start_sd)
    }
  }
  
  start_values <- sweep(start_values, 2, lower_bounds, pmax)
  start_values <- sweep(start_values, 2, upper_bounds, pmin)
  
  base_effort <- model@initial_effort
  
  
  # fast calibration ---------------------
  
  optim_fits <- vector(mode = "list", length = n_starts)
  optim_summary <- vector(mode = "list", length = n_starts)
  
  for (i in seq_len(n_starts)) {
    
    if (progress) {
      message( "\nCalibration start ", i, " of ", n_starts, "\n")}
    
    start_time <- proc.time()[["elapsed"]]
    
    fit_i <- tryCatch(
      stats::optim(
        par = start_values[i,],
        fn = multispecies_objective,
        method = "L-BFGS-B",
        lower = lower_bounds,
        upper = upper_bounds,
        model = model,
        parameter_map = parameter_map,
        interaction_target = interaction,
        biomass_target = biomass_target,
        yield_target = yield_target,
        predator_weight_min = predator_weight_min,
        predator_weight_max = predator_weight_max,
        fast = TRUE,
        projection_time = projection_time,
        projection_dt = projection_dt,
        max_equilibrium_iterations = max_equilibrium_iterations,
        equilibrium_tolerance = equilibrium_tolerance,
        fast_projection_time = fast_projection_time,
        fast_projection_dt = fast_projection_dt,
        fast_equilibrium_iterations = fast_equilibrium_iterations,
        fast_equilibrium_tolerance = fast_equilibrium_tolerance,
        relative_floor = relative_floor,
        diet_tolerance = diet_tolerance,
        biomass_tolerance = biomass_tolerance,
        yield_tolerance = yield_tolerance,
        equilibrium_penalty = 0,
        parameter_penalty = parameter_penalty,
        invalid_objective = invalid_objective,
        require_equilibrium = FALSE,
        control = list(
          maxit = calibration_maxit,
          factr = factr,
          pgtol = pgtol)),
      error = function(e) {
        structure(list(message = conditionMessage(e)),
                  class = "calibration_error")}
    )
    
    elapsed <- proc.time()[["elapsed"]] - start_time
    
    optim_fits[[i]] <- fit_i
    
    if (inherits(fit_i, "calibration_error")) {
      
      optim_summary[[i]] <- tibble::tibble(
        start_id = i, objective = Inf, convergence = NA_integer_,
        elapsed_seconds = elapsed, error = fit_i$message)
      
    } else {
      
      optim_summary[[i]] <- tibble::tibble(
        start_id = i, objective = fit_i$value,
        convergence = fit_i$convergence,
        elapsed_seconds = elapsed, error = NA_character_)
    }
  }
  
  optim_summary <- dplyr::bind_rows(optim_summary) |>
    dplyr::arrange(objective)
  
  best_start_id <- optim_summary |>
    dplyr::filter(is.finite(objective), objective < invalid_objective) |>
    dplyr::slice_min(objective, n = 1, with_ties = FALSE) |>
    dplyr::pull(start_id)
  
  if (length(best_start_id) == 0L) {
    stop( "The fast multispecies calibration did not find a valid parameter set.")}
  
  fast_optimiser <- optim_fits[[best_start_id]]
  
  
  # full refinement ----------------------
  
  if (progress) {
    message( "\nFull equilibrium refinement\n")}
  
  optimiser <- tryCatch(
    stats::optim(
      par = fast_optimiser$par,
      fn = multispecies_objective,
      method = "L-BFGS-B",
      lower = lower_bounds,
      upper = upper_bounds,
      model = model,
      parameter_map = parameter_map,
      interaction_target = interaction,
      biomass_target = biomass_target,
      yield_target = yield_target,
      predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      fast = FALSE,
      projection_time = projection_time,
      projection_dt = projection_dt,
      max_equilibrium_iterations = max_equilibrium_iterations,
      equilibrium_tolerance = equilibrium_tolerance,
      fast_projection_time = fast_projection_time,
      fast_projection_dt = fast_projection_dt,
      fast_equilibrium_iterations = fast_equilibrium_iterations,
      fast_equilibrium_tolerance = fast_equilibrium_tolerance,
      relative_floor = relative_floor,
      diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance,
      yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty,
      invalid_objective = invalid_objective,
      require_equilibrium = FALSE,
      control = list(
        maxit = refinement_maxit,
        factr = 1e7,
        pgtol = 1e-6)),
    error = function(e) {
      structure(list(message = conditionMessage(e)),
                class = "calibration_error")}
  )
  
  if (inherits(optimiser, "calibration_error")) {
    stop( "The full refinement failed: ", optimiser$message)}
  
  if ( !is.finite(optimiser$value) ||
       optimiser$value >= invalid_objective) {
    stop( "The full refinement produced an invalid objective value.")}
  
  
  # equilibrium recalibration ------------
  
  if (progress) {
    message( "\nExact-equilibrium recalibration\n")}
  
  equilibrium_optimiser <- tryCatch(
    stats::optim(
      par = optimiser$par,
      fn = multispecies_objective,
      method = "L-BFGS-B",
      lower = lower_bounds,
      upper = upper_bounds,
      model = model,
      parameter_map = parameter_map,
      interaction_target = interaction,
      biomass_target = biomass_target,
      yield_target = yield_target,
      predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      fast = FALSE,
      projection_time = equilibrium_check_time,
      projection_dt = equilibrium_check_dt,
      max_equilibrium_iterations = equilibrium_check_iterations,
      equilibrium_tolerance = equilibrium_check_tolerance,
      fast_projection_time = fast_projection_time,
      fast_projection_dt = fast_projection_dt,
      fast_equilibrium_iterations = fast_equilibrium_iterations,
      fast_equilibrium_tolerance = fast_equilibrium_tolerance,
      relative_floor = relative_floor,
      diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance,
      yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty,
      invalid_objective = invalid_objective,
      require_equilibrium = FALSE,
      control = list(
        maxit = equilibrium_recalibration_maxit,
        factr = 1e7,
        pgtol = 1e-6)),
    error = function(e) {NULL}
  )
  
  if ( !is.null(equilibrium_optimiser) &&
       is.finite(equilibrium_optimiser$value) &&
       equilibrium_optimiser$value < invalid_objective) {
    optimiser <- equilibrium_optimiser}
  
  
  # final exact-equilibrium evaluation ----
  
  final_evaluation <- evaluate_multispecies(
    par = optimiser$par,
    model = model,
    parameter_map = parameter_map,
    interaction_target = interaction,
    biomass_target = biomass_target,
    yield_target = yield_target,
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    fast = FALSE,
    projection_time = equilibrium_check_time,
    projection_dt = equilibrium_check_dt,
    max_equilibrium_iterations = equilibrium_check_iterations,
    equilibrium_tolerance = equilibrium_check_tolerance,
    fast_projection_time = fast_projection_time,
    fast_projection_dt = fast_projection_dt,
    fast_equilibrium_iterations = fast_equilibrium_iterations,
    fast_equilibrium_tolerance = fast_equilibrium_tolerance,
    relative_floor = relative_floor,
    diet_tolerance = diet_tolerance,
    biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance,
    equilibrium_penalty = equilibrium_penalty,
    parameter_penalty = parameter_penalty,
    require_equilibrium = FALSE)
  
  fitted_model <- final_evaluation$params
  
  if (!isTRUE(all.equal(fitted_model@initial_effort, base_effort))) {
    stop( "The fitted model does not preserve the original fishing effort.")}
  
  
  # final validation ---------------------
  
  interaction_validation <- parameter_map$interaction
  
  interaction_validation$fitted <- vapply(
    seq_len(nrow(interaction_validation)),
    function(i) {
      final_evaluation$fitted_interactions[
        interaction_validation$predator[i],
        interaction_validation$prey[i]]
    }, numeric(1))
  
  interaction_validation <- interaction_validation |>
    dplyr::mutate(
      absolute_difference = fitted - target,
      relative_difference = dplyr::if_else(
        target == 0, NA_real_, fitted / target - 1),
      raw_residual = qlogis(
        pmin(pmax(fitted, 1e-12), 1 - 1e-12)) -
        qlogis(pmin(pmax(target, 1e-12), 1 - 1e-12)),
      within_tolerance = abs(raw_residual) <= diet_tolerance)
  
  population_validation <- tibble::tibble(
    species = calibrated_species,
    biomass_target = biomass_target[calibrated_species],
    biomass_fitted = final_evaluation$fitted_biomass[calibrated_species],
    yield_target = yield_target[calibrated_species],
    yield_fitted = final_evaluation$fitted_yield[calibrated_species]) |>
    dplyr::mutate(
      biomass_relative_difference = biomass_fitted / biomass_target - 1,
      yield_relative_difference = yield_fitted / yield_target - 1,
      biomass_log_residual = log(biomass_fitted / biomass_target),
      yield_log_residual = log(yield_fitted / yield_target),
      biomass_within_tolerance =
        abs(biomass_log_residual) <= biomass_tolerance,
      yield_within_tolerance =
        abs(yield_log_residual) <= yield_tolerance)
  
  
  # parameter summary --------------------
  
  interaction_parameters <- parameter_map$interaction |>
    dplyr::mutate(
      type = "interaction",
      species = NA_character_,
      base_value = mapply(
        function(predator_i, prey_i) {
          model@interaction[predator_i,prey_i]
        }, predator, prey),
      fitted_value = mapply(
        function(predator_i, prey_i) {
          fitted_model@interaction[predator_i,prey_i]
        }, predator, prey)) |>
    dplyr::select(
      parameter, type, predator, prey, species, base_value, fitted_value)
  
  recruitment_parameters <- parameter_map$recruitment |>
    dplyr::mutate(
      type = "R_max",
      predator = NA_character_,
      prey = NA_character_,
      base_value = model@species_params$R_max[
        match(species, model@species_params$species)],
      fitted_value = fitted_model@species_params$R_max[
        match(species, fitted_model@species_params$species)]) |>
    dplyr::select(
      parameter, type, predator, prey, species, base_value, fitted_value)
  
  parameter_summary <- dplyr::bind_rows(
    interaction_parameters,
    recruitment_parameters) |>
    dplyr::mutate(
      difference = fitted_value - base_value,
      ratio = dplyr::if_else(
        base_value == 0, NA_real_, fitted_value / base_value))
  
  
  # quality checks -----------------------
  
  equilibrium_converged <- isTRUE(
    final_evaluation$equilibrium_converged)
  
  quality_checks <- c(
    optimiser_converged = optimiser$convergence == 0,
    equilibrium_converged = equilibrium_converged,
    all_interactions_within_tolerance =
      all(interaction_validation$within_tolerance),
    all_biomasses_within_tolerance =
      all(population_validation$biomass_within_tolerance),
    all_yields_within_tolerance =
      all(population_validation$yield_within_tolerance),
    effort_unchanged =
      isTRUE(all.equal(fitted_model@initial_effort, base_effort)))
  
  
  # results ------------------------------
  
  results <- list(
    fit = fitted_model,
    diagnostics = list(
      interaction_validation = interaction_validation,
      population_validation = population_validation,
      parameters = parameter_summary,
      quality_checks = quality_checks,
      objective = final_evaluation$objective,
      interaction_residuals = final_evaluation$interaction_residuals,
      biomass_residuals = final_evaluation$biomass_residuals,
      yield_residuals = final_evaluation$yield_residuals,
      equilibrium = list(
        converged = equilibrium_converged,
        iterations = attr(fitted_model, "equilibrium_iterations"),
        species_residual = attr(fitted_model, "species_equilibrium_residual"),
        resource_residual = attr(fitted_model, "resource_equilibrium_residual"),
        residual = final_evaluation$equilibrium_residual,
        tolerance = equilibrium_check_tolerance),
      optimisation = list(
        convergence = optimiser$convergence,
        value = optimiser$value,
        counts = optimiser$counts,
        message = optimiser$message,
        best_start_id = best_start_id,
        parameters = final_evaluation$parameters,
        fast_summary = optim_summary),
      targets = list(
        interaction = interaction,
        biomass = biomass_target,
        yield = yield_target),
      predator_weight_range = list(
        minimum = predator_weight_min,
        maximum = predator_weight_max),
      parameter_map = parameter_map,
      settings = list(
        projection_time = projection_time,
        projection_dt = projection_dt,
        max_equilibrium_iterations = max_equilibrium_iterations,
        equilibrium_tolerance = equilibrium_tolerance,
        fast_projection_time = fast_projection_time,
        fast_projection_dt = fast_projection_dt,
        fast_equilibrium_iterations = fast_equilibrium_iterations,
        fast_equilibrium_tolerance = fast_equilibrium_tolerance,
        equilibrium_check_time = equilibrium_check_time,
        equilibrium_check_dt = equilibrium_check_dt,
        equilibrium_check_iterations = equilibrium_check_iterations,
        equilibrium_check_tolerance = equilibrium_check_tolerance,
        calibration_maxit = calibration_maxit,
        refinement_maxit = refinement_maxit,
        equilibrium_recalibration_maxit = equilibrium_recalibration_maxit,
        n_starts = n_starts)))
    
    results
    
}


interaction_target <- interaction_mat


# Test -----------------------------------

multispecies_results <- set_multispecies_interactions(
  model = msm,
  interaction = interaction_target,
  projection_time = 40,
  projection_dt = 0.2,
  max_equilibrium_iterations = 10,
  equilibrium_tolerance = 1e-3,
  fast_projection_time = 10,
  fast_projection_dt = 0.25,
  fast_equilibrium_iterations = 1,
  fast_equilibrium_tolerance = 5e-3,
  n_starts = 1,
  calibration_maxit = 30,
  refinement_maxit = 50,
  equilibrium_check_time = 100,
  equilibrium_check_dt = 0.1,
  equilibrium_check_iterations = 50,
  equilibrium_check_tolerance = 1e-4,
  equilibrium_recalibration_maxit = 30,
  factr = 1e8,
  pgtol = 1e-5)

multispecies_fit <- multispecies_results$fit

save.image('tests/test_msm3.RData')

multispecies_results$diagnostics$interaction_validation
multispecies_results$diagnostics$population_validation
multispecies_results$diagnostics$parameters
multispecies_results$diagnostics$quality_checks
multispecies_results$diagnostics$optimisation$fast_summary
multispecies_results$diagnostics$equilibrium

plotBiomass( project(multispecies_fit, t_max=10))
