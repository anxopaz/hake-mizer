project_to_equilibrium <- function( 
    params, projection_time = 100, dt = 0.1, max_iterations = 50, tolerance = 1e-4,
    relative_floor = 1e-10
) {
  
  current_n <- params@initial_n
  current_n_pp <- params@initial_n_pp
  
  species_change <- Inf
  resource_change <- Inf
  residual <- Inf
  
  for (iteration in seq_len(max_iterations)) {
    
    sim <- mizer::project( params, effort = params@initial_effort,
                           t_max = projection_time, dt = dt,
                           t_save = projection_time, progress_bar = FALSE)
    
    last_time <- dim(sim@n)[1]
    
    new_n_values <- sim@n[ last_time, , , drop = TRUE]
    
    new_n <- matrix( as.numeric(new_n_values),
                     nrow = nrow(current_n),
                     ncol = ncol(current_n),
                     byrow = FALSE,
                     dimnames = dimnames(current_n))
    
    new_n_pp <- as.numeric(
      sim@n_pp[ last_time, , drop = TRUE])
    
    names(new_n_pp) <- names(current_n_pp)
    
    if (!all(dim(new_n) == dim(current_n))) {
      stop( "`new_n` and `current_n` have incompatible dimensions.")}
    
    if (length(new_n_pp) != length(current_n_pp)) {
      stop( "`new_n_pp` and `current_n_pp` have incompatible lengths.")}
    
    if ( any(!is.finite(new_n)) || any(new_n < 0)) {
      stop( "The projected species abundance contains invalid values.")}
    
    if ( any(!is.finite(new_n_pp)) || any(new_n_pp < 0)) {
      stop( "The projected resource abundance contains invalid values.")}
    
    species_scale <- max(
      c(current_n, new_n),
      na.rm = TRUE)
    
    resource_scale <- max(
      c(current_n_pp, new_n_pp),
      na.rm = TRUE)
    
    valid_species <- is.finite(current_n) &
      is.finite(new_n) &
      pmax(current_n, new_n) >
      species_scale * relative_floor
    
    valid_resource <- is.finite(current_n_pp) &
      is.finite(new_n_pp) &
      pmax(current_n_pp, new_n_pp) >
      resource_scale * relative_floor
    
    species_change <- if (any(valid_species)) {
      max( abs( log( (new_n[valid_species] + 1e-30)/(current_n[valid_species] + 1e-30))),
           na.rm = TRUE)} else {0}
    
    resource_change <- if (any(valid_resource)) {
      max( abs( log( (new_n_pp[valid_resource]+1e-30)/(current_n_pp[valid_resource] + 1e-30))),
           na.rm = TRUE)} else {0}
    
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


get_default_predator_weight <- function( 
    params, predator = "Hake"
){
  
  predator_index <- params@species_params$species == predator
  
  if (sum(predator_index) != 1L) {
    stop( "`predator` must identify exactly one species in `params`.")}
  
  w_mat <- params@species_params$w_mat[predator_index]
  w_max <- params@species_params$w_max[predator_index]
  
  if ( !is.finite(w_mat) || w_mat <= 0 || !is.finite(w_max) || w_max <= w_mat) {
    stop( "`w_mat` and `w_max` must be finite, positive and ordered.")}
  
  target_weight <- sqrt(w_mat * w_max)
  
  model_weights <- as.numeric( mizer::w(params))
  
  model_weights[which.min( abs( log(model_weights) - log(target_weight)))]
  
}


get_sampled_cannibalism <- function( 
    params, predator = "Hake", predator_weight_min, predator_weight_max = Inf
) {
  
  diet <- mizer::getDiet( params, proportion = TRUE)
  
  predator_names <- dimnames(diet)[[1]]
  prey_names <- dimnames(diet)[[3]]
  
  if (!predator %in% predator_names) {
    stop( "`predator` is absent from the predator dimension of `getDiet()`.")}
  
  if (!predator %in% prey_names) {
    stop( "`predator` is absent from the prey dimension of `getDiet()`.")}
  
  model_weights <- as.numeric( mizer::w(params))
  
  bin_width <- as.numeric( mizer::dw(params))
  
  cannibalism <- as.numeric( diet[predator,,predator,drop = TRUE])
  
  abundance_density <- as.numeric( params@initial_n[predator,,drop = TRUE])
  
  if ( length(cannibalism) != length(model_weights) ||
       length(abundance_density) != length(model_weights) ||
       length(bin_width) != length(model_weights)) {
    stop( "Diet, abundance and model-weight vectors have incompatible lengths.")}
  
  abundance <- abundance_density * bin_width
  
  valid <- is.finite(cannibalism) & is.finite(abundance) & is.finite(model_weights) &
    abundance > 0 & model_weights >= predator_weight_min & model_weights <= predator_weight_max
  
  if (!any(valid)) { return(NA_real_)}
  
  weighted.mean( x = cannibalism[valid], w = abundance[valid])
  
}

build_cannibal_model <- function( 
    par, base_params, predator = "Hake", projection_time = 100, dt = 0.1, 
    max_iterations = 50, equilibrium_tolerance = 1e-4, relative_floor = 1e-10
){
  
  required_parameters <- c( "interaction", "recruitment")
  
  if ( is.null(names(par)) || !all(required_parameters %in% names(par))) {
    stop( "`par` must contain `interaction` and `recruitment`.")}
  
  par <- par[required_parameters]
  
  if (any(!is.finite(par))) { stop( "All optimisation parameters must be finite.")}
  
  parameters <- exp(par)
  
  if ( any(!is.finite(parameters)) || any(parameters <= 0)) {
    stop( "All transformed parameters must be finite and positive.")}
  
  params <- base_params
  
  predator_index <- params@species_params$species == predator
  
  if (sum(predator_index) != 1L) {
    stop( "`predator` must identify exactly one species in `base_params`.")}
  
  if (!predator %in% rownames(params@interaction) ||
      !predator %in% colnames(params@interaction)) {
    stop( "`predator` is absent from the interaction matrix.")}
  
  params@interaction[predator,predator] <- unname( parameters["interaction"])
  
  params@species_params$R_max[predator_index] <- 
    base_params@species_params$R_max[predator_index] * unname( parameters["recruitment"])
  
  params@initial_effort[] <- base_params@initial_effort
  
  params <- project_to_equilibrium( params = params, projection_time = projection_time,
                                    dt = dt, max_iterations = max_iterations, tolerance = equilibrium_tolerance,
                                    relative_floor = relative_floor)
  
  attr( params, "calibration_parameters") <- parameters
  
  params
  
}


evaluate_cannibal_model <- function( 
    par, base_params, targets, predator = "Hake",
    predator_weight_min, predator_weight_max = Inf, projection_time = 100,
    dt = 0.1, max_iterations = 50, equilibrium_tolerance = 1e-4, relative_floor = 1e-10,
    diet_tolerance = 0.05, biomass_tolerance = 0.02, yield_tolerance = 0.02,
    equilibrium_penalty = 100, parameter_penalty = 0.1
){
  
  params <- build_cannibal_model( par = par, base_params = base_params, predator = predator,
                                  projection_time = projection_time, dt = dt, max_iterations = max_iterations,
                                  equilibrium_tolerance = equilibrium_tolerance, relative_floor = relative_floor)
  
  parameters <- attr( params, "calibration_parameters")
  
  cannibalism <- get_sampled_cannibalism( params = params, predator = predator,
                                          predator_weight_min = predator_weight_min, predator_weight_max = predator_weight_max)
  
  biomass <- unname( mizer::getBiomass(params)[predator])
  
  yield <- unname( mizer::getYield(params)[predator])
  
  equilibrium_residual <- attr( params, "equilibrium_residual")
  
  valid <- is.finite(cannibalism) && cannibalism >= 0 && cannibalism < 1 &&
    is.finite(biomass) && biomass > 0 && is.finite(yield) && yield > 0 &&
    is.finite(equilibrium_residual)
  
  if (!valid) { stop( "The model produced invalid calibration outputs.")}
  
  cannibalism_clipped <- pmin( pmax(cannibalism, 1e-12), 1 - 1e-12)
  
  target_cannibalism_clipped <- pmin( pmax( unname(targets["cannibalism"]), 1e-12), 1 - 1e-12)
  
  raw_residuals <- c( 
    cannibalism = qlogis(cannibalism_clipped) - qlogis(target_cannibalism_clipped),
    biomass = log( biomass / unname(targets["biomass"])),
    yield = log( yield / unname(targets["yield"]))
  )
  
  scaled_residuals <- c( 
    cannibalism = unname(raw_residuals["cannibalism"]) / diet_tolerance,
    biomass = unname(raw_residuals["biomass"]) / biomass_tolerance,
    yield = unname(raw_residuals["yield"]) / yield_tolerance
  )
  
  equilibrium_excess <- if ( equilibrium_residual > equilibrium_tolerance){
    log( equilibrium_residual / equilibrium_tolerance)} else {0}
  
  equilibrium_component <- equilibrium_penalty * equilibrium_excess^2
  
  recruitment_penalty <- parameter_penalty * log(parameters["recruitment"])^2
  
  objective <- sum( scaled_residuals^2) + equilibrium_component + recruitment_penalty
  
  list( 
    params = params, parameters = parameters, cannibalism = cannibalism,
    biomass = biomass, yield = yield, equilibrium_residual = equilibrium_residual,
    equilibrium_converged = attr( params, "equilibrium_converged"),
    raw_residuals = raw_residuals, scaled_residuals = scaled_residuals,
    equilibrium_component = equilibrium_component, recruitment_penalty = recruitment_penalty,
    objective = objective
  )
  
}


evaluate_model <- function( 
    par, model, targets, predator = "Hake", predator_weight_min, predator_weight_max = Inf,
    fast = FALSE, projection_time = 100, projection_dt = 0.1, max_equilibrium_iterations = 50,
    equilibrium_tolerance = 1e-4, fast_projection_time = 50, fast_projection_dt = 0.2,
    fast_equilibrium_iterations = 5, fast_equilibrium_tolerance = 1e-3, 
    relative_floor = 1e-10, diet_tolerance = 0.05, biomass_tolerance = 0.02, 
    yield_tolerance = 0.02, equilibrium_penalty = 100, parameter_penalty = 0.1
) {
  
  if (fast) {
    
    evaluate_cannibal_model(
      par = par,
      base_params = model,
      targets = targets,
      predator = predator,
      predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      projection_time = fast_projection_time,
      dt = fast_projection_dt,
      max_iterations = fast_equilibrium_iterations,
      equilibrium_tolerance = fast_equilibrium_tolerance,
      relative_floor = relative_floor,
      diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance,
      yield_tolerance = yield_tolerance,
      equilibrium_penalty = 0,
      parameter_penalty = parameter_penalty)
    
  } else {
    
    evaluate_cannibal_model(
      par = par,
      base_params = model,
      targets = targets,
      predator = predator,
      predator_weight_min = predator_weight_min,
      predator_weight_max = predator_weight_max,
      projection_time = projection_time,
      dt = projection_dt,
      max_iterations = max_equilibrium_iterations,
      equilibrium_tolerance = equilibrium_tolerance,
      relative_floor = relative_floor,
      diet_tolerance = diet_tolerance,
      biomass_tolerance = biomass_tolerance,
      yield_tolerance = yield_tolerance,
      equilibrium_penalty = equilibrium_penalty,
      parameter_penalty = parameter_penalty)
  }
  
}

objective_function <- function( 
    par, model, targets, predator = "Hake", predator_weight_min, predator_weight_max = Inf,
    projection_time = 100, projection_dt = 0.1, max_equilibrium_iterations = 50,
    equilibrium_tolerance = 1e-4, relative_floor = 1e-10, diet_tolerance = 0.05,
    biomass_tolerance = 0.02, yield_tolerance = 0.02, equilibrium_penalty = 100,
    parameter_penalty = 0.1, invalid_objective = 1e20
){
  
  evaluation <- tryCatch(
    evaluate_model( par = par, model = model, targets = targets, predator = predator,
                    predator_weight_min = predator_weight_min, predator_weight_max = predator_weight_max,
                    fast = FALSE, projection_time = projection_time, projection_dt = projection_dt,
                    max_equilibrium_iterations = max_equilibrium_iterations, equilibrium_tolerance =
                      equilibrium_tolerance, relative_floor = relative_floor, diet_tolerance = diet_tolerance,
                    biomass_tolerance = biomass_tolerance, yield_tolerance = yield_tolerance,
                    equilibrium_penalty = equilibrium_penalty, parameter_penalty = parameter_penalty),
    error = function(e) {NULL}
  )
  
  if ( is.null(evaluation) || !is.finite(evaluation$objective)) {
    return(invalid_objective)}
  
  evaluation$objective
  
}


set_cannibalism <- function( 
    model, interaction, predator = "Hake", predator_weight_min = NULL, 
    predator_weight_max = Inf, biomass_target = NULL, yield_target = NULL,
    preference_fun = NULL, preference_args = list(),
    projection_time = 100, projection_dt = 0.1, max_equilibrium_iterations = 50,
    equilibrium_tolerance = 1e-4, relative_floor = 1e-10, fast_projection_time = 50,
    fast_projection_dt = 0.2, fast_equilibrium_iterations = 5, 
    fast_equilibrium_tolerance = 1e-3, diet_tolerance = 0.05, biomass_tolerance = 0.02,
    yield_tolerance = 0.02, equilibrium_penalty = 100, parameter_penalty = 0.1,
    invalid_objective = 1e20, interaction_min = 1e-5, interaction_max = 1e3,
    recruitment_multiplier_min = 0.1, recruitment_multiplier_max = 100,
    interaction_grid = NULL, recruitment_grid = c(0.1, 0.25, 0.5, 1, 2, 5, 10, 25, 50, 100),
    n_starts = 5, maxit = 300, factr = 1e7, pgtol = 1e-6, progress = TRUE
){
  
  
  required_functions <- c( "project_to_equilibrium", "get_default_predator_weight",
                           "get_sampled_cannibalism", "build_cannibal_model", "evaluate_cannibal_model",
                           "evaluate_model", "objective_function")
  
  available_functions <- vapply( required_functions, exists, logical(1),
                                 mode = "function", inherits = TRUE)
  
  if (!all(available_functions)) { 
    stop( "The following required functions are not defined: ",
          paste( required_functions[!available_functions], collapse = ", "), ".")}
  
  if (!inherits(model, "MizerParams")) { stop( "`model` must be a `MizerParams` object.")}
  
  if ( length(interaction) != 1L || !is.finite(interaction) || interaction <= 0 ||
       interaction >= 1) { 
    stop( "`interaction` must be a finite proportion strictly between 0 and 1.")}
  
  if ( length(predator) != 1L || !predator %in% model@species_params$species) {
    stop( "`predator` must identify exactly one species in `model`.")}
  
  if (is.null(predator_weight_min)) {
    predator_weight_min <- get_default_predator_weight( params = model, predator = predator)}
  
  if ( length(predator_weight_min) != 1L || !is.finite(predator_weight_min) ||
       predator_weight_min <= 0){ stop( "`predator_weight_min` must be finite and positive.")}
  
  if ( length(predator_weight_max) != 1L || is.na(predator_weight_max) ||
       predator_weight_max <= predator_weight_min) {
    stop( "`predator_weight_max` must be greater than `predator_weight_min`.")}
  
  if (is.null(biomass_target)) { biomass_target <- unname( mizer::getBiomass(model)[predator])}
  
  if (is.null(yield_target)) { yield_target <- unname( mizer::getYield(model)[predator])}
  
  if (!is.null(preference_fun)) {
    
    if (!is.function(preference_fun)) {
      stop("`preference_fun` must be a function.")}
    
    if (!is.list(preference_args)) {
      stop("`preference_args` must be a list.")}
    
    model <- do.call(
      preference_fun,
      c(list(params = model, predator = predator), preference_args)
    )
  }
  
  targets <- c( cannibalism = interaction, biomass = biomass_target, yield = yield_target)
  
  if ( any(!is.finite(targets)) || any(targets <= 0)) {
    stop( "All calibration targets must be finite and positive.")}
  
  if ( interaction_min <= 0 || interaction_max <= interaction_min) {
    stop( "The interaction bounds are invalid.")}
  
  if ( recruitment_multiplier_min <= 0 || 
       recruitment_multiplier_max <= recruitment_multiplier_min) {
    stop( "The recruitment multiplier bounds are invalid.")}
  
  if ( length(n_starts) != 1L || !is.finite(n_starts) ||  n_starts < 1) {
    stop( "`n_starts` must be a positive integer.")}
  
  n_starts <- as.integer(n_starts)
  
  if (is.null(interaction_grid)) { interaction_grid <- 
    10^seq( log10(interaction_min), log10(interaction_max), length.out = 13)}
  
  interaction_grid <- sort( unique( 
    interaction_grid[ is.finite(interaction_grid) & interaction_grid >= interaction_min &
                        interaction_grid <= interaction_max]))
  
  recruitment_grid <- sort( unique(
    recruitment_grid[ is.finite(recruitment_grid) & recruitment_grid >=
                        recruitment_multiplier_min & recruitment_grid <=
                        recruitment_multiplier_max]))
  
  if ( length(interaction_grid) == 0L || length(recruitment_grid) == 0L) {
    stop( "The coarse calibration grid is empty.")}
  
  base_effort <- model@initial_effort
  
  coarse_grid <- tidyr::expand_grid( 
    interaction = interaction_grid, recruitment = recruitment_grid)
  
  coarse_results <- vector( mode = "list", length = nrow(coarse_grid))
  
  for (i in seq_len(nrow(coarse_grid))) {
    
    if ( progress && (i %% 25 == 0 || i == 1)) {
      message( "Coarse grid: ", i, " of ", nrow(coarse_grid))}
    
    par_i <- log( c( interaction = coarse_grid$interaction[i],
                     recruitment = coarse_grid$recruitment[i]))
    
    evaluation_i <- tryCatch(
      evaluate_model( par = par_i, model = model, targets = targets,
                      predator = predator, predator_weight_min = predator_weight_min,
                      predator_weight_max = predator_weight_max, fast = TRUE,
                      projection_time = projection_time, projection_dt = projection_dt,
                      max_equilibrium_iterations = max_equilibrium_iterations,
                      equilibrium_tolerance = equilibrium_tolerance,
                      fast_projection_time = fast_projection_time,
                      fast_projection_dt = fast_projection_dt,
                      fast_equilibrium_iterations = fast_equilibrium_iterations,
                      fast_equilibrium_tolerance = fast_equilibrium_tolerance,
                      relative_floor = relative_floor, diet_tolerance = diet_tolerance,
                      biomass_tolerance = biomass_tolerance, yield_tolerance = yield_tolerance,
                      equilibrium_penalty = equilibrium_penalty, parameter_penalty = parameter_penalty),
      error = function(e) { structure( list( message = conditionMessage(e)),
                                       class = "calibration_error")}
    )
    
    if (inherits( evaluation_i, "calibration_error")) {
      
      coarse_results[[i]] <- tibble::tibble( 
        interaction = coarse_grid$interaction[i],
        recruitment = coarse_grid$recruitment[i],
        cannibalism = NA_real_, biomass = NA_real_, yield = NA_real_,
        equilibrium_residual = NA_real_, objective = Inf,
        error = evaluation_i$message)
      
    } else {
      
      coarse_results[[i]] <- tibble::tibble(
        interaction = coarse_grid$interaction[i],
        recruitment = coarse_grid$recruitment[i],
        cannibalism = evaluation_i$cannibalism,
        biomass = evaluation_i$biomass,
        yield = evaluation_i$yield,
        equilibrium_residual = evaluation_i$equilibrium_residual,
        objective = evaluation_i$objective,
        error = NA_character_)
    }
  }
  
  coarse_results <- dplyr::bind_rows( coarse_results)
  
  coarse_errors <- coarse_results |> dplyr::filter(!is.na(error)) |>
    dplyr::count(error, sort = TRUE)
  
  best_coarse <- coarse_results |> dplyr::filter(is.finite(objective)) |>
    dplyr::slice_min( objective, n = n_starts, with_ties = FALSE)
  
  if (nrow(best_coarse) == 0L) {
    
    error_message <- if ( nrow(coarse_errors) > 0L) {
      paste0( " Most frequent error: ",coarse_errors$error[1]," [n = ",coarse_errors$n[1], "].")
    } else { ""}
    
    stop( "No valid model was found in the coarse calibration grid.", error_message)
  }
  
  lower_bounds <- log( c( interaction = interaction_min,
                          recruitment = recruitment_multiplier_min))
  
  upper_bounds <- log( c( interaction = interaction_max,
                          recruitment = recruitment_multiplier_max))
  
  optim_fits <- vector( mode = "list", length = nrow(best_coarse))
  
  optim_summary <- vector( mode = "list", length = nrow(best_coarse))
  
  message("\n")
  
  for (i in seq_len(nrow(best_coarse))) {
    
    if (progress) { message( "Calibration start ", i, " of ", nrow(best_coarse))}
    
    start_par <- log( c( interaction = best_coarse$interaction[i],
                         recruitment = best_coarse$recruitment[i]))
    
    fit_i <- tryCatch(
      stats::optim( par = start_par, fn = objective_function, method = "L-BFGS-B",
                    lower = lower_bounds, upper = upper_bounds, model = model, targets = targets,
                    predator = predator, predator_weight_min = predator_weight_min,
                    predator_weight_max = predator_weight_max, projection_time = projection_time,
                    projection_dt = projection_dt, max_equilibrium_iterations = max_equilibrium_iterations,
                    equilibrium_tolerance = equilibrium_tolerance, relative_floor = relative_floor,
                    diet_tolerance = diet_tolerance, biomass_tolerance = biomass_tolerance,
                    yield_tolerance = yield_tolerance, equilibrium_penalty = equilibrium_penalty,
                    parameter_penalty = parameter_penalty, invalid_objective = invalid_objective,
                    control = list( maxit = maxit, factr = factr, pgtol = pgtol)),
      error = function(e) {
        structure( list( message = conditionMessage(e)), class = "calibration_error")}
    )
    
    optim_fits[[i]] <- fit_i
    
    if (inherits( fit_i, "calibration_error")) {
      
      optim_summary[[i]] <- tibble::tibble(
        start_id = i, objective = Inf, interaction = NA_real_, recruitment = NA_real_,
        convergence = NA_integer_, error = fit_i$message)
      
    } else {
      
      parameters_i <- exp( fit_i$par)
      
      optim_summary[[i]] <- tibble::tibble(
        start_id = i, objective = fit_i$value, 
        interaction = unname( parameters_i["interaction"]),
        recruitment = unname( parameters_i["recruitment"]),
        convergence = fit_i$convergence,
        error = NA_character_)
    }
  }
  
  optim_summary <- dplyr::bind_rows( optim_summary) |> dplyr::arrange(objective)
  
  best_start_id <- optim_summary |> 
    dplyr::filter( is.finite(objective), objective < invalid_objective) |>
    dplyr::slice_min( objective, n = 1, with_ties = FALSE) |>
    dplyr::pull(start_id)
  
  if (length(best_start_id) == 0L) {
    stop( "The bounded calibration did not find a valid parameter set.")}
  
  optimiser <- optim_fits[[best_start_id]]
  
  final_evaluation <- evaluate_model( 
    par = optimiser$par, model = model, targets = targets, predator = predator, 
    predator_weight_min = predator_weight_min,predator_weight_max = predator_weight_max, 
    fast = FALSE,  projection_time = projection_time, projection_dt = projection_dt, 
    max_equilibrium_iterations = max_equilibrium_iterations,
    equilibrium_tolerance = equilibrium_tolerance, 
    fast_projection_time = fast_projection_time, fast_projection_dt = fast_projection_dt, 
    fast_equilibrium_iterations = fast_equilibrium_iterations,
    fast_equilibrium_tolerance = fast_equilibrium_tolerance, relative_floor = relative_floor,
    diet_tolerance = diet_tolerance, biomass_tolerance = biomass_tolerance,
    yield_tolerance = yield_tolerance, equilibrium_penalty = equilibrium_penalty,
    parameter_penalty = parameter_penalty
  )
  
  fitted_model <- final_evaluation$params
  
  if (!isTRUE( all.equal( fitted_model@initial_effort, base_effort))) {
    stop( "The fitted model does not preserve the original fishing effort.")}
  
  validation <- tibble::tibble( quantity = c( "Cannibalism", "Biomass", "Yield"),
                                target = unname( targets[ c( "cannibalism", "biomass", "yield")]),
                                fitted = c( final_evaluation$cannibalism, final_evaluation$biomass,
                                            final_evaluation$yield)) |>
    dplyr::mutate( 
      absolute_difference = fitted - target, relative_difference = fitted / target - 1,
      percent_difference = 100 * relative_difference)
  
  predator_index <- model@species_params$species == predator
  
  parameter_summary <- tibble::tibble( 
    parameter = c( "interaction", "R_max", "effort"),
    base_value = c( 
      model@interaction[ predator, predator], model@species_params$R_max[ predator_index],
      mean(base_effort)),
    fitted_value = c(
      fitted_model@interaction[ predator, predator], 
      fitted_model@species_params$R_max[ predator_index],
      mean(fitted_model@initial_effort))
  ) |>
    dplyr::mutate( difference = fitted_value - base_value, ratio = dplyr::if_else(
      base_value == 0, NA_real_, fitted_value / base_value))
  
  objective_components <- c( 
    cannibalism = unname( final_evaluation$scaled_residuals[ "cannibalism"])^2,
    biomass = unname( final_evaluation$scaled_residuals[ "biomass"])^2,
    yield = unname( final_evaluation$scaled_residuals[ "yield"])^2,
    equilibrium = final_evaluation$equilibrium_component,
    recruitment_penalty = final_evaluation$recruitment_penalty
  )
  
  optimiser_message <- if( is.null(optimiser$message)){ NA_character_ } else {
    optimiser$message}
  
  function_evaluations <- if( !is.null( optimiser$counts["function"])){
    unname( optimiser$counts["function"])} else { NA_integer_}
  
  gradient_evaluations <- if( !is.null( optimiser$counts["gradient"])){
    unname( optimiser$counts["gradient"])} else { NA_integer_}
  
  summary_diagnostics <- c( 
    objective = final_evaluation$objective,
    interaction = unname( final_evaluation$parameters[ "interaction"]),
    recruitment_multiplier = unname( final_evaluation$parameters[ "recruitment"]),
    fixed_effort = mean(fitted_model@initial_effort),
    cannibalism = final_evaluation$cannibalism,
    cannibalism_target = unname(targets["cannibalism"]),
    predator_weight_min = predator_weight_min,
    predator_weight_max = predator_weight_max,
    biomass = final_evaluation$biomass,
    biomass_target = unname(targets["biomass"]),
    yield = final_evaluation$yield,
    yield_target = unname(targets["yield"]),
    equilibrium_iterations = attr( fitted_model, "equilibrium_iterations"),
    species_equilibrium_residual = attr( fitted_model, "species_equilibrium_residual"),
    resource_equilibrium_residual = attr( fitted_model, "resource_equilibrium_residual"),
    equilibrium_residual = final_evaluation$equilibrium_residual,
    equilibrium_converged = as.numeric( final_evaluation$equilibrium_converged),
    optimiser_convergence = optimiser$convergence,
    optimiser_objective = optimiser$value,
    optimiser_function_evaluations = function_evaluations,
    optimiser_gradient_evaluations = gradient_evaluations
  )
  
  quality_checks <- c( 
    optimiser_converged = optimiser$convergence == 0,
    equilibrium_converged = isTRUE( final_evaluation$equilibrium_converged),
    cannibalism_within_tolerance = abs( final_evaluation$raw_residuals["cannibalism"]) <= 
      diet_tolerance,
    biomass_within_tolerance = abs( final_evaluation$raw_residuals["biomass"]) <= 
      biomass_tolerance,
    yield_within_tolerance = abs( final_evaluation$raw_residuals["yield"]) <= 
      yield_tolerance,
    effort_unchanged = isTRUE( all.equal( fitted_model@initial_effort, base_effort)),
    interaction_at_lower_bound = unname( final_evaluation$parameters["interaction"]) <= 
      interaction_min * (1 + 1e-6),
    interaction_at_upper_bound = unname( final_evaluation$parameters["interaction"]) >= 
      interaction_max * (1 - 1e-6),
    recruitment_at_lower_bound = unname( final_evaluation$parameters["recruitment"]) <=
      recruitment_multiplier_min * (1 + 1e-6),
    recruitment_at_upper_bound = unname( final_evaluation$parameters["recruitment"]) >=
      recruitment_multiplier_max *(1 - 1e-6)
  )
  
  results <- list(
    fit = fitted_model,
    diagnostics = list( 
      validation = validation, parameters = parameter_summary, summary = summary_diagnostics, 
      quality_checks = quality_checks, raw_residuals = final_evaluation$raw_residuals,
      scaled_residuals = final_evaluation$scaled_residuals,
      objective_components = objective_components,
      optimisation = list(
        convergence = optimiser$convergence,
        value = optimiser$value,
        counts = optimiser$counts,
        message = optimiser_message,
        log_parameters = optimiser$par,
        parameters = final_evaluation$parameters,
        best_start_id = best_start_id,
        summary = optim_summary),
      equilibrium = list(
        converged = final_evaluation$equilibrium_converged,
        iterations = attr( fitted_model, "equilibrium_iterations"),
        species_residual = attr( fitted_model, "species_equilibrium_residual"),
        resource_residual = attr( fitted_model, "resource_equilibrium_residual"),
        residual = final_evaluation$equilibrium_residual,
        tolerance = equilibrium_tolerance),
      targets = targets,
      predator = predator,
      predator_weight_range = c( 
        minimum = predator_weight_min,
        maximum = predator_weight_max),
      coarse_grid = list(
        results = coarse_results,
        errors = coarse_errors,
        selected = best_coarse),
      settings = list(
        projection_time = projection_time,
        projection_dt = projection_dt,
        max_equilibrium_iterations = max_equilibrium_iterations,
        equilibrium_tolerance = equilibrium_tolerance,
        relative_floor = relative_floor,
        fast_projection_time = fast_projection_time,
        fast_projection_dt = fast_projection_dt,
        fast_equilibrium_iterations = fast_equilibrium_iterations,
        fast_equilibrium_tolerance = fast_equilibrium_tolerance,
        diet_tolerance = diet_tolerance,
        biomass_tolerance = biomass_tolerance,
        yield_tolerance = yield_tolerance,
        equilibrium_penalty = equilibrium_penalty,
        parameter_penalty = parameter_penalty,
        interaction_bounds = c(
          minimum = interaction_min,
          maximum = interaction_max),
        recruitment_bounds = c(
          minimum = recruitment_multiplier_min,
          maximum = recruitment_multiplier_max),
        preference_function = if (is.null(preference_fun)) { "none"} else { "custom"},
        preference_parameters = preference_args
      )
    )
  )
  
  results
  
}


cannibalism_preference <- function(
    params, predator = "Hake", w1 = 35, w2 = 270,
    k2 = 8, adult_ratio = 0.5
) {
  
  if (!inherits(params, "MizerParams")) {
    stop("`params` must be a MizerParams object.")}
  
  if (!is.finite(w1) || !is.finite(w2) || w1 <= 0 || w2 <= w1) {
    stop("`w1` and `w2` must be positive and ordered.")}
  
  if (!is.finite(k2) || k2 <= 0) {
    stop("`k2` must be positive.")}
  
  if (!is.finite(adult_ratio) || adult_ratio < 0 || adult_ratio > 1) {
    stop("`adult_ratio` must be between 0 and 1.")}
  
  weights <- as.numeric(mizer::w(params))
  
  preference <- ifelse(
    weights < w1,
    0,
    adult_ratio + (1 - adult_ratio) *
      plogis(-k2 * log(weights / w2))
  )
  
  kernel <- mizer::pred_kernel(params)
  
  if (!predator %in% dimnames(kernel)[[1]]) {
    stop("`predator` is absent from the predation kernel.")}
  
  kernel[predator,,] <- sweep(
    kernel[predator,,],
    MARGIN = 1,
    STATS = preference,
    FUN = "*"
  )
  
  params <- mizer::setPredKernel(
    params,
    pred_kernel = kernel
  )
  
  params
}
