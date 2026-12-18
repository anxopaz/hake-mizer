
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
source( './scripts/Single_Interaction.R')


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


# Full

load('./input/full_hake_catch.RData')
load('./input/full_spp_catch.RData')
load( 'data/Diet.RData')


## Time series plots ------------------

full_ssb_df |> filter( species == 'Mic_pout') |> 
  mutate( common = 'Blue whiting', scientific = 'Micromesistius  poutassou') |>
  ggplot( aes( x = Year, y = SSB)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Blue whiting SSB')


full_lfd_s |> filter( fleet == 'disc') |>
  ggplot( aes( x = year, y = catch)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Hake discards', x = 'Year', y = 'Catch')


full_diet |> filter( Prey == 'Hake') |>
  ggplot( aes( x = Year, y = Percentage)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = '% cannibalism')

full_diet |> filter( Prey == 'Blue whiting') |>
  ggplot( aes( x = Year, y = Percentage)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Blue whiting consumption')

full_diet |> filter( Prey == 'Anchovy') |>
  ggplot( aes( x = Year, y = Percentage)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Anchovy consumption')

full_diet |> filter( Prey == 'Pilchard') |>
  ggplot( aes( x = Year, y = Percentage)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Sardine consumption')

full_lfds_spp$Mic_pout |> filter( fleet == 'Survey') |>
  ggplot( aes( x = year, y = catch)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Blue whiting survey')

assessment |> mutate( Catch = catches) |>
  ggplot( aes( x = Year, y = Catch)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Hake catch')

assessment |>
  ggplot( aes( x = Year, y = SSB)) + geom_line() + 
  geom_smooth( linetype = 'dashed', alpha = 0.15) + theme_bw() +
  labs( title = 'Hake SSB')


## Transformation (log + std) -----------------

standardize <- function(x) {
  x_mean <- mean(x, na.rm = TRUE)
  x_sd <- sd(x, na.rm = TRUE)
  if (is.na(x_sd) || x_sd == 0) { return(rep(NA_real_, length(x)))}
  (x - x_mean) / x_sd
}

scaled_log <- function(x) {
  x <- log1p(x)
  if (sum(is.finite(x)) < 3L || sd(x, na.rm = TRUE) == 0) { return(rep(NA_real_, length(x)))}
  as.numeric(scale(x))
}

scaled_logit <- function(x, epsilon = 0.005) {
  x <- pmin(pmax(x, epsilon), 1 - epsilon)
  x <- qlogis(x)
  
  if (sum(is.finite(x)) < 3L || sd(x, na.rm = TRUE) == 0) {
    return(rep(NA_real_, length(x)))
  }
  
  as.numeric(scale(x))
}

trajectories <- bind_rows(
  
  full_ssb_df |> filter(species == "Mic_pout") |>
    transmute( Year, value = SSB, series = "Blue whiting SSB", variable_type = "abundance"),
  
  full_lfds_spp$Mic_pout |> filter(fleet == "Survey") |> group_by(year) |>
    summarise(value = sum(catch, na.rm = TRUE), .groups = "drop") |>
    transmute( Year = year, value, series = "Blue whiting survey", variable_type = "abundance"),
  
  full_lfd_s |> filter(fleet == "disc") |> group_by(year) |>
    summarise(value = sum(catch, na.rm = TRUE), .groups = "drop") |>
    transmute( Year = year, value, series = "Hake discards", variable_type = "abundance"),
  
  full_diet |> filter(Prey == "Hake") |>
    transmute( Year, value = Percentage, series = "Hake cannibalism", variable_type = "proportion"),
  
  full_diet |> filter(Prey == "Blue whiting") |>
    transmute( Year, value = Percentage, series = "Blue whiting consumption", variable_type = "proportion"),
  
  full_diet |> filter(Prey == "Anchovy") |>
    transmute( Year, value = Percentage, series = "Anchovy consumption", variable_type = "proportion"),
  
  full_diet |> filter(Prey == "Pilchard") |>
    transmute( Year, value = Percentage, series = "Sardine consumption", variable_type = "proportion"),
  
  assessment |>
    transmute( Year, value = catches, series = "Hake catch", variable_type = "abundance"),
  
  assessment |>
    transmute( Year, value = recruitment, series = "Hake recruitment", variable_type = "abundance"),
  
  assessment |>
    transmute( Year, value = SSB, series = "Hake SSB", variable_type = "abundance")) |>
  
  filter(between(Year, 1992, 2023)) |>
  
  group_by(Year, series, variable_type) |>
  
  summarise( value = mean(value, na.rm = TRUE), .groups = "drop") |>
  
  group_by(series) |>
  
  arrange(Year, .by_group = TRUE) |>
  
  mutate( value_std = standardize(value), 
          value_scaled = if_else( variable_type == "proportion", 
                                  scaled_logit(value), scaled_log(value))) |>
  
  ungroup()

trajectories


## Plotly series ----------------

p1 <- trajectories |>
  ggplot( aes( x = Year, y = value_scaled, colour = series, group = series,
               text = paste0( "Series: ", series, "<br>Year: ", Year,
                              "<br>Standardized value: ", round(value_scaled, 2),
                              "<br>Original value: ", signif(value, 4)))) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_line(na.rm = TRUE) + geom_point(na.rm = TRUE) +
  labs( x = "Year", y = "Scaled value (log-logit)", colour = NULL) +
  theme_bw() +
  theme( legend.position = "right", panel.grid.minor = element_blank())

p2 <- trajectories |>
  ggplot( aes( x = Year, y = value_std, colour = series, group = series,
               text = paste0( "Series: ", series, "<br>Year: ", Year,
                              "<br>Standardized value: ", round(value_scaled, 2),
                              "<br>Original value: ", signif(value, 4)))) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_line(na.rm = TRUE) + geom_point(na.rm = TRUE) +
  labs( x = "Year", y = "Standardized value (z-centered)", colour = NULL) +
  theme_bw() +
  theme( legend.position = "right", panel.grid.minor = element_blank())

ggplotly(p1, tooltip = "text") |>
  layout( legend = list( itemclick = "toggle", itemdoubleclick = "toggleothers"),
          hovermode = "x unified")

ggplotly(p2, tooltip = "text") |>
  layout( legend = list( itemclick = "toggle", itemdoubleclick = "toggleothers"),
          hovermode = "x unified")

smooth_data <- trajectories |>
  group_by(series) |>
  group_modify(~{
    fit <- loess( value_scaled ~ Year, data = .x, span = 0.75)
    years <- seq( min(.x$Year, na.rm = TRUE), max(.x$Year, na.rm = TRUE), by = 1)
    pred <- predict( fit, newdata = data.frame(Year = years))
    tibble( Year = years, smooth = pred)}) |>
  ungroup() |>
  group_by(series) |>
  mutate( smooth_centered = smooth - mean(smooth, na.rm = TRUE)) |>
  ungroup()

smooth_data2 <- trajectories |>
  group_by(series) |>
  group_modify(~{
    fit <- loess( value_std ~ Year, data = .x, span = 0.75)
    years <- seq( min(.x$Year, na.rm = TRUE), max(.x$Year, na.rm = TRUE), by = 1)
    pred <- predict( fit, newdata = data.frame(Year = years))
    tibble( Year = years, smooth = pred)}) |>
  ungroup() |>
  group_by(series) |>
  mutate( smooth_centered = smooth - mean(smooth, na.rm = TRUE)) |>
  ungroup()

p_smooth1 <- smooth_data |>
  ggplot( aes( x = Year, y = smooth_centered, colour = series, group = series,
               text = paste0( "Series: ", series, "<br>Year: ", Year, "<br>Transformed smooth: ",
                              round(smooth_centered, 2)))) +
  geom_line() + geom_hline(yintercept = 0, colour = "grey60") +
  theme_bw() + xlim(c(1992,2023))

p_smooth2 <- smooth_data2 |>
  ggplot( aes( x = Year, y = smooth_centered, colour = series, group = series,
               text = paste0( "Series: ", series, "<br>Year: ", Year, "<br>Centered smooth: ",
                              round(smooth_centered, 2)))) +
  geom_line() + geom_hline(yintercept = 0, colour = "grey60") +
  theme_bw() + xlim(c(1992,2023))

ggplotly(p_smooth1, tooltip = "text")
ggplotly(p_smooth2, tooltip = "text")


## Correlation -------------------

correlation_data <- trajectories |>
  select(Year, series, value_scaled) |>
  distinct(Year, series, .keep_all = TRUE) |>
  pivot_wider( names_from = series, values_from = value_scaled)

series_names <- setdiff(names(correlation_data), "Year")

series_pairs <- combn(series_names, 2, simplify = FALSE)

correlations <- purrr::map_dfr(series_pairs, \(pair) {
  pair_data <- correlation_data |>
    select(Year, all_of(pair)) |>
    drop_na()
  
  if (nrow(pair_data) < 3) {
    return( tibble( series_1 = pair[1], series_2 = pair[2], n = nrow(pair_data), 
                    first_year = NA_integer_, last_year = NA_integer_, pearson_r = NA_real_,
                    spearman_rho = NA_real_, p_value = NA_real_))}
  
  pearson_test <- cor.test( pair_data[[pair[1]]],
                            pair_data[[pair[2]]],method = "pearson")
  
  tibble( series_1 = pair[1], series_2 = pair[2],
          n = nrow(pair_data), first_year = min(pair_data$Year),
          last_year = max(pair_data$Year), pearson_r = unname(pearson_test$estimate),
          spearman_rho = cor( pair_data[[pair[1]]], pair_data[[pair[2]]],
                              method = "spearman"), p_value = pearson_test$p.value)}) |>
  
  mutate( p_adjusted = p.adjust(p_value, method = "BH")) |>
  arrange(desc(abs(pearson_r)))

correlations

cor_matrix <- correlation_data |> select(-Year) |> cor(use = "pairwise.complete.obs")

plot_ly( x = colnames(cor_matrix), y = rownames(cor_matrix), z = cor_matrix,
         type = "heatmap", zmin = -1, zmax = 1, colors = colorRamp( c("#2166AC", "white", "#B2182B")),
         text = round(cor_matrix, 2), texttemplate = "%{text}",
         hovertemplate = paste( "%{y}<br>%{x}", "<br>r = %{z:.3f}", "<extra></extra>")) |>
  layout( xaxis = list(title = ""), yaxis = list(title = "", autorange = "reversed"))


## Brakpoints for hake SSB ------------------

hake_ssb <- assessment |>
  transmute( Year, response = log1p(SSB)) |>
  filter( between(Year, 1992, 2023), is.finite(response)) |>
  arrange(Year) |> mutate( time = Year - min(Year))

ssb_bp_full <- strucchange::breakpoints( response ~ time, data = hake_ssb,
                                         h = 6, breaks = 3)

plot(ssb_bp_full)
summary(ssb_bp_full)

ssb_bp_sum <- summary(ssb_bp_full)

n_breaks_ssb <- which.min(ssb_bp_sum$RSS['BIC',]) - 1L

ssb_bp <- strucchange::breakpoints( ssb_bp_full, breaks = n_breaks_ssb)

ssb_break_years <- hake_ssb$Year[ssb_bp$breakpoints]
ssb_break_years

confint(ssb_bp_full, breaks = n_breaks_ssb)

ssb_fitted <- hake_ssb |> mutate( fitted = as.numeric(fitted(ssb_bp_full)))

ggplot(ssb_fitted, aes(Year, response)) +
  geom_point() +
  geom_line() +
  geom_line(aes(y = fitted), colour = "#D73027", linewidth = 1) +
  geom_vline( xintercept = ssb_break_years, linetype = "dashed", colour = "#2166AC") +
  labs( x = "Year", y = "log(SSB + 1)", title = "Structural changes in hake SSB") +
  theme_bw()


## PCA ----------------

state_series <- c( "Hake SSB", "Hake recruitment", "Blue whiting SSB", "Blue whiting survey", 
                   "Hake cannibalism", "Blue whiting consumption", "Anchovy consumption", "Sardine consumption")

state_wide <- trajectories |>
  filter(series %in% state_series) |>
  select(Year, series, value_scaled) |>
  pivot_wider( names_from = series, values_from = value_scaled) |>
  arrange(Year)

library(zoo)

state_complete <- state_wide |>
  mutate( across( -Year, ~ zoo::na.approx( .x, x = Year, na.rm = FALSE, maxgap = 2))) |>
  filter(if_all(-Year, is.finite))

state_pca <- prcomp( state_complete |> select(-Year), center = FALSE, scale. = FALSE)

state_index <- state_complete |> transmute( Year, PC1 = state_pca$x[, 1], PC2 = state_pca$x[, 2])

hake_reference <- state_complete[["Hake SSB"]]

# Relative to hake

if (cor(state_index$PC1, hake_reference) < 0) {
  state_index <- state_index |> mutate(PC1 = -PC1)
  state_pca$rotation[, 1] <- -state_pca$rotation[, 1]
}

state_pca$rotation[, 1:2]

state_index <- state_index |> mutate(time = Year - min(Year))

state_bp_full <- strucchange::breakpoints( PC1 ~ time,
                                           data = state_index, h = 6, breaks = 4)

state_bp_sum <- summary(state_bp_full)

state_n_breaks <- which.min(state_bp_sum$RSS['BIC',]) - 1L

state_bp <- strucchange::breakpoints( state_bp_full, breaks = state_n_breaks)

state_break_years <- state_index$Year[state_bp$breakpoints]

state_break_years
confint(state_bp_full, breaks = state_n_breaks)

save.image( 'output/paper.RData')



# Loop -------------------------


beg_y <- c( 1998, 2008, 2018)
end_y <- c( 2002, 2012, 2022)

ydf <- cbind( beg_y, end_y) 


msm_mods <- hke_mods <- hke_mod0 <- can_mod0 <- osp_mods <- can_mods <- 
  can_mods_full <- can_mod0_full <- list()

for(tp in 1:nrow(ydf)){
  
  i_avy <- ydf[tp,'beg_y']:ydf[tp,'end_y']
  i_nme <- paste0(ydf[tp,'beg_y'],'-',ydf[tp,'end_y'])
  
  cat(paste0(i_nme,':'),'\n')
  
  ## Hake ----------------------------
  
  sp <- bio_pars@species_params |>
    select(species, w_mat, age_mat, w_max, a, b, pred_kernel_type, beta, sigma)
  
  quantity <- 'biomass' # 'SSB'
  ss_biomass <- assessment[,quantity][assessment$Year %in% i_avy]*1e6  # SS biomass (ton to gram)
  obs_q <- sum(ss_biomass)/length(i_avy); obs_q/1e6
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
  
  i_hake_catch <- full_lfd |> filter(year %in% i_avy) |>
    summarise( number = mean(number, na.rm = TRUE), .by = c(fleet, length, weight)) |>
    mutate( catch = number, gear = fleet, dl = 1, species = 'Hake') |>
    select( length, catch, dl, species, gear) |>
    mutate( length = pmin(length, l_max)-1) |>
    group_by( gear, species, dl, length) |>
    summarise( catch = sum(catch), .groups = "drop") |>
    arrange( gear, length)
  
  gear_names <- unique( i_hake_catch$gear)
  
  i_hake_catch_total <- full_lfd_s |> filter( year %in% i_avy) |>
    summarise( catch = mean( catch, na.rm = TRUE), .by = fleet)
  
  gp <- data.frame(
    gear = gear_names,
    species = "Hake",
    sel_func = ifelse( gear_names %in% c('palangre','vol'), 'sigmoid_length', 'double_sigmoid_length'),
    l50 =       c( 28.6, 30.7, 29.8, 14.8, 27.5, 30.3, 51.2, 54.9, 16.1),
    l25 =       c( 23.8, 28.5, 27.4, 13.0, 26.6, 28.1, 47.5, 51.3, 13.5),
    l50_right = c( 38.3, 33.6, 42.0, 20.6, 33.1, NA,   58.0, 54.4, NA  ),
    l25_right = c( 43.3, 45.0, 47.8, 27.0, 38.9, NA,   67.9, 60.8, NA  ),
    yield_observed = i_hake_catch_total$catch,
    catchability = i_hake_catch_total$catch/sum(i_hake_catch_total$catch))
  
  gear_params(hake_model) <- gp
  
  initial_effort(hake_model) <- 1
  
  hake_model <- matchCatch( hake_model, catch = i_hake_catch)
  
  plotYieldVsSizeByGear( hake_model, catch = i_hake_catch)
  
  i_hkm0 <- hake_model
  
  
  ### Cannibal hake model ----------------------
  
  i_pcan <- as.numeric( full_diet |> filter( Year %in% i_avy, Prey == "Hake") |>
                          summarise( Percentage = mean( Percentage, na.rm = TRUE)))
  
  i_hkm <- i_hkm0 |>
    setFeedingLevels( f = 0.6, f_c = 0.2) |>
    alignResource( w_pp_cutoff = 1) |>
    setResourceInteraction( resource_dynamics = "resource_semichemostat") |>
    setBevertonHolt( reproduction_level = 0.5)
  
  i_hkmc <- set_cannibalism( model = i_hkm, interaction = i_pcan)
  i_hkmc0 <- set_cannibalism( model = i_hkm0, interaction = i_pcan)
  
  
  hke_mods[[i_nme]] <- i_hkm
  hke_mod0[[i_nme]] <- i_hkm0
  can_mods[[i_nme]] <- i_hkmc$fit
  can_mod0[[i_nme]] <- i_hkmc0$fit
  can_mods_full[[i_nme]] <- i_hkmc
  can_mod0_full[[i_nme]] <- i_hkmc0
  
  cat('\n','\n')
  
}



# Comparison of hake models with and without cannibalism ------------------------------------------------------------

periods <- names(hke_mods)

model_types <- c("Without cannibalism", "With cannibalism")

f_range <- seq(0.5, 5, by = 0.05)

spectrum_list <- list()
diet_list <- list()
yield_list <- list()
summary_list <- list()

for (period in periods) {
  
  cat("\nProcessing:", period, "\n")
  
  models <- list( "Without cannibalism" = hke_mods[[period]], 
                  "With cannibalism" = can_mods[[period]])
  
  for (model_name in names(models)) {
    
    mod <- models[[model_name]]
    
    ## 1. Abundance spectrum --------------------------------------------------------
    
    weights <- mizer::w(mod)
    
    abundance <- as.numeric( mod@initial_n["Hake", ])
    
    spectrum_list[[paste(period, model_name)]] <- tibble::tibble(
      period = period, model = model_name, weight = weights,
      abundance_density = abundance)
    
    # 2. Diet composition --------------------------------------------------------
    
    diet <- mizer::getDiet( mod, proportion = TRUE)
    
    prey_names <- dimnames(diet)[[3]]
    
    diet_df <- purrr::map_dfr( prey_names,
      function(prey_name) {
        tibble::tibble( period = period, model = model_name, weight = weights,
          prey = prey_name, proportion = as.numeric( diet["Hake", , prey_name]))
      }
    )
    
    diet_list[[paste(period, model_name)]] <- diet_df
    
    # 3. Yield versus fishing effort --------------------------------------------------------
    
    yield_plot <- plotYieldVsF( mod, species = "Hake", F_range = f_range)
    
    yield_df <- yield_plot$data |>
      dplyr::mutate( period = period, model = model_name)
    
    yield_list[[paste(period, model_name)]] <- yield_df
    
    # 4. MSY and fishing effort at MSY --------------------------------------------------------
    
    i_msy <- which.max(yield_df$yield)
    
    msy <- yield_df$yield[i_msy] / 1e6
    
    e_msy <- yield_df$F[i_msy]
    
    # This is an effort-weighted proxy, not an age-specific F.
    gp <- mod@gear_params
    
    catch_weights <- gp$yield_observed / sum(gp$yield_observed)
    
    fmsy_proxy <- sum( e_msy * gp$catchability * catch_weights)
    
    # 5. Biomass, SSB and yield --------------------------------------------------------
    
    biomass <- as.numeric( mizer::getBiomass(mod)["Hake"]) / 1e6
    
    ssb <- as.numeric( mizer::getSSB(mod)["Hake"]) / 1e6
    
    yield <- as.numeric( mizer::getYield(mod)["Hake"]) / 1e6
    
    # 6. Recruitment --------------------------------------------------------
    
    rdi <- as.numeric( mizer::getRDI(mod)["Hake"])
    
    rdd <- as.numeric( mizer::getRDD(mod)["Hake"])
    
    # 7. Summary --------------------------------------------------------
    
    summary_list[[paste(period, model_name)]] <-
      tibble::tibble( period = period, model = model_name, biomass = biomass,
        ssb = ssb, yield = yield, msy = msy, e_msy = e_msy, fmsy_proxy = fmsy_proxy,
        rdi = rdi, recruitment = rdd)
    
  }
}

## Combine results ------------------------------------------------------------

spectrum_comparison <- dplyr::bind_rows(spectrum_list)

diet_comparison <- dplyr::bind_rows(diet_list)

yield_comparison <- dplyr::bind_rows(yield_list)

model_summary <- dplyr::bind_rows(summary_list)

spectrum_comparison <- spectrum_comparison |>
  dplyr::mutate( period = factor(period, levels = periods),
    model = factor(model, levels = model_types))

diet_comparison <- diet_comparison |>
  dplyr::mutate( period = factor(period, levels = periods),
    model = factor(model, levels = model_types))

yield_comparison <- yield_comparison |>
  dplyr::mutate( period = factor(period, levels = periods),
    model = factor(model, levels = model_types))

model_summary <- model_summary |>
  dplyr::mutate( period = factor(period, levels = periods),
    model = factor(model, levels = model_types))


## PLOT 1. Abundance size spectra ------------------------------------------------------------

abundance_spectrum_plot <- ggplot2::ggplot(
  spectrum_comparison |> dplyr::filter( weight > 0, abundance_density > 0),
  ggplot2::aes( x = weight, y = abundance_density, colour = model)) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::facet_wrap(~ period, nrow = 1) +
  ggplot2::scale_x_log10(limits = c(10,NA)) +
  ggplot2::scale_y_log10() +
  ggplot2::scale_colour_manual( values = c(
      "Without cannibalism" = "#2166AC",
      "With cannibalism" = "#B2182B"
    )
  ) +
  ggplot2::labs(
    x = "Individual weight (g)",
    y = "Abundance density",
    colour = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(abundance_spectrum_plot)


## PLOT 2. Cannibalism proportion by predator size ------------------------------------------------------------

cannibalism_comparison <- diet_comparison |>
  dplyr::filter(prey == "Hake")

cannibalism_plot <- ggplot2::ggplot(
  cannibalism_comparison,
  ggplot2::aes(
    x = weight,
    y = proportion,
    colour = model
  )
) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::facet_wrap(~ period, nrow = 1) +
  ggplot2::scale_x_log10(limits = c(10,NA)) +
  ggplot2::scale_colour_manual(
    values = c(
      "Without cannibalism" = "#2166AC",
      "With cannibalism" = "#B2182B"
    )
  ) +
  ggplot2::labs(
    x = "Predator individual weight (g)",
    y = "Proportion of hake in diet",
    colour = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(cannibalism_plot)


## PLOT 3. Complete diet composition ------------------------------------------------------------

diet_composition_plot <- ggplot2::ggplot(
  diet_comparison |>
    dplyr::filter(weight > 0),
  ggplot2::aes(
    x = weight,
    y = proportion,
    fill = prey
  )
) +
  ggplot2::geom_area() +
  ggplot2::facet_grid(
    model ~ period
  ) +
  ggplot2::scale_x_log10( limits = c(10,NA)) +
  ggplot2::labs(
    x = "Predator individual weight (g)",
    y = "Diet proportion",
    fill = "Prey"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(diet_composition_plot)


## PLOT 4. Yield curves ------------------------------------------------------------

yield_comparison_plot <- ggplot2::ggplot(
  yield_comparison,
  ggplot2::aes(
    x = F,
    y = yield / 1e6,
    colour = model
  )
) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(
    data = model_summary,
    ggplot2::aes(
      x = e_msy,
      y = msy
    ),
    size = 2.5
  ) +
  ggplot2::facet_wrap(~ period, nrow = 1) +
  ggplot2::scale_colour_manual(
    values = c(
      "Without cannibalism" = "#2166AC",
      "With cannibalism" = "#B2182B"
    )
  ) +
  ggplot2::labs(
    x = "Fishing effort multiplier",
    y = "Yield (t/year)",
    colour = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(yield_comparison_plot)


## PLOT 5. Recruitment comparison ------------------------------------------------------------

recruitment_plot <- model_summary |>
  dplyr::select(
    period,
    model,
    rdi,
    recruitment
  ) |>
  tidyr::pivot_longer(
    cols = c(rdi, recruitment),
    names_to = "recruitment_type",
    values_to = "value"
  ) |>
  dplyr::mutate(
    recruitment_type = dplyr::recode(
      recruitment_type,
      rdi = "Density-independent reproduction",
      recruitment = "Density-dependent recruitment"
    )
  ) |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = period,
      y = value,
      fill = model
    )
  ) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(width = 0.8),
    width = 0.7
  ) +
  ggplot2::facet_wrap(
    ~ recruitment_type,
    scales = "free_y"
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Without cannibalism" = "#2166AC",
      "With cannibalism" = "#B2182B"
    )
  ) +
  ggplot2::labs(
    x = "Period",
    y = "Individuals/year",
    fill = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "bottom"
  )

print(recruitment_plot)


## SUMMARY TABLE ------------------------------------------------------------

summary_matrix <- model_summary |>
  dplyr::mutate(
    scenario = paste(period, model, sep = " | ")
  ) |>
  dplyr::select(
    scenario,
    biomass,
    ssb,
    yield,
    msy,
    e_msy,
    fmsy_proxy,
    rdi,
    recruitment
  ) |>
  tibble::column_to_rownames("scenario") |>
  as.matrix()

print(round(summary_matrix, 3))


## RELATIVE DIFFERENCES: CANNIBALISM VS BASE ------------------------------------------------------------

relative_comparison <- model_summary |>
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      biomass,
      ssb,
      yield,
      msy,
      e_msy,
      fmsy_proxy,
      rdi,
      recruitment
    )
  )

metrics <- c(
  "biomass",
  "ssb",
  "yield",
  "msy",
  "e_msy",
  "fmsy_proxy",
  "rdi",
  "recruitment"
)

for (metric in metrics) {
  
  base_col <- paste0(
    metric,
    "_Without cannibalism"
  )
  
  can_col <- paste0(
    metric,
    "_With cannibalism"
  )
  
  relative_comparison[[paste0(metric, "_change_pct")]] <-
    100 * (
      relative_comparison[[can_col]] /
        relative_comparison[[base_col]] - 1
    )
}

relative_changes <- relative_comparison |>
  dplyr::select(
    period,
    dplyr::ends_with("_change_pct")
  )

print(relative_changes)

save.image('output/canmods.RData')



# Projections ------------------------

periods <- names(hke_mods)
model_types <- c("Without cannibalism", "With cannibalism")

tmax <- 20
tmax_msy <- 30

mizereff <- seq(0.2, 2, by = 0.02)

slope_min_w <- 100
slope_max_w <- min(sapply(c(hke_mods, can_mods), \(x) max(mizer::w(x))))

mizer_curves <- mizer_fs <- mizer_sims <- list()
mizer_slopes <- mizer_results <- list()

for(period in periods){
  
  cat('\n', period, '\n')
  
  models <- list(
    "Without cannibalism" = hke_mods[[period]],
    "With cannibalism" = can_mods[[period]])
  
  for(model_name in names(models)){
    
    mod <- models[[model_name]]
    iname <- paste(period, model_name, sep = " | ")
    
    cat('\n', model_name, '\n')
    
    eff0 <- mod@initial_effort
    
    ## MSY --------------------------------------------------------
    
    mizermsy <- numeric(length(mizereff))
    
    for(i in seq_along(mizereff)){
      
      simeff <- eff0 * mizereff[i]
      
      sim1 <- project(
        mod,
        effort = simeff,
        t_max = tmax_msy,
        progress_bar = FALSE)
      
      mizermsy[i] <- as.numeric(
        getYield(sim1)[tmax_msy,'Hake'])
      
    }
    
    mizer_fmsy <- mizereff[which.max(mizermsy)]
    mizer_msy <- max(mizermsy)
    
    ggdf <- data.frame(
      Period = period,
      Model = model_name,
      Yield = mizermsy/1e6,
      Effort = mizereff)
    
    mizer_curves[[iname]] <- ggdf
    
    ## F_lower and F_upper ----------------------------------------
    
    target_yield <- 0.95 * mizer_msy
    
    indlow <- which(
      mizermsy < target_yield &
        mizereff < mizer_fmsy)
    
    indupp <- which(
      mizermsy < target_yield &
        mizereff > mizer_fmsy)
    
    if(length(indlow) == 0 || length(indupp) == 0){
      stop(paste(
        "F_lower or F_upper not found for", iname,
        "- extend mizereff"))
    }
    
    indlow <- tail(indlow, 1)
    indupp <- indupp[1]
    
    mizer_flow <- approx(
      x = mizermsy[c(indlow, indlow + 1)],
      y = mizereff[c(indlow, indlow + 1)],
      xout = target_yield)$y
    
    mizer_fupp <- approx(
      x = mizermsy[c(indupp - 1, indupp)],
      y = mizereff[c(indupp - 1, indupp)],
      xout = target_yield)$y
    
    if(any(!is.finite(c(mizer_flow, mizer_fupp)))){
      stop(paste("Invalid fishing reference points for", iname))
    }
    
    mizer_fs[[iname]] <- data.frame(
      Period = period,
      Model = model_name,
      F_lower = mizer_flow,
      F_msy = mizer_fmsy,
      F_upper = mizer_fupp,
      MSY = mizer_msy/1e6)
    
    print(round(c(
      F_lower = mizer_flow,
      F_msy = mizer_fmsy,
      F_upper = mizer_fupp,
      MSY = mizer_msy/1e6), 3))
    
    ## Short-term projections ----------------------------------------
    
    fishing_scenarios <- c(
      F_lower = mizer_flow,
      F_msy = mizer_fmsy,
      F_upper = mizer_fupp,
      F_0 = 0,
      F_current = 1)
    
    sims <- list()
    
    for(i in seq_along(fishing_scenarios)){
      
      scenario <- names(fishing_scenarios)[i]
      
      simeff <- eff0 * fishing_scenarios[i]
      
      sims[[scenario]] <- project(
        mod,
        effort = simeff,
        t_max = tmax,
        progress_bar = FALSE)
      
    }
    
    mizer_sims[[iname]] <- sims
    
    ## Initial slope ----------------------------------------
    
    basedf <- getCommunitySlope(
      mod,
      species = "Hake",
      biomass = TRUE,
      min_w = slope_min_w,
      max_w = slope_max_w)[1,]
    
    sldf <- data.frame(
      Period = period,
      Model = model_name,
      Scenario = "Initial",
      Year = 0,
      slope = basedf$slope,
      intercept = basedf$intercept,
      r2 = basedf$r2)
    
    ## Projected biomass, yield and slopes -------------------------
    
    results <- list()
    
    for(i in seq_along(sims)){
      
      scenario <- names(sims)[i]
      sim <- sims[[i]]
      
      years <- 0:tmax
      
      ssb <- as.numeric(
        getSSB(sim)[as.character(years), "Hake"])
      
      yield <- as.numeric(
        getYield(sim)[as.character(years), "Hake"])
      
      slp <- getCommunitySlope(
        sim,
        species = "Hake",
        biomass = TRUE,
        min_w = slope_min_w,
        max_w = slope_max_w)
      
      stopifnot(
        length(ssb) == length(years),
        length(yield) == length(years),
        nrow(slp) == length(years))
      
      results[[scenario]] <- data.frame(
        Period = period,
        Model = model_name,
        Scenario = scenario,
        Year = years,
        Effort = unname(fishing_scenarios[i]),
        SSB = ssb/1e6,
        Yield = yield/1e6)
      
      sldf <- rbind(
        sldf,
        data.frame(
          Period = period,
          Model = model_name,
          Scenario = scenario,
          Year = years,
          slope = slp$slope,
          intercept = slp$intercept,
          r2 = slp$r2))
      
    }
    
    mizer_results[[iname]] <- bind_rows(results)
    mizer_slopes[[iname]] <- sldf
    
  }
}


## Combine results ------------------------

mizer_curves <- bind_rows(mizer_curves)
mizer_fs <- bind_rows(mizer_fs)
mizer_results <- bind_rows(mizer_results)
mizer_slopes <- bind_rows(mizer_slopes)

scenario_levels <- c(
  "Initial", "F_lower", "F_msy", "F_upper", "F_0", "F_current")

mizer_results <- mizer_results |>
  mutate(
    Period = factor(Period, levels = periods),
    Model = factor(Model, levels = model_types),
    Scenario = factor(Scenario, levels = scenario_levels))

mizer_slopes <- mizer_slopes |>
  mutate(
    Period = factor(Period, levels = periods),
    Model = factor(Model, levels = model_types),
    Scenario = factor(Scenario, levels = scenario_levels))


## Biomass and yield changes ------------------------

control <- mizer_results |>
  filter(Scenario == "F_current") |>
  select(
    Period, Model, Year,
    SSB_control = SSB,
    Yield_control = Yield)

mizer_results <- mizer_results |>
  left_join(control, by = c("Period", "Model", "Year")) |>
  group_by(Period, Model, Scenario) |>
  arrange(Year, .by_group = TRUE) |>
  mutate(
    SSB_initial = first(SSB),
    SSB_change = SSB - SSB_initial,
    SSB_change_pct = 100 *
      (SSB/SSB_initial - 1),
    Yield_change = Yield - Yield_control,
    Yield_change_pct = if_else(
      Yield_control > 0,
      100 * (Yield/Yield_control - 1),
      NA_real_),
    SSB_vs_control = SSB - SSB_control,
    SSB_vs_control_pct = 100 *
      (SSB/SSB_control - 1)) |>
  ungroup()


## Cumulative yield ------------------------

cumulative_yield <- mizer_results |>
  arrange(Period, Model, Scenario, Year) |>
  group_by(Period, Model, Scenario) |>
  summarise(
    Cumulative_yield = sum(
      diff(Year) *
        (head(Yield, -1) + tail(Yield, -1))/2),
    .groups = "drop")

control_yield <- cumulative_yield |>
  filter(Scenario == "F_current") |>
  select(
    Period, Model,
    Cumulative_control = Cumulative_yield)

cumulative_yield <- cumulative_yield |>
  left_join(control_yield, by = c("Period", "Model")) |>
  mutate(
    Cumulative_change = Cumulative_yield - Cumulative_control,
    Cumulative_change_pct = 100 *
      (Cumulative_yield/Cumulative_control - 1))


## Summary at years 2 and 3 ------------------------

projection_summary <- mizer_results |>
  filter(Year %in% c(2,3)) |>
  left_join(
    mizer_slopes |>
      select(Period, Model, Scenario, Year, slope, r2),
    by = c("Period", "Model", "Scenario", "Year")) |>
  select(
    Period, Model, Scenario, Year, Effort,
    SSB, SSB_change_pct,
    SSB_vs_control_pct,
    Yield, Yield_change_pct,
    slope, r2) |>
  arrange(Period, Model, Scenario, Year)

projection_summary


## Differences between models ------------------------

cannibalism_changes <- projection_summary |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  select(
    Period, Model, Scenario, Year,
    SSB, Yield,
    SSB_vs_control_pct,
    Yield_change_pct, slope) |>
  pivot_wider(
    names_from = Model,
    values_from = c(
      SSB, Yield,
      SSB_vs_control_pct,
      Yield_change_pct, slope)) |>
  mutate(
    SSB_difference_pct = 100 * (
      `SSB_With cannibalism`/
        `SSB_Without cannibalism` - 1),
    Yield_difference_pct = 100 * (
      `Yield_With cannibalism`/
        `Yield_Without cannibalism` - 1),
    SSB_response_difference =
      `SSB_vs_control_pct_With cannibalism` -
      `SSB_vs_control_pct_Without cannibalism`,
    Yield_response_difference =
      `Yield_change_pct_With cannibalism` -
      `Yield_change_pct_Without cannibalism`,
    Slope_difference =
      `slope_With cannibalism` -
      `slope_Without cannibalism`)

cannibalism_changes


## PLOT 1. MSY curves ------------------------

msy_plot <- ggplot(
  mizer_curves,
  aes(x = Effort, y = Yield, colour = Model)) +
  geom_line(linewidth = 0.9) +
  geom_point(
    data = mizer_fs,
    aes(x = F_msy, y = MSY),
    size = 2.5) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = c(
    "Without cannibalism" = "#2166AC",
    "With cannibalism" = "#B2182B")) +
  labs(
    x = "Fishing effort multiplier",
    y = "Yield at year 30 (t/year)",
    colour = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

msy_plot


## PLOT 2. SSB projections ------------------------

SSB_plot <- mizer_results |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year, y = SSB,
    colour = Scenario, linetype = Model)) +
  geom_line(linewidth = 0.9) +
  ylim(c(0,NA)) +
  facet_wrap(~ Period, nrow = 1, scales = "fixed") +
  labs(
    x = "Projection year",
    y = "SSB (t)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

SSB_plot


## PLOT 3. Yield projections ------------------------

yield_plot <- mizer_results |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year, y = Yield,
    colour = Scenario, linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1, scales = "fixed") +
  ylim(c(0,NA)) +
  labs(
    x = "Projection year",
    y = "Yield (t/year)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

yield_plot


## PLOT 4. Relative SSB changes ------------------------

SSB_change_plot <- mizer_results |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year, y = SSB_vs_control_pct,
    colour = Scenario, linetype = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Projection year",
    y = "SSB change relative to control (%)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

SSB_change_plot


## PLOT 5. Relative yield changes ------------------------

yield_change_plot <- mizer_results |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year, y = Yield_change_pct,
    colour = Scenario, linetype = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Projection year",
    y = "Yield change relative to control (%)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

yield_change_plot


## PLOT 6. Initial size-spectrum slopes ------------------------

initial_slope_plot <- mizer_slopes |>
  filter(Scenario == "Initial") |>
  ggplot(aes(
    x = Period, y = slope, color = Model)) +
  geom_point() +
  scale_color_manual(values = c(
    "Without cannibalism" = "#2166AC",
    "With cannibalism" = "#B2182B")) +
  labs(
    x = "Period",
    y = "SSB size-spectrum slope",
    fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

initial_slope_plot


## PLOT 7. Projected size-spectrum slopes ------------------------

slope_projection_plot <- mizer_slopes |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year, y = slope,
    colour = Scenario, linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Projection year",
    y = "SSB size-spectrum slope",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

slope_projection_plot


## PLOT 8. Fitted SSB spectra ------------------------

weight_range <- c(slope_min_w, slope_max_w)

sldf <- mizer_slopes |>
  filter(
    Scenario %in% c("Initial", "F_lower", "F_msy", "F_upper"),
    (Scenario == "Initial" & Year == 0) |
      (Scenario != "Initial" & Year == tmax)) |>
  tidyr::crossing(
    w = exp(seq(
      log(weight_range[1]),
      log(weight_range[2]),
      length.out = 200))) |>
  mutate(
    SSB_density = exp(intercept + slope * log(w)))

slopes <- ggplot(
  sldf,
  aes(
    x = w, y = SSB_density,
    colour = Scenario, linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "Individual weight (g)",
    y = "Fitted SSB spectrum",
    colour = "Scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

slopes


## PLOT 9. Cumulative yield ------------------------

cumulative_yield_plot <- cumulative_yield |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Scenario,
    y = Cumulative_change_pct,
    fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_wrap(~ Period, nrow = 1) +
  scale_fill_manual(values = c(
    "Without cannibalism" = "#2166AC",
    "With cannibalism" = "#B2182B")) +
  labs(
    x = "Fishing scenario",
    y = "Cumulative yield change (%)",
    fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

cumulative_yield_plot


## PLOT 10. Yield change relative to year 1 ------------------------

yield_first_year <- mizer_results |>
  filter(Year == 1) |>
  select(
    Period, Model, Scenario,
    Yield_year1 = Yield)

yield_year1_changes <- mizer_results |>
  left_join(
    yield_first_year,
    by = c("Period", "Model", "Scenario")) |>
  filter(Year %in% c(2, 10)) |>
  mutate(
    Yield_change_year1_pct = if_else(
      Yield_year1 > 0,
      100 * (Yield/Yield_year1 - 1),
      NA_real_))

yield_year1_plot <- yield_year1_changes |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Scenario,
    y = Yield_change_year1_pct,
    fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_grid(Year ~ Period) +
  scale_fill_manual(values = c(
    "Without cannibalism" = "#2166AC",
    "With cannibalism" = "#B2182B")) +
  labs(
    x = "Fishing scenario",
    y = "Yield change relative to year 1 (%)",
    fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

yield_year1_plot


## PLOT 11. SSB change relative to year 1 ------------------------

SSB_first_year <- mizer_results |>
  filter(Year == 1) |>
  select(
    Period, Model, Scenario,
    SSB_year1 = SSB)

SSB_year1_changes <- mizer_results |>
  left_join(
    SSB_first_year,
    by = c("Period", "Model", "Scenario")) |>
  filter(Year %in% c(2, 10)) |>
  mutate(
    SSB_change_year1_pct = if_else(
      SSB_year1 > 0,
      100 * (SSB/SSB_year1 - 1),
      NA_real_))

SSB_year1_plot <- SSB_year1_changes |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Scenario,
    y = SSB_change_year1_pct,
    fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_grid(Year ~ Period) +
  scale_fill_manual(values = c(
    "Without cannibalism" = "#2166AC",
    "With cannibalism" = "#B2182B")) +
  labs(
    x = "Fishing scenario",
    y = "SSB change relative to year 1 (%)",
    fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

SSB_year1_plot


## Summary matrices ------------------------

reference_matrix <- mizer_fs |>
  mutate(
    Model = paste(Period, Model, sep = " | ")) |>
  select(-Period) |>
  tibble::column_to_rownames("Model") |>
  as.matrix()

slope_matrix <- mizer_slopes |>
  filter(Scenario == "Initial") |>
  mutate(
    Model = paste(Period, Model, sep = " | ")) |>
  select(Model, slope, intercept, r2) |>
  tibble::column_to_rownames("Model") |>
  as.matrix()

projection_matrix <- projection_summary |>
  mutate(
    Model = paste(
      Period, Model, Scenario, Year, sep = " | ")) |>
  select(
    Model, SSB, SSB_change_pct,
    SSB_vs_control_pct,
    Yield, Yield_change_pct, slope, r2) |>
  tibble::column_to_rownames("Model") |>
  as.matrix()

round(reference_matrix, 3)
round(slope_matrix, 3)
round(projection_matrix, 3)


## Mortality -------------------------------

# Cannibalism and natural mortality indicators ------------------------

juvenile_max_w <- 100

mortality_list <- list()
mortality_summary_list <- list()

for(model_id in names(mizer_sims)){
  
  sims <- mizer_sims[[model_id]]
  
  for(scenario_name in names(sims)){
    
    sim <- sims[[scenario_name]]
    
    parts <- strsplit(model_id, " | ", fixed = TRUE)[[1]]
    
    period <- parts[1]
    model_name <- parts[2]
    
    weights <- mizer::w(sim@params)
    bin_width <- mizer::dw(sim@params)
    
    times <- as.numeric(mizer::getTimes(sim))
    
    # Mortality arrays --------------------------------------------------
    
    # Mortality arrays --------------------------------------------------
    
    m2 <- mizer::getPredMort(sim, drop = FALSE)
    
    f <- mizer::getFMort(sim, drop = FALSE)
    
    n <- mizer::N(sim)
    
    params <- sim@params
    
    times <- as.numeric(mizer::getTimes(sim))
    
    # Total mortality --------------------------------------------------
    
    z <- array(
      NA_real_,
      dim = dim(m2),
      dimnames = dimnames(m2)
    )
    
    n_pp <- mizer::NResource(sim)
    effort <- mizer::getEffort(sim)
    
    for(t in seq_along(times)){
      
      n_t <- n[t, , , drop = FALSE]
      
      dim(n_t) <- dim(n)[2:3]
      dimnames(n_t) <- dimnames(n)[2:3]
      
      z[t, , ] <- mizer::getMort(
        params,
        n = n_t,
        n_pp = n_pp[t, ],
        effort = effort[t, ],
        t = times[t]
      )
      
    }
    
    # Extract hake -----------------------------------------------------
    
    m2_hake <- m2[, "Hake", ]
    
    z_hake <- z[, "Hake", ]
    
    f_hake <- f[, "Hake", ]
    
    n_hake <- n[, "Hake", ]
    
    m_natural <- z_hake - f_hake
    
    # Long format ------------------------------------------------------
    
    mortality_df <- tibble(
      Period = period,
      Model = model_name,
      Scenario = scenario_name,
      Year = rep(times, each = length(weights)),
      Weight = rep(weights, times = length(times)),
      Bin_width = rep(bin_width, times = length(times)),
      Abundance_density = as.vector(t(n_hake)),
      M2 = as.vector(t(m2_hake)),
      M_natural = as.vector(t(m_natural)),
      F = as.vector(t(f_hake)),
      Z = as.vector(t(z_hake))
    ) |>
      mutate(
        Abundance = Abundance_density * Bin_width,
        Cannibalism_deaths = M2 * Abundance,
        Juvenile = Weight <= juvenile_max_w
      )
    
    mortality_list[[paste(model_id, scenario_name)]] <- mortality_df
    
    # Juvenile indicators ----------------------------------------------
    
    mortality_summary_list[[paste(model_id, scenario_name)]] <-
      mortality_df |>
      filter(Juvenile) |>
      group_by(Period, Model, Scenario, Year) |>
      summarise(
        Juvenile_abundance = sum(Abundance),
        
        M_cann_juvenile = sum(M2 * Abundance) /
          sum(Abundance),
        
        M_natural_juvenile = sum(M_natural * Abundance) /
          sum(Abundance),
        
        Cannibalism_deaths = sum(Cannibalism_deaths),
        
        Cannibalism_mortality_fraction =
          M_cann_juvenile / M_natural_juvenile,
        
        .groups = "drop"
      )
    
  }
}

mortality_results <- bind_rows(mortality_list)

mortality_summary <- bind_rows(mortality_summary_list)


## Juvenile mortality by cannibalism

cannibalism_mortality_plot <- mortality_summary |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year,
    y = M_cann_juvenile,
    colour = Scenario,
    linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Projection year",
    y = "Juvenile cannibalism mortality (year^-1)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_mortality_plot



## Moratilty percentage due to cannibalism

cannibalism_fraction_plot <- mortality_summary |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year,
    y = 100 * Cannibalism_mortality_fraction,
    colour = Scenario,
    linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Projection year",
    y = "Cannibalism contribution to natural mortality (%)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_fraction_plot


## Cannibal mortality by weight

cannibalism_size_plot <- mortality_results |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year == 3,
    Weight > 0
  ) |>
  ggplot(aes(
    x = Weight,
    y = M2,
    colour = Scenario,
    linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_x_log10() +
  labs(
    x = "Individual weight (g)",
    y = "Cannibalism mortality (year^-1)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_size_plot


# Mortality comparison between models ------------------------

periods <- names(hke_mods)
model_types <- c("Without cannibalism", "With cannibalism")
scenario_levels <- c("F_lower", "F_msy", "F_upper", "F_0", "F_current")

scenario_colours <- c(
  "F_lower" = "#1B9E77",
  "F_msy" = "#7570B3",
  "F_upper" = "#D95F02",
  "F_0" = "#666666",
  "F_current" = "#000000")

mortality_summary <- mortality_summary |>
  mutate(
    Period = factor(Period, levels = periods),
    Model = factor(Model, levels = model_types),
    Scenario = factor(Scenario, levels = scenario_levels))

mortality_results <- mortality_results |>
  mutate(
    Period = factor(Period, levels = periods),
    Model = factor(Model, levels = model_types),
    Scenario = factor(Scenario, levels = scenario_levels))


# 1. Differences in juvenile mortality ------------------------

mortality_base <- mortality_summary |>
  filter(Model == "Without cannibalism") |>
  select(
    Period, Scenario, Year,
    M_natural_base = M_natural_juvenile,
    M_cann_base = M_cann_juvenile,
    Juvenile_abundance_base = Juvenile_abundance)

mortality_can <- mortality_summary |>
  filter(Model == "With cannibalism") |>
  select(
    Period, Scenario, Year,
    M_natural_can = M_natural_juvenile,
    M_cann_can = M_cann_juvenile,
    Juvenile_abundance_can = Juvenile_abundance,
    Cannibalism_deaths,
    Cannibalism_mortality_fraction)

mortality_comparison <- mortality_can |>
  inner_join(
    mortality_base,
    by = c("Period", "Scenario", "Year")) |>
  mutate(
    Delta_M_natural = M_natural_can - M_natural_base,
    Delta_M_natural_pct = if_else(
      M_natural_base > 0,
      100 * (M_natural_can/M_natural_base - 1),
      NA_real_),
    Delta_M_cann = M_cann_can - M_cann_base,
    Delta_M_cann_pct = if_else(
      M_cann_base > 0,
      100 * (M_cann_can/M_cann_base - 1),
      NA_real_),
    Juvenile_abundance_change_pct = if_else(
      Juvenile_abundance_base > 0,
      100 * (Juvenile_abundance_can/Juvenile_abundance_base - 1),
      NA_real_),
    Cannibalism_fraction_pct = 100 * Cannibalism_mortality_fraction,
    Survival_cann = exp(-M_cann_can),
    Survival_natural_base = exp(-M_natural_base),
    Survival_natural_can = exp(-M_natural_can))


# 2. Changes relative to initial conditions ------------------------

mortality_initial <- mortality_comparison |>
  filter(abs(Year) < 1e-8) |>
  select(
    Period, Scenario,
    M_cann_initial = M_cann_can,
    M_natural_initial = M_natural_can,
    Delta_M_initial = Delta_M_natural)

mortality_comparison <- mortality_comparison |>
  left_join(
    mortality_initial,
    by = c("Period", "Scenario")) |>
  mutate(
    M_cann_change = M_cann_can - M_cann_initial,
    M_natural_change = M_natural_can - M_natural_initial,
    Delta_M_change = Delta_M_natural - Delta_M_initial,
    M_cann_change_pct = if_else(
      M_cann_initial > 0,
      100 * (M_cann_can/M_cann_initial - 1),
      NA_real_),
    M_natural_change_pct = if_else(
      M_natural_initial > 0,
      100 * (M_natural_can/M_natural_initial - 1),
      NA_real_))


# 3. Fishing-induced changes in natural mortality ------------------------

mortality_control <- mortality_comparison |>
  filter(Scenario == "F_current") |>
  select(
    Period, Year,
    Delta_M_control = Delta_M_natural,
    M_cann_control = M_cann_can,
    M_natural_control = M_natural_can)

mortality_fishing_effect <- mortality_comparison |>
  left_join(
    mortality_control,
    by = c("Period", "Year")) |>
  mutate(
    Fishing_induced_M = Delta_M_natural - Delta_M_control,
    Fishing_induced_M_cann = M_cann_can - M_cann_control,
    Fishing_induced_M_natural = M_natural_can - M_natural_control)


# 4. Summary at years 2 and 3 ------------------------

mortality_changes <- mortality_fishing_effect |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 3)) |>
  select(
    Period, Scenario, Year,
    M_natural_base,
    M_natural_can,
    Delta_M_natural,
    Delta_M_natural_pct,
    M_cann_can,
    M_cann_change,
    M_cann_change_pct,
    Cannibalism_fraction_pct,
    Juvenile_abundance_change_pct,
    Cannibalism_deaths,
    Fishing_induced_M,
    Fishing_induced_M_cann,
    Survival_cann) |>
  arrange(Period, Scenario, Year)

print(mortality_changes, n = Inf)


# 5. Size-specific mortality differences ------------------------

mortality_size_base <- mortality_results |>
  filter(Model == "Without cannibalism") |>
  select(
    Period, Scenario, Year, Weight,
    M_natural_base = M_natural,
    M2_base = M2)

mortality_size_can <- mortality_results |>
  filter(Model == "With cannibalism") |>
  select(
    Period, Scenario, Year, Weight,
    M_natural_can = M_natural,
    M2_can = M2)

mortality_size_comparison <- mortality_size_can |>
  inner_join(
    mortality_size_base,
    by = c("Period", "Scenario", "Year", "Weight")) |>
  mutate(
    Delta_M_natural = M_natural_can - M_natural_base,
    Delta_M2 = M2_can - M2_base,
    Delta_M_natural_pct = if_else(
      M_natural_base > 0,
      100 * (M_natural_can/M_natural_base - 1),
      NA_real_))


# 6. Relationship between mortality, biomass and yield ------------------------

population_changes <- mizer_results |>
  filter(Model %in% model_types) |>
  select(
    Period, Model, Scenario, Year,
    SSB, Yield,
    SSB_vs_control_pct,
    Yield_change_pct) |>
  pivot_wider(
    names_from = Model,
    values_from = c(
      SSB, Yield,
      SSB_vs_control_pct,
      Yield_change_pct)) |>
  mutate(
    SSB_difference_pct = if_else(
      `SSB_Without cannibalism` > 0,
      100 * (`SSB_With cannibalism`/
               `SSB_Without cannibalism` - 1),
      NA_real_),
    Yield_difference_pct = if_else(
      `Yield_Without cannibalism` > 0,
      100 * (`Yield_With cannibalism`/
               `Yield_Without cannibalism` - 1),
      NA_real_),
    SSB_response_difference =
      `SSB_vs_control_pct_With cannibalism` -
      `SSB_vs_control_pct_Without cannibalism`,
    Yield_response_difference =
      `Yield_change_pct_With cannibalism` -
      `Yield_change_pct_Without cannibalism`)

mortality_SSB <- mortality_fishing_effect |>
  left_join(
    population_changes |>
      select(
        Period, Scenario, Year,
        SSB_difference_pct,
        Yield_difference_pct,
        SSB_response_difference,
        Yield_response_difference),
    by = c("Period", "Scenario", "Year"))


# PLOT 1. Juvenile natural mortality differences ------------------------

mortality_difference_plot <- mortality_comparison |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year,
    y = Delta_M_natural,
    colour = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Projection year",
    y = "Difference in juvenile natural mortality (year^-1)",
    colour = "Fishing scenario") +
  theme_bw() +
  theme(legend.position = "bottom")

mortality_difference_plot


# PLOT 2. Juvenile cannibalism mortality ------------------------

cannibalism_mortality_plot <- mortality_summary |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year,
    y = M_cann_juvenile,
    colour = Scenario,
    linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Projection year",
    y = "Juvenile cannibalism mortality (year^-1)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_mortality_plot


# PLOT 3. Changes in cannibalism mortality ------------------------

cannibalism_change_plot <- mortality_comparison |>
  filter(Scenario %in% c("F_lower", "F_msy", "F_upper")) |>
  ggplot(aes(
    x = Year,
    y = M_cann_change,
    colour = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Projection year",
    y = "Change in juvenile cannibalism mortality (year^-1)",
    colour = "Fishing scenario") +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_change_plot


# PLOT 4. Cannibalism contribution to natural mortality ------------------------

cannibalism_fraction_plot <- mortality_comparison |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 3)) |>
  ggplot(aes(
    x = Scenario,
    y = Cannibalism_fraction_pct,
    fill = factor(Year))) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Fishing scenario",
    y = "Cannibalism contribution to natural mortality (%)",
    fill = "Projection year") +
  theme_bw() +
  theme(legend.position = "bottom")

cannibalism_fraction_plot


# PLOT 5. Size-specific natural mortality differences ------------------------

mortality_size_plot <- mortality_size_comparison |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    abs(Year - 3) < 1e-8,
    Weight > 0) |>
  ggplot(aes(
    x = Weight,
    y = Delta_M_natural,
    colour = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_x_log10() +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Individual weight (g)",
    y = "Difference in natural mortality (year^-1)",
    colour = "Fishing scenario") +
  theme_bw() +
  theme(legend.position = "bottom")

mortality_size_plot


# PLOT 6. Size-specific cannibalism mortality ------------------------

mortality_cann_size_plot <- mortality_results |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    abs(Year - 3) < 1e-8,
    Weight > 0) |>
  ggplot(aes(
    x = Weight,
    y = M2,
    colour = Scenario,
    linetype = Model)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ Period, nrow = 1) +
  scale_x_log10() +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Individual weight (g)",
    y = "Cannibalism mortality (year^-1)",
    colour = "Fishing scenario",
    linetype = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

mortality_cann_size_plot


# PLOT 7. Fishing-induced mortality differences ------------------------

fishing_mortality_plot <- mortality_fishing_effect |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 10)) |>
  ggplot(aes(
    x = Scenario,
    y = Fishing_induced_M,
    fill = factor(Year))) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Fishing scenario",
    y = "Fishing-induced natural mortality difference (year^-1)",
    fill = "Projection year") +
  theme_bw() +
  theme(legend.position = "bottom")

fishing_mortality_plot


# PLOT 8. Fishing-induced cannibalism mortality ------------------------

fishing_cannibalism_plot <- mortality_fishing_effect |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 10)) |>
  ggplot(aes(
    x = Scenario,
    y = Fishing_induced_M_cann,
    fill = factor(Year))) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7) +
  facet_wrap(~ Period, nrow = 1) +
  labs(
    x = "Fishing scenario",
    y = "Change in cannibalism mortality relative to control (year^-1)",
    fill = "Projection year") +
  theme_bw() +
  theme(legend.position = "bottom")

fishing_cannibalism_plot


# PLOT 9. Mortality versus SSB response ------------------------

mortality_SSB_plot <- mortality_SSB |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 10)) |>
  ggplot(aes(
    x = Fishing_induced_M,
    y = SSB_response_difference,
    colour = Scenario,
    shape = factor(Year))) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 3) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Fishing-induced natural mortality difference (year^-1)",
    y = "Difference in SSB response (percentage points)",
    colour = "Fishing scenario",
    shape = "Projection year") +
  theme_bw() +
  theme(legend.position = "bottom")

mortality_SSB_plot


# PLOT 10. Mortality versus yield response ------------------------

mortality_yield_plot <- mortality_SSB |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 10)) |>
  ggplot(aes(
    x = Fishing_induced_M,
    y = Yield_response_difference,
    colour = Scenario,
    shape = factor(Year))) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 3) +
  facet_wrap(~ Period, nrow = 1) +
  scale_colour_manual(values = scenario_colours) +
  labs(
    x = "Fishing-induced natural mortality difference (year^-1)",
    y = "Difference in yield response (percentage points)",
    colour = "Fishing scenario",
    shape = "Projection year") +
  theme_bw() +
  theme(legend.position = "bottom")

mortality_yield_plot


# Summary matrices ------------------------

mortality_matrix <- mortality_changes |>
  mutate(
    Model = paste(Period, Scenario, Year, sep = " | ")) |>
  select(
    Model,
    M_natural_base,
    M_natural_can,
    Delta_M_natural,
    M_cann_can,
    M_cann_change,
    Cannibalism_fraction_pct,
    Fishing_induced_M,
    Fishing_induced_M_cann) |>
  tibble::column_to_rownames("Model") |>
  as.matrix()

mortality_SSB_matrix <- mortality_SSB |>
  filter(
    Scenario %in% c("F_lower", "F_msy", "F_upper"),
    Year %in% c(2, 3)) |>
  mutate(
    Model = paste(Period, Scenario, Year, sep = " | ")) |>
  select(
    Model,
    Fishing_induced_M,
    Fishing_induced_M_cann,
    SSB_difference_pct,
    Yield_difference_pct,
    SSB_response_difference,
    Yield_response_difference) |>
  tibble::column_to_rownames("Model") |>
  as.matrix()

round(mortality_matrix, 4)
round(mortality_SSB_matrix, 4)



# Save results ------------------------

save.image('output/canmods_results.RData')






