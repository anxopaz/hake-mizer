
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

save.image( 'paper.RData')



# Loop -------------------------


beg_y <- c( 1998, 2008, 2018)
end_y <- c( 2002, 2012, 2022)

ydf <- cbind( beg_y, end_y) 


msm_mods <- hke_mods <- osp_mods <- can_mods <- can_mods_full <- list()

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
  
  i_hkm <- hake_model
  
  
  ### Cannibal hake model ----------------------
  
  i_pcan <- as.numeric( full_diet |> filter( Year %in% i_avy, Prey == "Hake") |>
    summarise( Percentage = mean( Percentage, na.rm = TRUE)))
  
  i_hkm0 <- i_hkm |>
    setFeedingLevels( f = 0.6, f_c = 0.2) |>
    alignResource( w_pp_cutoff = 1) |>
    setResourceInteraction( resource_dynamics = "resource_semichemostat") |>
    setBevertonHolt( reproduction_level = 0.5)
  
  i_hkmc <- set_cannibalism( model = i_hkm, interaction = i_pcan)
  
  # i_hkmc <- i_hkm
  # 
  # i_pcan <- as.numeric( full_diet |> filter( Year %in% i_avy, Prey == "Hake") |>
  #   summarise( Percentage = mean( Percentage, na.rm = TRUE)))
  # 
  # i_hkmc <- i_hkmc |> setFeedingLevels( f = 0.6, f_c = 0.2)
  # 
  # interaction_mat <- i_hkmc@interaction
  # interaction_mat[] <- i_pcan
  # 
  # i_hkmc <- i_hkmc |> setNotUniformInteraction( interaction_mat = interaction_mat) |>
  #    force_diet( species = 'Hake', proportion = i_pcan)
  # 
  # plotDiet( i_hkmc, species = 'Hake', xlim = c(1,NA))
  # 
  # i_hkmc <- i_hkmc |> alignResource( w_pp_cutoff = 1) |> 
  #   setResourceInteraction( resource_dynamics = "resource_semichemostat") |>
  #   setBevertonHolt( reproduction_level = 0.5)
  # 
  # i_hkm0 <- i_hkm |> 
  #   setFeedingLevels( f = 0.6, f_c = 0.2) |> 
  #   alignResource( w_pp_cutoff = 1) |> 
  #   setResourceInteraction( resource_dynamics = "resource_semichemostat") |>
  #   setBevertonHolt( reproduction_level = 0.5)
  # 
  # plotSpectra2( i_hkm0, i_hkmc, name1 = 'Without cannibalism', name2 = 'With cannibalism')
  # getBiomass(i_hkm0) *1e-6; getBiomass(i_hkmc) *1e-6
  # getSSB(i_hkm0) *1e-6; getSSB(i_hkmc) *1e-6
  # getYield(i_hkm0) *1e-6; getYield(i_hkmc) *1e-6
  # 
  # yieldf <- plotYieldVsF(i_hkm0, species = 'Hake', F_range = seq(0, 3, 0.05)); yieldf
  # max(yieldf$data$yield); yieldf$data$F[which.max(yieldf$data$yield)]
  # 
  # yieldf2 <- plotYieldVsF(i_hkmc, species = 'Hake', F_range = seq(0, 3, 0.05)); yieldf2
  # max(yieldf2$data$yield); yieldf2$data$F[which.max(yieldf2$data$yield)]
  
  
  
  ## Other spp -------------------
  
  pars <- tibble( spp_pars); pars
  
  spp <- pars$red
  
  i_ssb <- full_ssb_df |> filter( species %in% preys, Year %in% i_avy) |>
    summarise( SSB = mean( SSB, na.rm = TRUE), .by = species)
    
  i_lfd <- full_lfd_spp[ which( names(full_lfd_spp) %in% preys)]
  
  i_lfd <- purrr::imap( i_lfd, \(lfd, stock_name) {
      l_max <- pars |> filter(red == stock_name) |> pull(l_max)
      lfd |> 
        # filter( year %in% i_avy, fleet == "Commercial") |>
        filter( year %in% i_avy) |>
        summarise( number = mean(number, na.rm = TRUE), .by = c(fleet, length, weight, spp)) |>
        mutate( catch = number, dl = 1, species = spp, gear = fleet,
          length = pmin(length, floor(l_max)) - 1) |>
        select(length, catch, dl, species, gear) |>
        summarise( catch = sum(catch), .by = c(length, dl, species, gear))
  })
  
  i_catch <- full_catch_df |> filter( species %in% preys, Year %in% i_avy) |>
    summarise( catch = mean( catch, na.rm = TRUE), .by = species)
  
  spp_mods <- catch_mods <- plots_mods <- list()
  
  for(i in 1:length(spp)){
    
    iname <- spp[i]
    ipars <- pars |> filter( red == iname)
    icom <- ipars$common
    
    issb <- i_ssb |> filter( species == iname) |> mutate( SSB = 1e6 * SSB)
    
    ilfd <- i_lfd[[iname]]
    
    gear_names <- unique( ilfd$gear)
    
    yobs <- i_catch$catch[ which( i_catch$species == iname)] *1e6
    
    igp <- data.frame(
      gear = gear_names,
      species = icom,
      sel_func = 'double_sigmoid_length',
      l50 = ipars$l_mat,
      l25 = ipars$l_mat*0.8,
      l50_right = ipars$l_mat*1.05,
      l25_right = ipars$l_mat*1.2,
      yield_observed = yobs,
      catchability = 1)
    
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
    
    if( imodel@species_params$m > 1){
      imodel <- suppressWarnings( matchCatch( imodel0, catch = icatch))}
    
    spp_mods[[iname]] <- imodel
    catch_mods[[iname]] <- icatch
    plots_mods[[iname]] <- plotYieldVsSize(imodel, x_var = "Length",
      catch = icatch |> group_by(length, dl, species) |>
      summarise(catch = sum(catch, na.rm = TRUE), .groups = "drop"))
    
    print( data.frame( m = spp_mods[[iname]]@species_params$m,
                       erepro = spp_mods[[iname]]@species_params$erepro,
                       mu_mat = spp_mods[[iname]]@species_params$mu_mat))
    
    cat(paste0('erepro for a reproduction_level=0.5: ',round( setBevertonHolt(imodel, reproduction_level = 0.5)@species_params$erepro,4)))
    cat('\n')
    
    print(plots_mods[[iname]])
    print(plotSpectra(imodel))
    
  }
  
  cat('\n','Differences in SSB and Yield:','\n')
  
  for(i in spp){
    print( data.frame( SSB = getSSB(spp_mods[[i]])/1e6 / i_ssb$SSB[which(i_ssb$species==i)],
                       Yield = getYield(spp_mods[[i]])/1e6 / i_catch$catch[which(i_catch$species==i)],
                       SSBvsY = (getYield(spp_mods[[i]])/getSSB(spp_mods[[i]])) /
                         (i_catch$catch[which(i_catch$species==i)]/ i_ssb$SSB[which(i_ssb$species==i)])))
  }
  
  cat('\n')
  
  i_otm <- spp_mods
  
  
  ## Multi-Species Model -----------
  
  i_ttc <- allcatch <- c( list( Hake = i_hake_catch), catch_mods)
  allmods <- c( Hake = hake_model, spp_mods)
  
  catchdf <- bind_rows( allcatch)
  
  msm <- mizerEcopath::bindParams( allmods)
  
  msm@linecolour[1:4] <- NS_params@linecolour[1:4]
  
  plotSpectra( msm, wlim = c(1,NA), ylim = c(8000, NA))
  
  sp <- msm@species_params
  
  load( "data/kernel_params.RData")
  
  kernel_pars <- kernel_pars |> arrange( match(species, sp$species))
  
  for (col in colnames(kernel_pars)[-1]) { sp[[col]] <- kernel_pars[[col]]}
  sp[which(sp$species=='Hake'), 'pred_kernel_type'] <- 'lognormal'  # comment for using celtic values
  
  msm@species_params <- sp
  
  msm <- msm |> setPredKernel() |> setFeedingLevels( f = 0.6, f_c = 0.2)
  
  
  bio_rel <- getBiomass(msm)/getBiomass(msm)["Hake"]
  
  i_diet <- full_diet |> filter( Year %in% i_avy, Prey %in% msm@species_params$species) |>
    summarise( Percentage = mean( Percentage, na.rm = TRUE), .by = Prey) |>
    arrange( match( Prey, msm@species_params$species)) |>
    mutate( Bio_rel = bio_rel) |>
    mutate( Interaction = Percentage/Bio_rel) |>
    mutate( Interaction = Interaction/sum(Interaction))
  
  interaction_mat <- matrix( 1e-12, length(bio_rel), length(bio_rel),
                             dimnames = list(names(bio_rel), names(bio_rel)))
  
  for(i in names(bio_rel)){
    if(i %in% i_diet$Prey){ interaction_mat["Hake",i] <- i_diet$Interaction[i_diet$Prey==i]}
  }
  
  pelagics <- c("Anchovy", "Pilchard", "Blue whiting")
  demersals <- c("Hake")
  
  msm <- msm |> setNotUniformInteraction( interaction_mat = interaction_mat) |>
    force_diet_stable( species = demersals, proportion = sum(i_diet$Percentage))
  
  plotDiet(msm, species = 'Hake', xlim = c(1,NA)) + xlim(c(1,2500))
  
  msm <- msm |> alignResource( w_pp_cutoff = 1) |> 
    setResourceInteraction( resource_dynamics = "resource_semichemostat") |>
    setBevertonHolt( reproduction_level = 0.5)
  
  i_msm <- msm
  
  print( plotSpectra( i_msm))
 
  msm_mods[[i_nme]] <- i_msm 
  hke_mods[[i_nme]] <- i_hkm
  osp_mods[[i_nme]] <- i_otm
  can_mods[[i_nme]] <- i_hkmc$fit
  can_mods_full[[i_nme]] <- i_hkmc
  
  cat('\n','\n')
   
}

# End of loop --------------------

save.image('allmods.RData')


























# Projections ------------------------

eff0 <- msm@initial_effort

tmax <- 15
tmax_msy <- 30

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

basedf <- getCommunitySlope( mizer_sims[[1]], biomass = T, min_w = 10, max_w = 1e6)[1,]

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

hakediet <- plotDiet(msm, species = 'Hake'); hakediet
ggsave( paste0( outdir, "diet_msm.png"), plot = hakediet, width = 10, height = 8, units = "in", dpi = 1200)

hakedietzoom <- hakediet + xlim(c(0.01,2500)) + theme_bw() ; hakedietzoom
ggsave( paste0( outdir, "diet_msm_zoom.png"), plot = hakedietzoom, width = 6, height = 4, units = "in", dpi = 1200)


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

