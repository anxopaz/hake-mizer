# load -----------------------------------

rm(list = ls())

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

load("hke_cannibal.RData")


# targets --------------------------------

i_pcan <- full_diet |>
  filter( Year %in% i_avy, Prey == "Hake") |>
  summarise( Percentage = mean( Percentage, na.rm = TRUE)) |>
  pull( Percentage)

if ( length(i_pcan) != 1L || !is.finite(i_pcan)) { stop( "`i_pcan` could not be calculated.")}

if ( i_pcan > 1 && i_pcan <= 100) { i_pcan <- i_pcan / 100}

if ( i_pcan <= 0 || i_pcan >= 1) { stop( "`i_pcan` must be strictly between 0 and 1.")}



# Fit cannibalism --------------------

source( 'scripts/Single_Interaction.R')

results <- set_cannibalism( model = i_hkm0, interaction = i_pcan)

i_hkm_cannibal <- results$fit

results$diagnostics$validation
results$diagnostics$parameters
results$diagnostics$summary
results$diagnostics$quality_checks


# abundance spectrum ---------------------

spectrum_comparison <- bind_rows(
  tibble::tibble(
    weight = mizer::w(i_hkm0),
    abundance_density = as.numeric(i_hkm0@initial_n["Hake",]),
    model = "Base"),
  tibble::tibble(
    weight = mizer::w(i_hkm_cannibal),
    abundance_density = as.numeric(i_hkm_cannibal@initial_n["Hake",]),
    model = "Cannibalism calibrated")
)

abundance_spectrum_plot <- ggplot( spectrum_comparison,
                                   aes( x = weight, y = abundance_density, colour = model)) +
  geom_line( linewidth = 0.8) +
  scale_x_log10() +
  scale_y_log10() +
  labs( x = "Individual weight (g)", y = "Abundance density", colour = NULL) +
  theme_bw()

abundance_spectrum_plot


# cannibalism at size --------------------

final_diet <- mizer::getDiet( i_hkm_cannibal, proportion = TRUE)

cannibalism_at_size <- tibble::tibble(
  weight = mizer::w(i_hkm_cannibal),
  bin_width = mizer::dw(i_hkm_cannibal),
  cannibalism = as.numeric( final_diet["Hake", , "Hake", drop = TRUE]),
  abundance_density = as.numeric(i_hkm_cannibal@initial_n["Hake",])
) |>
  mutate( abundance = abundance_density * bin_width,
          included_in_diet_metric = weight >= get_default_predator_weight(i_hkm0))

cannibalism_plot <- ggplot( cannibalism_at_size,
                            aes( x = weight, y = cannibalism,
                                 colour = included_in_diet_metric)) +
  geom_line( linewidth = 0.8) +
  geom_hline( yintercept = unname(i_pcan), linetype = 2) +
  scale_x_log10() +
  scale_colour_manual( values = c( "FALSE" = "grey60", "TRUE" = "#B2182B")) +
  labs( x = "Predator individual weight (g)",
        y = "Proportion of hake in diet", colour = "Included in diet metric") +
  theme_bw()

cannibalism_plot



# cannibalism at size --------------------

final_diet <- mizer::getDiet( i_hkm_cannibal, proportion = TRUE)

cannibalism_at_size <- tibble::tibble(
  weight = mizer::w(i_hkm_cannibal),
  bin_width = mizer::dw(i_hkm_cannibal),
  cannibalism = as.numeric( final_diet["Hake", , "Hake", drop = TRUE]),
  abundance_density = as.numeric(i_hkm_cannibal@initial_n["Hake",])) |>
  mutate( abundance = abundance_density * bin_width,
          included_in_diet_metric = weight >= predator_weight_min &
            weight <= predator_weight_max)

cannibalism_at_size2 <- subset(cannibalism_at_size, weight>10)

cannibalism_at_size2$cannibalism_abundance <- cannibalism_at_size2$cannibalism *
  cannibalism_at_size2$abundance

cannibalism_at_size2$cannibalism_abundance <- cannibalism_at_size2$cannibalism_abundance /
  sum(cannibalism_at_size2$cannibalism_abundance)


cannibalism_plot <- ggplot( cannibalism_at_size2, aes( x = weight, y = cannibalism)) +
  geom_line( linewidth = 0.8) +
  geom_hline( yintercept = unname(targets["cannibalism"]), linetype = 2) +
  # geom_vline( xintercept = predator_weight_min, linetype = 3) +
  scale_x_log10( limits = c(10,9000)) + 
  # scale_colour_manual( values = c( "FALSE" = "grey60", "TRUE" = "#B2182B")) +
  labs( x = "Predator individual weight (g)", y = "Hake abundance in diet") +
  theme_bw()

cannibalism_plot


yieldf <- plotYieldVsF(i_hkm0, species = 'Hake', F_range = seq(0.5, 3, 0.02)); yieldf
MSY_nocan <- max(yieldf$data$yield)/1e6
Emsy_nocan <- yieldf$data$F[which.max(yieldf$data$yield)]
Fmsy_nocan <- sum(Emsy_nocan*i_hkm0@gear_params$catchability*
  (i_hkm0@gear_params$yield_observed/sum(i_hkm0@gear_params$yield_observed)))

yieldf2 <- plotYieldVsF(i_hkm_cannibal, species = 'Hake', F_range = seq(0.5, 3, 0.02)); yieldf2
MSY_can <- max(yieldf2$data$yield)/1e6
Emsy_can <- yieldf2$data$F[which.max(yieldf2$data$yield)]
Fmsy_can <- sum(Emsy_can*i_hkm_cannibal@gear_params$catchability*
  (i_hkm_cannibal@gear_params$yield_observed/sum(i_hkm_cannibal@gear_params$yield_observed)))


matrix( c(MSY_nocan, Fmsy_nocan, MSY_can, Fmsy_can), 2, 2, byrow = T, dimnames = list(
  c('Model without cannibalism', 'Model with cannibalism'), c('MSY', 'Fmsy')))


save.image( 'cannibalmodeldata.RData')


hakediet <- plotDiet(i_hkm_cannibal, species = 'Hake'); hakediet
hakediet + ylim(0,0.25) + scale_x_log10(limits = c(60,2500))
