preference_parameters <- list(
  w1 = 35,
  w2 = 270,
  k2 = 8,
  adult_ratio = 0.5
)

cannibalism_results <- set_cannibalism(
  model = i_hkm,
  interaction = 0.05,
  predator = "Hake",
  predator_weight_min = 35,
  predator_weight_max = Inf,
  preference_fun = cannibalism_preference,
  preference_args = preference_parameters,
  n_starts = 5,
  maxit = 300
)

i_hkm_cannibal <- cannibalism_results$fit

weights <- as.numeric(mizer::w(i_hkm_cannibal))

diet <- mizer::getDiet(
  i_hkm_cannibal,
  proportion = TRUE
)

cannibalism_by_size <- tibble::tibble(
  weight = weights,
  cannibalism = as.numeric(diet["Hake",,"Hake"]),
  age_group = dplyr::case_when(
    weight < 35 ~ "Age 0",
    weight <= 270 ~ "Age 1",
    TRUE ~ "Older"
  )
)

plotDiet(i_hkm_cannibal)

ggplot(cannibalism_by_size,
       aes(x = weight, y = cannibalism)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = c(0.05, 0.10),
             linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = c(35, 270),
             linetype = "dotted", colour = "grey50") +
  scale_x_log10() +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(
    x = "Hake weight (g)",
    y = "Cannibalism proportion"
  ) +
  theme_bw()

cannibalism_summary <- cannibalism_by_size |>
  mutate(
    abundance = as.numeric(i_hkm_cannibal@initial_n["Hake",]) *
      as.numeric(mizer::dw(i_hkm_cannibal))
  ) |>
  group_by(age_group) |>
  summarise(
    cannibalism = weighted.mean(
      cannibalism,
      abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

cannibalism_summary
