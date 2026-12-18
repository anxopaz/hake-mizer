
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~   Other spp Catch    ~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

rm(list=ls())


# Packages -------------

library(dplyr)
library(ggplot2)
library(plotly)
library(patchwork)
library(reshape)
library(sm)
library(mizer)
library(mizerExperimental)
library(tidyr)

source( './scripts/aux_functions.R')

plotdir <- c( './data/plots/catch/')
dir.create( path = plotdir, showWarnings = TRUE, recursive = TRUE)


# Years for average -------------

aver_y <- 2015:2023


# Pars -----------------------

load( './input/Bio_Pars_otherspp.RData')


## LFD ----------------------

surveys_LFD_dir  <- './data/Catch/Other/Demersales/length/'
commercial_LFD_dir  <- './data/Catch/Other/Commercial/'

LFD_list_spp_sur <- LFD_list_spp_com <- LFD_long_spp <- LFD_long_spp_sur <- LFD_long_spp_com <- list()

LFD_spp <- LFDc_spp <- LFDs_spp <- full_lfd_spp <- full_lfds_spp <- list()

for (i in 1:nrow(spp_pars)) {
  
  spp <- spp_pars$red[i]
  
  if(!spp %in% c('Lop_bude','Lop_pisc')){ 
    
    dat <- read.csv(paste0(surveys_LFD_dir,'DatTalCatch',spp,'.csv'), row.names = 1, check.names = FALSE)
    
    dat <- dat |> as.data.frame() |> mutate(length = as.numeric(rownames(dat)))
    
    year_cols <- setdiff(names(dat), "length")
    year_num  <- N_to_year(year_cols)
    
    dat <- dat |> select(length, all_of(year_cols))
    
    names(dat) <- c("length", sort(year_num))
    
    LFD_list_spp_sur[[spp]] <- dat
    
    LFD_long_spp_sur[[spp]] <- dat %>% pivot_longer( -length, names_to  = "year", values_to = "value") %>%
      mutate( year = as.integer(year), spp  = spp, fleet = 'Survey') %>% arrange(spp, year, length)
    
  }
  
  com <- readxl::read_xlsx( paste0(commercial_LFD_dir,spp,'.xlsx'), sheet = 2)
  
  com <- com %>%
    filter(grepl("8\\.c|9\\.a", `Fishing Area`)) %>%
    mutate( Lenght = case_when( UnitAgeOrLenght == "mm" ~ AgeLenght / 10,
                                UnitAgeOrLenght == "cm" ~ AgeLenght, TRUE ~ NA_real_)) %>%
    mutate(length = floor(Lenght)) %>%
    mutate(value = NumberCaught) %>%
    mutate( year = Year) %>%
    group_by(length, year) %>%
    summarise(value = sum(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = year, values_from = value, values_fill = 0) %>%
    tidyr::complete(length = 1:max(length, na.rm = TRUE)) %>%
    mutate(across(-length, ~replace_na(.x, 0)))
    
  
  LFD_list_spp_com[[spp]] <- com
  
  LFD_long_spp_com[[spp]] <- com %>% pivot_longer( -length, names_to  = "year", values_to = "value") %>%
    mutate( year = as.integer(year), spp  = spp, fleet = 'Commercial') |> arrange(spp, year, length)
  
  LFD_long_spp[[spp]] <- dplyr::bind_rows(LFD_long_spp_com[[spp]],
    if (exists("LFD_long_spp_sur") && spp %in% names(LFD_long_spp_sur)) {LFD_long_spp_sur[[spp]]}) %>%
    arrange(fleet, year, length)
  
  LFDc_spp[[spp]] <- LFD_long_spp[[spp]] %>%
    filter(year %in% aver_y) %>%
    group_by(length, fleet) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = fleet, values_from = value) %>%
    mutate( weight = lwf( length, spp_pars$a[i], spp_pars$b[i])) %>% 
    select(length, weight, everything())
  
  LFD_spp[[spp]] <- LFDc_spp[[spp]] %>%
    pivot_longer( cols = -c(length, weight), names_to = "fleet", values_to = "number") %>%
    filter(!is.na(number)) %>% mutate( spp = spp_pars$common[i], catch = weight * number) %>%
    arrange(fleet, length)
  
  LFDs_spp[[spp]] <- LFD_spp[[spp]] %>%
    group_by(fleet) %>% summarise( catch = sum( catch, na.rm = TRUE), .groups = "drop")
  
  full_lfd_spp[[spp]] <- LFD_long_spp[[spp]] |>
    group_by(year, fleet, length) |>
    summarise( number = sum(value, na.rm = TRUE), .groups = "drop") |>
    mutate(
      weight = lwf(length, spp_pars$a[i], spp_pars$b[i]),
      catch = weight * number,
      spp = spp_pars$common[i]) |>
    select( year, spp, fleet, length, weight, number, catch) |>
    arrange(year, fleet, length)
  
  full_lfds_spp[[spp]] <- full_lfd_spp[[spp]] |>
    group_by(year, spp, fleet) |>
    summarise( catch = sum(catch, na.rm = TRUE), .groups = "drop") |>
    arrange(year, fleet)
  
}


LFD_spp_all <- bind_rows(LFD_spp)

LFD_spp
LFDc_spp
LFDs_spp


### Plot -------------------------------

p <- LFD_spp_all %>% ggplot( aes( x = length, color = spp, linetype = fleet)) + 
  stat_density( aes( weight = number), adjust = 0.2, geom = "line", position = "identity") +
  theme_bw() + scale_x_continuous( n.breaks = 20) + 
  labs(title='Length distribution (N)',y='Density',x='Length (cm)',color='Species', linetype='Fleet')

p


p2 <- LFD_spp_all %>% ggplot( aes( x = length, color = spp, linetype = fleet)) + 
  stat_density( aes( weight = catch), adjust = 0.2, geom = "line", position = "identity") +
  theme_bw() + scale_x_continuous( n.breaks = 20) + 
  labs(title='Length distribution (W)',y='Density',x='Length (cm)',color='Species', linetype='Fleet')

p2


pdf(paste0( plotdir, "LFD_other_spp.pdf"), width = 10, height = 6, onefile = TRUE)
print(p)
dev.off()

pdf(paste0( plotdir, "LFD_W_other_spp.pdf"), width = 10, height = 6, onefile = TRUE)
print(p2)
dev.off()


p_plotly <- plotly::ggplotly(p)
for(i in seq_along(p_plotly$x$data)){ p_plotly$x$data[[i]]$visible <- "legendonly"}
p_plotly

p2_plotly <- plotly::ggplotly(p2)
for(i in seq_along(p2_plotly$x$data)){ p2_plotly$x$data[[i]]$visible <- "legendonly"}
p2_plotly


## Catch -------------------------

catch_dir   <- "./data/Catch/Other/Demersales/catch/"

Catch_spp <- full_catch_spp <- list()

for (i in seq_len(nrow(spp_pars))) {
  
  spp <- spp_pars$red[i]
  spp <- sub("^DatCatch|\\.csv$", "", spp)
  spp <- sub("\\.csv$", "", spp)
  
  # Survey catch -------------------------------------------------
  
  if (!spp %in% c("Lop_bude", "Lop_pisc")) {
    
    survey_catch_year <- read.csv(
      paste0(catch_dir, "DatCatch", spp, ".csv"),
      stringsAsFactors = FALSE
    )[, -1] |>
      mutate(
        year = N_to_year(camp),
        Catch = weight * 1e3
      ) |>
      group_by(year) |>
      summarise(
        Catch = sum(Catch, na.rm = TRUE),
        .groups = "drop"
      ) |>
      mutate(
        Fleet = "Survey",
        spp = spp_pars$common[i]
      ) |>
      select(year, spp, Fleet, Catch)
    
    survey_catch_mean <- survey_catch_year |>
      filter(year %in% aver_y) |>
      summarise(
        Catch = mean(Catch, na.rm = TRUE)
      ) |>
      mutate(
        Fleet = "Survey",
        spp = spp_pars$common[i]
      )
    
  } else {
    survey_catch_year <- NULL
    survey_catch_mean <- NULL
  }
  
  # Commercial catch ---------------------------------------------
  
  commercial_raw <- readxl::read_xlsx(
    paste0(commercial_LFD_dir, spp, ".xlsx"),
    sheet = 1
  )
  
  if ("SumaDeCATON" %in% names(commercial_raw)) {
    commercial_raw <- commercial_raw |>
      mutate(CATON = SumaDeCATON)
  }
  
  commercial_catch_year <- commercial_raw |>
    filter(grepl("8\\.c|9\\.a", `Fishing Area`)) |>
    mutate(
      Catch = case_when(
        `unit CATON` == "t" ~ CATON * 1e3,
        `unit CATON` == "kg" ~ CATON,
        TRUE ~ NA_real_
      )
    ) |>
    group_by(year = Year) |>
    summarise(
      Catch = sum(Catch, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      Fleet = "Commercial",
      spp = spp_pars$common[i]
    ) |>
    select(year, spp, Fleet, Catch)
  
  commercial_catch_mean <- commercial_catch_year |>
    filter(year %in% aver_y) |>
    summarise(
      Catch = mean(Catch, na.rm = TRUE)
    ) |>
    mutate(
      Fleet = "Commercial",
      spp = spp_pars$common[i]
    )
  
  # Store annual and averaged objects ----------------------------
  
  full_catch_spp[[spp]] <- bind_rows(
    survey_catch_year,
    commercial_catch_year
  ) |>
    arrange(year, Fleet)
  
  Catch_spp[[spp]] <- bind_rows(
    survey_catch_mean,
    commercial_catch_mean
  )
}

Catch_spp_all <- bind_rows(Catch_spp)


## Comparison --------------------

load('./input/Bio_Pars_spp.RData')

df_fleet <- purrr::imap_dfr(LFDs_spp, ~{.x %>% mutate(species = .y)})

df_wide <- df_fleet %>% tidyr::pivot_wider( names_from = fleet, values_from = catch) %>%
  mutate( LFD = (Commercial + coalesce(Survey, 0))/1e3) %>% select(species, LFD)

df_fleet2 <- purrr::imap_dfr(Catch_spp, ~{.x %>% mutate(species = .y)})

df_wide2 <- df_fleet2 %>% tidyr::pivot_wider( names_from = Fleet, values_from = Catch) %>%
  mutate( Catch = (Commercial + coalesce(Survey, 0))/1e3) %>% select(species, Catch)

final_df <- df_wide %>% left_join(df_wide2, by = c("species" = "species")) %>%
  left_join(spp_catch_df, by = c("species" = "species")) %>%
  mutate( ICES = catch) %>% select(-catch)

final_df


# Save --------------------

save( Catch_spp, Catch_spp_all, LFD_spp_all, LFD_spp, LFDc_spp, LFDs_spp, aver_y, file = './input/Catch_spp.RData')
save( full_lfds_spp, full_lfd_spp, file = './input/full_spp_catch.RData')
