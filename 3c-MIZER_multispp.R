
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~   Multi-species model  ~~~~~~~~~~~~~~ #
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
library(mizerEcopath)
library(TMB)
library(rlang)

source( './scripts/aux_functions.R')
# source('./allometric/new_funs.R')

load( './output/hake_model.RData')
load( './output/other_spp.RData')


# Species parameters -----------

for(i in 1:length(spp_mods)) print(getBiomass(spp_mods[[i]], use_cutoff = TRUE)/spp_mods[[i]]@species_params$biomass_observed)
getBiomass(hake_model, use_cutoff = TRUE)/hake_model@species_params$biomass_observed


# Bind species in MS model -----------

allcatch <- c( list( Hake = hake_catch), catch_mods[-c(8:9)])
allmods <- c( Hake = hake_model, spp_mods[-c(8:9)])

catchdf <- bind_rows( allcatch) 

save( allmods, allcatch, catchdf, file='./input/mods.RData')

msm <- mizerEcopath::bindParams( allmods)

msm@linecolour[1:8] <- NS_params@linecolour[1:8]

plotSpectra( msm)

sim <- project(msm, t_max = 10)
plotBiomass(sim)


## Predation ---------------------

# Taking predation kernel parameters from the Celtic Sea model for all species
# except Anchovy and Sardine that are determined from Mariella's data
# and Hake from own data

sp <- msm@species_params

celpars <- mizerEcopath::celtic_params@species_params

anc_sar_kerpars <- 
  readRDS("data/anchovy_sardine_kernel_params.rds")

trcols <- c("pred_kernel_type", "kernel_exp", "kernel_l_l", "kernel_u_l", "kernel_l_r", "kernel_u_r")

for (col in trcols) {if (!col %in% names(sp)) { sp[[col]] <- NA}}

for (i in seq_len(nrow(sp))) {
  sp_name <- sp$species[i]
  if (sp_name %in% celpars$species) {
    row_cel <- celpars[celpars$species == sp_name, trcols]
    sp[i, trcols] <- row_cel
  }
}

sp[sp$species == "Four-spot megrim", trcols] <- sp[sp$species == "Megrim", trcols]

sp[which(sp$species=='Hake'), 'pred_kernel_type'] <- 'lognormal'  # comment for using celtic values

anc_sar_kerpars$pred_kernel_type <- anc_sar_kerpars$kernel_type
sp[c('Anchovy','Pilchard'),trcols] <- anc_sar_kerpars[,trcols]

msm@species_params <- sp
msm <- setPredKernel(msm)


## Feeding Levels --------------

msm <- setFeedingLevels(msm, f = 0.6, f_c = 0.2)

sim <- project(msm, t_max = 10)
plotBiomass(sim)


## Interaction -------------

preint <- msm

load( 'data/Diet.RData')
load('./input/Bio_Pars_spp.RData')

spp_pars

diet <- diet_tp$aver_y; diet
abs_bio <- getBiomass(msm,max_w=1000)
getBiomass(msm)/getBiomass(msm)['Hake']

bio_rel <- getBiomass(msm)/getBiomass(msm)["Hake"]

diet2 <- diet %>% filter(Prey != "Other") %>%
  mutate( Bio_rel = c( bio_rel["Anchovy"], bio_rel["Hake"], bio_rel["Blue whiting"],
      bio_rel["Four-spot megrim"]*50 + bio_rel["Megrim"]*50,
      bio_rel["Pilchard"], bio_rel["Mackerel"], bio_rel["Horse mackerel"]),
    Interaction = Percentage/Bio_rel)

diet2$Interaction <- diet2$Interaction/sum(diet2$Interaction)

interaction_mat <- matrix( 1e-12, length(bio_rel), length(bio_rel), 
  dimnames = list(names(bio_rel), names(bio_rel)))

for(i in names(bio_rel)){
  if(i %in% diet2$Prey){ interaction_mat["Hake",i] <- diet2$Interaction[diet2$Prey==i]}
}

p_ost <- diet2$Interaction[diet2$Prey=="Osteichthyes"]
b_tot <- bio_rel["Four-spot megrim"] + bio_rel["Megrim"]

interaction_mat["Hake","Four-spot megrim"] <- p_ost*bio_rel["Four-spot megrim"]/b_tot
interaction_mat["Hake","Megrim"] <- p_ost*bio_rel["Megrim"]/b_tot

pelagics <- c("Anchovy", "Pilchard", "Mackerel", "Horse mackerel", "Blue whiting")
demersals <- c("Hake", "Four-spot megrim", "Megrim")


# nsp <- nrow(species_params(msm))
# sps <- msm@species_params$species
# interaction_mat <- matrix( 0.001, nsp, nsp, dimnames = list(sps, sps))
# 
# for(i in sps){
#   if(i %in% c('Megrim', 'Four-spot megrim')) interaction_mat[i,] <- 0.8
#   if(i == 'Hake') interaction_mat[i,] <- 1
# }

interaction_mat

# interaction_mat['Hake',] <- 1

msm <- setNotUniformInteraction( msm, interaction_mat = interaction_mat)
# msm <- setUniformInteraction( msm)

int <- interaction_matrix(msm); int 

plotDiet(msm) 
plotDeath(msm) 
plotBiomass( project(msm, t_max=10))

# msm <- preint



## Copilot --------------

# msm <- preint

# 1. Partimos del modelo base generado con tu función (por ejemplo, msm)
# Asegúrate de que 'msm' se haya creado con tu matriz original de 1s y 0.8s
msm_final <- msm 

# 2. Localizamos la columna exacta para el pez de 1 kg (1000 gramos) o para el máximo de dieta
w_mesh <- w(msm_final)
idx_1kg <- which.min(abs(w_mesh - 1000))

idx_wmax <- max( which( w_mesh <= 
  msm@species_params$w_max[which(msm@species_params$species=='Hake')]))

idx_max_dieta <- which.min(getDiet(msm)['Hake',1:idx_wmax,'External'])

# peso_detectado <- w_mesh[idx_1kg]
peso_detectado <- w_mesh[idx_max_dieta]
message(paste("Inyectando calibración para el tamaño:", round(peso_detectado, 2), "g"))

# 3. Extraemos las tasas actuales de encuentro para la Merluza
# Desactivamos momentáneamente lo externo para medir el encuentro interno real
temp_params <- msm_final
temp_params@ext_encounter[] <- 0
enc_interno_actual <- getEncounter(temp_params)["Hake", ]
enc_externo_actual <- msm_final@ext_encounter["Hake", ]

# Guardamos el encuentro TOTAL original (que es el que mantiene el crecimiento intacto)
enc_total_original <- enc_interno_actual + enc_externo_actual

# 4. Forzamos los nuevos valores OBJETIVO para el tamaño de 1 kg:
# Queremos: Interno = 80% del Total original, Externo = 20% del Total original
enc_interno_objetivo <- 0.80 * enc_total_original[idx_max_dieta]
enc_externo_objetivo <- 0.20 * enc_total_original[idx_max_dieta]

# 5. Calculamos el multiplicador que necesitamos aplicar a la capacidad de búsqueda (gamma)
# de la Merluza para pasar del encuentro interno actual al objetivo en ese tamaño
multiplicador_gamma <- enc_interno_objetivo / enc_interno_actual[idx_max_dieta]

# 6. Escalamos el encuentro interno de la merluza para TODOS sus tamaños usando ese factor
# (Multiplicar gamma escala el encuentro interno de forma idéntica)
msm_final@species_params$gamma[msm_final@species_params$species == "Hake"] <- 
  msm_final@species_params$gamma[msm_final@species_params$species == "Hake"] * multiplicador_gamma

msm_final@search_vol["Hake", ] <- msm_final@search_vol["Hake", ] * multiplicador_gamma

# 7. Volvemos a calcular el nuevo encuentro interno con la gamma modificada
temp_params2 <- msm_final
temp_params2@ext_encounter[] <- 0
enc_interno_nuevo <- getEncounter(temp_params2)["Hake", ]

# 8. PASO CRÍTICO PARA EL STEADY STATE:
# Ajustamos el encuentro externo restando el nuevo encuentro interno al total original.
# Así garantizamos que el pez sigue encontrando exactamente la misma energía que antes.
nuevo_ext_encounter <- enc_total_original - enc_interno_nuevo

# Si en algún tamaño el encuentro interno supera al original, evitamos valores negativos
nuevo_ext_encounter[nuevo_ext_encounter < 0] <- 0

# Inyectamos el nuevo encuentro externo en el modelo
msm_final@ext_encounter["Hake", ] <- nuevo_ext_encounter

dieta_test <- getDiet(msm_final)["Hake", idx_max_dieta, ]
proporciones <- dieta_test / sum(dieta_test)

print("--- PORCENTAJES EN EL ESTÓMAGO DE LA MERLUZA DE MÁX DIETA ---")
print(round(proporciones, 4))

interno_total <- sum(proporciones[names(proporciones) != "External"])
print(paste("Porcentaje Interno Total (Otras especies):", round(interno_total * 100, 2), "%"))
print(paste("Porcentaje Externo (External):", round(proporciones["External"] * 100, 2), "%"))

# Verificamos que el modelo sigue siendo estable en el tiempo
plotBiomass(project(msm_final, t_max = 10))

plotDiet(msm_final)


model <- msm

force_diet <- function( model, species = NULL, proportion = 0.8){

  msm_final <- model
  
  # Allocate the required weights
  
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
  
  # Get encounter deactivating ext_encounter
  temp_params <- msm_final
  temp_params@ext_encounter[] <- 0
  
  if(length(proportion) == 1){ proportion <- rep(proportion, length(species))}
  names(proportion) <- species
  
  for(i in species){
    
    # Get internal and external encounter by spp
    internal_enc <- getEncounter(temp_params)[i,]
    external_enc <- msm_final@ext_encounter[i,]
    
    # Get total encounter (keeps growth)
    total_enc <- internal_enc + external_enc
    
    # Forcing diet to be the wished proportion
    internal_enc_obj <- proportion[i] * total_enc[idx_spp[[i]]]
    external_enc_obj <- (1-proportion[i]) * total_enc[idx_spp[[i]]]
    
    # Get the multiplier which will be applied to search rate (gamma)
    multiplier <- internal_enc_obj / internal_enc[idx_spp[[i]]]
    
    # Scale internal encounter for all weights using this factor
    msm_final@species_params$gamma[msm_final@species_params$species == i] <- 
      msm_final@species_params$gamma[msm_final@species_params$species == i] * multiplier
    
    msm_final@search_vol[i, ] <- msm_final@search_vol[i, ] * multiplier
    
    # Rescale new internal encounter with new gamma
    temp_params2 <- msm_final
    temp_params2@ext_encounter[] <- 0
    internal_enc_new <- getEncounter(temp_params2)[i, ]
    
    # Adjust external encounter substracting internal encounter
    external_enc_new <- total_enc - internal_enc_new
    
    # No negative values
    external_enc_new[external_enc_new < 0] <- 0
    
    # Save new encounter in the model
    msm_final@ext_encounter[i, ] <- external_enc_new
    
    # Check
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


forced_msm1 <- force_diet( msm, species = 'Hake', proportion = 0.8)
plotBiomass(project(forced_msm1, t_max = 10))
plotDiet(forced_msm1)

forced_msm2 <- force_diet( msm, species= c('Hake', 'Megrim'), proportion = 0.8)
plotBiomass(project(forced_msm2, t_max = 10))
plotDiet(forced_msm2)

forced_msm3 <- force_diet( msm, proportion = 0.8)
plotBiomass(project(forced_msm3, t_max = 10))
plotDiet(forced_msm3)


force_diet_stable <- function(model, species = NULL, proportion = 0.8){
  
  # 1. Aplicamos tu lógica original de reescala de gamma y ext_encounter
  msm_final <- force_diet(model, species = species, proportion = proportion)
  
  message("Recalibrando el estado estacionario del ecosistema (steady state)...")
  
  # 2. Corrección del argumento preserve:
  # Usamos "reproduction_level" para que mizer ajuste las abundancias y tasas de 
  # mortalidad manteniendo la presión reproductiva basal.
  msm_final <- steady(msm_final, preserve = "reproduction_level", t_max = 100, tol = 1e-2)
  
  return(msm_final)
}


# Aplicamos la función a todo el ecosistema
forced_msm <- force_diet_stable(msm, proportion = 0.8)

# Verificamos si tras la calibración automática el modelo es plano en el tiempo
sim_calibrado <- project(forced_msm, t_max = 20)
plotBiomass(sim_calibrado)
plotDiet(forced_msm)


# Seleccionamos solo los depredadores demersales
depredadores <- c("Hake", "Megrim", "Four-spot megrim")

# Forzamos la dieta SOLO para ellos y estabilizamos
forced_msm <- force_diet_stable(msm, species = depredadores, proportion = 0.8)

# Comprobamos si ahora se mantiene el equilibrio y la dieta
plotBiomass(project(forced_msm, t_max = 15))
plotDiet(forced_msm)



## Resource ------------

msm <- alignResource(msm, w_pp_cutoff = 1)
msm <- setResourceInteraction(msm, "resource_semichemostat")

resource_level(msm)
plotSpectra(msm)

sim <- project(msm, t_max = 10)
plotBiomass(sim)


msm <- setBevertonHolt(msm, reproduction_level = 0.5)

sim <- project(msm, t_max = 10)
plotBiomass(sim)



# Projections ------------------------

msm <- forced_msm

eff0 <- msm@initial_effort

simeff <- eff0 * 0.8
sim08 <- project( msm, effort = simeff, t_max = 50)
plotBiomass(sim08)

simeff <- eff0 * 1.5
sim15 <- project( msm, effort = simeff, t_max = 50)
plotBiomass(sim15)

simeff <- eff0
simeff[1] <- simeff[1] * 1.5
sim15_2 <- project( msm, effort = simeff, t_max = 50)
plotBiomass(sim15_2)



# Indicators -------------

pelagics <- msm@species_params$species[ 
  -which( msm@species_params$species %in% demersals)]

y08 <- getYield(sim08)
y08[50,]/y08[2,]
sum(y08[50,demersals])/sum(y08[2,demersals])
sum(y08[50,pelagics])/sum(y08[2,pelagics])
(sum(y08[50,demersals])/sum(y08[50,pelagics]))/(sum(y08[2,demersals])/sum(y08[2,pelagics]))

y15 <- getYield(sim15)
y15[50,]/y15[2,]

y15_2 <- getYield(sim15_2)
y15_2[50,]/y15_2[2,]

y08[ 50, demersals]


b08 <- getBiomass(sim08)
b08[50,]/b08[2,]

b15 <- getBiomass(sim15)
b15[50,]/b15[2,]

b15_2 <- getBiomass(sim15_2)
b15_2[50,]/b15_2[2,]



