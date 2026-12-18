## SS MSY ---------------

# cur_eff <- 0.21
# msy_eff <- 0.22
# low_eff <- 0.15
# upp_eff <- 0.31
# 
# diff_eff <- c( ss_msy = msy_eff, ss_low = low_eff, ss_upp = upp_eff)/cur_eff; diff_eff
# 
# 
# cur_c <- 10793*1e6
# msy_c <- 12919*1e6
# low_c <- 9119*1e6
# upp_c <- 17445*1e6
# 
# cmsy <- c( ss_msy = msy_c, ss_low = low_c, ss_upp = upp_c); cmsy/1e6
# diff_c <- cmsy/cur_c; diff_c
# 
# 
# ## One year loop... searching effort that provides MSY (with upper and lower)
# 
# eff_mult <- diff_eff
# y_proj <- cmsy
# mizer_msy_yield <- list()
# 
# for( i in 1:length(diff_eff)){
# 
#   iname <- names(diff_eff)[i]
#   simmeff <- eff0
#   multi <- diff_eff[i]
#   yobj <- cmsy[i]
#   savemult <- NULL
# 
#   simeff[1:(length(eff0)-1)] <- eff0[1:(length(eff0)-1)] * multi
# 
#   sim0 <- project( msm, effort = simeff, t_max = 1)
# 
#   proy <- as.numeric( getYield(sim0)[1,'Hake'])
#   print( names(cmsy)[i])
# 
#   print( paste0( round( multi,3),': ', round(proy/1e6,1)))
# 
#   savemult <- c( savemult, multi)
# 
#   if( proy < yobj){
# 
#     multi <- multi * 1.001
# 
#     while( proy < yobj){
# 
#       simmeff <- eff0
#       simeff[1:(length(eff0)-1)] <- eff0[1:(length(eff0)-1)] * multi
# 
#       sim1 <- project( msm, effort = simeff, t_max = 1)
# 
#       proy <- as.numeric( getYield(sim1)[1,'Hake'])
# 
#       print(paste0( round( multi,3),': ', round(proy/1e6,1)))
# 
#       savemult <- c( savemult, multi)
# 
#       multi <- multi * 1.001
# 
#     }
# 
# 
#   } else {
# 
#     multi <- multi * 0.999
# 
#     while( proy > yobj){
# 
#       simmeff <- eff0
#       simeff[1:(length(eff0)-1)] <- eff0[1:(length(eff0)-1)] * multi
# 
#       sim1 <- project( msm, effort = simeff, t_max = 1)
# 
#       proy <- as.numeric( getYield(sim1)[1,'Hake'])
# 
#       print(paste0( round( multi,3),': ', round(proy/1e6,1)))
# 
#       savemult <- c( savemult, multi)
# 
#       multi <- multi * 0.999
# 
#     }
# 
#   }
# 
#   eff_mult[i] <- (savemult[length(savemult)] + savemult[length(savemult)-1])/ 2
#   y_proj[i] <- proy
#   mizer_msy_yield[[iname]] <- sim1
# 
# }
# 
# 
# ## Check
# y_proj/1e6
# cmsy/1e6
# (y_proj/1e6)/(cmsy/1e6)
# 
# for(i in 1:3){
# 
#   print(getYield(mizer_msy_yield[[i]])[,'Hake'])
#   print(mizer_msy_yield[[i]]@effort)
# 
# }



### Effort ---------------

# mizer_sim <- list()
# 
# eff_mult <- c( eff_mult)
# eff_mult
# 
# y_proj <- c( cmsy)
# y_proj/1e6
# 
# sim_msy <- eff_mult
# 
# for(i in 1:length(eff_mult)){
# 
#   iname <- names(eff_mult)[i]
# 
#   simeff <- eff0
#   simeff[1:(length(eff0)-1)] <- simeff[1:(length(eff0)-1)] * eff_mult[i]
#   mizer_sim[[iname]] <- project( msm, effort = simeff, t_max = tmax)
# 
#   sim_msy[i] <- getYield(mizer_sim[[iname]])[tmax,'Hake']
# 
#   p1 <- plotBiomass(mizer_sim[[iname]])
#   p1 <- p1 + ggtitle( iname)
#   print(p1)
# 
#   p2 <- plotYield(mizer_sim[[iname]])
#   p2 <- p2 + ggtitle( iname)
#   print(p2)
# 
# }
# 
# sim_msy/1e6



### Yield -----------------------

# y_proj/1e6
# efforts0 <- eff_mult[-length(eff_mult)]; efforts0
# 
# sim_yield <- efforts <- list()
# 
# tmax <- 5
# 
# for(i in 1:length(efforts0)){
# 
#   iname <- names(efforts0)[i]
# 
#   yobj <- y_proj[i]
# 
#   efforts[[iname]] <- matrix( 1, tmax, length(eff0),
#     dimnames = list(as.character(1:tmax), names(eff0)))
# 
#   for( t in 1:tmax){
# 
#     sim0 <- project( msm, effort = efforts[[iname]][1:t,], t_max = t)
# 
#     proy <- getYield(sim0)[t,'Hake']
#     tryeff <- rbind( efforts[[iname]][t,], efforts[[iname]][t,])
# 
#     if( proy < yobj){
# 
#       while( proy < yobj){
# 
#         tryeff <- rbind( efforts[[iname]][t,1:(length(eff0)-1)],
#           efforts[[iname]][t,1:(length(eff0)-1)] * 1.005)
# 
#         efforts[[iname]][t,1:(length(eff0)-1)] <- tryeff[2,]
# 
#         sim0 <- project( msm, effort = efforts[[iname]][1:t,], t_max = t)
# 
#         proy <- getYield(sim0)[t,'Hake']
# 
#       }
# 
#     } else if( proy > yobj){
# 
#       while( proy > yobj){
# 
#         tryeff <- rbind( efforts[[iname]][t,1:(length(eff0)-1)],
#                          efforts[[iname]][t,1:(length(eff0)-1)] * 0.995)
# 
#         efforts[[iname]][t,1:(length(eff0)-1)] <- tryeff[2,]
# 
#         sim0 <- project( msm, effort = efforts[[iname]][1:t,], t_max = t)
# 
#         proy <- getYield(sim0)[t,'Hake']
# 
#       }
# 
#     }
# 
#     efforts[[iname]][t,1:(length(eff0)-1)] <- colMeans(tryeff)
# 
#   }
# 
#   sim_yield[[iname]] <- project( msm, effort = efforts[[iname]])
# 
#   p2 <- plotYield(sim_yield[[iname]])
#   p2 <- p2 + ggtitle( iname)
#   print(p2)
# 
#   p1 <- plotBiomass(sim_yield[[iname]])
#   p1 <- p1 + ggtitle( iname)
#   print(p1)
# 
# }
# 
# 
# mizer_efforts <- c( mizer_fmsy = mizer_fmsy,
#   mizer_fmsy_plus = mizer_fmsy * 1.15, mizer_fmsy_minus = mizer_fmsy * 0.85)
# 
# sim_mizer <- list()
# 
# tmax = 20
# 
# for(i in 1:length(mizer_efforts)){
# 
#   iname <- names(mizer_efforts)[i]
# 
#   simeff <- eff0
#   simeff[1:(length(eff0)-1)] <- simeff[1:(length(eff0)-1)] * mizer_efforts[i]
# 
#   sim_mizer[[iname]] <- project( msm, effort = simeff, t_max = tmax)
# 
#   p2 <- plotYield(sim_mizer[[iname]])
#   p2 <- p2 + ggtitle( iname)
#   print(p2)
# 
#   p1 <- plotBiomass(sim_mizer[[iname]])
#   p1 <- p1 + ggtitle( iname)
#   print(p1)
# 
# }
# 
# 
# simulations <- list( ss = sim_yield, mizer = sim_mizer)
# 
# 
# 
# scenario_labels <- c( ss_msy = "MSY", ss_low = "MSY lower", 
#   ss_upp = "MSY upper", mizer_fmsy = "Fmsy", 
#   mizer_fmsy_plus  = "Fmsy + 15%",
#   mizer_fmsy_minus = "Fmsy - 15%")
# 
# 
# 
# bio_ss <- extract_metric( simulations$ss, getBiomass, scenario_labels)
# 
# mp1 <- ggplot( bio_ss, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() +
#   labs( x = "Time", y = "Biomass [g]", color = 'Species', linetype = 'Scenario',
#         title = 'SS MSY projections')
# mp1
# 
# ggsave("ASC26/mp1.png", plot = mp1, width = 9, height = 6, units = "in", dpi = 1200)
# 
# yield_ss <- extract_metric( simulations$ss, getYield, scenario_labels)
# 
# mp2 <- ggplot( yield_ss, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() +
#   labs( x = "Time", y = "Yield [g]", color = 'Species', linetype = 'Scenario',
#         title = 'SS MSY projections')
# mp2
# 
# ggsave("ASC26/mp2.png", plot = mp2, width = 9, height = 6, units = "in", dpi = 1200)
# 
# bio_mizer <- extract_metric( simulations$mizer, getBiomass, scenario_labels)
# 
# mp3 <- ggplot( bio_mizer, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() +
#   labs( x = "Time", y = "Biomass [g]", color = 'Species', linetype = 'Scenario',
#         title = 'MIZER FMSY projections')
# mp3
# 
# ggsave("ASC26/mp3.png", plot = mp3, width = 9, height = 6, units = "in", dpi = 1200)
# 
# yield_mizer <- extract_metric( simulations$mizer, getYield, scenario_labels)
# 
# mp4 <- ggplot( yield_mizer, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() +
#   labs( x = "Time", y = "Yield [g]", color = 'Species', linetype = 'Scenario',
#         title = 'MIZER FMSY projections')
# mp4
# 
# ggsave("ASC26/mp4.png", plot = mp4, width = 9, height = 6, units = "in", dpi = 1200)
# 
# bio_mizer$facet <- bio_ss$facet <- 'Biomass [g]'
# yield_mizer$facet <- yield_ss$facet <- 'Yield [g]'
# 
# ssdf <- rbind( bio_ss, yield_ss)
# midf <- rbind( bio_mizer, yield_mizer)
# 
# ssp <- ggplot( ssdf, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() + facet_wrap( ~facet, scales ='free', ncol = 1) +
#   labs( x = "Time", y = '', color = 'Species', linetype = 'Scenario',
#         title = 'SS MSY projections') 
# 
# ggsave("ASC26/ssp.png", plot = ssp, width = 6, height = 4, units = "in", dpi = 1200)
# 
# 
# mip <- ggplot( midf, aes( x = time, y = value, colour = species, linetype = scenario)) +
#   geom_line(linewidth = 1) + theme_bw() + facet_wrap( ~facet, scales ='free', ncol = 1) +
#   labs( x = "Time", y = '', color = 'Species', linetype = 'Scenario',
#         title = 'MIZER FMSY projections') 
# 
# ggsave("ASC26/mip.png", plot = mip, width = 6, height = 4, units = "in", dpi = 1200)

