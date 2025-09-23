rm(list = ls())

# code for the analyses is in: /g/data/ia39/users/dh3280/DeCarlo/final_analyses/reefcheck/

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - max ETS vs days apart")

library(ggplot2)

# dim of all files
# 1st dim: days_apart, max_mhw_ets, max_mhw_ets_lwr, max_mhw_ets_upr, max_dhw_ets, max_dhw_ets_lwr, max_dhw_ets_upr
# length of 2nd dim obtained from original length of days_apart_ets
# length of 3rd dim = length of cat_cut
# don't change this:
days_apart_vect = seq(20, 270, by = 10)
mhw_categories <- seq(from = 0.5, to = 2.5, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1) # you can't go to less than 0 for both

# IMPORTANT NOTE: you made an error in the NCI code, where you forgot to re-initialize
# max_ets_X_days_apart for each window (6,9,12,15). In the code below, make sure to 
# trim only the relevant parts... for e.g., w6 is ok, nothing to trim, but for w9
# take 22 to 42 only in the 3rd dim

#### bt30_w6

max_ets_X_days_apart_bt30_w6 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt30_w6_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt30_w6[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w6[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w6[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w6[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt30_w6[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w6[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w6[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w6[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt30_w6 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt30_w9

max_ets_X_days_apart_bt30_w9 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt30_w9_all_cat_cut.Rds")
max_ets_X_days_apart_bt30_w9 = max_ets_X_days_apart_bt30_w9[,,22-42] # trim: 1-21, 22-42, 43-63

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt30_w9[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w9[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w9[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w9[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt30_w9[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w9[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w9[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w9[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt30_w9 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt30_w12

max_ets_X_days_apart_bt30_w12 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt30_w12_all_cat_cut.Rds")
max_ets_X_days_apart_bt30_w12 = max_ets_X_days_apart_bt30_w12[,,43:63] # trim: 1-21, 22-42, 43-63

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt30_w12[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w12[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w12[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w12[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt30_w12[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w12[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w12[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w12[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt30_w12 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        legend.position='none',
        text = element_text(size = 20)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) +
  ggtitle("Bleaching level = 30%")

#### bt30_w15

max_ets_X_days_apart_bt30_w15 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt30_w15_all_cat_cut.Rds")
max_ets_X_days_apart_bt30_w15 = max_ets_X_days_apart_bt30_w15[,,64:84] # trim: 1-21, 22-42, 43-63

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt30_w15[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w15[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w15[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w15[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt30_w15[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt30_w15[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt30_w15[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt30_w15[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt30_w15 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt40_w6

max_ets_X_days_apart_bt40_w6 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt40_w6_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt40_w6[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w6[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w6[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w6[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt40_w6[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w6[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w6[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w6[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt40_w6 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt40_w9

max_ets_X_days_apart_bt40_w9 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt40_w9_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt40_w9[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w9[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w9[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w9[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt40_w9[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w9[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w9[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w9[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt40_w9 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt40_w12

max_ets_X_days_apart_bt40_w12 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt40_w12_all_cat_cut.Rds")
max_ets_X_days_apart_bt40_w12 = max_ets_X_days_apart_bt40_w12[,,43:63] # trim: 1-21, 22-42, 43-63

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt40_w12[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w12[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w12[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w12[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt40_w12[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w12[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w12[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w12[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt40_w12 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        legend.position='none',
        axis.title.y = element_blank(),
        text = element_text(size = 20)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) +
  ggtitle("Bleaching level = 40%")

#### bt40_w15

max_ets_X_days_apart_bt40_w15 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt40_w15_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt40_w15[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w15[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w15[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w15[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt40_w15[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt40_w15[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt40_w15[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt40_w15[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt40_w15 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt50_w6

max_ets_X_days_apart_bt50_w6 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt50_w6_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt50_w6[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w6[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w6[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w6[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt50_w6[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w6[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w6[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w6[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt50_w6 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt50_w9

max_ets_X_days_apart_bt50_w9 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt50_w9_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt50_w9[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w9[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w9[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w9[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt50_w9[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w9[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w9[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w9[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt50_w9 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

#### bt50_w12

max_ets_X_days_apart_bt50_w12 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt50_w12_all_cat_cut.Rds")
max_ets_X_days_apart_bt50_w12 = max_ets_X_days_apart_bt50_w12[,,43:63] # trim: 1-21, 22-42, 43-63

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt50_w12[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w12[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w12[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w12[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt50_w12[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w12[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w12[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w12[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt50_w12 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        text = element_text(size = 20)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) +
  ggtitle("Bleaching level = 50%")

#### bt50_w15

max_ets_X_days_apart_bt50_w15 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt50_w15_all_cat_cut.Rds")

days_apart_ets2 = data.frame(days_apart = vector(),
                             max_ets = vector(),
                             max_ets_lwr = vector(),
                             max_ets_upr = vector(),
                             mhw_or_dhw = vector())

for (i in 1:length(days_apart_vect)) {
  mhw_max_ets = max(max_ets_X_days_apart_bt50_w15[2,i,])[1] # MHW is index 2
  mhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w15[2,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = mhw_max_ets, 
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w15[3,i,mhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w15[4,i,mhw_max_ets_index],
                                                      mhw_or_dhw = "MHW"))
  dhw_max_ets = max(max_ets_X_days_apart_bt50_w15[5,i,])[1] # DHW is index 5
  dhw_max_ets_index = which.max(max_ets_X_days_apart_bt50_w15[5,i,])[1] 
  days_apart_ets2 = rbind(days_apart_ets2, data.frame(days_apart = days_apart_vect[i],
                                                      max_ets = dhw_max_ets,
                                                      max_ets_lwr = max_ets_X_days_apart_bt50_w15[6,i,dhw_max_ets_index],
                                                      max_ets_upr = max_ets_X_days_apart_bt50_w15[7,i,dhw_max_ets_index],
                                                      mhw_or_dhw = "DHW"))
}


plot_bt50_w15 = ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Impact window length (days)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none') + # Remove the legend for fill
  coord_cartesian(ylim = c(0.08,0.6)) 

##### PLOTS FOR 12 WEEK WINDOW ONLY ####
# ratio A4 = 1:1.41
ggsave(filename="Fig_ETS_vs_impact_window.pdf", height=5, width=15, 
       plot=grid.arrange(plot_bt30_w12, plot_bt40_w12, plot_bt50_w12,
                         ncol = 3, widths=c(0.8, 0.8, 1)))

ggsave(filename="Fig_ETS_vs_impact_window.png", height=5, width=15, 
       plot=grid.arrange(plot_bt30_w12, plot_bt40_w12, plot_bt50_w12,
                         ncol = 3, widths=c(0.8, 0.8, 1)))
