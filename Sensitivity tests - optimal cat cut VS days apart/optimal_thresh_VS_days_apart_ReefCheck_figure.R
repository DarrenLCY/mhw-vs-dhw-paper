rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - optimal cat cut VS days apart")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)

# load
# dims: 7x26x21
# 1st dim: days_apart, max_mhw_ets, max_mhw_ets_lwr, max_mhw_ets_upr, max_dhw_ets, 
# max_dhw_ets_lwr, max_dhw_ets_upr
# 2nd dim: length(days_apart_vect)
# 3rd dim: length(mhw_categories)
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_opt_cat_cut_VS_days_apart_12w_bt30.Rds")
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_opt_cat_cut_VS_days_apart_12w_bt50.Rds")
# the below are the original parameters of the loaded array. DON'T CHANGE
mhw_categories <- seq(from = 0.5, to = 2.5, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1)
days_apart_vect = seq(20, 270, by = 10)

# final df
days_apart_ets = data.frame(days_apart = vector(),
                            optimal_mhw_cat = vector(),
                            mhw_ets_se = vector(),
                            optimal_dhw_cut = vector(),
                            dhw_ets_se = vector())

for (i in 1:length(days_apart_vect)) {
  optimal_mhw_index = which(nci_results[2,i,] == max(nci_results[2,i,])) # index 2 for MHW - what is the optimal MHW cat at days apart i
  optimal_dhw_index = which(nci_results[5,i,] == max(nci_results[5,i,])) # index 5 for DHW - what is the optimal DHW cut at days apart i
  days_apart_ets_temp = data.frame(days_apart = days_apart_vect[i],
                              optimal_mhw_cat = mhw_categories[optimal_mhw_index],
                              mhw_ets_se = (nci_results[4,i,optimal_mhw_index]-
                                              nci_results[3,i,optimal_mhw_index])/2,
                              optimal_dhw_cut = dhw_cutoffs[optimal_dhw_index],
                              dhw_ets_se = (nci_results[7,i,optimal_dhw_index]-
                                              nci_results[6,i,optimal_dhw_index])/2)
  days_apart_ets = rbind(days_apart_ets, days_apart_ets_temp)
}

ggplot(days_apart_ets, aes(days_apart, optimal_mhw_cat)) +
  geom_tile(aes(fill = mhw_ets_se)) +
  scale_fill_gradient(low = "white", high = "red") +
  coord_cartesian(ylim = c(0.5,2.5)) +
  labs(y = "Optimal MHW Category", x = "Days Apart (days)",
       fill = "ETS se") +
  ggtitle("Reef Check bleaching dataset") +
  theme(plot.title = element_text(hjust = 0.5))

ggplot(days_apart_ets, aes(days_apart, optimal_dhw_cut)) +
  geom_tile(aes(fill = dhw_ets_se)) +
  scale_fill_gradient(low = "white", high = "red") +
  coord_cartesian(ylim = c(0,2)) +
  labs(y = "Optimal DHW Cutoff", x = "Days Apart (days)",
       fill = "ETS se") +
  ggtitle("Reef Check bleaching dataset") +
  theme(plot.title = element_text(hjust = 0.5))
