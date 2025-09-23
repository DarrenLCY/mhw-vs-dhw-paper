rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)
library(abind)

# load
# dims: 5x58842x10
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW hughes ETS cat_cut 12w.R)
# 3rd dim: windows = 6:15
nci_results = readRDS("dhw_vs_mhw_hughes_ETS_window_vs_cat_cut_severe.Rds")
# the below are the original parameters of the loaded array. DON'T CHANGE
windows = 6:15
mhw_categories <- seq(from = 0, to = 2, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1)

# load for 6:30 window
# dims: 5x58842x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW hughes ETS cat_cut 12w.R)
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_hughes_ETS_window_vs_cat_cut_severe_6-30.Rds")
# the below are the original parameters of the loaded array. DON'T CHANGE
windows = 6:30
mhw_categories <- seq(from = 0, to = 2, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1)

# important to convert them to double before further work
# UPDATE: for some weird reasons, converting here doesn't work
# nci_results[1,,] = as.double(nci_results[1,,])
# nci_results[2,,] = as.double(nci_results[2,,])
# nci_results[3,,] = as.double(nci_results[3,,])
# nci_results[5,,] = as.double(nci_results[5,,])

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 21, 0))
dhw_final_array <- array(NA, dim = c(3, 21, 0))

for (i in 1:length(windows)) {
  
  # MHW
  all_results_mhw = nci_results[,which(nci_results[4,,i] == "MHW"),i]
  cat_cuts = unique(all_results_mhw[5,])
  
  max_ets = vector(length = length(cat_cuts))
  max_ets_se = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  max_ets_mhw = data.frame(max_ets, max_ets_se, categories)
  for (j in 1:length(cat_cuts)) {
    ets_at_ith_catcut = all_results_mhw[2,which(all_results_mhw[5,] == cat_cuts[j])]
    ets_at_ith_catcut = as.double(ets_at_ith_catcut) # important to convert them to double before further work
    ets_se_at_ith_catcut = all_results_mhw[3,which(all_results_mhw[5,] == cat_cuts[j])]
    ets_se_at_ith_catcut = as.double(ets_se_at_ith_catcut) # important to convert them to double before further work
    max_ets_mhw$max_ets[j] = max(ets_at_ith_catcut)[1]
    max_ets_mhw$max_ets_se[j] = ets_se_at_ith_catcut[which(ets_at_ith_catcut == max(ets_at_ith_catcut))[1]] 
    max_ets_mhw$categories[j] = cat_cuts[j]
  }
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 21)), along = 3)
  
  # DHW
  all_results_dhw = nci_results[,which(nci_results[4,,i] == "DHW"),i]
  cat_cuts = unique(all_results_dhw[5,])
  
  max_ets = vector(length = length(cat_cuts))
  max_ets_se = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  max_ets_dhw = data.frame(max_ets, max_ets_se, categories)
  for (j in 1:length(cat_cuts)) {
    ets_at_ith_catcut = all_results_dhw[2,which(all_results_dhw[5,] == cat_cuts[j])]
    ets_at_ith_catcut = as.double(ets_at_ith_catcut) # important to convert them to double before further work
    ets_se_at_ith_catcut = all_results_dhw[3,which(all_results_dhw[5,] == cat_cuts[j])]
    ets_se_at_ith_catcut = as.double(ets_se_at_ith_catcut) # important to convert them to double before further work
    max_ets_dhw$max_ets[j] = max(ets_at_ith_catcut)[1]
    max_ets_dhw$max_ets_se[j] = ets_se_at_ith_catcut[which(ets_at_ith_catcut == max(ets_at_ith_catcut))[1]] 
    max_ets_dhw$categories[j] = cat_cuts[j]
  }
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 21)), along = 3)
}

dim(mhw_final_array)
dim(dhw_final_array)

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  for (j in 1:10) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

dhw_final_df = dhw_final_df[1:7,]
dhw_final_df$window = as.integer(dhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
ggplot() + 
  geom_line(data = dhw_final_df, aes(x = window, y = max_ets))
