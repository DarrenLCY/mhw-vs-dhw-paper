rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/reefcheck_files")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)
library(abind)
library(scales)

# the below are the original parameters of the loaded array. DON'T CHANGE
windows = 6:30
mhw_categories <- seq(from = 0, to = 3, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 3, by = 0.1) # you can't go to less than 0 for both

index_15th_window = 10

#### da60

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da60.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da60.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da60)") + 
  coord_cartesian(ylim = c(0.2,0.32)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da60)") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da60_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  ggtitle("Impact window = 60") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS at the optimal thresholds", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da90

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da90.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da90.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da90)") + 
  coord_cartesian(ylim = c(0.2,0.32)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da90)") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da90_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw),size=1) +
  ggtitle("Impact window = 90") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(), text = element_text(size = 15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da120

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da120.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da120)") + 
  coord_cartesian(ylim = c(0.16,0.26)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da120)") + 
  coord_cartesian(ylim = c(0.16,0.26)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da120_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  ggtitle("Impact window = 120") + 
  coord_cartesian(ylim = c(0.15,0.25)) +
  labs(y = "Max ETS at the optimal thresholds", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da150

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da150.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da150.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da150 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da150)") + 
  coord_cartesian(ylim = c(0.16,0.23)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da150 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da150)") + 
  coord_cartesian(ylim = c(0.14,0.23)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da150_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw),size=1) +
  ggtitle("Impact window = 150") + 
  coord_cartesian(ylim = c(0.15,0.25)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(), text = element_text(size = 15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da180

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da180.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da180.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da180 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da180)") + 
  coord_cartesian(ylim = c(0.16,0.23)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da180 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da180)") + 
  coord_cartesian(ylim = c(0.14,0.23)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da180_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw), size=1) +
  ggtitle("Impact window = 180") + 
  coord_cartesian(ylim = c(0.14,0.23)) +
  labs(y = "Max ETS at the optimal thresholds", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) + 
  scale_x_continuous(breaks = breaks_pretty()) +
  theme_classic()

#### da210

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da210.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da210.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da210 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da210)") + 
  coord_cartesian(ylim = c(0.16,0.23)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da210 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da210)") + 
  coord_cartesian(ylim = c(0.14,0.23)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da210_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw)) +
  ggtitle("Impact window = 210") + 
  coord_cartesian(ylim = c(0.14,0.23)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank()) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da240

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da240.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da240.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da240 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da240)") + 
  coord_cartesian(ylim = c(0.12,0.19)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da240 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da240)") + 
  coord_cartesian(ylim = c(0.12,0.19)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da240_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw)) +
  ggtitle("Impact window = 240") + 
  coord_cartesian(ylim = c(0.12,0.19)) +
  labs(y = "Max ETS at the optimal thresholds", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none") + 
  scale_x_continuous(breaks = breaks_pretty())

#### da270

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt30_w6-30_da270.Rds")
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da270.Rds")

# final results array
# 1st dim: max_ets, max_ets_se, categories
# length of 2nd dim = length of categories
# length of 3rd dim = length of windows
mhw_final_array <- array(NA, dim = c(3, 31, 0))
dhw_final_array <- array(NA, dim = c(3, 31, 0))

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
  mhw_final_array <- abind(mhw_final_array, array(unlist(t(max_ets_mhw)), dim = c(3, 31)), along = 3)
  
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
  dhw_final_array <- abind(dhw_final_array, array(unlist(t(max_ets_dhw)), dim = c(3, 31)), along = 3)
}

# MHW
mhw_final_df = data.frame(categories = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(mhw_categories)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(categories = mhw_categories[i],
                      window = windows[j],
                      max_ets = mhw_final_array[1, i, j],
                      max_ets_se = mhw_final_array[2, i, j])
    mhw_final_df = rbind(mhw_final_df, temp)
  }
}

# DHW
dhw_final_df = data.frame(cutoffs = vector(),
                          window = vector(),
                          max_ets = vector(),
                          max_ets_se = vector())
for (i in 1:length(dhw_cutoffs)) {
  # choose only windows 6 to 15
  for (j in 1:index_15th_window) {
    temp = data.frame(cutoffs = dhw_cutoffs[i],
                      window = windows[j],
                      max_ets = dhw_final_array[1, i, j],
                      max_ets_se = dhw_final_array[2, i, j])
    dhw_final_df = rbind(dhw_final_df, temp)
  }
}

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### max ETS vs window
# MHW
max_ets_vs_window_mhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
}

optimal_mhw_window_bt30_da270 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da270)") + 
  coord_cartesian(ylim = c(0.11,0.17)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

# dhw
max_ets_vs_window_dhw = data.frame(max_ets = vector(),
                                   window = vector())
for (j in 1:10) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
                                      window = windows[j])
  max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
}

optimal_dhw_window_bt30_da270 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt30_da270)") + 
  coord_cartesian(ylim = c(0.11,0.17)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da270_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw)) +
  ggtitle("Impact window = 270") + 
  coord_cartesian(ylim = c(0.12,0.19)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank()) + 
  scale_x_continuous(breaks = breaks_pretty())

##### ALL PLOTS ####
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut")

# ratio A4 = 1:1.41
ggsave(filename="Fig_optimal_window_reefcheck_bt30.pdf", height=8, width=10, 
       plot=gridExtra::grid.arrange(da60_plots, da90_plots,
                                    da120_plots, da150_plots,
                                    ncol = 2))

ggsave(filename="Fig_optimal_window_reefcheck_bt30.png", height=8, width=10, 
       plot=gridExtra::grid.arrange(da60_plots, da90_plots,
                                    da120_plots, da150_plots,
                                    ncol = 2))
