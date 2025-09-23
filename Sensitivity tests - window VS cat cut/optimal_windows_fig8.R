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

#### reef check - bt30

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

bt30_da60_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  ggtitle("Impact window = 60") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        legend.position = "none", text = element_text(size=15)) + 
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

bt30_da90_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  ggtitle("Impact window = 90") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.position = "none", text = element_text(size=15)) + 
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

bt30_da120_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  ggtitle("Impact window = 120") + 
  coord_cartesian(ylim = c(0.17,0.32)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size=15),
        legend.position = "inside",
        legend.position.inside = c(0.9, 0.9),
        plot.margin = unit(c(1, 5, 1, 1), "cm")) + 
  scale_x_continuous(breaks = breaks_pretty()) + annotate("text", x=20, y=0.26, label="Reef Check (BL = 30%)", hjust=0, angle=-90)

bt30_all_plots = grid.arrange(arrangeGrob(bt30_da60_plots, bt30_da90_plots,
                                          bt30_da120_plots ,widths=c(4.5,4.5,5.5)), nrow = 1)

#### reef check - bt40

#### da60

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt40_w6-30_da60.Rds")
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

optimal_mhw_window_bt40_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da60)") + 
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

optimal_dhw_window_bt40_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da60)") + 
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
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.16,0.3)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none",
        axis.title.x = element_blank(), text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da90

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt40_w6-30_da90.Rds")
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

optimal_mhw_window_bt40_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da90)") + 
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

optimal_dhw_window_bt40_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da90)") + 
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
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.16,0.3)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       axis.title.x = element_blank()) +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.position = "none", text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da120

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt40_w6-30_da120.Rds")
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

optimal_mhw_window_bt40_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da120)") + 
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

optimal_dhw_window_bt40_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt40_da120)") + 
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
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.16,0.3)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", axis.title.y = element_blank(),
        axis.title.x = element_blank(), text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

bt40_all_plots = grid.arrange(arrangeGrob(da60_plots, da90_plots,
                                          da120_plots ,widths=c(4.5,4.5,5.5)), nrow = 1)

#### reef check - bt50

#### da60

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da60.Rds")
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

optimal_mhw_window_bt50_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da60)") + 
  coord_cartesian(ylim = c(0.18,0.28)) +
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

optimal_dhw_window_bt50_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da60)") + 
  coord_cartesian(ylim = c(0.14,0.28)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da60_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                    color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.28)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none",
        axis.title.x = element_blank(), text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da90

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da90.Rds")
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

optimal_mhw_window_bt50_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da90)") + 
  coord_cartesian(ylim = c(0.16,0.28)) +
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

optimal_dhw_window_bt50_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da90)") + 
  coord_cartesian(ylim = c(0.17,0.28)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da90_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets,
                                                    color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.28)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.position = "none", text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da120

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da120.Rds")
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

optimal_mhw_window_bt50_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da120)") + 
  coord_cartesian(ylim = c(0.14,0.22)) +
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

optimal_dhw_window_bt50_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (bt50_da120)") + 
  coord_cartesian(ylim = c(0.16,0.22)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_reefcheck = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da120_plots = ggplot() +
  geom_line(data = max_ets_vs_window_reefcheck, aes(x = window, y = max_ets, 
                                                    color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.28)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", axis.title.y = element_blank(),
        axis.title.x = element_blank(), text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

bt50_all_plots = grid.arrange(arrangeGrob(da60_plots, da90_plots,
                                          da120_plots ,widths=c(4.5,4.5,5.5)), nrow = 1)

#### donner
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/donner_files")

#### da60

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_severe_w6-30_da60.Rds")
all_n = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_all_n_w6-30_da60.Rds")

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

optimal_mhw_window_severe_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da60)") + 
  coord_cartesian(ylim = c(0.2,0.25)) +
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

optimal_dhw_window_severe_da60 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da60)") + 
  coord_cartesian(ylim = c(0.19,0.23)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_donner = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da60_plots = ggplot() +
  geom_line(data = max_ets_vs_window_donner, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.25)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da90

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_severe_w6-30_da90.Rds")
all_n = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_all_n_w6-30_da90.Rds")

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

optimal_mhw_window_severe_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da90)") + 
  coord_cartesian(ylim = c(0.16,0.25)) +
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

optimal_dhw_window_severe_da90 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da90)") + 
  coord_cartesian(ylim = c(0.16,0.23)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_donner = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da90_plots = ggplot() +
  geom_line(data = max_ets_vs_window_donner, aes(x = window, y = max_ets,
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.25)) +
  labs(y = "Max ETS at the optimal MHW categories", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.position = "none", text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

#### da120

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_severe_w6-30_da120.Rds")
all_n = readRDS("dhw_vs_mhw_donner_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")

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

optimal_mhw_window_severe_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da120)") + 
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

optimal_dhw_window_severe_da120 = ggplot() +
  geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
  ggtitle("Reef Check (severe_da120)") + 
  coord_cartesian(ylim = c(0.14,0.21)) +
  labs(y = "Max ETS at the optimal DHW cutoffs", x = "Heat stress window (weeks)") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_x_continuous(breaks = breaks_pretty())

max_ets_vs_window_mhw$mhw_or_dhw = "MHW"
max_ets_vs_window_dhw$mhw_or_dhw = "DHW"
max_ets_vs_window_donner = rbind(max_ets_vs_window_mhw, max_ets_vs_window_dhw)

da120_plots = ggplot() +
  geom_line(data = max_ets_vs_window_donner, aes(x = window, y = max_ets, 
                                                 color = mhw_or_dhw),size=1) +
  geom_rect(aes(xmin = 10, xmax = 12, ymin = - Inf,
                ymax = Inf, fill = "red"), alpha = 0.2) +
  guides(fill = "none") +
  coord_cartesian(ylim = c(0.15,0.25)) +
  labs(y = "Max ETS", x = "Heat stress window (weeks)",
       color = "Metric") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5), legend.position = "none", 
        axis.title.y = element_blank(), text = element_text(size=15)) + 
  scale_x_continuous(breaks = breaks_pretty())

donner_all_plots = grid.arrange(arrangeGrob(da60_plots, da90_plots,
                                          da120_plots ,widths=c(4.5,4.5,5.5)), nrow = 1)

##### ALL PLOTS ####
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut")

# ratio A4 = 1:1.41
ggsave(filename="Fig8_optimal_window.pdf", height=14.1, width=10, 
       plot=gridExtra::grid.arrange(bt30_all_plots, bt40_all_plots,
                                    bt50_all_plots, donner_all_plots,
                                    ncol = 1))

ggsave(filename="Fig8_optimal_window.png", height=12, width=10, 
       plot=gridExtra::grid.arrange(bt30_all_plots, bt40_all_plots,
                                    bt50_all_plots, donner_all_plots,
                                    ncol = 1))
