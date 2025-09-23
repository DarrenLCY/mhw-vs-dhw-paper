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

# # check if results same as original (12 weeks window)
# max_ets_mhw = mhw_final_df[which(mhw_final_df$window == "12"),]
# ggplot(max_ets_mhw) +
#   geom_line(aes(categories, max_ets)) +
#   labs(y = "Max ETS", x = "MHW Categorical Threshold") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1),
#         plot.title = element_text(hjust = 0.5)) +
#   ggtitle("Reef Check bleaching dataset") + 
#   coord_cartesian(ylim = c(0,0.15))
# max(max_ets_mhw$max_ets)
# 
# # check if results same as original (12 weeks window)
# max_ets_dhw = dhw_final_df[which(dhw_final_df$window == "12"),]
# ggplot(max_ets_dhw) +
#   geom_line(aes(cutoffs, max_ets)) +
#   labs(y = "Max ETS", x = "DHW Cutoffs") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1),
#         plot.title = element_text(hjust = 0.5)) +
#   ggtitle("Reef Check bleaching dataset") + 
#   coord_cartesian(ylim = c(0,0.15))
# max(max_ets_dhw$max_ets)

# #### max ETS vs window
# # MHW
# max_ets_vs_window_mhw = data.frame(max_ets = vector(),
#                                    window = vector())
# for (j in 1:length(windows)) {
#   temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
#   max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
#                                       window = windows[j])
#   max_ets_vs_window_mhw = rbind(max_ets_vs_window_mhw, max_ets_vs_window_temp)
# }
# 
# ggplot() +
#   geom_line(data = max_ets_vs_window_mhw, aes(x = window, y = max_ets)) +
#   ggtitle("Reef Check bleaching dataset") + 
#   coord_cartesian(ylim = c(0.06,0.27)) +
#   labs(y = "Max ETS at the optimal MHW categories", x = "Window (weeks)") +
#   theme(plot.title = element_text(hjust = 0.5))
# 
# # DHW
# max_ets_vs_window_dhw = data.frame(max_ets = vector(),
#                                    window = vector())
# for (j in 1:length(windows)) {
#   temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
#   max_ets_vs_window_temp = data.frame(max_ets = temp$max_ets[which(temp$max_ets == max(temp$max_ets))][1],
#                                       window = windows[j])
#   max_ets_vs_window_dhw = rbind(max_ets_vs_window_dhw, max_ets_vs_window_temp)
# }
# 
# ggplot() +
#   geom_line(data = max_ets_vs_window_dhw, aes(x = window, y = max_ets)) +
#   ggtitle("Reef Check bleaching dataset") + 
#   coord_cartesian(ylim = c(0.06,0.27)) +
#   labs(y = "Max ETS at the optimal DHW cutoffs", x = "Window (weeks)") +
#   theme(plot.title = element_text(hjust = 0.5))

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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da60 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets) # max = 0.2714458
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets)
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(cutoffs = 3,
                  window = 6,
                  max_ets = 0.2714458,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da60 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 60)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da60 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 60)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da60 = gridExtra::grid.arrange(mhw_plot_da60, dhw_plot_da60, mhw_less_dhw_plot_da60, 
                                    nrow = 1, widths=c(1, 1, 0.4))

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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da90 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets) # max = 0.2518375
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets)
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(cutoffs = 3,
                  window = 6,
                  max_ets = 0.2518375,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da90 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 90)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da90 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 90)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da90 = gridExtra::grid.arrange(mhw_plot_da90, dhw_plot_da90, mhw_less_dhw_plot_da90, 
                                    nrow = 1, widths=c(1, 1, 0.4))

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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da120 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.2151259
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.2151259,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da120 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 120)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da120 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 120)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da120 = gridExtra::grid.arrange(mhw_plot_da120, dhw_plot_da120, mhw_less_dhw_plot_da120, 
                                     nrow = 1, widths=c(1, 1, 0.4))

#### da150

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da150.Rds")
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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da150 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.1939579
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.1939579,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da150 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 150)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da150 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 150)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da150 = gridExtra::grid.arrange(mhw_plot_da150, dhw_plot_da150, mhw_less_dhw_plot_da150, 
                                     nrow = 1, widths=c(1, 1, 0.4))

#### da180

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da180.Rds")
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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da180 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.2197634
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.2197634,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da180 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 180)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da180 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 180)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da180 = gridExtra::grid.arrange(mhw_plot_da180, dhw_plot_da180, mhw_less_dhw_plot_da180, 
                                     nrow = 1, widths=c(1, 1, 0.4))

#### da210

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da210.Rds")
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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da210 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.2007424
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.2007424,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da210 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 210)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da210 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 210)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da210 = gridExtra::grid.arrange(mhw_plot_da210, dhw_plot_da210, mhw_less_dhw_plot_da210, 
                                     nrow = 1, widths=c(1, 1, 0.4))

#### da240

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da240.Rds")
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

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da240 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.1684127
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.1684127,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da240 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 240)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da240 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 240)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da240 = gridExtra::grid.arrange(mhw_plot_da240, dhw_plot_da240, mhw_less_dhw_plot_da240, 
                                     nrow = 1, widths=c(1, 1, 0.4))

#### da270

# load for 6:30 window
# dims: 5x8122x25
# 1st dim: dhw_threshold, ets, ets_se, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df
# 3rd dim: windows = 6:30
nci_results = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_bt50_w6-30_da270.Rds")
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

#check
mhw_15th_window = mhw_final_df[which(mhw_final_df$window == "15"),]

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

#check
dhw_15th_window = dhw_final_df[which(dhw_final_df$window == "15"),]

mhw_final_df$max_ets = as.double(mhw_final_df$max_ets)
mhw_final_df$max_ets_se = as.double(mhw_final_df$max_ets_se)
mhw_final_df$window = as.factor(mhw_final_df$window)
dhw_final_df$max_ets = as.double(dhw_final_df$max_ets)
dhw_final_df$max_ets_se = as.double(dhw_final_df$max_ets_se)
dhw_final_df$window = as.factor(dhw_final_df$window)

#### mhw less dhw for all windows

# CAREFUL: remove the fake values prior to proceeding
mhw_less_dhw_df = data.frame(mhw_less_dhw = vector(),
                             p_val = vector(),
                             sig = vector(),
                             window = vector())
alpha <- 0.05
for (j in 1:index_15th_window) {
  mhw_ets_for_jth_window = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  dhw_ets_for_jth_window = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = all_n[j]
  mhw_ets_se = mhw_ets_for_jth_window$max_ets_se[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets_se = dhw_ets_for_jth_window$max_ets_se[which.max(dhw_ets_for_jth_window$max_ets)]
  mhw_ets = mhw_ets_for_jth_window$max_ets[which.max(mhw_ets_for_jth_window$max_ets)]
  dhw_ets = dhw_ets_for_jth_window$max_ets[which.max(dhw_ets_for_jth_window$max_ets)]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  mhw_less_dhw_df_temp = data.frame(mhw_less_dhw = mhw_ets - dhw_ets,
                                    p_val = p_value,
                                    sig = p_value < alpha, 
                                    window = windows[j])
  mhw_less_dhw_df = rbind(mhw_less_dhw_df, mhw_less_dhw_df_temp)
}

mhw_less_dhw_df$window = as.factor(mhw_less_dhw_df$window)
sig_mhw_less_dhw_df = mhw_less_dhw_df[which(mhw_less_dhw_df$sig == TRUE),]

mhw_less_dhw_plot_da270 = ggplot() +
  geom_tile(data = mhw_less_dhw_df, aes(1, window, fill = mhw_less_dhw))  +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  geom_point(data = sig_mhw_less_dhw_df, aes(1, window)) +
  labs(y = "Window", x = " ",
       fill = "MHW less \nDHW") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12), text = element_text(size = 15))  +
  ggtitle("MHW less DHW at \noptimal thresholds")

#### non-difference plots 
mhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = mhw_final_df[which(mhw_final_df$window == windows[j]),]
  mhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

mhw_final_df_dots = mhw_final_df[which(mhw_final_df$dots_for_max == 1),]

dhw_final_df$dots_for_max = 0
for (j in 1:index_15th_window) {
  temp = dhw_final_df[which(dhw_final_df$window == windows[j]),]
  dhw_final_df$dots_for_max[as.integer(rownames(temp[which(temp$max_ets == max(temp$max_ets)),]))] = 1
}

dhw_final_df_dots = dhw_final_df[which(dhw_final_df$dots_for_max == 1),]

# let's make the scale similar for both MHW and DHW
max(mhw_final_df$max_ets)
min(mhw_final_df$max_ets) # min = 0
max(dhw_final_df$max_ets) # max = 0.1553849
min(dhw_final_df$max_ets) 
# add fake value
temp = data.frame(categories = 3,
                  window = 6,
                  max_ets = 0.1553849,
                  max_ets_se = 0,
                  dots_for_max = NA)
mhw_final_df = rbind(mhw_final_df, temp)

temp = data.frame(cutoffs = 4,
                  window = 6,
                  max_ets = 0,
                  max_ets_se = 0,
                  dots_for_max = NA)
dhw_final_df = rbind(dhw_final_df, temp)
#

mhw_plot_da270 = ggplot() +
  geom_tile(data = mhw_final_df, aes(categories, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = mhw_final_df_dots, aes(categories, window)) +
  labs(y = "Heat stress window (weeks)", x = "MHW severity threshold",
       fill = "Max ETS") +
  ggtitle("\nMHW (impact window = 270)") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none", text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

dhw_plot_da270 = ggplot() +
  geom_tile(data = dhw_final_df, aes(cutoffs, window, fill = max_ets))  +
  scale_fill_gradient(low = "white", high = "red") +
  geom_point(data = dhw_final_df_dots, aes(cutoffs, window)) +
  labs(y = "Window", x = "DHW threshold",
       fill = "Max ETS") +
  ggtitle("\nDHW (impact window = 270)") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.title.y = element_blank(),
        legend.key.size = unit(0.5, 'cm'),
        legend.title = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), text = element_text(size = 15)) +
  coord_cartesian(xlim = c(0,2))

plot_da270 = gridExtra::grid.arrange(mhw_plot_da270, dhw_plot_da270, mhw_less_dhw_plot_da270, 
                                     nrow = 1, widths=c(1, 1, 0.4))

##### ALL PLOTS ####
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut")

# ratio A4 = 1:1.41
ggsave(filename="Fig_bt50_da60to150.pdf", height=14.1, width=10, 
       plot=gridExtra::grid.arrange(plot_da60, plot_da90, plot_da120, plot_da150,
                                    ncol = 1))
ggsave(filename="Fig_bt50_da180to270.pdf", height=14.1, width=10, 
       plot=gridExtra::grid.arrange(plot_da180, plot_da210, plot_da240, plot_da270,
                                    ncol = 1))

ggsave(filename="Fig_bt50_da60to150.png", height=12, width=10, 
       plot=gridExtra::grid.arrange(plot_da60, plot_da90, plot_da120, plot_da150,
                                    ncol = 1))
ggsave(filename="Fig_bt50_da180to270.png", height=12, width=10, 
       plot=gridExtra::grid.arrange(plot_da180, plot_da210, plot_da240, plot_da270,
                                    ncol = 1))
