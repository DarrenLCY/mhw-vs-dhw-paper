rm(list = ls())

library(RSQLite)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)
library(caTools)
library(abind)
library(doParallel)
library(foreach)

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split")

# load
all_split_results = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe_split.Rds")

# 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW hughes ETS cat_cut 12w.R)
# all_split_results <- array(NA, dim = c(10, 58842, 0))
dim(all_split_results)

# loop through all 100 iterations and check how many times p value < 5% level
no_sig_p_val = 0
no_of_mhw_greater_than_dhw = 0
for (h in 1:100) {
  all_results = all_split_results[,,h]
  all_results = t(all_results)
  all_results = as.data.frame(all_results)
  colnames(all_results) = c("dhw_threshold", "ets", "ets_se", "acc", "bias", "pod", "far", "pofd", "mhw_or_dhw", "cat_cut")
  all_results$dhw_threshold = as.double(all_results$dhw_threshold)
  all_results$ets = as.double(all_results$ets)
  all_results$ets_se = as.double(all_results$ets_se)
  all_results$acc = as.double(all_results$acc)
  all_results$bias = as.double(all_results$bias)
  all_results$pod = as.double(all_results$pod)
  all_results$far = as.double(all_results$far)
  all_results$pofd = as.double(all_results$pofd)
  all_results$mhw_or_dhw = as.factor(all_results$mhw_or_dhw)
  all_results$cat_cut = as.double(all_results$cat_cut)
  
  all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
  cat_cuts = unique(all_results_mhw$cat_cut)
  
  max_ets = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  acc = vector(length = length(cat_cuts))
  bias = vector(length = length(cat_cuts))
  pod = vector(length = length(cat_cuts))
  far = vector(length = length(cat_cuts))
  pofd = vector(length = length(cat_cuts))
  max_ets_mhw = data.frame(max_ets, categories, acc, bias, pod, far, pofd)
  for (i in 1:length(cat_cuts)) {
    all_results_mhw_ith_catcut = all_results_mhw[which(all_results_mhw$cat_cut == cat_cuts[i]),]
    max_ets_mhw$max_ets[i] = max(all_results_mhw_ith_catcut$ets)
    max_ets_mhw$categories[i] = cat_cuts[i]
    max_ets_mhw$acc[i] = all_results_mhw_ith_catcut$acc[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$bias[i] = all_results_mhw_ith_catcut$bias[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pod[i] = all_results_mhw_ith_catcut$pod[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$far[i] = all_results_mhw_ith_catcut$far[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pofd[i] = all_results_mhw_ith_catcut$pofd[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
  }
  
  all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
  cat_cuts = unique(all_results_dhw$cat_cut)
  
  max_ets = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  acc = vector(length = length(cat_cuts))
  bias = vector(length = length(cat_cuts))
  pod = vector(length = length(cat_cuts))
  far = vector(length = length(cat_cuts))
  pofd = vector(length = length(cat_cuts))
  max_ets_dhw = data.frame(max_ets, categories, acc, bias, pod, far, pofd)
  for (i in 1:length(cat_cuts)) {
    all_results_mhw_ith_catcut = all_results_dhw[which(all_results_dhw$cat_cut == cat_cuts[i]),]
    max_ets_dhw$max_ets[i] = max(all_results_mhw_ith_catcut$ets)
    max_ets_dhw$categories[i] = cat_cuts[i]
    max_ets_dhw$acc[i] = all_results_mhw_ith_catcut$acc[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$bias[i] = all_results_mhw_ith_catcut$bias[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$pod[i] = all_results_mhw_ith_catcut$pod[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$far[i] = all_results_mhw_ith_catcut$far[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$pofd[i] = all_results_mhw_ith_catcut$pofd[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
  }
  
  optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
  
  optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]),]
  
  # checking whether the maximum value for MHW is statistically greater than that of DHW
  n = 34*80
  mhw_ets_se = optimal_mhw_cat$ets_se[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
  dhw_ets_se = optimal_dhw_cat$ets_se[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
  mhw_ets = optimal_mhw_cat$ets[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
  dhw_ets = optimal_dhw_cat$ets[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
  
  pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- 2 * (1 - pt(abs(t_statistic), df))
  alpha <- 0.05
  
  if (mhw_ets > dhw_ets) {
    no_of_mhw_greater_than_dhw = no_of_mhw_greater_than_dhw +1
  }
  
  if (p_value < alpha) {
    no_sig_p_val = no_sig_p_val +1
  }
}

no_of_mhw_greater_than_dhw
no_sig_p_val

# 11/100 less than 5%
# 47/100 less than 10%

# loop through all 100 iterations and perform t test on the mean and standard deviation of the max ETS obtained in the 100 iterations
mhw_max_ets = vector()
dhw_max_ets = vector()
mhw_cat = vector()
dhw_cut = vector()
mhw_bleach_thresh = vector()
dhw_bleach_thresh = vector()

optimal_ets_curves_mhw = data.frame(dhw_threshold = vector(), ets = vector(), split = vector())
optimal_ets_curves_dhw = data.frame(dhw_threshold = vector(), ets = vector(), split = vector())
for (h in 1:100) {
  all_results = all_split_results[,,h]
  all_results = t(all_results)
  all_results = as.data.frame(all_results)
  colnames(all_results) = c("dhw_threshold", "ets", "ets_se", "acc", "bias", "pod", "far", "pofd", "mhw_or_dhw", "cat_cut")
  all_results$dhw_threshold = as.double(all_results$dhw_threshold)
  all_results$ets = as.double(all_results$ets)
  all_results$ets_se = as.double(all_results$ets_se)
  all_results$acc = as.double(all_results$acc)
  all_results$bias = as.double(all_results$bias)
  all_results$pod = as.double(all_results$pod)
  all_results$far = as.double(all_results$far)
  all_results$pofd = as.double(all_results$pofd)
  all_results$mhw_or_dhw = as.factor(all_results$mhw_or_dhw)
  all_results$cat_cut = as.double(all_results$cat_cut)
  
  all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
  cat_cuts = unique(all_results_mhw$cat_cut)
  
  max_ets = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  acc = vector(length = length(cat_cuts))
  bias = vector(length = length(cat_cuts))
  pod = vector(length = length(cat_cuts))
  far = vector(length = length(cat_cuts))
  pofd = vector(length = length(cat_cuts))
  max_ets_mhw = data.frame(max_ets, categories, acc, bias, pod, far, pofd)
  for (i in 1:length(cat_cuts)) {
    all_results_mhw_ith_catcut = all_results_mhw[which(all_results_mhw$cat_cut == cat_cuts[i]),]
    max_ets_mhw$max_ets[i] = max(all_results_mhw_ith_catcut$ets)
    max_ets_mhw$categories[i] = cat_cuts[i]
    max_ets_mhw$acc[i] = all_results_mhw_ith_catcut$acc[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$bias[i] = all_results_mhw_ith_catcut$bias[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pod[i] = all_results_mhw_ith_catcut$pod[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$far[i] = all_results_mhw_ith_catcut$far[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pofd[i] = all_results_mhw_ith_catcut$pofd[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
  }
  
  all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
  cat_cuts = unique(all_results_dhw$cat_cut)
  
  max_ets = vector(length = length(cat_cuts))
  categories = vector(length = length(cat_cuts))
  acc = vector(length = length(cat_cuts))
  bias = vector(length = length(cat_cuts))
  pod = vector(length = length(cat_cuts))
  far = vector(length = length(cat_cuts))
  pofd = vector(length = length(cat_cuts))
  max_ets_dhw = data.frame(max_ets, categories, acc, bias, pod, far, pofd)
  for (i in 1:length(cat_cuts)) {
    all_results_mhw_ith_catcut = all_results_dhw[which(all_results_dhw$cat_cut == cat_cuts[i]),]
    max_ets_dhw$max_ets[i] = max(all_results_mhw_ith_catcut$ets)
    max_ets_dhw$categories[i] = cat_cuts[i]
    max_ets_dhw$acc[i] = all_results_mhw_ith_catcut$acc[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$bias[i] = all_results_mhw_ith_catcut$bias[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$pod[i] = all_results_mhw_ith_catcut$pod[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$far[i] = all_results_mhw_ith_catcut$far[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_dhw$pofd[i] = all_results_mhw_ith_catcut$pofd[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
  }
  
  optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
  optimal_ets_curves_mhw = rbind(optimal_ets_curves_mhw, data.frame(dhw_threshold = optimal_mhw_cat$dhw_threshold, ets = optimal_mhw_cat$ets, split = h))
  
  optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]),]
  optimal_ets_curves_dhw = rbind(optimal_ets_curves_dhw, data.frame(dhw_threshold = optimal_dhw_cat$dhw_threshold, ets = optimal_dhw_cat$ets, split = h))
  
  mhw_max_ets = append(mhw_max_ets, optimal_mhw_cat$ets[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1])
  dhw_max_ets = append(dhw_max_ets, optimal_dhw_cat$ets[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1])
  mhw_cat = append(mhw_cat, max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)[1]])
  dhw_cut = append(dhw_cut, max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)[1]])
  mhw_bleach_thresh = append(mhw_bleach_thresh, optimal_mhw_cat$dhw_threshold[which.max(optimal_mhw_cat$ets)[1]])
  dhw_bleach_thresh = append(dhw_bleach_thresh, optimal_dhw_cat$dhw_threshold[which.max(optimal_dhw_cat$ets)[1]])
}

n = 34*80

optimal_ets_curves_mhw$mhw_or_dhw = "MHW"
optimal_ets_curves_dhw$mhw_or_dhw = "DHW"
optimal_ets_curves = rbind(optimal_ets_curves_mhw, optimal_ets_curves_dhw)

ggplot(optimal_ets_curves) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Maximum ETS", x = "Categorical threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        text = element_text(size = 20)) +
  coord_cartesian(ylim = c(0.11,0.25))

# optimized cat/cut and thresholds from training dataset
mean_mhw_cat <- mean(mhw_cat)
std_mhw_cat <- (var(mhw_cat))^0.5
se_mhw_cat <- std_mhw_cat / sqrt(n)

mean_dhw_cut <- mean(dhw_cut)
std_dhw_cut <- (var(dhw_cut))^0.5
se_dhw_cut <- std_dhw_cut / sqrt(n)

mean_mhw_bleach_thresh <- mean(mhw_bleach_thresh)
std_mhw_bleach_thresh <- (var(mhw_bleach_thresh))^0.5
se_mhw_bleach_thresh <- std_mhw_bleach_thresh / sqrt(n)

mean_dhw_bleach_thresh <- mean(dhw_bleach_thresh)
std_dhw_bleach_thresh <- (var(dhw_bleach_thresh))^0.5
se_dhw_bleach_thresh <- std_dhw_bleach_thresh / sqrt(n)

# Compute the means, standard deviations, and sample sizes
mean_mhw <- mean(mhw_max_ets)
std_mhw <- (var(mhw_max_ets))^0.5

mean_dhw <- mean(dhw_max_ets)
std_dhw <- (var(dhw_max_ets))^0.5

# Calculate the standard errors
se_mhw <- std_mhw / sqrt(n)
se_dhw <- std_dhw / sqrt(n)

# Calculate the t-statistic
t_stat <- (mean_mhw - mean_dhw) / sqrt(se_mhw^2 + se_dhw^2)

# Degrees of freedom
df <- (se_mhw^2 + se_dhw^2)^2 / ((se_mhw^2)^2 / (n - 1) + (se_dhw^2)^2 / (n - 1))
df = 2*n - 1

# Calculate the p-value
p_value <- pt(t_stat, df, lower.tail = FALSE)
p_value <- 2 * (1 - pt(abs(t_stat), df))

# Print the results
cat("T-statistic:", t_stat, "\n")
cat("P-value:", p_value, "\n")

# Check if one group is significantly greater than the other
if (p_value < 0.05) {
  cat("Group 1 is significantly greater than Group 2\n")
} else {
  cat("Group 1 is not significantly greater than Group 2\n")
}

#### compute ETS at the optimal parameters from training dataset

