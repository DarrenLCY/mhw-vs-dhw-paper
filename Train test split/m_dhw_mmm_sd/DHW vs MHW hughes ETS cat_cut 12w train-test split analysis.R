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

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split/m_dhw_mmm_sd")

# load
all_split_results = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe_split_m_dhw_mmm_sd.Rds")
all_split_data = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe_split_data_m_dhw_mmm_sd.Rds")

# 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW hughes ETS cat_cut 12w.R)
# all_split_results <- array(NA, dim = c(10, 58842, 0))
dim(all_split_results)

# loop through all 100 iterations and check how many times p value < 5% level
no_sig_5_p_val_mhw_better_than_dhw = 0
no_sig_10_p_val_mhw_better_than_dhw = 0
no_sig_5_p_val_dhw_better_than_mhw = 0
no_sig_10_p_val_dhw_better_than_mhw = 0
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
  
  # MHW > DHW 5%
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  alpha <- 0.05
  if (p_value < alpha) {
    no_sig_5_p_val_mhw_better_than_dhw = no_sig_5_p_val_mhw_better_than_dhw +1
  }
  
  # MHW > DHW 10%
  t_statistic <- (mhw_ets - dhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  alpha <- 0.1
  if (p_value < alpha) {
    no_sig_10_p_val_mhw_better_than_dhw = no_sig_10_p_val_mhw_better_than_dhw +1
  }
  
  # DHW > MHW 5%
  t_statistic <- (dhw_ets - mhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  alpha <- 0.05
  if (p_value < alpha) {
    no_sig_5_p_val_dhw_better_than_mhw = no_sig_5_p_val_dhw_better_than_mhw +1
  }
  
  # DHW > MHW 10%
  t_statistic <- (dhw_ets - mhw_ets) / pooled_se
  df <- 2*n - 1
  p_value <- pt(t_statistic, df, lower.tail = FALSE)
  alpha <- 0.1
  if (p_value < alpha) {
    no_sig_10_p_val_dhw_better_than_mhw = no_sig_10_p_val_dhw_better_than_mhw +1
  }
  
  if (mhw_ets > dhw_ets) {
    no_of_mhw_greater_than_dhw = no_of_mhw_greater_than_dhw +1
  }
}

no_of_mhw_greater_than_dhw
no_sig_5_p_val_mhw_better_than_dhw
no_sig_10_p_val_mhw_better_than_dhw
no_sig_5_p_val_dhw_better_than_mhw
no_sig_10_p_val_dhw_better_than_mhw

# loop through all 100 iterations and perform t test on the mean and standard deviation of the max ETS obtained in the 100 iterations
mhw_max_ets = vector()
dhw_max_ets = vector()
mhw_cat = vector()
dhw_cut = vector()
mhw_bleach_thresh = vector()
dhw_bleach_thresh = vector()
for (i in 1:100) {
  all_results = all_split_results[,,i]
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
  
  mhw_max_ets = append(mhw_max_ets, optimal_mhw_cat$ets[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1])
  dhw_max_ets = append(dhw_max_ets, optimal_dhw_cat$ets[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1])
  mhw_cat = append(mhw_cat, max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)[1]])
  dhw_cut = append(dhw_cut, max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)[1]])
  mhw_bleach_thresh = append(mhw_bleach_thresh, optimal_mhw_cat$dhw_threshold[which.max(optimal_mhw_cat$ets)[1]])
  dhw_bleach_thresh = append(dhw_bleach_thresh, optimal_dhw_cat$dhw_threshold[which.max(optimal_dhw_cat$ets)[1]])
}

n = 34*80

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

# separate the different optimal definitions?
hist(mhw_cat)
hist(mhw_bleach_thresh)
hist(dhw_cut)
hist(dhw_bleach_thresh)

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

#### compute ETS at the optimal parameters from testing dataset
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")

filename <- "C:/Users/dlcyli/OneDrive/Development of project and thesis/Approach of DeCarlo (2020) to determine MHW baselines/bleaching_data_reclassified.txt"
bleach_data = read.table(filename, sep = " ", header = TRUE)
bleach_data = bleach_data[,3:36]

# change here to test for severe only
bleach_data <- bleach_data %>% replace(bleach_data == "NaN", 0)
bleach_data <- bleach_data %>% replace(bleach_data == 1, 0) # delete moderate events (change only this line for severe)
bleach_data <- bleach_data %>% replace(bleach_data > 0, 1)

# OISST data from UCAR
OISST_nc = nc_open("oisst_of_bleach_data_hughes.nc")
oisst_lat = ncvar_get(OISST_nc, "matched_lat")
oisst_lon = ncvar_get(OISST_nc, "matched_lon")
sst = ncvar_get(OISST_nc, "sst")
# time is wrongly saved. Let's get it back
start_date <- as.Date("1982-01-01")
end_date <- as.Date("2016-12-31")
oisst_dates <- seq(from = start_date, to = end_date, by = "days")
all_coords = data.frame(oisst_lon, oisst_lat)
colnames(all_coords)[1] = "lon"
colnames(all_coords)[2] = "lat"
unique_coordinates = unique(all_coords[c("lon","lat")])

################
### Analysis ###
################

# As the previous analyses, we'll define our year from 1 June of one year to 31 May of next.

### get max month and MMM of each unique OISST coordinate
unique_coordinates$max_month = NA
unique_coordinates$MMM = NA
unique_coordinates$seas = NA
unique_coordinates$thresh = NA

for (i in 1:length(unique_coordinates$lon)) {
  
  #####################################################
  ### Calculation of MMM as per original definition ###
  #####################################################
  
  # double sst[time,hughes_index]
  sst_of_interest = sst[,i]
  sst_of_interest = data.frame(sst = sst_of_interest, 
                               time = oisst_dates)
  
  # filter ts between 1985 and 2012 (this is from the original MMM definition)
  start <- as.Date("1985/1/1")
  end <- as.Date("2012/12/31")
  sst_of_interest <- sst_of_interest[!(sst_of_interest$time > end | sst_of_interest$time < start), ]
  
  
  # Calculate mean temperature for each month in each year
  monthly_data <- aggregate(sst ~ format(time, format = "%Y-%m"), data = sst_of_interest, mean)
  colnames(monthly_data)[1] = "time"
  monthly_data$Year <- as.integer(substr(monthly_data$time, 1, 4))
  monthly_data$Month <- as.integer(substr(monthly_data$time, 6, 7))
  
  # Perform linear regression
  final_clim <- numeric(0)
  for (j in 1:12) {
    monthly_means_filtered <- subset(monthly_data, Month == j)
    lm_result <- lm(sst ~ Year, data = monthly_means_filtered)
    predicted_mean_temp <- coef(lm_result)[1] + coef(lm_result)[2] * 1988.286
    final_clim <- c(final_clim, predicted_mean_temp)
  }
  
  unique_coordinates$MMM[i] = max(final_clim)
  unique_coordinates$max_month[i] = which.max(final_clim)
  
  ########################################################################################
  ### Calculation of mean+SD using the same climatology as for MHW under Hobday et al. ###
  ########################################################################################
  
  # double sst[time,hughes_index]
  sst_of_interest = sst[,i]
  sst_of_interest = data.frame(sst = sst_of_interest, 
                               time = oisst_dates)
  
  # filter ts between 1983 and 2012 (same climatology as for MHW under Hobday et al.)
  start <- as.Date("1983/1/1")
  end <- as.Date("2012/12/31")
  sst_of_interest <- sst_of_interest[!(sst_of_interest$time > end | sst_of_interest$time < start), ]
  sst_of_interest$summer = NA
  
  # NEED to calculate clim and thresh during summer only
  for (j in 1:length(sst_of_interest$sst)) {
    if (sst_of_interest$time[j] >= (as.Date(paste0(substr(sst_of_interest$time[j], 1, 4), "-",
                                                   unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) & 
        sst_of_interest$time[j] <= (as.Date(paste0(substr(sst_of_interest$time[j], 1, 4), "-",
                                                   unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42)) {
      sst_of_interest$summer[j] = TRUE
    }
  }
  sst_of_interest = sst_of_interest[which(sst_of_interest$summer == TRUE),]
  
  # check distribution to know which mean to compute (arithmetic vs geometric)
  # hist(sst_of_interest$sst) # looks pretty normal
  
  unique_coordinates$seas[i] = mean(sst_of_interest$sst)
  unique_coordinates$thresh[i] = quantile(sst_of_interest$sst, probs = 0.9)
}

unique_coordinates$cat1 = unique_coordinates$thresh - unique_coordinates$MMM

# reminder: the bleaching years were re-classified from 1982 to 2015
colnames(bleach_data) = 1982:2015
mhw_matrix = bleach_data[1:80,] # CHANGE HERE: select subset for train-test split
dhw_matrix = bleach_data[1:80,] # CHANGE HERE: select subset for train-test split

# Number of split iterations
n_split_iterations <- 100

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

# need to keep an index for reference to get the sst after splitting
unique_coordinates$index = 1:length(unique_coordinates$lon)

chosen_indices = 1:34

# quick to run
for (i in 1:100) {
  
  # cum_mhw computation 
  # double sst[time,hughes_index] 
  OISST_of_interest = data.frame(temp = sst[,i], t = oisst_dates)
  
  ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
  
  for (j in 1:length(mhw_matrix)) {
    # 12*7 = 84. 
    if (unique_coordinates$max_month[i] >= 6) {
      year_reclassified = as.integer(colnames(mhw_matrix)[j])
    } else {
      year_reclassified = as.integer(colnames(mhw_matrix)[j]) + 1
    }
    events_of_interest <- ts[ts$t >= (as.Date(paste0(year_reclassified, "-",
                                                     unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) & 
                               ts$t <= (as.Date(paste0(year_reclassified, "-",
                                                       unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42), ]
    events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
    events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat*events_of_interest$cat1
    events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
    hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
    hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
    if (length(hs_greater_than_zero$temp) > 0) {
      mhw_matrix[i,j] = sum(hs_greater_than_zero$temp_less_seas)
    } else {
      mhw_matrix[i,j] = 0
    }
    
    # cum_dhw computation 
    OISST_of_interest2 <- 
      OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(year_reclassified, "-",
                                                               unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) &
                          OISST_of_interest$t <= (as.Date(paste0(year_reclassified, "-",
                                                                 unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42), ]
    OISST_of_interest2$diff = OISST_of_interest2$temp - unique_coordinates$MMM[i]
    cat_of_interest = unique_coordinates$MMM[i] + mean_dhw_cut*unique_coordinates$cat1[i]
    OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),]
    dhw_matrix[i,j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
  }
} 

mhw_ets = vector()

for (i in 1:100) {
  split_data = all_split_data[i,]
  test_indices = which(split_data == FALSE)
  
  cum_intensity_temp <- mhw_matrix / 7
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mean_mhw_bleach_thresh, 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mean_mhw_bleach_thresh, 1)
  table_stats <- table.stats(as.vector(t(bleach_data[test_indices,chosen_indices])), as.vector(t(cum_intensity_temp[test_indices,chosen_indices])))
  
  mhw_ets <- append(mhw_ets, table_stats$ETS)
  
}

dhw_ets = vector()

for (i in 1:100) {
  split_data = all_split_data[i,]
  test_indices = which(split_data == FALSE)
  
  dhw_temp <- dhw_matrix
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh, 1)
  table_stats <- table.stats(as.vector(t(bleach_data[test_indices,chosen_indices])), as.vector(t(dhw_temp[test_indices,chosen_indices])))
  
  dhw_ets <- append(dhw_ets, table_stats$ETS)
  
}

n = 100
# Compute the means, standard deviations, and sample sizes
mean_mhw <- mean(mhw_ets)
mean_mhw
std_mhw <- (var(mhw_ets))^0.5
std_mhw

mean_dhw <- mean(dhw_ets)
mean_dhw
std_dhw <- (var(dhw_ets))^0.5
std_dhw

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


