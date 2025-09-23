rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split/m_dhw_mmm_sd")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)
library(caTools)
library(abind)
library(doParallel)
library(foreach)

# load
all_n = readRDS("dhw_vs_mhw_donner_ETS - cat_cut_12w_severe_da120_split_all_n.Rds")
all_split_results = readRDS("dhw_vs_mhw_donner_ETS - cat_cut_12w_severe_da120_split_m_dhw_mmm_sd.Rds")
all_split_data = readRDS("dhw_vs_mhw_donner_ETS - cat_cut_12w_severe_da120_split_data.Rds")

# 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# all_split_results <- array(NA, dim = c(10, 62062, 0))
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
  n = all_n[h]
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

n = 100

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

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)

filename <- "BleachingdatabaseV1.0.csv"

bleach_data = read.csv(filename)

# OISST data from UCAR
OISST_nc = nc_open("oisst_of_bleach_data_donner.nc")
oisst_lat = ncvar_get(OISST_nc, "matched_lat")
oisst_lon = ncvar_get(OISST_nc, "matched_lon")
sst = ncvar_get(OISST_nc, "sst")
# time is wrongly saved. Let's get it back
start_date <- as.Date("1982-01-01")
end_date <- as.Date("2012-12-31")
oisst_dates <- seq(from = start_date, to = end_date, by = "days")
all_coords = data.frame(oisst_lon, oisst_lat)
colnames(all_coords)[1] = "lon"
colnames(all_coords)[2] = "lat"
unique_coordinates = unique(all_coords[c("lon","lat")])

sst_df = as.data.frame(sst)
sst_df = t(sst_df)
which(is.na(sst_df[,1])) # 6 records have NA values

# remove them (just to see map - commented out cos we remove them further below)
# all_coords = all_coords[-c(which(is.na(sst_df[,1]))),]
# unique_coordinates = unique(all_coords[c("lon","lat")])

################
### Analysis ###
################

# filter only available bleaching data
bleach_data = bleach_data[which(bleach_data$SEVERITY_CODE != -1),]

# remove data without month record 
length(which(is.na(bleach_data$MONTH)))
bleach_data = bleach_data[which(!is.na(bleach_data$MONTH)),]

# create new column of index of closest OISST grid point to the coordinates in bleach_data
bleach_data$closest_coord_index = NA

# new loop
for (i in 1:length(bleach_data$COUNTRY)) {
  # what is the index in unique_coordinates?
  chosen_index = which(unique_coordinates$lon == all_coords$lon[i] & unique_coordinates$lat == all_coords$lat[i])
  bleach_data$closest_coord_index[i] = chosen_index
}

# check
max(bleach_data$closest_coord_index)
min(bleach_data$closest_coord_index)

# years from 1980 to 2011... (Hughes' data - 1982 to 2016)
min(bleach_data$YEAR)
max(bleach_data$YEAR)

# As the previous analyses, we'll define our year from 1 June of one year to 31 May of next. UPDATE: no need to define years, since we have the exact date of survey...

### get max month and MMM of each unique OISST coordinate
unique_coordinates$max_month = NA
unique_coordinates$MMM = NA
unique_coordinates$seas = NA
unique_coordinates$thresh = NA

for (i in 1:length(unique_coordinates$lon)) {
  
  #####################################################
  ### Calculation of MMM as per original definition ###
  #####################################################
  
  # what is the index in all_coords?
  chosen_index = which(all_coords$lon == unique_coordinates$lon[i] &  all_coords$lat == unique_coordinates$lat[i])[1]
  
  # double sst[time,donner_index]
  sst_of_interest = sst[,chosen_index]
  sst_of_interest = data.frame(sst = sst_of_interest, 
                               time = oisst_dates)
  
  # filter ts between 1985 and 2012 (this is from the original MMM definition)
  start <- as.Date("1985/1/1")
  end <- as.Date("2012/12/31")
  sst_of_interest <- sst_of_interest[!(sst_of_interest$time > end | sst_of_interest$time < start), ]
  
  if (sst_of_interest$sst[1] == "NaN") {
    unique_coordinates$MMM[i] = NA
    unique_coordinates$max_month[i] = NA
  } else {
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
  }
  
  ########################################################################################
  ### Calculation of mean+SD using the same climatology as for MHW under Hobday et al. ###
  ########################################################################################
  
  # double sst[time,donner_index]
  sst_of_interest = sst[,chosen_index]
  sst_of_interest = data.frame(sst = sst_of_interest, 
                               time = oisst_dates)
  
  # filter ts between 1983 and 2012 (same climatology as for MHW under Hobday et al.)
  start <- as.Date("1983/1/1")
  end <- as.Date("2012/12/31")
  sst_of_interest <- sst_of_interest[!(sst_of_interest$time > end | sst_of_interest$time < start), ]
  sst_of_interest2 = sst_of_interest[0,]
  
  if (sst_of_interest$sst[1] == "NaN") {
    unique_coordinates$seas[i] = NA
    unique_coordinates$thresh[i] = NA
  } else {
    # NEED to calculate clim and thresh during summer only
    unq_yrs = unique(substr(sst_of_interest$time, 1, 4))
    for (j in 1:length(unq_yrs)) {
      sst_of_interest2 = rbind(sst_of_interest2, sst_of_interest[sst_of_interest$time >= (as.Date(paste0(unq_yrs[j], "-",
                                                                                                         unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) & 
                                                                   sst_of_interest$time <= (as.Date(paste0(unq_yrs[j], "-",
                                                                                                           unique_coordinates$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42),])
    }
  }
  
  # check distribution to know which mean to compute (arithmetic vs geometric)
  # hist(sst_of_interest2$sst) # looks pretty normal
  
  unique_coordinates$seas[i] = mean(sst_of_interest2$sst)
  unique_coordinates$thresh[i] = quantile(sst_of_interest2$sst, probs = 0.9)
}

# now we can compute MHW/DHW at the max month prior to the survey
bleach_data$max_month = NA
bleach_data$MMM = NA
bleach_data$seas = NA
bleach_data$thresh = NA
bleach_data$hw_date = NA
for (i in 1:length(bleach_data$COUNTRY)) {
  bleach_data$max_month[i] = unique_coordinates$max_month[bleach_data$closest_coord_index[i]]
  bleach_data$MMM[i] = unique_coordinates$MMM[bleach_data$closest_coord_index[i]]
  bleach_data$seas[i] = unique_coordinates$seas[bleach_data$closest_coord_index[i]]
  bleach_data$thresh[i] = unique_coordinates$thresh[bleach_data$closest_coord_index[i]]
  if (is.na(bleach_data$max_month[i])) {
    bleach_data$hw_date[i] = NA
  } else {
    # LET'S take the centre of the month cos we don't have day of survey unlike ReefCheck
    bleaching_date = as.POSIXct(paste0(bleach_data$YEAR[i], "-",
                                       bleach_data$MONTH[i], "-",
                                       15), format="%Y-%m-%d", tz="UTC")
    # let's define the hw_date 2 months into the 3 month-window
    # plus 1 month, because beginning of next month after centred month
    tentative_hw_date = as.POSIXct(paste0(bleach_data$YEAR[i], "-",
                                          bleach_data$max_month[i], "-1"), format="%Y-%m-%d", tz="UTC") + 60*60*24*31
    # if the tentative hw date occurs after the bleaching survey, then we subtract one year so that the hw date
    # always occurs before the bleaching survey
    if (tentative_hw_date < bleaching_date) {
      bleach_data$hw_date[i] = as.character(as.POSIXct(paste0(bleach_data$YEAR[i], "-",
                                                              bleach_data$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC"))
    } else {
      bleach_data$hw_date[i] = as.character(as.POSIXct(paste0((bleach_data$YEAR[i]-1), "-",
                                                              bleach_data$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC"))
    }
  }
}
# bleach_data will be the main table of analyses
# cum_mhw and cum_dhw as columns

bleach_data$cum_mhw = NA
bleach_data$cum_dhw = NA

unq_coords_indices = unique(bleach_data$closest_coord_index)
length(unq_coords_indices)

# need to keep an index for reference to get the sst after splitting
unique_coordinates$index = 1:length(unique_coordinates$lon)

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

# separate the different optimal definitions
hist(mhw_cat)
hist(mhw_bleach_thresh)
mhw_group1 = which(mhw_cat >= 1.05)
mhw_group2 = which(mhw_cat < 1.05) # no need to separate for MHW

hist(dhw_cut)
hist(dhw_bleach_thresh)
dhw_group1 = which(dhw_cut < 1.4) # used the same classification as for the original DHW...
dhw_group2 = which(dhw_cut >= 1.4)
mean_dhw_cut_group1 = mean(dhw_cut[dhw_group1])
std_dhw_cut_group1 <- (var(dhw_cut[dhw_group1]))^0.5
mean_dhw_cut_group2 = mean(dhw_cut[dhw_group2])
std_dhw_cut_group2 <- (var(dhw_cut[dhw_group2]))^0.5
mean_dhw_bleach_thresh_group1 = mean(dhw_bleach_thresh[dhw_group1])
mean_dhw_bleach_thresh_group2 = mean(dhw_bleach_thresh[dhw_group2])
std_dhw_bleach_thresh_group2 <- (var(dhw_bleach_thresh[dhw_group2]))^0.5
# dhw_bleach_thresh[which(dhw_cut < 0.5)]

# ------- mhw

chosen_cat = mean_mhw_cat
mhw_ets = vector()

for (h in 1:100) {
  print(h)
  split_data = all_split_data[h,]
  test_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[test_indices,]
  bleach_data2 = bleach_data[0,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    index_of_interest = testing_data$index[i]
    
    temp_data = bleach_data
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    mmm_of_interest = temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values
    if (all(is.na(OISST_of_interest$temp))) {
      bleach_data2 = rbind(bleach_data2, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$COUNTRY)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + chosen_cat*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
      }
      bleach_data2 = rbind(bleach_data2, temp_data)
    }
  } 
  
  # remove NAs
  bleach_data2 = bleach_data2[which(!is.na(bleach_data2$MMM)),]
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  bleach_data2$year_reclassified = NA
  for (i in 1:length(bleach_data2$year_reclassified)) {
    if (as.integer(substr(bleach_data2$hw_date[i], 6, 7)) < 6) {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4)) - 1
    } else {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(bleach_data2$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleach_data2[which(bleach_data2$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$COUNTRY)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$YEAR[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$MONTH[i], "-",
                                                                        15), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = bleaching_and_hw_for_chosen_years$SEVERITY_CODE,
                       cum_intensity = bleaching_and_hw_for_chosen_years$cum_mhw,
                       dhw = bleaching_and_hw_for_chosen_years$cum_dhw)
  
  # 2 (MODERATE) - 11-50% bleached
  # 3 (severe ) - > 50% bleached
  chosen_bleach_thresh = 3
  results$score[which(results$score < chosen_bleach_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_thresh)] = 1
  length(which(results$score == 1))
  
  cum_intensity_temp = results$cum_intensity/7
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mean_mhw_bleach_thresh, 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mean_mhw_bleach_thresh, 1)
  table_stats = table.stats(as.vector(results$score), cum_intensity_temp)
  mhw_ets = append(mhw_ets, table_stats$ETS)
  
}

# ---------- dhw

# don't separate for DHW - probably best cos you considered everything together for other analyses

chosen_cutoff = mean_dhw_cut
dhw_ets = vector()

for (h in 1:100) {
  print(h)
  bleach_data2 = bleach_data[0,]
  split_data = all_split_data[h,]
  test_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[test_indices,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    index_of_interest = testing_data$index[i]
    
    temp_data = bleach_data
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    mmm_of_interest = temp_data$MMM[1]
    cat1 = temp_data$thresh[1] - mmm_of_interest
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values
    if (all(is.na(OISST_of_interest$temp))) {
      bleach_data2 = rbind(bleach_data2, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$COUNTRY)) {
        # 12*7 = 84. 
        
        # cum_dhw computation
        OISST_of_interest2 <-
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j],
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j],
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - mmm_of_interest
        cat_of_interest = temp_data$MMM[1] + chosen_cutoff*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),]
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      bleach_data2 = rbind(bleach_data2, temp_data)
    }
  } 
  
  # remove NAs
  bleach_data2 = bleach_data2[which(!is.na(bleach_data2$MMM)),]
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  bleach_data2$year_reclassified = NA
  for (i in 1:length(bleach_data2$year_reclassified)) {
    if (as.integer(substr(bleach_data2$hw_date[i], 6, 7)) < 6) {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4)) - 1
    } else {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(bleach_data2$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleach_data2[which(bleach_data2$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$COUNTRY)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$YEAR[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$MONTH[i], "-",
                                                                        15), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = bleaching_and_hw_for_chosen_years$SEVERITY_CODE,
                       cum_intensity = bleaching_and_hw_for_chosen_years$cum_mhw,
                       dhw = bleaching_and_hw_for_chosen_years$cum_dhw)
  
  # 2 (MODERATE) - 11-50% bleached
  # 3 (severe ) - > 50% bleached
  chosen_bleach_thresh = 3
  results$score[which(results$score < chosen_bleach_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_thresh)] = 1
  length(which(results$score == 1))
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets = append(dhw_ets, table_stats$ETS)
  
}

# separate

chosen_cutoff = mean_dhw_cut_group1
dhw_ets_group1 = vector()

for (h in dhw_group1) {
  print(h)
  bleach_data2 = bleach_data[0,]
  split_data = all_split_data[h,]
  test_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[test_indices,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    index_of_interest = testing_data$index[i]
    
    temp_data = bleach_data
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    mmm_of_interest = temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values
    if (all(is.na(OISST_of_interest$temp))) {
      bleach_data2 = rbind(bleach_data2, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$COUNTRY)) {
        # 12*7 = 84. 
        
        # cum_dhw computation
        OISST_of_interest2 <-
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j],
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j],
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - mmm_of_interest
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$diff >= chosen_cutoff),]
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      bleach_data2 = rbind(bleach_data2, temp_data)
    }
  } 
  
  # remove NAs
  bleach_data2 = bleach_data2[which(!is.na(bleach_data2$MMM)),]
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  bleach_data2$year_reclassified = NA
  for (i in 1:length(bleach_data2$year_reclassified)) {
    if (as.integer(substr(bleach_data2$hw_date[i], 6, 7)) < 6) {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4)) - 1
    } else {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(bleach_data2$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleach_data2[which(bleach_data2$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$COUNTRY)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$YEAR[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$MONTH[i], "-",
                                                                        15), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = bleaching_and_hw_for_chosen_years$SEVERITY_CODE,
                       cum_intensity = bleaching_and_hw_for_chosen_years$cum_mhw,
                       dhw = bleaching_and_hw_for_chosen_years$cum_dhw)
  
  # 2 (MODERATE) - 11-50% bleached
  # 3 (severe ) - > 50% bleached
  chosen_bleach_thresh = 3
  results$score[which(results$score < chosen_bleach_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_thresh)] = 1
  length(which(results$score == 1))
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh_group1, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh_group1, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets_group1 = append(dhw_ets_group1, table_stats$ETS)
  
}

chosen_cutoff = mean_dhw_cut_group2
dhw_ets_group2 = vector()

for (h in dhw_group2) {
  print(h)
  bleach_data2 = bleach_data[0,]
  split_data = all_split_data[h,]
  test_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[test_indices,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    index_of_interest = testing_data$index[i]
    
    temp_data = bleach_data
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    mmm_of_interest = temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values
    if (all(is.na(OISST_of_interest$temp))) {
      bleach_data2 = rbind(bleach_data2, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$COUNTRY)) {
        # 12*7 = 84. 
        
        # cum_dhw computation
        OISST_of_interest2 <-
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j],
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j],
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - mmm_of_interest
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$diff >= chosen_cutoff),]
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      bleach_data2 = rbind(bleach_data2, temp_data)
    }
  } 
  
  # remove NAs
  bleach_data2 = bleach_data2[which(!is.na(bleach_data2$MMM)),]
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  bleach_data2$year_reclassified = NA
  for (i in 1:length(bleach_data2$year_reclassified)) {
    if (as.integer(substr(bleach_data2$hw_date[i], 6, 7)) < 6) {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4)) - 1
    } else {
      bleach_data2$year_reclassified[i] = as.integer(substr(bleach_data2$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(bleach_data2$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleach_data2[which(bleach_data2$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$COUNTRY)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$YEAR[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$MONTH[i], "-",
                                                                        15), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = bleaching_and_hw_for_chosen_years$SEVERITY_CODE,
                       cum_intensity = bleaching_and_hw_for_chosen_years$cum_mhw,
                       dhw = bleaching_and_hw_for_chosen_years$cum_dhw)
  
  # 2 (MODERATE) - 11-50% bleached
  # 3 (severe ) - > 50% bleached
  chosen_bleach_thresh = 3
  results$score[which(results$score < chosen_bleach_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_thresh)] = 1
  length(which(results$score == 1))
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh_group2, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh_group2, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets_group2 = append(dhw_ets_group2, table_stats$ETS)
  
}

# save results
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split/m_dhw_mmm_sd")
# saveRDS(mhw_ets, "mhw_ets_from_test_data_donner.Rds")
# saveRDS(dhw_ets, "dhw_ets_from_test_data_donner.Rds")
# saveRDS(dhw_ets_group1, "dhw_ets_group1_from_test_data_donner.Rds")
# saveRDS(dhw_ets_group2, "dhw_ets_group2_from_test_data_donner.Rds")

mhw_ets = readRDS("mhw_ets_from_test_data_donner.Rds")
n_mhw_ets = length(mhw_ets)
dhw_ets = readRDS("dhw_ets_from_test_data_donner.Rds")
n_dhw_ets = length(dhw_ets)

dhw_ets_group1 = readRDS("dhw_ets_group1_from_test_data_donner.Rds")
n_dhw_ets_group1 = length(dhw_ets_group1)
dhw_ets_group2 = readRDS("dhw_ets_group2_from_test_data_donner.Rds")
n_dhw_ets_group2 = length(dhw_ets_group2)

# Compute the means, standard deviations, and sample sizes
# mean_mhw <- mean(mhw_ets)
# mean_mhw
# length(mhw_ets)
# std_mhw <- (var(mhw_ets))^0.5

# DHW: don't separate

mean_dhw <- mean(dhw_ets)
mean_dhw
length(dhw_ets)
std_dhw <- (var(dhw_ets))^0.5

# Calculate the standard errors
se_mhw <- std_mhw / sqrt(n_mhw_ets)
se_dhw <- std_dhw / sqrt(n_dhw_ets_group2)

# Calculate the t-statistic
t_stat <- (mean_mhw - mean_dhw) / sqrt(se_mhw^2 + se_dhw^2)

# Degrees of freedom
df <- (se_mhw^2 + se_dhw^2)^2 / ((se_mhw^2)^2 / (n_mhw_ets - 1) + (se_dhw^2)^2 / (n_dhw_ets_group2 - 1))

# Calculate the p-value
p_value <- pt(t_stat, df, lower.tail = FALSE) # one-tailed test
p_value <- 2 * (1 - pt(abs(t_stat), df)) # two-tailed test

# Print the results
cat("T-statistic:", t_stat, "\n")
cat("P-value:", p_value, "\n")

# Check if one group is significantly greater than the other
if (p_value < 0.05) {
  cat("Group 1 is significantly greater than Group 2\n")
} else {
  cat("Group 1 is not significantly greater than Group 2\n")
}

# DHW: separate

mean_dhw <- mean(dhw_ets_group1)
mean_dhw
length(dhw_ets_group1)
std_dhw <- (var(dhw_ets_group1))^0.5

mean_dhw <- mean(dhw_ets_group2)
mean_dhw
length(dhw_ets_group2)
std_dhw <- (var(dhw_ets_group2))^0.5 # we will choose group2 despite lower freq cos the optimised DHW cut and bleach threshs are closer to the no-split results

# Calculate the standard errors
se_mhw <- std_mhw / sqrt(n_mhw_ets)
se_dhw <- std_dhw / sqrt(n_dhw_ets_group2)

# Calculate the t-statistic
t_stat <- (mean_mhw - mean_dhw) / sqrt(se_mhw^2 + se_dhw^2)

# Degrees of freedom
df <- (se_mhw^2 + se_dhw^2)^2 / ((se_mhw^2)^2 / (n_mhw_ets - 1) + (se_dhw^2)^2 / (n_dhw_ets_group2 - 1))

# Calculate the p-value
p_value <- pt(t_stat, df, lower.tail = FALSE) # one-tailed test
p_value <- 2 * (1 - pt(abs(t_stat), df)) # two-tailed test

# Print the results
cat("T-statistic:", t_stat, "\n")
cat("P-value:", p_value, "\n")

# Check if one group is significantly greater than the other
if (p_value < 0.05) {
  cat("Group 1 is significantly greater than Group 2\n")
} else {
  cat("Group 1 is not significantly greater than Group 2\n")
}

