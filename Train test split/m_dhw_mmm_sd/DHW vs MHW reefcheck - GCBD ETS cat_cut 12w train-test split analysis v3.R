rm(list = ls())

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

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split/m_dhw_mmm_sd")

# load
all_n = readRDS("dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_all_n.Rds")
all_split_results = readRDS("dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_v3_m_dhw_mmm_sd.Rds")
all_split_data = readRDS("dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_v3_data_m_dhw_mmm_sd.Rds")
# also, control + f to change "chosen_bleach_int_thresh = 40" to chosen bt

# 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# all_split_results <- array(NA, dim = c(10, 8122 , 0))
dim(all_split_results)

# loop through all 100 iterations and check how many times p value < 5% level
no_sig_5_p_val_mhw_better_than_dhw = 0
no_sig_10_p_val_mhw_better_than_dhw = 0
no_sig_5_p_val_dhw_better_than_mhw = 0
no_sig_10_p_val_dhw_better_than_mhw = 0
no_of_mhw_greater_than_dhw = 0
mhw_improvement = vector()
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
  ggplot() +
    geom_point(data = all_results_mhw, aes(x = dhw_threshold, y = ets))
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
    ggplot() +
      geom_point(data = all_results_mhw_ith_catcut, aes(x = dhw_threshold, y = ets))
    max_ets_mhw$max_ets[i] = max(all_results_mhw_ith_catcut$ets)
    max_ets_mhw$categories[i] = cat_cuts[i]
    max_ets_mhw$acc[i] = all_results_mhw_ith_catcut$acc[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$bias[i] = all_results_mhw_ith_catcut$bias[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pod[i] = all_results_mhw_ith_catcut$pod[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$far[i] = all_results_mhw_ith_catcut$far[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
    max_ets_mhw$pofd[i] = all_results_mhw_ith_catcut$pofd[which(all_results_mhw_ith_catcut$ets == max(all_results_mhw_ith_catcut$ets))[1]]
  }
  
  ggplot() + geom_line(data=max_ets_mhw, aes(x=categories,y=max_ets))
  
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
    mhw_improvement = append(mhw_improvement, (mhw_ets-dhw_ets)/dhw_ets*100)
  }
  
}

no_of_mhw_greater_than_dhw
no_sig_5_p_val_mhw_better_than_dhw
no_sig_10_p_val_mhw_better_than_dhw
no_sig_5_p_val_dhw_better_than_mhw
no_sig_10_p_val_dhw_better_than_mhw
min(mhw_improvement)
max(mhw_improvement)
mean(mhw_improvement)

# loop through all 100 iterations and perform t test on the mean and standard deviation of the max ETS obtained in the 100 iterations
mhw_max_ets = vector()
dhw_max_ets = vector()
mhw_cat = vector()
dhw_cut = vector()
mhw_bleach_thresh = vector()
dhw_bleach_thresh = vector()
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
  ggplot() + geom_line(data=max_ets_mhw, aes(x=categories,y=max_ets))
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
mean_mhw_cat <- mean(mhw_cat) #### NOTE slight difference compared to the code with original DHW, cos of higher res used here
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

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Hunt for other coral mortality or bleaching data")

library(RSQLite)
library(geosphere)
library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)

# NOTE: load the data directly (start from ~ line 350)

filename <- "Global_Coral_Bleaching_Database_SQLite_11_24_21.db"

# dbDriver deprecated
sqlite.driver <- RSQLite::SQLite()

db <- dbConnect(sqlite.driver,
                dbname = filename)

## Some operations
dbListTables(db)

Bleaching_tbl <- dbReadTable(db,"Bleaching_tbl")
Bleaching_Level_LUT <- dbReadTable(db,"Bleaching_Level_LUT")
length(which(!is.na(Bleaching_tbl$Percent_Bleached)))/length(Bleaching_tbl$Bleaching_ID)*100
length(which(!is.na(Bleaching_tbl$S1)))/length(Bleaching_tbl$Bleaching_ID)*100
length(which(!is.na(Bleaching_tbl$S2)))/length(Bleaching_tbl$Bleaching_ID)*100
length(which(!is.na(Bleaching_tbl$S3)))/length(Bleaching_tbl$Bleaching_ID)*100
length(which(!is.na(Bleaching_tbl$S4)))/length(Bleaching_tbl$Bleaching_ID)*100
length(unique(Bleaching_tbl$Sample_ID))

Cover_tbl <- dbReadTable(db,"Cover_tbl")

Sample_Event_tbl <- dbReadTable(db,"Sample_Event_tbl")
length(unique(Sample_Event_tbl$Sample_ID))

Site_Info_tbl <- dbReadTable(db,"Site_Info_tbl")

# OISST data from UCAR
OISST_nc = nc_open("oisst_of_bleach_data_reefcheck.nc")
oisst_lat = ncvar_get(OISST_nc, "matched_lat")
oisst_lon = ncvar_get(OISST_nc, "matched_lon")
sst = ncvar_get(OISST_nc, "sst")
# time is wrongly saved. Let's get it back
start_date <- as.Date("1983-01-01")
end_date <- as.Date("2021-12-31")
oisst_dates <- seq(from = start_date, to = end_date, by = "days")
all_coords = data.frame(oisst_lon, oisst_lat)
colnames(all_coords)[1] = "lon"
colnames(all_coords)[2] = "lat"
unique_coordinates = unique(all_coords[c("lon","lat")])

################
### Analysis ###
################

library(dplyr)
# filter only available bleaching data
Bleaching_tbl_filtered = Bleaching_tbl[which(!is.na(Bleaching_tbl$S4)),]
Sample_Event_tbl_filtered = Sample_Event_tbl[which(Sample_Event_tbl$Sample_ID %in% unique(Bleaching_tbl_filtered$Sample_ID)),]
Site_Info_tbl_filtered = Site_Info_tbl[which(Site_Info_tbl$Site_ID %in% unique(Sample_Event_tbl_filtered$Site_ID)),]
length(unique(Site_Info_tbl_filtered$Site_ID))

# remove depths greater than 10 m ? UPDATE: don't remove, just to be consistent with Donner et al. (2017) data
# length(which(Sample_Event_tbl_filtered$Depth_m > 10))
# max(Sample_Event_tbl_filtered$Depth_m)
# Sample_Event_tbl_filtered2 = Sample_Event_tbl_filtered[which(Sample_Event_tbl_filtered$Depth_m <= 10),]
# Site_Info_tbl_filtered2 = Site_Info_tbl_filtered[which(Site_Info_tbl_filtered$Site_ID %in% unique(Sample_Event_tbl_filtered2$Site_ID)),]
# Bleaching_tbl_filtered2 = Bleaching_tbl_filtered[which(Bleaching_tbl_filtered$Sample_ID %in% unique(Sample_Event_tbl_filtered2$Sample_ID)),]
Sample_Event_tbl_filtered2 = Sample_Event_tbl_filtered
Site_Info_tbl_filtered2 = Site_Info_tbl_filtered
Bleaching_tbl_filtered2 = Bleaching_tbl_filtered

# Above updated: choose only population bleaching level (i.e., 1)
# N.B: There are more levels 2 than 1. Makes sense, since can have several colonies for the same Sample ID
Bleaching_tbl_filtered3 = Bleaching_tbl_filtered2[which(Bleaching_tbl_filtered2$Bleaching_Level == "1"),]
Bleaching_tbl_filtered3 = Bleaching_tbl_filtered3[,c(2,4:7)]
length(unique(Bleaching_tbl_filtered3$Sample_ID))

# combine bleaching and sample tbls
Sample_Event_tbl_filtered3 = Sample_Event_tbl_filtered2 %>%
  full_join(Bleaching_tbl_filtered3) # confirmed correct

# Remove those Sample IDs that have Bleaching Levels2 only
Sample_Event_tbl_filtered3 = Sample_Event_tbl_filtered3[which(!is.na(Sample_Event_tbl_filtered3$S4)),]

# create new column of index of closest OISST grid point to the coordinates in Site_Info_tbl_filtered2
Site_Info_tbl_filtered2$closest_coord_index = NA

# new loop
for (i in 1:length(Site_Info_tbl_filtered2$Site_ID)) {
  # what is the index in unique_coordinates?
  chosen_index = which(unique_coordinates$lon == all_coords$lon[i] & unique_coordinates$lat == all_coords$lat[i])
  Site_Info_tbl_filtered2$closest_coord_index[i] = chosen_index
}

# check
max(Site_Info_tbl_filtered2$closest_coord_index)
min(Site_Info_tbl_filtered2$closest_coord_index)

# years from 1998 to 2020... (Hughes' data - 1982 to 2016)
min(Sample_Event_tbl_filtered3$Date_Year)
max(Sample_Event_tbl_filtered3$Date_Year)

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
  
  # double sst[time,reefcheck_index]
  sst_of_interest = sst[,chosen_index]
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
  
  # double sst[time,reefcheck_index]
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
Sample_Event_tbl_filtered3$max_month = NA
Sample_Event_tbl_filtered3$MMM = NA
Sample_Event_tbl_filtered3$hw_date = NA
Sample_Event_tbl_filtered3$seas = NA
Sample_Event_tbl_filtered3$thresh = NA
for (i in 1:length(Sample_Event_tbl_filtered3$Sample_ID)) {
  Sample_Event_tbl_filtered3$max_month[i] = unique_coordinates$max_month[Site_Info_tbl_filtered2$closest_coord_index[which(Site_Info_tbl_filtered2$Site_ID == Sample_Event_tbl_filtered3$Site_ID[i])]]
  Sample_Event_tbl_filtered3$MMM[i] = unique_coordinates$MMM[Site_Info_tbl_filtered2$closest_coord_index[which(Site_Info_tbl_filtered2$Site_ID == Sample_Event_tbl_filtered3$Site_ID[i])]]
  Sample_Event_tbl_filtered3$seas[i] = unique_coordinates$seas[Site_Info_tbl_filtered2$closest_coord_index[which(Site_Info_tbl_filtered2$Site_ID == Sample_Event_tbl_filtered3$Site_ID[i])]]
  Sample_Event_tbl_filtered3$thresh[i] = unique_coordinates$thresh[Site_Info_tbl_filtered2$closest_coord_index[which(Site_Info_tbl_filtered2$Site_ID == Sample_Event_tbl_filtered3$Site_ID[i])]]
  bleaching_date = as.POSIXct(paste0(Sample_Event_tbl_filtered3$Date_Year[i], "-",
                                     Sample_Event_tbl_filtered3$Date_Month[i], "-",
                                     Sample_Event_tbl_filtered3$Date_Day[i]), format="%Y-%m-%d", tz="UTC")
  # plus 1, because beginning of next month of centre
  tentative_hw_date = as.POSIXct(paste0(Sample_Event_tbl_filtered3$Date_Year[i], "-",
                                        Sample_Event_tbl_filtered3$max_month[i], "-1"), format="%Y-%m-%d", tz="UTC") + 60*60*24*31
  if (tentative_hw_date < bleaching_date) {
    Sample_Event_tbl_filtered3$hw_date[i] = as.character(as.POSIXct(paste0(Sample_Event_tbl_filtered3$Date_Year[i], "-",
                                                                           Sample_Event_tbl_filtered3$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC"))
  } else {
    Sample_Event_tbl_filtered3$hw_date[i] = as.character(as.POSIXct(paste0((Sample_Event_tbl_filtered3$Date_Year[i]-1), "-",
                                                                           Sample_Event_tbl_filtered3$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC"))
  }
}

# Sample_Event_tbl_filtered3 will be the main table of analyses
# cum_mhw and cum_dhw as columns

Sample_Event_tbl_filtered3$cum_mhw = NA
Sample_Event_tbl_filtered3$cum_dhw = NA
Sample_Event_tbl_filtered3$closest_coord_index = NA
for (i in 1:length(Sample_Event_tbl_filtered3$Sample_ID)) {
  Sample_Event_tbl_filtered3$closest_coord_index[i] = Site_Info_tbl_filtered2$closest_coord_index[which(Site_Info_tbl_filtered2$Site_ID == Sample_Event_tbl_filtered3$Site_ID[i])]
} 

unq_coords_indices = unique(Sample_Event_tbl_filtered3$closest_coord_index)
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
mhw_group1 = which(mhw_cat < 0.5)
mhw_group2 = which(mhw_cat >= 0.5)
mean_mhw_cat_group1 = mean(mhw_cat[mhw_group1])
mean_mhw_cat_group2 = mean(mhw_cat[mhw_group2])
(var(mhw_cat[mhw_group2]))^0.5
mean_mhw_bleach_thresh_group1 = mean(mhw_bleach_thresh[mhw_group1])
mean_mhw_bleach_thresh_group2 = mean(mhw_bleach_thresh[mhw_group2])
mhw_bleach_thresh[which(mhw_cat < 0.5)]

hist(dhw_cut)
hist(dhw_bleach_thresh)
dhw_group1 = which(dhw_cut < 0.9)
dhw_group2 = which(dhw_cut >= 0.9)
mean_dhw_cut_group1 = mean(dhw_cut[dhw_group1])
mean_dhw_cut_group2 = mean(dhw_cut[dhw_group2])
mean_dhw_bleach_thresh_group1 = mean(dhw_bleach_thresh[dhw_group1])
mean_dhw_bleach_thresh_group2 = mean(dhw_bleach_thresh[dhw_group2])
dhw_bleach_thresh[which(dhw_cut < 0.5)]

mhw_ets = vector()
dhw_ets = vector()
mhw_ets_group1 = vector()
dhw_ets_group1 = vector()
mhw_ets_group2 = vector()
dhw_ets_group2 = vector()

mean_mhw_cat
mean_dhw_cut

mean_mhw_bleach_thresh
mean_dhw_bleach_thresh

for (g in 1:100) {
  print(g)
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = Sample_Event_tbl_filtered3[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  unq_coords_indices = unique(testing_data$closest_coord_index)
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(unq_coords_indices)) {
    
    index_of_interest = unq_coords_indices[i]
    
    temp_data = testing_data[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    mmm_of_interest = temp_data$MMM[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  cum_intensity_temp = results$cum_intensity/7 # divide by 7 to make its units similar to DHW
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mean_mhw_bleach_thresh, 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mean_mhw_bleach_thresh, 1)
  table_stats = table.stats(as.vector(results$score), cum_intensity_temp)
  mhw_ets <- append(mhw_ets, table_stats$ETS)
  
}

for (g in 1:100) {
  print(g)
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = Sample_Event_tbl_filtered3[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  unq_coords_indices = unique(testing_data$closest_coord_index)
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(unq_coords_indices)) {
    
    index_of_interest = unq_coords_indices[i]
    
    temp_data = testing_data[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    seas_of_interest = temp_data$seas[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets <- append(dhw_ets, table_stats$ETS)
  
}

# mhw group 1
for (g in mhw_group1) {
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    
    index_of_interest = testing_data$index[i]
    
    temp_data = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    seas_of_interest = temp_data$seas[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat_group1*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  cum_intensity_temp = results$cum_intensity/7 # divide by 7 to make its units similar to DHW
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mean_mhw_bleach_thresh_group1, 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mean_mhw_bleach_thresh_group1, 1)
  table_stats = table.stats(as.vector(results$score), cum_intensity_temp)
  mhw_ets_group1 <- append(mhw_ets_group1, table_stats$ETS)
  
}

for (g in mhw_group2) {
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    
    index_of_interest = testing_data$index[i]
    
    temp_data = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    seas_of_interest = temp_data$seas[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat_group2*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  cum_intensity_temp = results$cum_intensity/7 # divide by 7 to make its units similar to DHW
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mean_mhw_bleach_thresh_group2, 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mean_mhw_bleach_thresh_group2, 1)
  table_stats = table.stats(as.vector(results$score), cum_intensity_temp)
  mhw_ets_group2 <- append(mhw_ets_group2, table_stats$ETS)
  
}

for (g in dhw_group1) {
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    
    index_of_interest = testing_data$index[i]
    
    temp_data = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    seas_of_interest = temp_data$seas[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut_group1*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh_group1, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh_group1, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets_group1 <- append(dhw_ets_group1, table_stats$ETS)
  
}

for (g in dhw_group2) {
  split_data = all_split_data[g,]
  split_data_indices = which(split_data == FALSE)
  testing_data = unique_coordinates[split_data_indices,]
  
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)] # choose just the columns of interest 
  Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
  
  # takes a long time to run (NEW loop)
  for (i in 1:length(testing_data$lon)) {
    
    index_of_interest = testing_data$index[i]
    
    temp_data = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)]
    temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
    seas_of_interest = temp_data$seas[1]
    cat1 = temp_data$thresh[1] - temp_data$MMM[1]
    
    # cum_mhw computation 
    OISST_of_interest = data.frame(t = oisst_dates,
                                   temp = sst[,which(all_coords$lon == unique_coordinates$lon[index_of_interest] &
                                                       all_coords$lat == unique_coordinates$lat[index_of_interest])[1]])
    
    # OISST data from NCI has locations with NA values (UPDATED: no NAs should be present now - data from UCAR redownloaded)
    if (all(is.na(OISST_of_interest$temp))) {
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    } else {
      ts = ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(temp_data$Sample_ID)) {
        # 12*7 = 84. 
        events_of_interest <- ts[ts$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                         tz = "GMT", format = "%Y-%m-%d")) - 42) & 
                                   ts$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                           tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        events_of_interest$cat1 = events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest = events_of_interest$seas + mean_mhw_cat*events_of_interest$cat1
        events_of_interest$hs = events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero = events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas = hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          temp_data$cum_mhw[j] = sum(hs_greater_than_zero$temp_less_seas)
        } else {
          temp_data$cum_mhw[j] = 0
        }
        
        # cum_dhw computation 
        OISST_of_interest2 <- 
          OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(temp_data$hw_date[j], 
                                                                   tz = "GMT", format = "%Y-%m-%d")) - 42) &
                              OISST_of_interest$t <= (as.Date(paste0(temp_data$hw_date[j], 
                                                                     tz = "GMT", format = "%Y-%m-%d")) + 42), ]
        OISST_of_interest2$diff = OISST_of_interest2$temp - temp_data$MMM[1]
        cat_of_interest = temp_data$MMM[1] + mean_dhw_cut_group2*cat1
        OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$temp >= cat_of_interest),] 
        temp_data$cum_dhw[j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
      }
      Sample_Event_tbl_filtered4 = rbind(Sample_Event_tbl_filtered4, temp_data)
    }
  } 
  
  # let's cluster in different years to see the effect of El Nino
  # as in previous analysis, year starts on 1 June till 31 May of next year
  Sample_Event_tbl_filtered4$year_reclassified = NA
  for (i in 1:length(Sample_Event_tbl_filtered4$year_reclassified)) {
    if (as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 6, 7)) < 6) {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4)) - 1
    } else {
      Sample_Event_tbl_filtered4$year_reclassified[i] = as.integer(substr(Sample_Event_tbl_filtered4$hw_date[i], 1, 4))
    }
  }
  
  all_yrs = unique(Sample_Event_tbl_filtered4$year_reclassified)
  
  # filtering ENSO vs non-ENSO years
  enso_yrs = c(1998,2003,2007,2010,2016)
  enso_yrs = enso_yrs - 1
  non_enso_yrs = all_yrs[!(all_yrs %in% enso_yrs)]
  
  chosen_yrs = all_yrs # change here
  
  # NEED to get enough data so that the SE is small even at large DHW thresholds
  bleaching_and_hw_for_chosen_years = Sample_Event_tbl_filtered4[which(Sample_Event_tbl_filtered4$year_reclassified %in% chosen_yrs),]
  
  # remove data where the bleaching survey and hw period are more than X days apart
  bleaching_and_hw_for_chosen_years$days_apart = NA
  for (i in 1:length(bleaching_and_hw_for_chosen_years$Sample_ID)) {
    bleaching_and_hw_for_chosen_years$days_apart[i] = as.POSIXct(paste0(bleaching_and_hw_for_chosen_years$Date_Year[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Month[i], "-",
                                                                        bleaching_and_hw_for_chosen_years$Date_Day[i]), format="%Y-%m-%d", tz="UTC") -
      as.POSIXct(bleaching_and_hw_for_chosen_years$hw_date[i], format="%Y-%m-%d", tz="UTC") - 42
    
  }
  
  max(bleaching_and_hw_for_chosen_years$days_apart)
  
  # X days chosen based on McClanahan et al. 2019 - UPDATE: scrapped cos not enough data for large DHW thresholds
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart < 120),]
  length(which(bleaching_and_hw_for_chosen_years$days_apart < 0))
  bleaching_and_hw_for_chosen_years = bleaching_and_hw_for_chosen_years[which(bleaching_and_hw_for_chosen_years$days_apart > 0),]
  length(unique(bleaching_and_hw_for_chosen_years$closest_coord_index))
  
  # create results df
  results = data.frame(score = vector(),
                       cum_intensity = vector(),
                       dhw = vector())
  
  # stack all 4 samples together
  for (i in 6:9) {
    results_temp = data.frame(score = bleaching_and_hw_for_chosen_years[,i],
                              cum_intensity = bleaching_and_hw_for_chosen_years[,15],
                              dhw = bleaching_and_hw_for_chosen_years[,16])
    results = rbind(results, results_temp)
  }
  
  results = results[which(!is.na(results$score)),]
  
  # which.max(bleach_intensity_ets$max_mhw_ets)
  # chosen_bleach_int_thresh = which.max(bleach_intensity_ets$max_mhw_ets)
  # when the chosen_bleach_int_thresh = 0.1, 7711 out of 32519 are bleached (31%)
  # when the chosen_bleach_int_thresh = 10, 2655 out of 32519 are bleached (9%)
  # when the chosen_bleach_int_thresh = 1, 7517 out of 32519 are bleached (30%)
  # chosen_bleach_int_thresh should NOT be more than 5, so that the bleach:unbleach ratio remains around 17% (ratio from Hughes et al. database) 
  chosen_bleach_int_thresh = 40
  # length(which(results$score < chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))
  # length(which(results$score >= chosen_bleach_int_thresh))/length(which(results$score < chosen_bleach_int_thresh))
  results$score[which(results$score < chosen_bleach_int_thresh)] = 0
  results$score[which(results$score >= chosen_bleach_int_thresh)] = 1
  
  # when there are too few values at the higher DHW threshold values, the SE becomes large and the curve is a bit weird and staggered
  # hist(results$cum_intensity/7)
  # hist(results$dhw)
  
  dhw_temp = results$dhw
  dhw_temp <- dhw_temp %>% replace(dhw_temp < mean_dhw_bleach_thresh_group2, 0)
  dhw_temp <- dhw_temp %>% replace(dhw_temp >= mean_dhw_bleach_thresh_group2, 1)
  table_stats = table.stats(as.vector(results$score), dhw_temp)
  dhw_ets_group2 <- append(dhw_ets_group2, table_stats$ETS)
  
}

# save results
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split/m_dhw_mmm_sd")
# saveRDS(mhw_ets_group1, "mhw_ets_group1_from_test_data_reefcheck.Rds")
# saveRDS(mhw_ets_group2, "mhw_ets_group2_from_test_data_reefcheck.Rds")
# saveRDS(dhw_ets_group1, "dhw_ets_group1_from_test_data_reefcheck.Rds")
# saveRDS(dhw_ets_group2, "dhw_ets_group2_from_test_data_reefcheck.Rds")
# saveRDS(dhw_ets, "dhw_ets_from_test_data_reefcheck.Rds")
# saveRDS(mhw_ets, "mhw_ets_from_test_data_bt30_reefcheck.Rds")
# saveRDS(dhw_ets, "dhw_ets_from_test_data_bt30_reefcheck.Rds")
# saveRDS(mhw_ets, "mhw_ets_from_test_data_bt50_reefcheck.Rds")
# saveRDS(dhw_ets, "dhw_ets_from_test_data_bt50_reefcheck.Rds")
# saveRDS(mhw_ets, "mhw_ets_from_test_data_bt40_reefcheck_v3.Rds")

mhw_ets = readRDS("mhw_ets_from_test_data_bt30_reefcheck.Rds")
dhw_ets = readRDS("dhw_ets_from_test_data_bt30_reefcheck.Rds")

mhw_ets_group1 = readRDS("mhw_ets_group1_from_test_data_reefcheck.Rds")
n_mhw_ets_group1 = length(mhw_ets_group1)
mhw_ets_group2 = readRDS("mhw_ets_group2_from_test_data_reefcheck.Rds")
n_mhw_ets_group2 = length(mhw_ets_group2)
dhw_ets_group1 = readRDS("dhw_ets_group1_from_test_data_reefcheck.Rds")
n_dhw_ets_group1 = length(dhw_ets_group1)
dhw_ets_group2 = readRDS("dhw_ets_group2_from_test_data_reefcheck.Rds")
n_dhw_ets_group2 = length(dhw_ets_group2)

# Compute the means, standard deviations, and sample sizes
mean_mhw <- mean(mhw_ets)
mean_mhw
std_mhw <- (var(mhw_ets))^0.5

mean_dhw <- mean(dhw_ets)
mean_dhw
std_dhw <- (var(dhw_ets))^0.5

mean_mhw <- mean(mhw_ets_group1)
mean_mhw
std_mhw <- (var(mhw_ets_group1))^0.5

mean_dhw <- mean(dhw_ets_group1)
mean_dhw
std_dhw <- (var(dhw_ets_group1))^0.5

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

# Compute the means, standard deviations, and sample sizes
mean_mhw <- mean(mhw_ets_group2)
mean_mhw
length(mhw_ets_group2)
std_mhw <- (var(mhw_ets_group2))^0.5

mean_dhw <- mean(dhw_ets_group2)
mean_dhw
length(dhw_ets_group2)
std_dhw <- (var(dhw_ets_group2))^0.5

# Calculate the standard errors
se_mhw <- std_mhw / sqrt(n_mhw_ets_group2)
se_dhw <- std_dhw / sqrt(n_dhw_ets_group2)

# Calculate the t-statistic
t_stat <- (mean_mhw - mean_dhw) / sqrt(se_mhw^2 + se_dhw^2)

# Degrees of freedom
df <- (se_mhw^2 + se_dhw^2)^2 / ((se_mhw^2)^2 / (n_mhw_ets_group2 - 1) + (se_dhw^2)^2 / (n_dhw_ets_group2 - 1))

# Calculate the p-value
p_value <- pt(t_stat, df, lower.tail = FALSE) # CHECK HOW TO CALCULATE P VALUE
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
