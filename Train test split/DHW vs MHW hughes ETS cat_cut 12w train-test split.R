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

# Make this example reproducible for the train-test split
set.seed(99)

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

for (i in 1:length(unique_coordinates$lon)) {
  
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
}

# reminder: the bleaching years were re-classified from 1982 to 2015
colnames(bleach_data) = 1982:2015
mhw_matrix = bleach_data[1:80,] # CHANGE HERE: select subset for train-test split
dhw_matrix = bleach_data[1:80,] # CHANGE HERE: select subset for train-test split

# Number of split iterations
n_split_iterations <- 100

#### test different MHW categories and DHW cutoffs
mhw_categories <- seq(from = 0, to = 2, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1)

# Create the 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW hughes ETS cat_cut 12w.R)
all_split_results <- array(NA, dim = c(10, 58842, 0))
dim(all_split_results)

# Create df to store train and test data indices
# row: each split
# column: 1:100 coordinates in the dataset
train_test_data = matrix(nrow = 0, ncol = 100)

# need to keep an index for reference to get the sst after splitting
unique_coordinates$index = 1:length(unique_coordinates$lon)

chosen_indices = 1:34

# Detect the number of cores
numCores <- detectCores()
# Create a cluster with the detected number of cores
cl <- makeCluster(numCores-2)
# Register the cluster
registerDoParallel(cl)

for (g in 1:2) {
  # Perform the split
  sample <- sample.split(unique_coordinates$lon, SplitRatio = 0.8)
  train <- subset(unique_coordinates, sample == TRUE)
  trained_indices = train$index
  test <- subset(unique_coordinates, sample == FALSE)
  
  all_results <- foreach(h = 1:length(mhw_categories), .combine = rbind, .packages = c("dplyr", "lubridate",
                                                                                       "heatwaveR", "verification",
                                                                                       "abind")) %dopar% {
    chosen_cat <- mhw_categories[h]
    chosen_cutoff <- dhw_cutoffs[h]
    
    for (i in 1:length(train$lon)) {
      index_of_interest <- train$index[i]
      OISST_of_interest <- data.frame(temp = sst[,index_of_interest], t = oisst_dates)
      ts <- ts2clm(OISST_of_interest, climatologyPeriod = c("1983-01-01", "2012-12-31"))
      
      for (j in 1:length(mhw_matrix)) {
        if (train$max_month[i] >= 6) {
          year_reclassified <- as.integer(colnames(mhw_matrix)[j])
        } else {
          year_reclassified <- as.integer(colnames(mhw_matrix)[j]) + 1
        }
        events_of_interest <- ts[ts$t >= (as.Date(paste0(year_reclassified, "-", train$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) & 
                                   ts$t <= (as.Date(paste0(year_reclassified, "-", train$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42), ]
        events_of_interest$cat1 <- events_of_interest$thresh - events_of_interest$seas
        events_of_interest$cat_of_interest <- events_of_interest$seas + chosen_cat * events_of_interest$cat1
        events_of_interest$hs <- events_of_interest$temp - events_of_interest$cat_of_interest
        hs_greater_than_zero <- events_of_interest[which(events_of_interest$hs > 0),]
        hs_greater_than_zero$temp_less_seas <- hs_greater_than_zero$temp - hs_greater_than_zero$seas
        if (length(hs_greater_than_zero$temp) > 0) {
          mhw_matrix[i,j] <- sum(hs_greater_than_zero$temp_less_seas)
        } else {
          mhw_matrix[i,j] <- 0
        }
        
        OISST_of_interest2 <- OISST_of_interest[OISST_of_interest$t >= (as.Date(paste0(year_reclassified, "-", train$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") - 42) &
                                                  OISST_of_interest$t <= (as.Date(paste0(year_reclassified, "-", train$max_month[i], "-15"), format="%Y-%m-%d", tz="UTC") + 42), ]
        OISST_of_interest2$diff <- OISST_of_interest2$temp - train$MMM[i]
        OISST_of_interest3 <- OISST_of_interest2[which(OISST_of_interest2$diff >= chosen_cutoff),]
        dhw_matrix[i,j] <- sum(OISST_of_interest3$diff) / 7
      }
    }
    
    mhw_results <- data.frame(dhw_threshold = seq(1, 15, by = 0.01))
    mhw_results$ets <- NA
    mhw_results$ets_se <- NA
    mhw_results$acc <- NA
    mhw_results$bias <- NA
    mhw_results$pod <- NA
    mhw_results$far <- NA
    mhw_results$pofd <- NA
    mhw_results$mhw_or_dhw <- "MHW"
    
    for (i in 1:length(mhw_results$dhw_threshold)) {
      cum_intensity_temp <- mhw_matrix / 7
      cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mhw_results$dhw_threshold[i], 0)
      cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mhw_results$dhw_threshold[i], 1)
      table_stats <- table.stats(as.vector(t(bleach_data[trained_indices,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
      hit <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 1) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 1), 1, 0)
      CN <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 0) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 0), 1, 0)
      miss <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 0) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 1), 1, 0)
      FA <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 1) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 0), 1, 0)
      mhw_results$ets[i] <- table_stats$ETS
      mhw_results$ets_se[i] <- table_stats$ETS.se
      mhw_results$acc[i] <- (sum(hit) + sum(CN)) / length(hit)
      mhw_results$bias[i] <- table_stats$BIAS
      mhw_results$pod[i] <- table_stats$POD
      mhw_results$far[i] <- table_stats$FAR
      mhw_results$pofd[i] <- table_stats$F
    }
    
    dhw_results <- data.frame(dhw_threshold = seq(1, 15, by = 0.01))
    dhw_results$ets <- NA
    dhw_results$ets_se <- NA
    dhw_results$acc <- NA
    dhw_results$bias <- NA
    dhw_results$pod <- NA
    dhw_results$far <- NA
    dhw_results$pofd <- NA
    dhw_results$mhw_or_dhw <- "DHW"
    
    for (i in 1:length(dhw_results$dhw_threshold)) {
      cum_intensity_temp <- dhw_matrix
      cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < dhw_results$dhw_threshold[i], 0)
      cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= dhw_results$dhw_threshold[i], 1)
      table_stats <- table.stats(as.vector(t(bleach_data[trained_indices,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
      hit <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 1) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 1), 1, 0)
      CN <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 0) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 0), 1, 0)
      miss <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 0) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 1), 1, 0)
      FA <- ifelse((as.vector(t(cum_intensity_temp[,chosen_indices])) == 1) & (as.vector(t(bleach_data[trained_indices,chosen_indices])) == 0), 1, 0)
      dhw_results$ets[i] <- table_stats$ETS
      dhw_results$ets_se[i] <- table_stats$ETS.se
      dhw_results$acc[i] <- (sum(hit) + sum(CN)) / length(hit)
      dhw_results$bias[i] <- table_stats$BIAS
      dhw_results$pod[i] <- table_stats$POD
      dhw_results$far[i] <- table_stats$FAR
      dhw_results$pofd[i] <- table_stats$F
    }
    
    mhw_results$cat_cut <- chosen_cat
    dhw_results$cat_cut <- chosen_cutoff
    temp_results <- rbind(mhw_results, dhw_results)
    temp_results
  }
  all_split_results <- abind(all_split_results, array(unlist(t(all_results)), dim = c(10, 58842)), along = 3)
  train_test_data = rbind(train_test_data, sample)
  rm(all_results)
}

# save results because it takes a long time to run
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Train test split")

# load
all_results = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe_split.Rds")

all_results = all_split_results[,,2]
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

plot(max_ets_mhw$max_ets, ylim = c(0.1,0.25))
ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "MHW Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  ggtitle("Hughes et al. (2018) bleaching dataset") + 
  coord_cartesian(ylim = c(0.11,0.25))

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "Equitable Threat Score (ETS)", x = expression("DHW threshold ("^o*"C-weeks)"),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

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

plot(max_ets_dhw$max_ets, ylim = c(0.13,0.21))
ggplot(max_ets_dhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "DHW Cutoffs") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  ggtitle("Hughes et al. (2018) bleaching dataset") + 
  coord_cartesian(ylim = c(0.11,0.25)) 

all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "Equitable Threat Score (ETS)", x = expression("DHW threshold ("^o*"C-weeks)"),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

# max ets for MHW
which.max(max_ets_mhw$max_ets)
max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]
max_ets_mhw$acc[which.max(max_ets_mhw$max_ets)]
max_ets_mhw$bias[which.max(max_ets_mhw$max_ets)]
max_ets_mhw$pod[which.max(max_ets_mhw$max_ets)]
max_ets_mhw$far[which.max(max_ets_mhw$max_ets)]
max_ets_mhw$pofd[which.max(max_ets_mhw$max_ets)]
optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
max(optimal_mhw_cat$ets)

# max ets for DHW
which.max(max_ets_dhw$max_ets)
max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]
max_ets_dhw$acc[which.max(max_ets_dhw$max_ets)]
max_ets_dhw$bias[which.max(max_ets_dhw$max_ets)]
max_ets_dhw$pod[which.max(max_ets_dhw$max_ets)]
max_ets_dhw$far[which.max(max_ets_dhw$max_ets)]
max_ets_dhw$pofd[which.max(max_ets_dhw$max_ets)]
optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]),]
max(optimal_dhw_cat$ets)

# difference
max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)

# checking whether the maximum value for MHW is statistically greater than that of DHW
n = 34*80
mhw_ets_se = optimal_mhw_cat$ets_se[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
mhw_ets_se
dhw_ets_se = optimal_dhw_cat$ets_se[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
dhw_ets_se
mhw_ets = optimal_mhw_cat$ets[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
mhw_ets
dhw_ets = optimal_dhw_cat$ets[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
dhw_ets

pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
t_statistic <- (mhw_ets - dhw_ets) / pooled_se
df <- 2*n - 1
p_value <- 2 * (1 - pt(abs(t_statistic), df))
p_value
alpha <- 0.05

p_value < alpha

## ETS plots at the optimal MHW and DHW thresholds
ets_results = rbind(optimal_mhw_cat, optimal_dhw_cat)

# at which DHW threshold are the ETS max?
optimal_dhw_cat$dhw_threshold[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))]
optimal_mhw_cat$dhw_threshold[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))]

# confidence intervals
ets_results$ets_lwr = ets_results$ets - 2*ets_results$ets_se
ets_results$ets_upr = ets_results$ets + 2*ets_results$ets_se

ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw)) +
  labs(y = "Equitable Threat Score (ETS)", x = expression("DHW threshold ("^o*"C-weeks)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1, 15)) +
  ggtitle("Hughes et al. (2018) bleaching dataset")

