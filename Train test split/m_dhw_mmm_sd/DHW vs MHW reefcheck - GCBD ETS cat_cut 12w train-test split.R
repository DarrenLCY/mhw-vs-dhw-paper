rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Hunt for other coral mortality or bleaching data")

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

# Make this example reproducible for the train-test split
set.seed(99)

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
Sample_Event_tbl_filtered3$seas = NA
Sample_Event_tbl_filtered3$thresh = NA
Sample_Event_tbl_filtered3$hw_date = NA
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

# Number of split iterations
n_split_iterations <- 100

#### test different MHW categories and DHW cutoffs
mhw_categories <- seq(from = 0, to = 2, by = 0.1)

# Create the 3D array of results for 100 iterations
# 1st dim: dhw_threshold, ets, ets_se, acc, bias, pod, far, pofd, mhw_or_dhw, cat_cut
# length of 2nd dim obtained from original length of all_results df (DHW vs MHW reefcheck - GCBD ETS cat_cut 12w.R)
all_split_results <- array(NA, dim = c(10, 8122, 0))
dim(all_split_results)

# Create df to store train and test data indices
# row: each split
# column: 1:766 coordinates in the dataset
train_test_data = matrix(nrow = 0, ncol = 766)

# Create vector to store n for each split
n_all = vector()

# need to keep an index for reference to get the sst after splitting
unique_coordinates$index = 1:length(unique_coordinates$lon)

# Detect the number of cores
numCores <- detectCores()
# Create a cluster with the detected number of cores
cl <- makeCluster(numCores)
# Register the cluster
registerDoParallel(cl)

for (g in 1:n_split_iterations) {
  # Perform the split
  sample <- sample.split(unique_coordinates$index, SplitRatio = 0.8)
  train <- subset(unique_coordinates, sample == TRUE)
  trained_indices = train$index
  test <- subset(unique_coordinates, sample == FALSE) 
  
  all_results <- foreach(h = 1:length(mhw_categories), .combine = rbind, .packages = c("dplyr", "lubridate",
                                                                                       "heatwaveR", "verification",
                                                                                       "abind")) %dopar% {
                                                                                         chosen_cat = mhw_categories[h]
                                                                                         
                                                                                         Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:20)] # choose just the columns of interest 
                                                                                         Sample_Event_tbl_filtered4 = Sample_Event_tbl_filtered4[0,]
                                                                                         
                                                                                         # takes a long time to run (NEW loop)
                                                                                         for (i in 1:length(train$lon)) {
                                                                                           
                                                                                           index_of_interest = train$index[i]
                                                                                           
                                                                                           temp_data = Sample_Event_tbl_filtered3[,c(1,2,4,5,6,11:22)]
                                                                                           temp_data = temp_data[which(temp_data$closest_coord_index == index_of_interest),]
                                                                                           mmm_of_interest = temp_data$MMM[1]
                                                                                           seas_of_interest = temp_data$seas[1]
                                                                                           cat1 = temp_data$thresh[1] - temp_data$seas[1]
                                                                                           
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
                                                                                               events_of_interest$cat_of_interest = events_of_interest$seas + chosen_cat*events_of_interest$cat1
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
                                                                                               OISST_of_interest2$diff = OISST_of_interest2$temp - mmm_of_interest
                                                                                               cat_of_interest = seas_of_interest + chosen_cat*cat1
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
                                                                                         
                                                                                         n_all = append(n_all, length(results$score))
                                                                                         
                                                                                         # create results df
                                                                                         mhw_results = seq(1, 15, by = 0.1)
                                                                                         mhw_results = as.data.frame(mhw_results)
                                                                                         colnames(mhw_results)[1] = "dhw_threshold"
                                                                                         mhw_results$ets <- NA
                                                                                         mhw_results$ets_se <- NA
                                                                                         mhw_results$acc <- NA
                                                                                         mhw_results$bias <- NA
                                                                                         mhw_results$pod <- NA
                                                                                         mhw_results$far <- NA
                                                                                         mhw_results$pofd <- NA
                                                                                         mhw_results$mhw_or_dhw <- "MHW"
                                                                                         
                                                                                         for (i in 1:length(mhw_results$dhw_threshold)) {
                                                                                           cum_intensity_temp = results$cum_intensity/7 # divide by 7 to make its units similar to DHW
                                                                                           cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mhw_results$dhw_threshold[i], 0)
                                                                                           cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mhw_results$dhw_threshold[i], 1)
                                                                                           table_stats = table.stats(as.vector(results$score), cum_intensity_temp)
                                                                                           hit <- ifelse((cum_intensity_temp == 1) & (as.vector(results$score) == 1), 1, 0)
                                                                                           CN <- ifelse((cum_intensity_temp == 0) & (as.vector(results$score) == 0), 1, 0)
                                                                                           miss <- ifelse((cum_intensity_temp == 0) & (as.vector(results$score) == 1), 1, 0)
                                                                                           FA <- ifelse((cum_intensity_temp == 1) & (as.vector(results$score) == 0), 1, 0)
                                                                                           mhw_results$ets[i] <- table_stats$ETS
                                                                                           mhw_results$ets_se[i] <- table_stats$ETS.se
                                                                                           mhw_results$acc[i] <- (sum(hit) + sum(CN)) / length(hit)
                                                                                           mhw_results$bias[i] <- table_stats$BIAS
                                                                                           mhw_results$pod[i] <- table_stats$POD
                                                                                           mhw_results$far[i] <- table_stats$FAR
                                                                                           mhw_results$pofd[i] <- table_stats$F
                                                                                         }
                                                                                         
                                                                                         # create results df
                                                                                         dhw_results = seq(1, 15, by = 0.1)
                                                                                         dhw_results = as.data.frame(dhw_results)
                                                                                         colnames(dhw_results)[1] = "dhw_threshold"
                                                                                         dhw_results$ets <- NA
                                                                                         dhw_results$ets_se <- NA
                                                                                         dhw_results$acc <- NA
                                                                                         dhw_results$bias <- NA
                                                                                         dhw_results$pod <- NA
                                                                                         dhw_results$far <- NA
                                                                                         dhw_results$pofd <- NA
                                                                                         dhw_results$mhw_or_dhw <- "DHW"
                                                                                         
                                                                                         for (i in 1:length(dhw_results$dhw_threshold)) {
                                                                                           dhw_temp = results$dhw
                                                                                           dhw_temp <- dhw_temp %>% replace(dhw_temp < dhw_results$dhw_threshold[i], 0)
                                                                                           dhw_temp <- dhw_temp %>% replace(dhw_temp >= dhw_results$dhw_threshold[i], 1)
                                                                                           table_stats = table.stats(as.vector(results$score), dhw_temp)
                                                                                           hit <- ifelse((cum_intensity_temp == 1) & (as.vector(results$score) == 1), 1, 0)
                                                                                           CN <- ifelse((cum_intensity_temp == 0) & (as.vector(results$score) == 0), 1, 0)
                                                                                           miss <- ifelse((cum_intensity_temp == 0) & (as.vector(results$score) == 1), 1, 0)
                                                                                           FA <- ifelse((cum_intensity_temp == 1) & (as.vector(results$score) == 0), 1, 0)
                                                                                           dhw_results$ets[i] <- table_stats$ETS
                                                                                           dhw_results$ets_se[i] <- table_stats$ETS.se
                                                                                           dhw_results$acc[i] <- (sum(hit) + sum(CN)) / length(hit)
                                                                                           dhw_results$bias[i] <- table_stats$BIAS
                                                                                           dhw_results$pod[i] <- table_stats$POD
                                                                                           dhw_results$far[i] <- table_stats$FAR
                                                                                           dhw_results$pofd[i] <- table_stats$F
                                                                                         }
                                                                                         
                                                                                         mhw_results$cat_cut <- chosen_cat
                                                                                         dhw_results$cat_cut <- chosen_cat
                                                                                         temp_results <- rbind(mhw_results, dhw_results)
                                                                                         temp_results
                                                                                       }
  
  all_split_results <- abind(all_split_results, array(unlist(t(all_results)), dim = c(10, 8122)), along = 3)
  train_test_data = rbind(train_test_data, sample)
  rm(all_results)
}

# save results because it takes a long time to run
setwd("/g/data/ia39/users/dh3280/DeCarlo/final_analyses/reefcheck/train_test_splits/m_dhw_mmm_sd/")
# bt = bleaching thresh
# da = days apart. Default is 270 days (nothing stated)
saveRDS(all_split_results, "dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_m_dhw_mmm_sd.Rds")
saveRDS(train_test_data, "dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_data_m_dhw_mmm_sd.Rds")
saveRDS(all_n, "dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_split_all_n_m_dhw_mmm_sd.Rds")