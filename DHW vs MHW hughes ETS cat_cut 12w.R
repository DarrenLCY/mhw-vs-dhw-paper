#' ------------------------------------------------------------------------------
#' R script to calculate ETS for the Hughes et al. (2018) dataset only, using a 12-week heat stress window
#' Results are output to a .Rds file
#' 
#' @author  Darren Li Shing Hiung, University of Tasmania
#' @date    2025-09-22
#' @version 1.0
#' @license MIT
#' ------------------------------------------------------------------------------

rm(list = ls())

library(heatwaveR)
library(ncdf4)
library(verification)
library(dplyr)
library(ggplot2)

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")

filename <- "C:/Users/dlcyli/OneDrive/Development of thesis/Approach of DeCarlo (2020) to determine MHW baselines/bleaching_data_reclassified.txt"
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

#################################################
###  Check if OISST data correctly downloaded ###
#################################################

theme_JMS <- function () {
  theme_bw(base_size = 12) + theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "plain"),
    legend.text = element_text(size = 12, face = "plain"),
    legend.title = element_text(size = 14, face = "bold")
  )
}

### Recenter ###

center <- 200 # positive values only - US centered view is 260

# shift coordinates to recenter world
library(ggmap)
world <- map_data("world")
world$long.recenter <-  ifelse(world$long  < center - 180 , world$long + 360, world$long)

### Function to regroup split lines and polygons
# takes dataframe, column with long and unique group variable, returns df with added column named group.regroup
RegroupElements <- function(df, longcol, idcol){  
  g <- rep(1, length(df[,longcol]))
  if (diff(range(df[,longcol])) > 300) {          # check if longitude within group differs more than 300 deg, ie if element was split
    d <- df[,longcol] > mean(range(df[,longcol])) # we use the mean to help us separate the extreme values
    g[!d] <- 1     # some marker for parts that stay in place (we cheat here a little, as we do not take into account concave polygons)
    g[d] <- 2      # parts that are moved
  }
  g <-  paste(df[, idcol], g, sep=".") # attach to id to create unique group variable for the dataset
  df$group.regroup <- g
  df
}

### Function to close regrouped polygons
# takes dataframe, checks if 1st and last longitude value are the same, if not, inserts first as last and reassigns order variable
ClosePolygons <- function(df, longcol, ordercol){
  if (df[1,longcol] != df[nrow(df),longcol]) {
    tmp <- df[1,]
    df <- rbind(df,tmp)
  }
  o <- c(1: nrow(df))  # rassign the order variable
  df[,ordercol] <- o
  df
}

library(plyr)
# now regroup
worldmap.rg <- ddply(world, .(group), RegroupElements, "long.recenter", "group")

# close polys
worldmap.cp <- ddply(worldmap.rg, .(group.regroup), ClosePolygons, "long.recenter", "order")  # use the new grouping var

# plot
mp <- ggplot() +
  geom_polygon(aes(long.recenter,lat,group=group.regroup), size = 0.1, 
               fill="lightgray", colour = "lightgray", data=worldmap.cp) + theme_bw() 

my_map_function <- function(coords_df) {
  # shift coordinates to recenter data
  coords_df$long.recenter <-  ifelse(coords_df$lon < center - 180 , 
                                     coords_df$lon + 360, coords_df$lon) 
  MAP<-mp + geom_point(data = coords_df, 
                       aes(x = long.recenter, y = lat, 
                           color = "red"), size = 2, alpha = 0.6)+theme_JMS() + 
    scale_size(guide = "none") + 
    theme(panel.background = element_rect(fill = "white",
                                          colour = "white",
                                          size = 0.5, linetype = "solid"),
          legend.position = "none",
          panel.border = element_rect(colour = "black", fill=NA, size=1),
          axis.title=element_blank(), axis.text=element_blank(), axis.ticks=element_blank())+ # adds box around legend and fixes spacing 
    scale_color_manual(values=c("#FC440F", "#E8C547", "#50D8D7"))+ 
    scale_y_continuous(expand = c(0,0), limits = c(-60, 90))+
    scale_x_continuous(expand = c(0,0), limits = c(20, 380))
  
  MAP
}

my_map_function(unique_coordinates)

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
mhw_matrix = bleach_data
dhw_matrix = bleach_data

# quick to run
for (i in 1:100) {
  print(i)
  chosen_cat = 1
  chosen_cutoff = 1
  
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
    events_of_interest$cat_of_interest = events_of_interest$seas + chosen_cat*events_of_interest$cat1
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
    OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$diff >= chosen_cutoff),] # 1 deg above MMM cutoff
    dhw_matrix[i,j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
  }
}

# filtering ENSO vs non-ENSO years
unq_yrs = 1982:2015
enso_yrs = c(1983,1987,1992,1995,1998,2003,2007,2010,2016)
enso_yrs = enso_yrs - 1
strong_enso_yrs = c(1983,1998,2016)
strong_enso_yrs = strong_enso_yrs - 1

all_indices = 1:34
enso_indices = which(unq_yrs %in% enso_yrs)
non_enso_indices = which(!(unq_yrs %in% enso_yrs))
strong_enso_indices = which(unq_yrs %in% strong_enso_yrs)
other_indices = which(!(unq_yrs %in% strong_enso_yrs))

chosen_indices = all_indices # change here

# create results df
mhw_results = seq(1, 15, by = 0.01)
mhw_results = as.data.frame(mhw_results)
colnames(mhw_results)[1] = "dhw_threshold"
mhw_results$ets = NA
mhw_results$ets_se = NA
mhw_results$mhw_or_dhw = NA

for (i in 1:length(mhw_results$dhw_threshold)) {
  cum_intensity_temp <- mhw_matrix/7
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mhw_results$dhw_threshold[i], 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mhw_results$dhw_threshold[i], 1)
  table_stats = table.stats(as.vector(t(bleach_data[,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
  mhw_results$ets[i] = table_stats$ETS
  mhw_results$ets_se[i] = table_stats$ETS.se
  mhw_results$mhw_or_dhw[i] = "MHW"
}

# create results df
dhw_results = seq(1, 15, by = 0.01)
dhw_results = as.data.frame(dhw_results)
colnames(dhw_results)[1] = "dhw_threshold"
dhw_results$ets = NA
dhw_results$ets_se = NA
dhw_results$mhw_or_dhw = NA

for (i in 1:length(dhw_results$dhw_threshold)) {
  cum_intensity_temp <- dhw_matrix
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mhw_results$dhw_threshold[i], 0)
  cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mhw_results$dhw_threshold[i], 1)
  table_stats = table.stats(as.vector(t(bleach_data[,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
  dhw_results$ets[i] = table_stats$ETS
  dhw_results$ets_se[i] = table_stats$ETS.se
  dhw_results$mhw_or_dhw[i] = "DHW"
}

# all results
ets_results = rbind(mhw_results, dhw_results)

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
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

#### statistical test ####
# max ets for MHW
mhw_results$ets[which(mhw_results$ets == max(mhw_results$ets))][1]

# max ets for DHW
dhw_results$ets[which(dhw_results$ets == max(dhw_results$ets))][1]

# difference
mhw_results$ets[which(mhw_results$ets == max(mhw_results$ets))][1] - dhw_results$ets[which(dhw_results$ets == max(dhw_results$ets))][1]

# checking whether the maximum value for MHW is statistically greater than that of DHW
n = 34*100
mhw_ets_se = mhw_results$ets_se[which(mhw_results$ets == max(mhw_results$ets))][1]
mhw_ets_se
dhw_ets_se = dhw_results$ets_se[which(dhw_results$ets == max(dhw_results$ets))][1]
dhw_ets_se
mhw_ets = mhw_results$ets[which(mhw_results$ets == max(mhw_results$ets))][1]
mhw_ets
dhw_ets = dhw_results$ets[which(dhw_results$ets == max(dhw_results$ets))][1]
dhw_ets

pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
t_statistic <- (mhw_ets - dhw_ets) / pooled_se
df <- 2*n - 1
p_value <- 2 * (1 - pt(abs(t_statistic), df))
p_value
alpha <- 0.05

p_value < alpha

#### test different MHW categories and DHW cutoffs
mhw_categories <- seq(from = 0, to = 2, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 2, by = 0.1)
for (h in 1:length(mhw_categories)) {
  print(h)
  chosen_cat = mhw_categories[h]
  chosen_cutoff = dhw_cutoffs[h]
  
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
      events_of_interest$cat_of_interest = events_of_interest$seas + chosen_cat*events_of_interest$cat1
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
      OISST_of_interest3 = OISST_of_interest2[which(OISST_of_interest2$diff >= chosen_cutoff),] # 1 deg above MMM cutoff
      dhw_matrix[i,j] = sum(OISST_of_interest3$diff)/7 # divide by 7 to make it DHW
    }
  } 
  
  # create results df
  mhw_results = seq(1, 15, by = 0.01)
  mhw_results = as.data.frame(mhw_results)
  colnames(mhw_results)[1] = "dhw_threshold"
  mhw_results$ets = NA
  mhw_results$ets_se = NA
  mhw_results$mhw_or_dhw = NA
  
  for (i in 1:length(mhw_results$dhw_threshold)) {
    cum_intensity_temp <- mhw_matrix/7
    cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < mhw_results$dhw_threshold[i], 0)
    cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= mhw_results$dhw_threshold[i], 1)
    table_stats = table.stats(as.vector(t(bleach_data[,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
    mhw_results$ets[i] = table_stats$ETS
    mhw_results$ets_se[i] = table_stats$ETS.se
    mhw_results$mhw_or_dhw[i] = "MHW"
  }
  
  # create results df
  dhw_results = seq(1, 15, by = 0.01)
  dhw_results = as.data.frame(dhw_results)
  colnames(dhw_results)[1] = "dhw_threshold"
  dhw_results$ets = NA
  dhw_results$ets_se = NA
  dhw_results$mhw_or_dhw = NA
  
  for (i in 1:length(dhw_results$dhw_threshold)) {
    cum_intensity_temp <- dhw_matrix
    cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp < dhw_results$dhw_threshold[i], 0)
    cum_intensity_temp <- cum_intensity_temp %>% replace(cum_intensity_temp >= dhw_results$dhw_threshold[i], 1)
    table_stats = table.stats(as.vector(t(bleach_data[,chosen_indices])), as.vector(t(cum_intensity_temp[,chosen_indices])))
    dhw_results$ets[i] = table_stats$ETS
    dhw_results$ets_se[i] = table_stats$ETS.se
    dhw_results$mhw_or_dhw[i] = "DHW"
  }
  
  # all results
  mhw_results$cat_cut = chosen_cat
  dhw_results$cat_cut = chosen_cutoff
  temp_results = rbind(mhw_results, dhw_results)
  if (exists("all_results")) {
    all_results = rbind(all_results, temp_results)
  } else {
    all_results = temp_results
  }
}

# save results because it takes a long time to run
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")
# saveRDS(all_results, "dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe.Rds")

# load
all_results = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe.Rds")

all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

plot(max_ets_mhw$max_ets, ylim = c(0.1,0.25))
poster_plot2 = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Maximum ETS", x = "Categorical threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        text = element_text(size = 20)) +
  coord_cartesian(ylim = c(0.11,0.25))

# save for poster
# setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Poster plots")
# ggsave(filename="poster_fig2.png",height=9, width=12, plot=poster_plot2)

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)

poster_plot1 =  ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "Equitable Threat Score (ETS)", x = expression("DHW threshold ("^o*"C-weeks)"),
       color = "Categorical \nthreshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        text = element_text(size = 20))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

# save for poster
# setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Poster plots")
# ggsave(filename="poster_fig1.png",height=9, width=13.5, plot=poster_plot1)

all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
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
optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
max(optimal_mhw_cat$ets)

# max ets for DHW
which.max(max_ets_dhw$max_ets)
max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]
optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]),]
max(optimal_dhw_cat$ets)

# difference
max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)

# checking whether the maximum value for MHW is statistically greater than that of DHW
n = 34*100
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
# NOTE: below approach used to calculate df later on when n was unequal for both groups
# df <- (mhw_ets_se^2 + dhw_ets_se^2)^2 / ((mhw_ets_se^2)^2 / (n - 1) + (dhw_ets_se^2)^2 / (n - 1))
p_value <- pt(t_statistic, df, lower.tail = FALSE)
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

# save for poster
poster_plot3 = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw)) +
  labs(y = "Equitable Threat Score (ETS)", x = expression("DHW threshold ("^o*"C-weeks)"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        text = element_text(size = 20))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1, 15))

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Poster plots")
ggsave(filename="poster_fig3.png",height=9, width=12.5, plot=poster_plot3)

#### area under curve

auc_function <- function(df) {
  auc = 0
  auc_se = 0
  n = 0
  for (i in 1:(length(df$dhw_threshold)-1)) {
    if (df$ets[i] > 0 & df$ets[i+1] > 0) {
      auc = auc + 0.5*(df$ets[i] + df$ets[i+1])*0.01
      auc_se = auc_se + 0.5*(df$ets_se[i] + df$ets_se[i+1])*0.01
      n = n + 1
    }
  }
  return(c(auc, auc_se, n))
}

auc_function(optimal_mhw_cat)
auc_function(optimal_dhw_cat)

# checking whether the AUCs are statistically different
n = 1400
mhw_auc_se = auc_function(optimal_mhw_cat)[2]
dhw_auc_se = auc_function(optimal_dhw_cat)[2]
mhw_auc = auc_function(optimal_mhw_cat)[1]
dhw_auc = auc_function(optimal_dhw_cat)[1]

pooled_se <- sqrt(mhw_auc_se^2 + dhw_auc_se^2)
t_statistic <- (mhw_auc - dhw_auc) / pooled_se
df <- 2*n - 1
p_value <- 2 * (1 - pt(abs(t_statistic), df))
p_value
alpha <- 0.05

p_value < alpha

