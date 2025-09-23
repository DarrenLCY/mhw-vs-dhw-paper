#' ------------------------------------------------------------------------------
#' R script to plot Fig. S1
#' 
#' @author  Darren Li Shing Hiung, University of Tasmania
#' @date    2025-09-22
#' @version 1.0
#' @license MIT
#' ------------------------------------------------------------------------------

rm(list = ls())

library(dplyr) # For basic data manipulation
library(ggplot2) # For visualising data
library(heatwaveR) # For detecting MHWs
# library(tidync) # For easily dealing with NetCDF data
library(gridExtra)
library(grid)
# library(maps)
# library(lubridate)
library(ncdf4)

# Hughes data
filename <- "C:/Users/dlcyli/OneDrive/Development of project and thesis/Approach of DeCarlo (2020) to determine MHW baselines/bleaching_Hughes_2018_corrected.txt"
bleach_data = read.table(filename, sep = "\t", header = TRUE)
colnames(bleach_data)[1] = "Latitude_Degrees"
colnames(bleach_data)[2] = "Longitude_Degrees"

# ReefCheck data
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Hunt for other coral mortality or bleaching data")
filename2 <- "Global_Coral_Bleaching_Database_SQLite_11_24_21.db"
# dbDriver deprecated
sqlite.driver <- RSQLite::SQLite()
db <- dbConnect(sqlite.driver,
                dbname = filename2)
Bleaching_tbl <- dbReadTable(db,"Bleaching_tbl")
Sample_Event_tbl <- dbReadTable(db,"Sample_Event_tbl")
Site_Info_tbl <- dbReadTable(db,"Site_Info_tbl")
Bleaching_tbl_filtered = Bleaching_tbl[which(!is.na(Bleaching_tbl$S4)),]
Sample_Event_tbl_filtered = Sample_Event_tbl[which(Sample_Event_tbl$Sample_ID %in% unique(Bleaching_tbl_filtered$Sample_ID)),]
Site_Info_tbl_filtered = Site_Info_tbl[which(Site_Info_tbl$Site_ID %in% unique(Sample_Event_tbl_filtered$Site_ID)),]
# remove depths greater than 10 m ? UPDATE: don't remove, just to be consistent with Donner et al. (2017) data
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

#####################
all_bleach_data = bleach_data[,c(1,2)]
all_bleach_data = rbind(all_bleach_data, Site_Info_tbl_filtered2[,c(3,4)])

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")
max_month_MMM <- nc_open("max_month_MMM_global_1x1.nc")
lat = ncvar_get(max_month_MMM, varid = "lat")
lon = ncvar_get(max_month_MMM, varid = "lon")
max_month_MMM = ncvar_get(max_month_MMM, varid = "__xarray_dataarray_variable__")
# mmm_and_max_month, lon, lat
max_month_MMM[1,100,100]

# transform data to df
max_month_MMM_df = data.frame(lat = vector(),
                              lon = vector(),
                              mmm = vector(),
                              max_month = vector())

t1 = Sys.time()
for (i in 1:180) {
  for (j in 1:360) {
    max_month_MMM_df_temp = data.frame(lat = lat[i],
                                  lon = lon[j],
                                  mmm = max_month_MMM[1,j,i],
                                  max_month = max_month_MMM[2,j,i])
    max_month_MMM_df = rbind(max_month_MMM_df, max_month_MMM_df_temp)
  }
}
t2 = Sys.time()
t2-t1 # 2 mins
unique(max_month_MMM_df$max_month)

# ---------- map bleaching data without month of MMM

library(rworldmap)
map.polygon <- getMap(resolution = "low")

require(ggplot2)
require(pheatmap)

ggplot() + 
  geom_polygon(data = map.polygon, aes(x = long, y = lat, group = group),lwd=0.1,fill="grey80",col="black") +
  coord_equal() + 
  geom_point(data=all_bleach_data, aes(x=Longitude_Degrees, y=Latitude_Degrees),alpha=0.5, colour="red")+
  theme_void()

##############################
### Month of MMM World Map ###
##############################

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

### Recenter ####

center <- 200 # positive values only - US centered view is 260

# shift coordinates to recenter loggers
max_month_MMM_df$long.recenter <-  ifelse(max_month_MMM_df$lon < center - 180 , 
                                          max_month_MMM_df$lon + 360, max_month_MMM_df$lon) 

# shift coordinates to recenter loggers
all_bleach_data$long.recenter <-  ifelse(all_bleach_data$Longitude_Degrees < center - 180 , 
                                         all_bleach_data$Longitude_Degrees + 360, all_bleach_data$Longitude_Degrees) 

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

map_mmm <- function(Site_Info_data) {
  MAP<-ggplot() + geom_point(data = Site_Info_data, 
                       aes(x = long.recenter, y = lat, 
                           colour = mmm), size = 2, alpha = 0.6)+theme_JMS() + 
    geom_polygon(aes(long.recenter,lat,group=group.regroup), size = 0.1, 
                 fill="lightgray", colour = "lightgray", data=worldmap.cp) + theme_bw() +
    scale_size(guide = "none") + 
    guides(shape = guide_legend(override.aes = list(size = 5))) +
    theme(panel.background = element_rect(fill = "white",
                                          colour = "white",
                                          size = 0.5, linetype = "solid"),
          panel.border = element_rect(colour = "black", fill=NA, size=1),
          axis.title=element_blank(), axis.text=element_blank(), axis.ticks=element_blank())+ # adds box around legend and fixes spacing 
    scale_y_continuous(expand = c(0,0), limits = c(-60, 90))+
    scale_x_continuous(expand = c(0,0), limits = c(20, 380))
  
  MAP
}

# Create a grid of polar coordinates
r <- seq(0, 1, length = 13)  # 12 values + 1 for the center
th <- seq(0, 2 * pi, length = 13)
d <- expand.grid(r = r, th = th)

# Convert polar coordinates to Cartesian coordinates
gg <- with(d, data.frame(d, x = r * sin(th), y = r * cos(th), z = hcl(h = 360 * th / (2 * pi), c = 100 * r, l = 65)))

# chosen colours 
chosen_colours <- seq(from = 13, to = 156, by = 13)

# Create the color wheel plot
ggplot(gg[chosen_colours,]) +
  geom_point(aes(x, y, color = z), size = 3) +
  scale_color_identity() +
  labs(x = "", y = "") +
  coord_fixed()

map_max_month <- function(Site_Info_data) {
  MAP<-ggplot() + geom_point(data = Site_Info_data[which(!is.na(Site_Info_data$max_month)),], 
                       aes(x = long.recenter, y = lat, 
                           colour = factor(max_month)), size = 1.5) + 
    geom_polygon(aes(long.recenter,lat,group=group.regroup), size = 0.1, 
                 fill="lightgray", colour = "lightgray", data=worldmap.cp) + theme_bw() +
    geom_point(data = all_bleach_data, 
               aes(x = long.recenter, y = Latitude_Degrees), size = 2, alpha = 0.6) +
    scale_color_manual(values = gg$z[chosen_colours]) +  # Use the color wheel values
    scale_size(guide = "none") + 
    guides(color = guide_legend(override.aes = list(size = 3))) + # Increase legend circle size 
    theme(panel.background = element_rect(fill = "white",
                                          colour = "white",
                                          size = 0.5, linetype = "solid"),
          panel.border = element_rect(colour = "black", fill=NA, size=1),
          axis.title=element_blank(),
          text = element_text(size = 15))+ # adds box around legend and fixes spacing 
    scale_y_continuous(expand = c(0,0), limits = c(-70, 90))+
    scale_x_continuous(expand = c(0,0), limits = c(20, 380)) +
    coord_cartesian(ylim = c(-40,40)) +
    geom_hline(yintercept = 0) +
    labs(colour = "Month")
  
  MAP
}

max_month_MMM_df$max_month[which(max_month_MMM_df$mmm == "NaN")] = NA

map_max_month(max_month_MMM_df)

# save
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")
ggsave(filename="FigS1.pdf", height=4, width=10, 
       plot=map_max_month(max_month_MMM_df))

ggsave(filename="FigS1.png", height=4, width=10, 
       plot=map_max_month(max_month_MMM_df))
