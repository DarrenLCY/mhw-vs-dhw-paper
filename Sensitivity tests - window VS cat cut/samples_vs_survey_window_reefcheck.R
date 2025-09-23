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

# the below are the original parameters of the loaded array. DON'T CHANGE
windows = 6:30
mhw_categories <- seq(from = 0, to = 3, by = 0.1)
dhw_cutoffs <- seq(from = 0, to = 3, by = 0.1) # you can't go to less than 0 for both

index_15th_window = 10

all_n_da60 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da60.Rds")
all_n_da90 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da90.Rds")
all_n_da120 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")
all_n_da150 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da150.Rds")
all_n_da180 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da180.Rds")
all_n_da210 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da210.Rds")
all_n_da240 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da240.Rds")
all_n_da270 = readRDS("dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da270.Rds")

all_n = c(all_n_da60, all_n_da90, all_n_da120, all_n_da150, all_n_da180, all_n_da210, all_n_da240, all_n_da270)
days_apart = c(60,90,120,150,180,210,240,270)
results = data.frame(n = vector(), da = vector(), mhw_window = vector())

for (j in 1:index_15th_window) {
  results = rbind(results, data.frame(n = all_n_da60[j],
                                      da = days_apart[1],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da90[j],
                                      da = days_apart[2],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da120[j],
                                      da = days_apart[3],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da150[j],
                                      da = days_apart[4],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da180[j],
                                      da = days_apart[5],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da210[j],
                                      da = days_apart[6],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da240[j],
                                      da = days_apart[7],
                                      mhw_window = windows[j]))
  results = rbind(results, data.frame(n = all_n_da270[j],
                                      da = days_apart[8],
                                      mhw_window = windows[j]))
}

ggplot() +
  geom_point(data = results, aes(x = da, y = n)) 
