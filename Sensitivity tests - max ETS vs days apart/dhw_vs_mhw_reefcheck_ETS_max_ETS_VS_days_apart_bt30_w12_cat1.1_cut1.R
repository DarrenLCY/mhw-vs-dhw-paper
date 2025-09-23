rm(list = ls())

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - max ETS vs days apart")

library(ggplot2)

days_apart_ets2 = readRDS("dhw_vs_mhw_reefcheck_ETS_max_ETS_VS_days_apart_bt30_w12_cat1.1_cut1.Rds")

ggplot(days_apart_ets2) +
  geom_line(aes(days_apart, max_ets, color = mhw_or_dhw)) +
  geom_ribbon(aes(days_apart, ymin = max_ets_lwr, ymax = max_ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  labs(y = "Max Equitable Threat Score (ETS)", x = expression("Days apart"),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5)) +
  guides(fill = 'none')  +  # Remove the legend for fill
  ggtitle("GCBD bleaching dataset (bleaching threshold = 30%)") 

