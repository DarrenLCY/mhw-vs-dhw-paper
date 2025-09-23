#' ------------------------------------------------------------------------------
#' R script to plot Fig. 2 of manuscript
#' .Rds file can be generated from "DHW vs MHW hughes ETS cat_cut 12w.R" script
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
library(ggplot2)
library(gridExtra)
library(grid)

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")

# load hughes results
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

dhw_threshold = vector(length = length(cat_cuts))
max_ets_mhw2 = data.frame(max_ets, dhw_threshold)
for (i in 1:length(cat_cuts)) {
  results_of_interest = all_results_mhw[which(all_results_mhw$cat_cut == cat_cuts[i]),]
  max_ets_mhw2$max_ets[i] = max(results_of_interest$ets)
  max_ets_mhw2$dhw_threshold[i] = results_of_interest$dhw_threshold[which(results_of_interest$ets == max(results_of_interest$ets))]
}

plot(max_ets_mhw$max_ets, ylim = c(0.1,0.25))
max_ets_plot = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 14)) +
  ggtitle("Maximum ETS of each curve\n corresponding to a MHW severity threshold") + 
  coord_cartesian(ylim = c(0.11,0.25)) + 
  annotation_custom(grobTree(textGrob("b", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=15,fontface='bold')))) +
  scale_y_continuous(position = "right")

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ets_plot = ggplot(all_results_mhw) +
  geom_line(data = all_results_mhw, aes(dhw_threshold, ets, color = cat_cut)) +
  geom_line(data = max_ets_mhw2, aes(dhw_threshold, max_ets),size=1) +
  labs(y = "ETS", x = expression("Minimum cumulative heat stress ("^o*"C-weeks)"),
       color = "Severity\nthreshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5),
        legend.position = "left", text = element_text(size = 14))  +
  coord_cartesian(ylim = c(0,0.25)) +
  ggtitle("ETS curves for each\n MHW severity threshold tested") + 
  scale_y_continuous(position = "right")

##### ALL PLOTS ####
# ratio A4 = 1:1.41
ggsave(filename="Fig2.pdf", height=4, width=10, 
       plot=grid.arrange(ets_plot, max_ets_plot, nrow = 1, widths=c(1, 0.7)))

ggsave(filename="Fig2.png", height=4, width=10, 
       plot=grid.arrange(ets_plot, max_ets_plot, nrow = 1, widths=c(1, 0.7)))
