#' ------------------------------------------------------------------------------
#' R script to plot Fig. S2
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
library(gridExtra)
library(grid)

setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")

# load hughes results
all_results = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe.Rds")
all_results_mmm_sd = readRDS("dhw_vs_mhw_hughes_ETS - cat_cut_12w_severe_MMM+SD.Rds")

# original DHW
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
mhw_plot_hughes = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets), color = "#00BFC4", size =1) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank()) +
  ggtitle("Determination of\noptimal threshold") + 
  coord_cartesian(ylim = c(0.11,0.25)) + 
  annotation_custom(grobTree(textGrob("a", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["MHW"]^"*" == 1), x=0.75,  y=0.92,
                                      gp=gpar(fontsize=22, col="#00BFC4"))))



mhw_plot_hughes_bigger_labels = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets), size =1) +
  labs(y = "Predictive skill for coral bleaching", x = "MHW baseline") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        text = element_text(size=15)) +
  coord_cartesian(ylim = c(0.11,0.25)) 

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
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
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

plot(max_ets_dhw$max_ets, ylim = c(0.13,0.21))

max_ets_mhw$mhw_or_dhw = "MHW"
max_ets_dhw$mhw_or_dhw = "DHW"
max_ets_mhw_dhw = rbind(max_ets_mhw, max_ets_dhw)

mhw_dhw_plot_hughes = ggplot(max_ets_mhw_dhw) +
  geom_line(aes(categories, max_ets, color = mhw_or_dhw), size =1) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        legend.position="none") +
  ggtitle("Determination of\noptimal threshold") + 
  coord_cartesian(ylim = c(0.11,0.25)) + 
  annotation_custom(grobTree(textGrob("a", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["MHW"]^"*" == 1), x=0.75,  y=0.89,
                                      gp=gpar(fontsize=22, col="#00BFC4",fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["DHW"]^"*" == 1), x=0.25,  y=0.28,
                                      gp=gpar(fontsize=22, col="#F8766D",fontface='bold'))))

all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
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
ets_diff_hughes = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_hughes/max(optimal_dhw_cat$ets)*100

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

optimal_plot_hughes = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        legend.position="none",
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        axis.title.x = element_blank())  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1, 15)) +
  ggtitle("ETS at optimal\nthresholds (original DHW)") + 
  annotation_custom(grobTree(textGrob("b", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold'))))

# ----------- modified DHW
all_results_mhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

plot(max_ets_mhw$max_ets, ylim = c(0.1,0.25))
ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20)) +
  ggtitle("Optimal\nseverity threshold = 1") + 
  coord_cartesian(ylim = c(0.11,0.25)) + 
  annotation_custom(grobTree(textGrob("a", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold'))))

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

all_results_dhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

plot(max_ets_dhw$max_ets, ylim = c(0.13,0.25))
ggplot(max_ets_dhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "DHW threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.y = element_blank()) +
  ggtitle("Optimal\nDHW threshold = 1") + 
  coord_cartesian(ylim = c(0.11,0.25)) + 
  annotation_custom(grobTree(textGrob("b", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.25))

# max ets for MHW
which.max(max_ets_mhw$max_ets)
mhw_cat = which.max(max_ets_mhw$max_ets) # test
max_ets_mhw$categories[mhw_cat]
optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[mhw_cat]),]
max(optimal_mhw_cat$ets)

# max ets for DHW
which.max(max_ets_dhw$max_ets)
dhw_cat = which.max(max_ets_mhw$max_ets) # I believe you have to use the same cat as for MHW to make the curves comparable
max_ets_dhw$categories[dhw_cat]
optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[dhw_cat]),]
max(optimal_dhw_cat$ets)

# difference
ets_diff_hughes = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_hughes/max(optimal_dhw_cat$ets)*100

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

optimal_plot_hughes_mdhw = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "Hughes et al. (2018)", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 18),
        axis.ticks.y = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.8, 0.7))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1, 15)) +
  ggtitle("ETS at optimal severity\nthreshold (modified DHW)") + 
  annotation_custom(grobTree(textGrob("c", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) +
  scale_y_continuous(position = "right")

final_plot_hughes = grid.arrange(mhw_dhw_plot_hughes, optimal_plot_hughes, optimal_plot_hughes_mdhw,
             nrow = 1, widths=c(1, 1, 0.9))

# load reefcheck results
setwd("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis")
all_results = readRDS("dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120.Rds")
all_results_mmm_sd = readRDS("dhw_vs_mhw_reefcheck_ETS - cat_cut_12w_bt40_da120_MMM+SD.Rds")

all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

max_ets_mhw$categories[which(max_ets_mhw$max_ets == max(max_ets_mhw$max_ets))]
mhw_plot_reefcheck = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets), size =1) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank()) +
  coord_cartesian(ylim = c(0,0.25)) + # for bt30 
  annotation_custom(grobTree(textGrob("e", x=0.08,  y=0.92,
                                    gp=gpar(fontsize=20,fontface='bold')))) 

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.2))

all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

max_ets_dhw$categories[which(max_ets_dhw$max_ets == max(max_ets_dhw$max_ets))]

max_ets_mhw$mhw_or_dhw = "MHW"
max_ets_dhw$mhw_or_dhw = "DHW"
max_ets_mhw_dhw = rbind(max_ets_mhw, max_ets_dhw)

mhw_dhw_plot_reefcheck = ggplot(max_ets_mhw_dhw) +
  geom_line(aes(categories, max_ets, color = mhw_or_dhw), size =1) +
  labs(y = "Max ETS", x = "DHW threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        legend.position="none") + 
  coord_cartesian(ylim = c(0,0.25)) + # for bt30 
  annotation_custom(grobTree(textGrob("d", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["MHW"]^"*" == 0.8), x=0.75,  y=0.89,
                                      gp=gpar(fontsize=22, col="#00BFC4",fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["DHW"]^"*" == 1), x=0.55,  y=0.52,
                                      gp=gpar(fontsize=22, col="#F8766D",fontface='bold')))) 
  
all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.20))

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
ets_diff_reefcheck = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_reefcheck/max(optimal_dhw_cat$ets)*100

# checking whether the maximum value for MHW is statistically greater than that of DHW
all_n_reefcheck = readRDS("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/reefcheck_files/dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")
n = all_n_reefcheck[7]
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

optimal_plot_reefcheck = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        legend.position="none",
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        axis.title.x = element_blank())  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(2, 15)) +
  annotation_custom(grobTree(textGrob("e", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

# ----------- modified DHW

all_results_mhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

max_ets_mhw$categories[which(max_ets_mhw$max_ets == max(max_ets_mhw$max_ets))]
ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20)) +
  ggtitle("Optimal\nseverity threshold = 1") + 
  coord_cartesian(ylim = c(0,0.25)) + # for bt30 
  annotation_custom(grobTree(textGrob("d", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.2))

all_results_dhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

max_ets_dhw$categories[which(max_ets_dhw$max_ets == max(max_ets_dhw$max_ets))]
ggplot(max_ets_dhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "DHW threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.y = element_blank()) +
  ggtitle("Optimal\nDHW threshold = 1") + 
  coord_cartesian(ylim = c(0,0.25)) + # for bt30 
  annotation_custom(grobTree(textGrob("e", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.20))

# max ets for MHW
which.max(max_ets_mhw$max_ets)
max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]
optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
max(optimal_mhw_cat$ets)

# max ets for DHW
dhw_cut = which.max(max_ets_dhw$max_ets) 
dhw_cut = 9 # using the same cat as MHW to make the curves comparable
max_ets_dhw$categories[dhw_cut]
optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[dhw_cut]),]
max(optimal_dhw_cat$ets)

# difference
ets_diff_reefcheck = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_reefcheck/max(optimal_dhw_cat$ets)*100

# checking whether the maximum value for MHW is statistically greater than that of DHW
all_n_reefcheck = readRDS("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/reefcheck_files/dhw_vs_mhw_reefcheck_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")
n = all_n_reefcheck[7]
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

optimal_plot_reefcheck_mdhw = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "Reef Check", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 18),
        legend.position = 'none')  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(2, 15)) +
  annotation_custom(grobTree(textGrob("f", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) +
  scale_y_continuous(position = "right") 

final_plot_reefcheck = grid.arrange(mhw_dhw_plot_reefcheck, optimal_plot_reefcheck, optimal_plot_reefcheck_mdhw,
                                 nrow = 1, widths=c(1, 1, 0.9))

# load donner results
all_results = readRDS("dhw_vs_mhw_donner_ETS - cat_cut_12w_severe_da120.Rds")
all_results_mmm_sd = readRDS("dhw_vs_mhw_donner_ETS - cat_cut_12w_severe_da120_MMM+SD.Rds")

all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

max_ets_mhw$categories[which(max_ets_mhw$max_ets == max(max_ets_mhw$max_ets))]
mhw_plot_donner = ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets), size =1) +
  labs(y = "Max ETS", x = expression(atop("MHW severity threshold", paste(" ")))) +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20)) +
  ggtitle("Optimal\nseverity threshold = 0.9") + 
  coord_cartesian(ylim = c(0.1,0.25)) + 
  annotation_custom(grobTree(textGrob("i", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  # see: https://stackoverflow.com/questions/13223846/ggplot2-two-line-label-with-expression
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.20))

all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

max_ets_dhw$categories[which(max_ets_dhw$max_ets == max(max_ets_dhw$max_ets))]

max_ets_mhw$mhw_or_dhw = "MHW"
max_ets_dhw$mhw_or_dhw = "DHW"
max_ets_mhw_dhw = rbind(max_ets_mhw, max_ets_dhw)

mhw_dhw_plot_donner = ggplot(max_ets_mhw_dhw) +
  geom_line(aes(categories, max_ets, color = mhw_or_dhw), size =1) +
  labs(y = "Max ETS", x = expression(atop("MHW/DHW threshold", paste(" ")))) +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        legend.position = 'none') +
  coord_cartesian(ylim = c(0.1,0.25)) + 
  annotation_custom(grobTree(textGrob("g", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["MHW"]^"*" == 0.9), x=0.75,  y=0.89,
                                      gp=gpar(fontsize=22, col="#00BFC4",fontface='bold')))) + 
  annotation_custom(grobTree(textGrob(expression(alpha["DHW"]^"*" == 1.5), x=0.55,  y=0.32,
                                      gp=gpar(fontsize=22, col="#F8766D",fontface='bold'))))  

ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.2))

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
ets_diff_donner = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_donner/max(optimal_dhw_cat$ets)*100

# checking whether the maximum value for MHW is statistically greater than that of DHW
all_n_donner = readRDS("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/donner_files/dhw_vs_mhw_donner_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")
n = all_n_donner[7]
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

optimal_plot_donner = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18),
        legend.position="none")  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1.5, 10)) +
  annotation_custom(grobTree(textGrob("h", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

# ----------- modified DHW

all_results_mhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "MHW"),]
cat_cuts = unique(all_results_mhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_mhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
  max_ets_mhw$categories[i] = cat_cuts[i]
}

max_ets_mhw$categories[which(max_ets_mhw$max_ets == max(max_ets_mhw$max_ets))]
ggplot(max_ets_mhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "MHW severity threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20)) +
  ggtitle("Optimal\nseverity threshold = 0.9") + 
  coord_cartesian(ylim = c(0.1,0.25)) + 
  annotation_custom(grobTree(textGrob("g", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) 

ggplot(all_results_mhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.20))

all_results_dhw = all_results_mmm_sd[which(all_results_mmm_sd$mhw_or_dhw == "DHW"),]
cat_cuts = unique(all_results_dhw$cat_cut)

max_ets = vector(length = length(cat_cuts))
categories = vector(length = length(cat_cuts))
max_ets_dhw = data.frame(max_ets, categories)
for (i in 1:length(cat_cuts)) {
  max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
  max_ets_dhw$categories[i] = cat_cuts[i]
}

max_ets_dhw$categories[which(max_ets_dhw$max_ets == max(max_ets_dhw$max_ets))]
ggplot(max_ets_dhw) +
  geom_line(aes(categories, max_ets)) +
  labs(y = "Max ETS", x = "DHW threshold") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.title.y = element_blank()) +
  ggtitle("Optimal\nDHW threshold = 1.5") + 
  coord_cartesian(ylim = c(0.1,0.25)) + 
  annotation_custom(grobTree(textGrob("h", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold'))))  

ggplot(all_results_dhw) +
  geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
  labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Category") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1))  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.2))

# max ets for MHW
which.max(max_ets_mhw$max_ets)
max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]
optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
max(optimal_mhw_cat$ets)

# max ets for DHW
dhw_cut = which.max(max_ets_dhw$max_ets)
dhw_cut = 10
max_ets_dhw$categories[dhw_cut]
optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[dhw_cut]),]
max(optimal_dhw_cat$ets)

# difference
ets_diff_donner = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
ets_diff_donner/max(optimal_dhw_cat$ets)*100

# checking whether the maximum value for MHW is statistically greater than that of DHW
all_n_donner = readRDS("C:/Users/dlcyli/OneDrive/PhD_Code/Linking DHW and MHW/Final ETS DHW vs MHW analysis/Sensitivity tests - window VS cat cut/donner_files/dhw_vs_mhw_donner_ETS_window_VS_cat_cut_all_n_w6-30_da120.Rds")
n = all_n_donner[7]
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

optimal_plot_donner_mdhw = ggplot(ets_results) +
  geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
  geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw), size =1) +
  labs(y = "Donner et al. (2017)", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
       color = "Metric") +
  theme(panel.background = element_rect(fill = "white",
                                        colour = "white",
                                        size = 0.5, linetype = "solid"),
        panel.border = element_rect(colour = "black", fill=NA, size=1),
        plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 18),
        legend.position = 'none')  +
  guides(fill = 'none') +  # Remove the legend for fill
  coord_cartesian(ylim = c(0,0.3), xlim = c(1.5, 10)) +
  annotation_custom(grobTree(textGrob("i", x=0.08,  y=0.92,
                                      gp=gpar(fontsize=20,fontface='bold')))) +
  scale_y_continuous(position = "right") 

final_plot_donner = grid.arrange(mhw_dhw_plot_donner, optimal_plot_donner, optimal_plot_donner_mdhw,
                                    nrow = 1, widths=c(1, 1, 0.9))

# load all results - all datasets combined
# all_results = readRDS("dhw_vs_mhw_all_datasets_ETS - cat_cut_12w.Rds")
# 
# all_results_mhw = all_results[which(all_results$mhw_or_dhw == "MHW"),]
# cat_cuts = unique(all_results_mhw$cat_cut)
# 
# max_ets = vector(length = length(cat_cuts))
# categories = vector(length = length(cat_cuts))
# max_ets_mhw = data.frame(max_ets, categories)
# for (i in 1:length(cat_cuts)) {
#   max_ets_mhw$max_ets[i] = max(all_results_mhw$ets[which(all_results_mhw$cat_cut == cat_cuts[i])])
#   max_ets_mhw$categories[i] = cat_cuts[i]
# }
# 
# plot(max_ets_mhw$max_ets, ylim = c(0.1,0.25))
# mhw_plot_all = ggplot(max_ets_mhw) +
#   geom_line(aes(categories, max_ets)) +
#   labs(y = "Max ETS", x = "MHW severity threshold") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1),
#         plot.title = element_text(hjust = 0.5), text = element_text(size = 20)) +
#   ggtitle("Optimal\nseverity threshold = 1") + 
#   coord_cartesian(ylim = c(0.11,0.25)) + 
#   annotation_custom(grobTree(textGrob("a", x=0.08,  y=0.92,
#                                       gp=gpar(fontsize=20,fontface='bold'))))
# 
# all_results_mhw$cat_cut = as.factor(all_results_mhw$cat_cut)
# ggplot(all_results_mhw) +
#   geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
#   labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
#        color = "Category") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1))  +
#   guides(fill = 'none') +  # Remove the legend for fill
#   coord_cartesian(ylim = c(0,0.25))
# 
# all_results_dhw = all_results[which(all_results$mhw_or_dhw == "DHW"),]
# cat_cuts = unique(all_results_dhw$cat_cut)
# 
# max_ets = vector(length = length(cat_cuts))
# categories = vector(length = length(cat_cuts))
# max_ets_dhw = data.frame(max_ets, categories)
# for (i in 1:length(cat_cuts)) {
#   max_ets_dhw$max_ets[i] = max(all_results_dhw$ets[which(all_results_dhw$cat_cut == cat_cuts[i])])
#   max_ets_dhw$categories[i] = cat_cuts[i]
# }
# 
# plot(max_ets_dhw$max_ets, ylim = c(0.13,0.25))
# dhw_plot_hughes = ggplot(max_ets_dhw) +
#   geom_line(aes(categories, max_ets)) +
#   labs(y = "Max ETS", x = "DHW threshold") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1),
#         plot.title = element_text(hjust = 0.5), text = element_text(size = 20),
#         axis.title.y = element_blank()) +
#   ggtitle("Optimal\nDHW threshold = 1") + 
#   coord_cartesian(ylim = c(0.11,0.25)) + 
#   annotation_custom(grobTree(textGrob("b", x=0.08,  y=0.92,
#                                       gp=gpar(fontsize=20,fontface='bold')))) 
# 
# all_results_dhw$cat_cut = as.factor(all_results_dhw$cat_cut)
# ggplot(all_results_dhw) +
#   geom_line(aes(dhw_threshold, ets, color = cat_cut)) +
#   labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
#        color = "Category") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1))  +
#   guides(fill = 'none') +  # Remove the legend for fill
#   coord_cartesian(ylim = c(0,0.25))
# 
# # max ets for MHW
# which.max(max_ets_mhw$max_ets)
# max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]
# optimal_mhw_cat = all_results_mhw[which(all_results_mhw$cat_cut == max_ets_mhw$categories[which.max(max_ets_mhw$max_ets)]),]
# max(optimal_mhw_cat$ets)
# 
# # max ets for DHW
# which.max(max_ets_dhw$max_ets)
# max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]
# optimal_dhw_cat = all_results_dhw[which(all_results_dhw$cat_cut == max_ets_dhw$categories[which.max(max_ets_dhw$max_ets)]),]
# max(optimal_dhw_cat$ets)
# 
# # difference
# overall_diff = max(optimal_mhw_cat$ets) - max(optimal_dhw_cat$ets)
# overall_diff/max(optimal_dhw_cat$ets)*100
# 
# # checking whether the maximum value for MHW is statistically greater than that of DHW
# n = 34*100 + all_n_reefcheck[7] + all_n_donner[7]
# mhw_ets_se = optimal_mhw_cat$ets_se[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
# mhw_ets_se
# dhw_ets_se = optimal_dhw_cat$ets_se[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
# dhw_ets_se
# mhw_ets = optimal_mhw_cat$ets[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))][1]
# mhw_ets
# dhw_ets = optimal_dhw_cat$ets[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))][1]
# dhw_ets
# 
# pooled_se <- sqrt(mhw_ets_se^2 + dhw_ets_se^2)
# t_statistic <- (mhw_ets - dhw_ets) / pooled_se
# df <- 2*n - 1
# p_value <- 2 * (1 - pt(abs(t_statistic), df))
# p_value
# alpha <- 0.05
# 
# p_value < alpha
# 
# ## ETS plots at the optimal MHW and DHW thresholds
# ets_results = rbind(optimal_mhw_cat, optimal_dhw_cat)
# 
# # at which DHW threshold are the ETS max?
# optimal_dhw_cat$dhw_threshold[which(optimal_dhw_cat$ets == max(optimal_dhw_cat$ets))]
# optimal_mhw_cat$dhw_threshold[which(optimal_mhw_cat$ets == max(optimal_mhw_cat$ets))]
# 
# # confidence intervals
# ets_results$ets_lwr = ets_results$ets - 2*ets_results$ets_se
# ets_results$ets_upr = ets_results$ets + 2*ets_results$ets_se
# 
# optimal_plot_hughes = ggplot(ets_results) +
#   geom_ribbon(aes(dhw_threshold, ymin = ets_lwr, ymax = ets_upr, fill = mhw_or_dhw), alpha = 0.1) +
#   geom_line(aes(dhw_threshold, ets, color = mhw_or_dhw)) +
#   labs(y = "ETS", x = expression(atop("Minimum cumulative", paste("heat stress ("^o*"C-weeks)"))),
#        color = "Metric") +
#   theme(panel.background = element_rect(fill = "white",
#                                         colour = "white",
#                                         size = 0.5, linetype = "solid"),
#         panel.border = element_rect(colour = "black", fill=NA, size=1),
#         plot.title = element_text(hjust = 0.5), text = element_text(size = 20))  +
#   guides(fill = 'none') +  # Remove the legend for fill
#   coord_cartesian(ylim = c(0,0.3), xlim = c(1, 15)) +
#   ggtitle("Optimal thresholds\nfor both definitions") + 
#   annotation_custom(grobTree(textGrob("c", x=0.08,  y=0.92,
#                                       gp=gpar(fontsize=20,fontface='bold'))))

# final_plot_all = grid.arrange(mhw_plot_hughes, dhw_plot_hughes, optimal_plot_hughes,
#                                  nrow = 1, widths=c(1, 1, 0.9))

##### ALL PLOTS ####
# ratio A4 = 1:1.41
ggsave(filename="FigS2.pdf", height=10, width=15, 
       plot=grid.arrange(final_plot_hughes, final_plot_reefcheck, final_plot_donner,
                         ncol = 1, heights=c(1.2,1,1.2)))

ggsave(filename="FigS2.png", height=10, width=15, 
       plot=grid.arrange(final_plot_hughes, final_plot_reefcheck, final_plot_donner,
                         ncol = 1, heights=c(1.2,1,1.2)))
