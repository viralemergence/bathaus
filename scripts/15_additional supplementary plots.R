# 15_predictions
# Variable importance of anthropogenic roosting and human population density 
# measures and citation correlation analyses
# briana.a.betke-1@ou.edu
# updated 12/07/26

#clear
rm(list=ls())
graphics.off()

# packages 
library(tidyverse)
library(plotrix)
library(mgcv)
library(patchwork)

setwd("/Users/brianabetke/Desktop/bathaus")

#### functions
# Variable importance extraction function
mean_var <- function(data_name){
  
  # pull relative importance
  vinf <- lapply(data_name,function(x) x$rinf)
  
  # bind with rbind
  data_vinf <- do.call(rbind,vinf)
  
  # tidy output
  df_name <- data_vinf %>%
    group_by(var) %>%
    summarize(avg = mean(rel.inf),
              se = std.error(rel.inf)) %>%
    ungroup()
}

# Performance extraction function
perf_agg=function(full, no_syn, no_hd, no_all, measure){
  
  ## format data
  n=length(sapply(full,function(x) x$measure))
  adata=data.frame(y=c(sapply(full,function(x) x[measure][[1]]),
                       sapply(no_syn,function(x) x[measure][[1]]),
                       sapply(no_hd,function(x) x[measure][[1]]),
                       sapply(no_all,function(x) x[measure][[1]])),
                   mod=c(rep('none',n),
                         rep('roosting ecology',n),
                         rep('human density metrics',n), 
                         rep('all',n)),
                   seed=c(sapply(full,function(x) x$seed),
                          sapply(no_syn,function(x) x$seed),
                          sapply(no_hd, function(x) x$seed),
                          sapply(no_all, function(x) x$seed)))
  rm(n)
  
  # conditionally cutoff negative pseudo R2 values
  if(full[[1]][["mod"]][["distribution"]][["name"]] != "bernoulli") {
    
    # change negatives to 0
    adata <- adata %>% mutate(y = ifelse(y <= 0, 0, y))
    
  }else{
    
    adata <- adata
    
  }
  
}

# performance comparisons 
comp_fig <- function(perf_df, response, bin){
  
  # factor mods
  perf_df$mod <- factor(perf_df$mod, levels = c("none", 
                                                "roosting ecology", 
                                                "human density metrics", 
                                                "all"))
  
  # 
  
  # run gam
  comp_gam <- gam(y ~ mod + s(seed, bs = "re"), 
                  data=perf_df, method="REML", family=betar)
  
  # pull pairwise comparisons
  means <- emmeans::emmeans(object = comp_gam,
                            specs = "mod")
  
  # add letters to each mean 
  mod_cld <- multcomp::cld(object = means,
                           adjust = "BH",
                           Letters = letters,
                           alpha = 0.05)
  if(bin=="yes"){
    
    # fig
    ggplot(perf_df, aes(x=mod,y=y,group=mod,color = mod)) +
      geom_violin() +
      geom_boxplot(width=0.2) +
      geom_jitter(position = position_jitter(seed = 1738))+
      geom_text(data = mod_cld, 
                aes(x = mod, y = (max(perf_df$y)+0.0001), label = .group), 
                size = 3, vjust=-2, hjust = 0.5, color = "black")+
      ylim(NA,max(perf_df$y)+0.005) +
      theme_bw() +
      labs(x = "variable removed", y = response) +
      scale_x_discrete(labels = function(x) str_wrap(x, width = 10)) +
      theme(panel.grid.major=element_blank(),
            panel.grid.minor=element_blank(),
            axis.text = element_text(size = 8),
            legend.position = "none")
    
  }else{
    
    ggplot(perf_df, aes(x=mod,y=y,group=mod,color = mod)) +
      geom_violin() +
      geom_boxplot(width=0.2) +
      geom_jitter(position = position_jitter(seed = 1738))+
      geom_text(data = mod_cld, 
                aes(x = mod, y = (max(perf_df$y)+0.0001), label = .group), 
                size = 3, vjust=-2, hjust = 0.5, color = "black")+
      ylim(NA,max(perf_df$y)+0.05) +
      theme_bw() +
      labs(x = "variable removed", y = response) +
      scale_x_discrete(labels = function(x) str_wrap(x, width = 10)) +
      theme(panel.grid.major=element_blank(),
            panel.grid.minor=element_blank(),
            axis.text = element_text(size = 8),
            legend.position = "none")
  }
  
}

#### extract info from models
## Virus species richness
# read in
vsp_brts <- readRDS("flat files/virus species richness full brts.rds")
vsp_no_syn_brts <- readRDS("flat files/virus species richness sans syn brts.rds")
vsp_no_hd_brts <- readRDS("flat files/virus species richness sans hd brts.rds")
vsp_no_all_brts <- readRDS("flat files/virus species richness sans all brts.rds")

# extract info
vsp_full <- mean_var(vsp_brts)
vsp_no_syn <- mean_var(vsp_no_syn_brts)
vsp_no_hd <- mean_var(vsp_no_hd_brts)
vsp_no_all <- mean_var(vsp_no_all_brts)

# model perf
vsp_perf <- perf_agg(vsp_brts, vsp_no_syn_brts, 
                     vsp_no_hd_brts, vsp_no_all_brts, "testr2")

# unload
rm(vsp_brts, vsp_no_syn_brts, vsp_no_hd_brts, vsp_no_all_brts)

## Zoonotic virus species richness
zsp_brts <- readRDS("flat files/zoonotic species richness full brts.rds")
zsp_no_syn_brts <- readRDS("flat files/zoonotic species richness sans syn brts.rds")
zsp_no_hd_brts <- readRDS("flat files/zoonotic species richness sans hd brts.rds")
zsp_no_all_brts <- readRDS("flat files/zoonotic species richness sans all brts.rds")

# variable importance
zsp_full <- mean_var(zsp_brts)
zsp_no_syn <- mean_var(zsp_no_syn_brts)
zsp_no_hd <- mean_var(zsp_no_hd_brts)
zsp_no_all <- mean_var(zsp_no_all_brts)

# performance
zsp_perf <- perf_agg(zsp_brts, zsp_no_syn_brts, 
                     zsp_no_hd_brts, zsp_no_all_brts, "testr2")

# unload
rm(zsp_brts, zsp_no_syn_brts, zsp_no_hd_brts, zsp_no_all_brts)

## Virus host models
vbin_brts <- readRDS("flat files/binary virus full brts.rds")
vbin_no_syn_brts <- readRDS("flat files/binary virus sans syn brts.rds")
vbin_no_hd_brts <- readRDS("flat files/binary virus sans hd brts.rds")
vbin_no_all_brts <- readRDS("flat files/binary virus sans all brts.rds")

# variable importance
vbin_full <- mean_var(vbin_brts)
vbin_no_syn <- mean_var(vbin_no_syn_brts)
vbin_no_hd <- mean_var(vbin_no_hd_brts)
vbin_no_all <- mean_var(vbin_no_all_brts)

# performance
vbin_perf <- perf_agg(vbin_brts, vbin_no_syn_brts, 
                      vbin_no_hd_brts, vbin_no_all_brts, "testAUC")

# unload
rm(vbin_brts, vbin_no_syn_brts, vbin_no_hd_brts, vbin_no_all_brts)

## Zoonotic binary model
zbin_brts <- readRDS("flat files/zoonotic binary full brts.rds")
zbin_no_syn_brts <- readRDS("flat files/zoonotic binary sans syn brts.rds")
zbin_no_hd_brts <- readRDS("flat files/zoonotic binary sans hd brts.rds")
zbin_no_all_brts <- readRDS("flat files/zoonotic binary sans all brts.rds")

# variable importance
zbin_full <- mean_var(zbin_brts)
zbin_no_syn <- mean_var(zbin_no_syn_brts)
zbin_no_hd <- mean_var(zbin_no_hd_brts)
zbin_no_all <- mean_var(zbin_no_all_brts)

# performance
zbin_perf <- perf_agg(zbin_brts, zbin_no_syn_brts, 
                      zbin_no_hd_brts, zbin_no_all_brts, "testAUC")

# unload
rm(zbin_brts, zbin_no_syn_brts, zbin_no_hd_brts, zbin_no_all_brts)

## citation models
cites_brts <- readRDS("flat files/citation brts.rds")
vcites_brts <- readRDS("flat files/virus citation brts.rds")

# extract variable importance only
cites_full <- mean_var(cites_brts)
vcites_full <- mean_var(vcites_brts)

rm(cites_brts, vcites_brts)

#### variable importance plots
# figure S5
# filter full by hd and synurbic
vsp_full %>% 
  filter(var %in% c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
                    "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2",
                    "Synurbic")) %>%
  mutate(outcome = "virus species richness") -> vsp_anthro

zsp_full %>% 
  filter(var %in% c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
                    "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2",
                    "Synurbic")) %>%
  mutate(outcome = "zoonotic virus species richness") -> zsp_anthro

vbin_full %>% 
  filter(var %in% c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
                    "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2",
                    "Synurbic")) %>%
  mutate(outcome = "virus hosting ability") -> vbin_anthro

zbin_full %>% 
  filter(var %in% c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
                    "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2",
                    "Synurbic")) %>%
  mutate(outcome = "zoonotic virus hosting ability") -> zbin_anthro

# bind
anthro_var <- rbind(vsp_anthro, zsp_anthro, vbin_anthro, zbin_anthro)

# figure
anthro_var$color <- ifelse(anthro_var$var == "Synurbic","red",NA)

# add column of clean variable names
anthro_var$names <- anthro_var$var

anthro_var$names <- anthro_var$names %>% 
  recode("log_X27.2_HuPopDen_Mean_n.km2" = "log mean human density",
         "X27.4_HuPopDen_Change" = "human density change",
         "log_X27.1_HuPopDen_Min_n.km2" = "log minimum human density",
         "log_X27.3_HuPopDen_5p_n.km2" = "log human density 5th %tile",
         "Synurbic" = "anthropogenic roosting ability")

anthro_var$outcome <- factor(anthro_var$outcome, 
                             levels = c("virus species richness",
                                        "zoonotic virus species richness",
                                        "virus hosting ability",
                                        "zoonotic virus hosting ability"))

# plot
png("/Users/brianabetke/Desktop/bathaus/figs/figure S6.png", 
    width=9,height=5.5,units="in",res=600)
ggplot(anthro_var, aes(x = reorder(names, desc(names)), y = avg, fill = color)) +
  geom_bar(stat = "identity",
           show.legend = FALSE) +
  geom_errorbar(aes(ymin = avg-se, ymax = avg+se),width = 0.2) +
  facet_wrap(~outcome) +
  xlab(" ") +
  ylab("average relative importance (%)") +
  theme_bw() +
  coord_flip()
dev.off()

rm(vsp_anthro, zsp_anthro, vbin_anthro, zbin_anthro, anthro_var)

# figure S12
# need to pull top 15 from Betke et al. 2024
# filter to top 15 plus anthro roosting
top <- c("log_X26.1_GR_Area_km2","habitat_breadth_n",
         "X28.1_Precip_Mean_mm","X30.1_AET_Mean_mm",
         "litter_size_n","X30.2_PET_Mean_mm",
         "dphy_plant","log_adult_body_length_mm",
         "det_fruit","log_adult_mass_g",
         "X26.2_GR_MaxLat_dd","category",
         "log_adult_forearm_length_mm", 
         "log_X27.2_HuPopDen_Mean_n.km2",
         "X26.3_GR_MinLat_dd", "Synurbic")

# might need to turn top into an df with a rank column 
topdf <- tibble(var = top, rank = 1:16)

# merge 
merge(topdf, vsp_full, by = "var") -> vsp_rank
merge(topdf, zsp_full, by = "var") -> zsp_rank
merge(topdf, vbin_full, by = "var") -> vbin_rank
merge(topdf, zbin_full, by = "var") -> zbin_rank

# add outcome names
vsp_rank$outcome <- "species richness"
zsp_rank$outcome <- "zoonotic species richness"
vbin_rank$outcome <- "virus host"
zbin_rank$outcome <- "zoonotic host"

# bind
rank <- rbind(vsp_rank, zsp_rank, vbin_rank, zbin_rank)

# add column of clean variable names
rank$names <- rank$var 

rank$names <- rank$names %>% recode("log_X26.1_GR_Area_km2" = "log geographic area",
                                    "habitat_breadth_n" = "habitat breadth",
                                    "X28.1_Precip_Mean_mm" = "mean precipitation",
                                    "X30.1_AET_Mean_mm" = "mean AET",
                                    "litter_size_n" = "litter size",
                                    "X30.2_PET_Mean_mm" = "mean PET",
                                    "dphy_plant" = "diet plants",
                                    "log_adult_body_length_mm" = "log adult body length",
                                    "det_fruit" = "diet fruit",
                                    "log_adult_mass_g" = "log adult mass",
                                    "X26.2_GR_MaxLat_dd" = "maximum lattitude",
                                    "category" = "conservation status",
                                    "log_adult_forearm_length_mm" = "log adult forearm length",
                                    "log_X27.2_HuPopDen_Mean_n.km2" = "mean human density",
                                    "X26.3_GR_MinLat_dd" = "minimum latitude",
                                    "Synurbic" = "anthropogenic roosting ability")


# color by top traits and anthro just to be clear?
rank$color <- ifelse(rank$var == "Synurbic","red",NA)

png("/Users/brianabetke/Desktop/bathaus/figs/figure S22.png", 
    width=9,height=5.5,units="in",res=600)
ggplot(rank, aes(x = reorder(names, -rank), y = avg, 
                 fill=color)) +
  geom_bar(stat = "identity",
           show.legend = FALSE) +
  geom_errorbar(aes(ymin = avg-se, ymax = avg+se),width = 0.2) +
  facet_wrap(~outcome) +
  xlab("anthropogenic roosting trait profile") +
  ylab("average relative importance") +
  #scale_fill_manual(name = var, ) +
  #scale_x_discrete(labels = anth$names) +
  theme_bw() +
  coord_flip()
dev.off()

rm(top, topdf, vsp_rank, zsp_rank, vbin_rank, zbin_rank, rank)

# difference plots
# need to calculate differences in variable importance from full model
# you'll need synurbic variable importance from no_hd (so anthro only models)
# pull anthro from fulls

# base values
all <- c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
         "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2",
         "Synurbic")

vsp_full %>% filter(var %in% all) -> vsp_b
zsp_full %>% filter(var %in% all) -> zsp_b
vbin_full %>% filter(var %in% all) -> vbin_b
zbin_full %>% filter(var %in% all) -> zbin_b

# pull hd from no anthro models
hd <- c("log_X27.2_HuPopDen_Mean_n.km2","X27.4_HuPopDen_Change",
        "log_X27.1_HuPopDen_Min_n.km2", "log_X27.3_HuPopDen_5p_n.km2")

vsp_no_syn %>% filter(var %in% hd) -> vsp_hd
zsp_no_syn %>% filter(var %in% hd) -> zsp_hd
vbin_no_syn %>% filter(var %in% hd) -> vbin_hd
zbin_no_syn %>% filter(var %in% hd) -> zbin_hd

# pull anthro from all no_hd
vsp_no_hd %>% filter(var == "Synurbic") -> vsp_syn
zsp_no_hd %>% filter(var == "Synurbic") -> zsp_syn
vbin_no_hd %>% filter(var == "Synurbic") -> vbin_syn
zbin_no_hd %>% filter(var == "Synurbic") -> zbin_syn

# pull synurbics from full
vsp_full %>% filter(var == "Synurbic") -> vsp_x
zsp_full %>% filter(var == "Synurbic") -> zsp_x
vbin_full %>% filter(var == "Synurbic") -> vbin_x
zbin_full %>% filter(var == "Synurbic") -> zbin_x

# merge together
# change col names in full before binding
vsp_b %>% rename(c("f_avg"="avg", "f_se"="se")) -> vsp_b
zsp_b %>% rename(c("f_avg"="avg", "f_se"="se")) -> zsp_b
vbin_b %>% rename(c("f_avg"="avg", "f_se"="se")) -> vbin_b
zbin_b %>% rename(c("f_avg"="avg", "f_se"="se")) -> zbin_b

# bind
merge(vsp_b[c("var","f_avg")], vsp_hd, by = "var") -> vsp_hd_diffs
merge(zsp_b[c("var","f_avg")], zsp_hd, by = "var") -> zsp_hd_diffs
merge(vbin_b[c("var","f_avg")], vbin_hd, by = "var") -> vbin_hd_diffs
merge(zbin_b[c("var","f_avg")], zbin_hd, by = "var") -> zbin_hd_diffs

# subtract var importance values 
vsp_hd_diffs$diffs <- vsp_hd_diffs$f_avg - vsp_hd_diffs$avg
zsp_hd_diffs$diffs <- zsp_hd_diffs$f_avg - zsp_hd_diffs$avg
vbin_hd_diffs$diffs <- vbin_hd_diffs$f_avg - vbin_hd_diffs$avg
zbin_hd_diffs$diffs <- zbin_hd_diffs$f_avg - zbin_hd_diffs$avg

# ggplot
# add names 
vsp_hd_diffs$outcomes <- "species richness"
zsp_hd_diffs$outcomes <- "zoonotic species richness"
vbin_hd_diffs$outcomes <- "virus host"
zbin_hd_diffs$outcomes <- "zoonotic virus host"

hd_diffs <- rbind(vsp_hd_diffs,zsp_hd_diffs,vbin_hd_diffs,zbin_hd_diffs)

hd_diffs$var2 <- hd_diffs$var %>% 
  recode("log_X27.2_HuPopDen_Mean_n.km2" = "log mean human density",
         "X27.4_HuPopDen_Change" = "human density change",
         "log_X27.1_HuPopDen_Min_n.km2" = "log minimum human density",
         "log_X27.3_HuPopDen_5p_n.km2" = "log human density 5th %tile")

png("/Users/brianabetke/Desktop/bathaus/figs/figure S7.png", 
    width=7,height=5.5,units="in",res=600)
ggplot(hd_diffs, aes(outcomes, diffs))+
  geom_bar(stat="identity") +
  facet_wrap(~var2) +
  labs(x="response",y="difference in variable importance (%)")+
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 10))+
  #theme(axis.text.x = element_text(angle = 45,vjust = 0.75))
  theme_bw()
dev.off()

# synurbic
vsp_x %>% rename(c("f_avg"="avg", "f_se"="se")) -> vsp_x
zsp_x %>% rename(c("f_avg"="avg", "f_se"="se")) -> zsp_x
vbin_x %>% rename(c("f_avg"="avg", "f_se"="se")) -> vbin_x
zbin_x %>% rename(c("f_avg"="avg", "f_se"="se")) -> zbin_x

merge(vsp_x[c("var","f_avg")], vsp_syn, by = "var") -> vsp_syn_diffs
merge(zsp_x[c("var","f_avg")], zsp_syn, by = "var") -> zsp_syn_diffs
merge(vbin_x[c("var","f_avg")], vbin_syn, by = "var") -> vbin_syn_diffs
merge(zbin_x[c("var","f_avg")], zbin_syn, by = "var") -> zbin_syn_diffs

# subtract var importance values 
vsp_syn_diffs$diffs <- vsp_syn_diffs$f_avg - vsp_syn_diffs$avg
zsp_syn_diffs$diffs <- zsp_syn_diffs$f_avg - zsp_syn_diffs$avg
vbin_syn_diffs$diffs <- vbin_syn_diffs$f_avg - vbin_syn_diffs$avg
zbin_syn_diffs$diffs <- zbin_syn_diffs$f_avg - zbin_syn_diffs$avg

# names
vsp_syn_diffs$outcomes <- "species richness"
zsp_syn_diffs$outcomes <- "zoonotic species richness"
vbin_syn_diffs$outcomes <- "virus host"
zbin_syn_diffs$outcomes <- "zoonotic virus host"

# bind 
syn_diffs <- rbind(vsp_syn_diffs, zsp_syn_diffs, vbin_syn_diffs, zbin_syn_diffs)

# you'll need variable importance for HD variables from no_syn models
png("/Users/brianabetke/Desktop/bathaus/figs/figure S8.png", 
    width=7,height=4,units="in",res=600)
ggplot(syn_diffs, aes(outcomes, diffs))+
  geom_bar(stat="identity") +
  labs(x="response",
       y="difference in variable importance (%)") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))+
  theme_bw()
dev.off()

#### model performance comparisons
vsp_comp <- comp_fig(vsp_perf, "test pseudo-R2", "no")
zsp_comp <- comp_fig(zsp_perf, "test pseudo-R2", "no")
vbin_comp <- comp_fig(vbin_perf, "test AUC", "yes")
zbin_comp <- comp_fig(zbin_perf,"test AUC", "yes")

# then patch them together
library(patchwork)

# export
png("figs/figure S3.png",width=7,height=7,units="in",res=600)
(vsp_comp + zsp_comp) / (vbin_comp + zbin_comp) + 
  plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 10)) 
dev.off()

#### Citation model comparisons 

## order all the var importance values and add ranks
# cite models
cites_full %>% arrange(-avg) %>% mutate(rank_cites = row_number()) -> cites_ranks
vcites_full %>% arrange(-avg) %>% mutate(rank_cites = row_number()) -> vcites_ranks

# full models
vsp_full %>% arrange(-avg) %>% mutate(rank_vsp = row_number()) -> vsp_ranks
zsp_full %>% arrange(-avg) %>% mutate(rank_zsp = row_number()) -> zsp_ranks
vbin_full %>% arrange(-avg) %>% mutate(rank_vbin = row_number()) -> vbin_ranks
zbin_full %>% arrange(-avg) %>% mutate(rank_zbin = row_number()) -> zbin_ranks

# merge
list(cites_ranks[c("var","rank_cites")], vsp_ranks[c("var","rank_vsp")],
     zsp_ranks[c("var","rank_zsp")], vbin_ranks[c("var","rank_vbin")],
     zbin_ranks[c("var","rank_zbin")]) %>% reduce(left_join) -> cite_merge

list(vcites_ranks[c("var","rank_cites")], vsp_ranks[c("var","rank_vsp")],
     zsp_ranks[c("var","rank_zsp")], vbin_ranks[c("var","rank_vbin")],
     zbin_ranks[c("var","rank_zbin")]) %>% reduce(left_join) -> vcite_merge

# maybe make this a function
cite_plots <- function(merge_df, cite_type){
  
  # calculate differences for new labels
  merge_df$vsp_difs <- abs(merge_df$rank_cites - merge_df$rank_vsp)
  merge_df$zsp_difs <- abs(merge_df$rank_cites - merge_df$rank_zsp)
  merge_df$vbin_difs <- abs(merge_df$rank_cites - merge_df$rank_vbin)
  merge_df$zbin_difs <- abs(merge_df$rank_cites - merge_df$rank_zbin)
  
  # new label column to point out largest differences
  merge_df$label_vsp <- ifelse(merge_df$vsp_difs > 20, merge_df$var, "")
  merge_df$label_zsp <- ifelse(merge_df$zsp_difs > 20, merge_df$var, "")
  merge_df$label_vbin <- ifelse(merge_df$vbin_difs > 20, merge_df$var, "")
  merge_df$label_zbin <- ifelse(merge_df$zbin_difs > 20, merge_df$var, "")
  
  # scatter plots
  ggplot(merge_df, aes(rank_cites, rank_vsp, label = label_vsp)) + 
    geom_point(color = "#E78AC3") +
    geom_abline(intercept = 0, slope = 1) +
    ggrepel::geom_text_repel(size = 2) +
    scale_x_continuous(limits = c(0,NA)) +
    scale_y_continuous(limits = c(0,NA)) +
    labs(y="feature rank for species richness", 
         x=paste("feature rank for ", cite_type, sep = "")) +
    theme_bw() +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text=element_text(size=6),
          axis.title=element_text(size=7),
          title = element_text(size=7)) -> rich 
  
  rich <- rich + ggpubr::stat_cor(method="spearman", cor.coef.name = "rho",
                                  size = 2.5)
  
  ggplot(merge_df, aes(rank_cites, rank_zsp, label = label_zsp)) + 
    geom_point(color = "#FC8D62") +
    geom_abline(intercept = 0, slope = 1) +
    ggrepel::geom_text_repel(size = 2) +
    scale_x_continuous(limits = c(0,NA)) +
    scale_y_continuous(limits = c(0,NA)) +
    labs(y="feature rank for zoonotic species richness", 
         x=paste("feature rank for ", cite_type, sep = "")) +
    theme_bw() +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text=element_text(size=6),
          axis.title=element_text(size=7)) -> zrich
  
  zrich <- zrich + ggpubr::stat_cor(method="spearman", cor.coef.name = "rho",
                                    size = 2.5)
  
  ggplot(merge_df, aes(rank_cites, rank_vbin, label = label_vbin)) + 
    geom_point(color = "#66C2A5") +
    geom_abline(intercept = 0, slope = 1) +
    ggrepel::geom_text_repel(size = 2) +
    scale_x_continuous(limits = c(0,NA)) +
    scale_y_continuous(limits = c(0,NA)) +
    labs(y="feature rank for host", 
         x=paste("feature rank for ", cite_type, sep = "")) +
    theme_bw() +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text=element_text(size=6),
          axis.title=element_text(size=7)) -> binary
  
  binary <- binary + ggpubr::stat_cor(method="spearman", cor.coef.name = "rho",
                                      size = 2.5)
  
  ggplot(merge_df, aes(rank_cites, rank_zbin, label = label_zbin)) +
    geom_point(color = "#8DA0CB") +
    geom_abline(intercept = 0, slope = 1) +
    ggrepel::geom_text_repel(size = 2) +
    scale_x_continuous(limits = c(0,NA)) +
    scale_y_continuous(limits = c(0,NA)) +
    labs(y="feature rank for zoonotic host", 
         x=paste("feature rank for ", cite_type, sep = "")) +
    theme_bw() +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text=element_text(size=6),
          axis.title=element_text(size=7)) -> zbinary
  
  zbinary <- zbinary + ggpubr::stat_cor(method="spearman", cor.coef.name = "rho",
                                        size = 2.5)
  
  # multiplot
  (rich + zrich) / (binary + zbinary) + plot_annotation(tag_levels = "A") & 
    theme(plot.tag = element_text(size = 10)) -> comp_plot
  
  # correlations
  rho_vsp <- cor.test(merge_df$rank_cites, merge_df$rank_vsp, method = "spearman")
  rho_zsp <- cor.test(merge_df$rank_cites, merge_df$rank_zsp, method = "spearman")
  rho_vbin <- cor.test(merge_df$rank_cites, merge_df$rank_vbin, method = "spearman")
  rho_zbin <- cor.test(merge_df$rank_cites, merge_df$rank_zbin, method = "spearman")
  
  # return a list with the plot and cor vals
  return(list(comp_plot, rho_vsp, rho_zsp, rho_vbin, rho_zbin))
  
}

# run function
cites_ls <- cite_plots(cite_merge, "citation")

# multiplot
png("figs/figure S9.png", width=6,height=6,units="in",res=300)
cites_ls[[1]]
dev.off()

# cor summaries
cites_ls[[2]]
cites_ls[[3]]
cites_ls[[4]]
cites_ls[[5]]

# virus citation comparisons
vcites_ls <- cite_plots(vcite_merge, "virus citation")

# compare ranks with correlation
png("figs/figure S10.png", width=6,height=6,units="in",res=300)
vcites_ls[[1]]
dev.off()

# cor summaries
vcites_ls[[2]]
vcites_ls[[3]]
vcites_ls[[4]]
vcites_ls[[5]]
