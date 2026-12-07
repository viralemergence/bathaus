# 14_predictions
# Host model predictions and maps
# briana.a.betke-1@ou.edu
# updated 12/06/26

# comparing 
# clear environment
rm(list=ls()) 
graphics.off()

# Packages
library(tidyverse)
library(PresenceAbsence)
library(patchwork)

###### Model predictions
# read in model prediction csv files
setwd("/Users/brianabetke/Desktop/bathaus")
zbin_apreds <- read.csv("flat files/zoonotic virus host predictions.csv")
vbin_apreds <- read.csv("flat files/virus host predictions.csv")

#### threshold predictions
### testing thresholds
### MaxSens+Spec (3), MaxKappa(4), ObsPrev (7), MeanProb (8), ReqSens85 (10),
### ReqSens90 (10), ReqSens95 (10)

## virus models with roosting
ts.p95 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','with')]),
                             threshold = 10001,
                             opt.methods = c(3,4,7,8,10),
                             req.sens = 0.95,
                             na.rm = TRUE)

ts.p90 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','with')]),
                             threshold = 10001,
                             opt.methods = c(3,4,7,8,10),
                             req.sens = 0.90,
                             na.rm = TRUE)

ts.p85 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','with')]),
                             threshold = 10001,
                             opt.methods = c(3,4,7,8,10),
                             req.sens = 0.85,
                             na.rm = TRUE)

## Virus models without
nts.p95 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','without')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.95,
                              na.rm = TRUE)

nts.p90 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','without')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.90,
                              na.rm = TRUE)

nts.p85 <- optimal.thresholds(data.frame(vbin_apreds[,c('species','dum_virus','without')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.85,
                              na.rm = TRUE)

### Zoonotic hosts
## virus models with roosting
zts.p95 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','with')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.95,
                              na.rm = TRUE)

zts.p90 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','with')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.90,
                              na.rm = TRUE)


zts.p85 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','with')]),
                              threshold = 10001,
                              opt.methods = c(3,4,7,8,10),
                              req.sens = 0.85,
                              na.rm = TRUE)

## without
# 95%
nzts.p95 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','without')]),
                               threshold = 10001,
                               opt.methods = c(3,4,7,8,10),
                               req.sens = 0.95,
                               na.rm = TRUE)

nzts.p90 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','without')]),
                               threshold = 10001,
                               opt.methods = c(3,4,7,8,10),
                               req.sens = 0.90,
                               na.rm = TRUE)

nzts.p85 <- optimal.thresholds(data.frame(zbin_apreds[,c('species','dum_zvirus','without')]),
                               threshold = 10001,
                               opt.methods = c(3,4,7,8,10),
                               req.sens = 0.85,
                               na.rm = TRUE)

#### Pull counts, sensitivity, and specificity for comparison
### summary function
# t is the df of thresholds/the output of the optimal.threshold()
# pdata is the data with the probabilities from the brts
# type is the outcome - virus or zoonotic virus
# with is to run using the with or without column
t_summary <- function(t, pdata, type, anthro){
  
  # outcome type to assign observed values for sen and spec functions
  if(type == "dum_virus"){
    
    obs <- pdata$dum_virus
    
  }else{
    
    obs <- pdata$dum_zvirus
    
  }
  
  # with or without anthro
  if(anthro == "with") {
    
    probs <- pdata$with
    
  }else{
    
    probs <- pdata$without
    
  }
  
  ## for loop to run through rows of cut offs
  # initial list
  vals <- list()
  
  for(i in 1:nrow(t)) {
    
    pdata %>% mutate(bin = !!sym(anthro) > t[i,2]) %>% 
      filter(!!sym(type)==0 & bin==T) %>% summarize(n = n()) %>% 
      mutate(Method = t[i,1]) -> no
    
    InformationValue::sensitivity(obs, probs, t[i, 2]) -> sen
    
    InformationValue::specificity(obs, probs, t[i, 2]) -> spec
    
    tbbl <- tibble(no, sen, spec)
    
    vals[[i]] <-  tbbl
    
  }
  
  # bind rows of stats together  
  agg <- do.call(rbind, vals)
  
  # merge to thresholds
  df <- merge(t, agg, by = "Method")
  
  # return df     
  return(df)
  
}

## create the threshold dfs
# virus with synurbic
ts.p85 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens85", Method)) -> t.85
ts.p90 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens90", Method)) -> t.90
ts.p95 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens95", Method)) -> t.95

rbind(t.85, t.90[5,], t.95[5,]) -> ts

# virus without synurbic
nts.p85 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens85", Method)) -> nt.85
nts.p90 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens90", Method)) -> nt.90
nts.p95 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens95", Method)) -> nt.95

rbind(nt.85, nt.90[5,], nt.95[5,]) -> nts

# zoonotic virus with synurbic
zts.p85 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens85", Method)) -> zt.85
zts.p90 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens90", Method)) -> zt.90
zts.p95 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens95", Method)) -> zt.95

rbind(zt.85, zt.90[5,], zt.95[5,]) -> zts

# zoonotic virus without synurbic
nzts.p85 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens85", Method)) -> nzt.85
nzts.p90 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens90", Method)) -> nzt.90
nzts.p95 %>% 
  mutate(Method = ifelse(Method == "ReqSens", "ReqSens95", Method)) -> nzt.95

rbind(nzt.85, nzt.90[5,], nzt.95[5,]) -> nzts

# run summary function
v_df <- t_summary(ts, vbin_apreds, "dum_virus", "with")
nv_df <- t_summary(nts, vbin_apreds, "dum_virus", "without")
z_df <- t_summary(zts, zbin_apreds, "dum_zvirus", "with")
nz_df <- t_summary(nzts, zbin_apreds, "dum_zvirus", "without")

# bind with and without
v_df$anthro <- "with"
nv_df$anthro <- "without"
z_df$anthro <- "with"
nz_df$anthro <- "without"

# rename threshold col
v_df %>% rename(t = with) -> v_df
nv_df %>% rename(t = without) -> nv_df
z_df %>% rename(t = with) -> z_df
nz_df %>% rename(t = without) -> nz_df

# bind virus
rbind(v_df, nv_df) -> virus
rbind(z_df, nz_df) -> zvirus

# order and export
virus %>% group_by(Method) %>% arrange(Method) %>% ungroup() -> virus
zvirus %>% group_by(Method) %>% arrange(Method) %>% ungroup() -> zvirus

virus %>% mutate_if(is.numeric, round, digits = 5) -> virus
zvirus %>% mutate_if(is.numeric, round, digits = 5) -> zvirus 

# save
write.csv(virus, "flat files/Table S3 host thresholds.csv", row.names = FALSE)
write.csv(zvirus, "flat files/Table S4 zoonotic host thresholds.csv", row.names = FALSE)

### summary figures
## virus hosting plots
# barplot of counts
virus %>% ggplot(aes(reorder(Method, n), n, fill = anthro)) + 
  geom_col(position="dodge") +
  labs(y = "predicted novel species", x = "method", 
       fill = "roosting variable") +
  theme_bw() +
  theme(legend.position = "top",
        legend.text = element_text(size=6),
        legend.key.size = unit(0.35, "cm"),
        legend.title = element_text(size=7),
        axis.text=element_text(size=6),
        axis.title=element_text(size=7)) -> n_bar

# specificity plot
virus %>% select(Method, spec, anthro) %>% 
  ggplot(aes(anthro, spec, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "specificity", x = "roosting variable") +
  theme_bw() +
  theme(legend.position = "none", 
        axis.text=element_text(size=6),
        axis.title=element_text(size=7))-> spec_gg

# sensitivity plot
virus %>% select(Method, sen, anthro) %>% 
  ggplot(aes(anthro, sen, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "sensitivty", x = "roosting variable", color = "method") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.text = element_text(size=6),
        legend.title = element_text(size=7),
        axis.text=element_text(size=6),
        axis.title=element_text(size=7))-> sen_gg

# threshold plot
virus %>% select(Method, t, anthro) %>% 
  ggplot(aes(anthro, t, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "threshold", x = "roosting variable") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text=element_text(size=6),
        axis.title=element_text(size=7)) -> t_gg

# multiplot
(t_gg + sen_gg + spec_gg) -> bottom
n_bar/bottom -> togetha

# save
png("figs/figure S14.png", width=5,height=6,units="in",res=300)
togetha + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

## zoonotic hosting summary figure
# count barplot
zvirus %>% ggplot(aes(reorder(Method, n), n, fill = anthro)) + 
  geom_col(position="dodge") +
  labs(y = "predicted novel species", x = "method", 
       fill = "roosting variable") +
  theme_bw() +
  theme(legend.position = "top",
        legend.text = element_text(size=6),
        legend.key.size = unit(0.35, "cm"),
        legend.title = element_text(size=7),
        axis.text=element_text(size=6),
        axis.title=element_text(size=7)) -> n_bar

# specificity plot
zvirus %>% select(Method, spec, anthro) %>% 
  ggplot(aes(anthro, spec, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "specificity", x = "roosting variable") +
  theme_bw() +
  theme(legend.position = "none", 
        axis.text=element_text(size=6),
        axis.title=element_text(size=7))-> spec_gg

# sensitivity plot
zvirus %>% select(Method, sen, anthro) %>% 
  ggplot(aes(anthro, sen, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "sensitivty", x = "roosting variable", color = "method") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.text = element_text(size=6),
        legend.title = element_text(size=7),
        axis.text=element_text(size=6),
        axis.title=element_text(size=7))-> sen_gg

# threshold plot
zvirus %>% select(Method, t, anthro) %>% 
  ggplot(aes(anthro, t, group = Method, color = Method)) + 
  geom_point() + geom_line(aes(group = Method)) +
  labs(y = "threshold", x = "roosting variable") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text=element_text(size=6),
        axis.title=element_text(size=7)) -> t_gg

# multiplot
(t_gg + sen_gg + spec_gg) -> bottom
n_bar/bottom -> togetha

# save
png("figs/figure S15.png", 
    width=5,height=6,units="in",res=300)
togetha + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

# clear
rm(t.85, t.90, t.95, ts, nt.85, nt.90, nt.95, nts, zt.85, zt.90, zt.95, zts,
   nzt.85, nzt.90, nzt.95, nzts, v_df, nv_df, z_df, nz_df, bottom, n_bar, sen_gg,
   spec_gg, t_gg, togetha)

#### Looking at taxonomic and geographic summaries
### binning virus hosts by thresholds
vbin_apreds %>% mutate(bin_with_MSS = with > ts.p85$with[1],
                       #bin_with_p85 = with > ts.p85$with[5],
                       bin_with_OP = with > ts.p85$with[3],
                       #bin_with_p90 = with > ts.p90$with[5],
                       bin_with_p95 = with > ts.p95$with[5],
                       bin_without_MSS = without > nts.p85$without[1],
                       #bin_without_p85 = without > nts.p85$without[5],
                       bin_without_OP = without > nts.p85$without[3],
                       #bin_without_p90 = without > nts.p90$without[5],
                       bin_without_p95 = without > nts.p95$without[5]) -> preds

## Pull species names for each model
# with
preds %>% filter(dum_virus == 0 & bin_with_MSS == T) %>% pull(species) -> preds_MSS
# preds %>% filter(dum_virus == 0 & bin_with_p85 == T) %>% pull(species) -> preds_p85
preds %>% filter(dum_virus == 0 & bin_with_OP == T) %>% pull(species) -> preds_OP
# preds %>% filter(dum_virus == 0 & bin_with_p90 == T) %>% pull(species) -> preds_p90
preds %>% filter(dum_virus == 0 & bin_with_p95 == T) %>% pull(species) -> preds_p95

#without
preds %>% filter(dum_virus == 0 & bin_without_MSS == T) %>% pull(species) -> preds_MSS_without
# preds %>% filter(dum_virus == 0 & bin_without_p85 == T) %>% pull(species) -> preds_p85_without
preds %>% filter(dum_virus == 0 & bin_without_OP == T) %>% pull(species) -> preds_OP_without
# preds %>% filter(dum_virus == 0 & bin_without_p90 == T) %>% pull(species) -> preds_p90_without
preds %>% filter(dum_virus == 0 & bin_without_p95 == T) %>% pull(species) -> preds_p95_without

#### binning zoonotic hosts by thresholds
zbin_apreds %>% mutate(zbin_with_MSS = with > zts.p85$with[1],
                       # zbin_with_p85 = with > zts.p85$with[5],
                       zbin_with_OP = with > zts.p85$with[3],
                       # zbin_with_p90 = with > zts.p90$with[5],
                       zbin_with_p95 = with > zts.p95$with[5],
                       zbin_without_MSS = without > nzts.p85$without[1],
                       # zbin_without_p85 = without > nzts.p85$without[5],
                       zbin_without_OP = without > ts.p85$with[3],
                       # zbin_without_p90 = without > nzts.p90$without[5],
                       zin_without_p95 = without > nzts.p95$without[5]) -> zpreds

## Pull species names for each model
# with
zpreds %>% filter(dum_zvirus == 0 & zbin_with_MSS == T) %>% pull(species) -> zpreds_MSS
# preds %>% filter(dum_virus == 0 & bin_with_p85 == T) %>% pull(species) -> preds_p85
zpreds %>% filter(dum_zvirus == 0 & zbin_with_OP == T) %>% pull(species) -> zpreds_OP
# preds %>% filter(dum_virus == 0 & bin_with_p90 == T) %>% pull(species) -> preds_p90
zpreds %>% filter(dum_zvirus == 0 & zbin_with_p95 == T) %>% pull(species) -> zpreds_p95
# without
zpreds %>% filter(dum_zvirus == 0 & zbin_without_MSS == T) %>% pull(species) -> zpreds_MSS_without
# preds %>% filter(dum_virus == 0 & bin_without_p85 == T) %>% pull(species) -> preds_p85_without
zpreds %>% filter(dum_zvirus == 0 & zbin_without_OP == T) %>% pull(species) -> zpreds_OP_without
# preds %>% filter(dum_virus == 0 & bin_without_p90 == T) %>% pull(species) -> preds_p90_without
zpreds %>% filter(dum_zvirus == 0 & zbin_with_p95 == T) %>% pull(species) -> zpreds_p95_without

### Summary figures
# read in trait data
traits <- readRDS("flat files/synurbic and traits only.rds")

# function to pull traits
trait_pull <- function(with_names, without_names){
  
  tibble(intersect(with_names, without_names)) %>% 
    rename("species" = `intersect(with_names, without_names)`) %>%
    mutate(commonality = "both") -> both
  
  tibble(setdiff(with_names, without_names)) %>% 
    rename("species" = `setdiff(with_names, without_names)`) %>%
    mutate(commonality = "with only") -> w
  
  tibble(setdiff(without_names, with_names)) %>%
    rename("species" = `setdiff(without_names, with_names)`) %>%
    mutate(commonality = "without only") -> wout
  
  rbind(both, w, wout) -> everyting
  
  merge(everyting, traits[c("species", "Synurbic", 
                            "fam", "biogeographical_realm", 
                            "category", "population_trend", 
                            "cites", "vcites")], by = "species") -> pred_traits
}

## pull traits 
# virus host traits
OP_traits <- trait_pull(preds_OP, preds_OP_without)
mss_traits <- trait_pull(preds_MSS, preds_MSS_without)
p95_traits <- trait_pull(preds_p95, preds_p95_without)

# zoonotic host traits
OP_ztraits <- trait_pull(zpreds_OP, zpreds_OP_without)
mss_ztraits <- trait_pull(zpreds_MSS, zpreds_MSS_without)
p95_ztraits <- trait_pull(zpreds_p95, zpreds_p95_without)

# list for figure functions
ls <- list(OP_traits, mss_traits, p95_traits)
zls <- list(OP_ztraits, mss_ztraits, p95_ztraits)

# Functions to make family, biogrographical realm, and synubic balloon plots
fam_fig <- function(ls, hex){
  
  dfs <- list()
  
  # for loop to run through list
  for(i in seq_along(ls)){
    
    # pull families for with
    ls[[i]] %>% filter(commonality == "both" | commonality == "with only") %>% 
      count(fam) %>% rename(with = n) -> w_fam
    
    # pull families for without
    ls[[i]] %>% filter(commonality == "both" | commonality == "without only") %>% 
      count(fam) %>% rename(without = n) -> wout_fam
    
    # merge
    merge(w_fam, wout_fam, by = "fam", all = TRUE) -> fam_pull
    
    # save to list
    dfs[[i]] <- fam_pull
    
  }
  
  # add method cols
  dfs[[1]]$method <- "ObsPrev"
  dfs[[2]]$method <- "MaxSens+Spec"
  dfs[[3]]$method <- "ReqSens95"
  
  # bind 
  rbind(dfs[[1]], dfs[[2]], dfs[[3]]) -> fams
  
  # format for ggplot
  pivot_longer(fams, cols = c("with", "without"), 
               names_to = "anthro", values_to = "freq") -> long_fams
  
  # factor methods
  long_fams$method <- factor(long_fams$method, 
                             levels = c("ObsPrev", "MaxSens+Spec","ReqSens95")) 
  
  # ggplot
  ggplot(long_fams, aes(anthro, fct_rev(fam), size = freq)) +
    geom_point(color = hex) + 
    facet_grid(~method) +
    geom_text(aes(label=freq), size=2) +
    scale_size_continuous(range = c(4, 12), breaks = c(1, 20, 40, 60, 80, 100)) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(legend.position = "none",
          axis.text=element_text(size=6),
          axis.title=element_text(size=7),
          strip.text=element_text(size=6)) -> fams_gg
  
  # return fig   
  return(fams_gg)
}

# biogeo fig func
geo_fig <- function(ls, hex){
  
  # initialize
  dfs <- list()
  
  # for loop to run through list
  for(i in seq_along(ls)){
    
    # pull geos for with
    ls[[i]] %>% filter(commonality == "both" | commonality == "with only") %>% 
      separate_rows(biogeographical_realm, sep = ", ") %>% 
      count(biogeographical_realm) %>%
      rename(with = n) %>% 
      mutate(biogeographical_realm = ifelse(is.na(biogeographical_realm),
                                            "no data", biogeographical_realm)) -> w_geo
    
    # pull geos for without
    ls[[i]] %>% filter(commonality == "both" | commonality == "without only") %>% 
      separate_rows(biogeographical_realm, sep = ", ") %>% 
      count(biogeographical_realm) %>%
      rename(without = n) %>% 
      mutate(biogeographical_realm = ifelse(is.na(biogeographical_realm),
                                            "no data", biogeographical_realm)) -> wout_geo
    
    # merge
    merge(w_geo, wout_geo, by = "biogeographical_realm", all = TRUE) -> geo_pull
    
    # save to list
    dfs[[i]] <- geo_pull
    
  }
  
  # add method cols
  dfs[[1]]$method <- "ObsPrev"
  dfs[[2]]$method <- "MaxSens+Spec"
  dfs[[3]]$method <- "ReqSens95"
  
  # rbind for figure
  rbind(dfs[[1]], dfs[[2]], dfs[[3]]) -> geos
  
  # format for ggplot
  pivot_longer(geos, cols = c("with", "without"), 
               names_to = "anthro", values_to = "freq") -> long_geos
  
  # factor methods
  long_geos$method <- factor(long_geos$method, 
                             levels = c("ObsPrev", "MaxSens+Spec","ReqSens95"))
  
  # factor geos, no data last
  long_geos$biogeographical_realm <- factor(long_geos$biogeographical_realm,
                                            levels = c("Afrotropical", 
                                                       "Australasian",
                                                       "Indomalayan",
                                                       "Nearctic",
                                                       "Neotropical", 
                                                       "Oceanian",
                                                       "Palearctic",
                                                       "no data"))
  
  # make balloon plot
  ggplot(long_geos, aes(anthro, fct_rev(biogeographical_realm), size = freq)) +
    geom_point(color = hex) + 
    facet_grid(~method) +
    geom_text(aes(label=freq), size=2) +
    scale_size_continuous(range = c(4, 12), breaks = c(1, 20, 40, 60, 80, 100)) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(legend.position = "none", 
          axis.text=element_text(size=6),
          axis.title=element_text(size=7),
          strip.text=element_text(size=6)) -> geos_gg
  
  # return fig
  return(geos_gg)
}

# synurbic
syn_fig <- function(ls){
  
  # initialize
  dfs <- list()
  
  # for loop to filter through traits
  for(i in seq_along(ls)){
    
    # pull synurbic for with
    ls[[i]] %>% filter(commonality == "both" | commonality == "with only") %>%
      count(Synurbic) %>%
      rename(with = n) %>%
      mutate(Synurbic = ifelse(is.na(Synurbic),"missing", 
                               ifelse(Synurbic == 1, "yes", "no"))) -> w_syn
    
    # pull synurbic for without
    ls[[i]] %>% filter(commonality == "both" | commonality == "without only") %>%
      count(Synurbic) %>%
      rename(without = n) %>%
      mutate(Synurbic = ifelse(is.na(Synurbic),"missing", 
                               ifelse(Synurbic == 1, "yes", "no"))) -> wout_syn
    
    # merge
    merge(w_syn, wout_syn, by = "Synurbic", all = TRUE) -> syn_pull
    
    # save to list
    dfs[[i]] <- syn_pull
    
  }
  
  # add method cols
  dfs[[1]]$method <- "ObsPrev"
  dfs[[2]]$method <- "MaxSens+Spec"
  dfs[[3]]$method <- "ReqSens95"
  
  # bind 
  rbind(dfs[[1]], dfs[[2]], dfs[[3]]) -> syn
  
  # format for ggplot
  pivot_longer(syn, cols = c("with", "without"), 
               names_to = "anthro", values_to = "freq") -> long_syns
  
  # factor methods
  long_syns$method <- factor(long_syns$method, 
                             levels = c("ObsPrev", "MaxSens+Spec","ReqSens95")) 
  
  # factor synurbic
  long_syns$Synurbic <- factor(long_syns$Synurbic, 
                               levels = c("no", "yes","missing")) 
  
  # make balloon plot
  ggplot(long_syns, aes(anthro, fct_rev(Synurbic), size = freq)) +
    geom_point(aes(color = Synurbic)) + 
    facet_grid(~method) +
    geom_text(aes(label=freq), size=2) +
    scale_size_continuous(range = c(4, 12), breaks = c(1, 20, 40, 60, 80, 100)) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(legend.position = "none",
          axis.text=element_text(size=6),
          axis.title=element_text(size=7),
          strip.text=element_text(size=6)) +
    scale_color_manual(labels = c("no","yes","missing"), 
                       values = c("#8470ff","#9DD866","#A0B1BA")) -> syn_gg
  
  # return fig
  return(list(syn, syn_gg))
}

# virus hosting figs
fam_fig(ls, "#66C2A5") -> vfams
geo_fig(ls, "#66C2A5") -> vgeos
syn_fig(ls) -> vsyn

# define layout for panels
design <- "AAAAAA
           AAAAAA
           AAAAAA
           AAAAAA
           BBBBBB"

# save
png("figs/figure S16.png", width=7,height=7,units="in",res=300)
(vfams + vgeos) /vsyn[[2]] + plot_layout() +
  plot_layout(design = design) + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

# virus hosting figs
fam_fig(zls, "#8DA0CB") -> zfams
geo_fig(zls, "#8DA0CB") -> zgeos
syn_fig(zls) -> zsyn

# define layout for panels
design <- "AAAAAA
           AAAAAA
           AAAAAA
           AAAAAA
           BBBBBB"

# save
png("figs/figure S17.png", width=7,height=7,units="in",res=300)
(zfams + zgeos) / zsyn[[2]] + plot_layout() +
  plot_layout(design = design) + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

# Citation distributions
cite_fig <- function(ls, hex, type){
  
  # initialize
  dfs <- list()
  
  # for loop to filter through traits
  for(i in seq_along(ls)){
    
    # pull citations or virus citations
    if(type == "cite"){
      
      # pull citations for with 
      ls[[i]] %>% filter(commonality == "both" | commonality == "with only") %>%
        select(species, cites) %>% rename(with = cites) -> w_cites
      
      # pull citations for without
      ls[[i]] %>% filter(commonality == "both" | commonality == "without only") %>%
        select(species, cites) %>% rename(without = cites) -> wout_cites
      
      # merge
      merge(w_cites, wout_cites, by = "species", all = TRUE) -> cite_pull
      
      # save to list
      dfs[[i]] <- cite_pull
      
    }else{ 
      
      # pull citations for with 
      ls[[i]] %>% filter(commonality == "both" | commonality == "with only") %>%
        select(species, vcites) %>% rename(with = vcites) -> w_vcites
      
      # pull citations for without
      ls[[i]] %>% filter(commonality == "both" | commonality == "without only") %>%
        select(species, vcites) %>% rename(without = vcites) -> wout_vcites
      
      # merge
      merge(w_vcites, wout_vcites, by = "species", all = TRUE) -> vcite_pull
      
      # save to list
      dfs[[i]] <- vcite_pull
      
    }
    
  }
  
  # add method cols
  dfs[[1]]$method <- "ObsPrev"
  dfs[[2]]$method <- "MaxSens+Spec"
  dfs[[3]]$method <- "ReqSens95"
  
  # pull knowns
  if(type == "cite"){
    
    traits %>% filter(dum_virus==1) %>% select(species, cites) -> known
    
  }else{
    
    traits %>% filter(dum_virus==1) %>% select(species, vcites) %>%
      rename(cites = vcites) -> known
    
  }
  
  # label
  known$anthro <- "known"
  known$method <- "known"
  
  # bind 
  rbind(dfs[[1]], dfs[[2]], dfs[[3]]) -> cites
  
  # format for ggplot
  pivot_longer(cites, cols = c("with", "without"), 
               names_to = "anthro", values_to = "cites") -> long_cites
  
  # bind cites and knowns
  rbind(long_cites, known) -> long_cites
  
  # factor methods
  long_cites$method <- factor(long_cites$method, 
                              levels = c("known","ObsPrev", 
                                         "MaxSens+Spec","ReqSens95")) 
  # plot
  ggplot(long_cites, aes(anthro, log1p(cites), color = method)) +
    geom_violin() +
    geom_boxplot(width=0.2) +
    geom_jitter(position = position_jitter(width = 0.3, seed = 1738), 
                size = 0.5, alpha = 0.5) +
    facet_wrap(~method, scales = "free_x", ncol = 4) +
    labs(y = ifelse(type=="cite", "log citations", "log virus citations"),
         x = "roosting variable") +
    theme_bw() +
    theme(legend.position = "none",
          panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          axis.text=element_text(size=6),
          axis.title=element_text(size=7),
          strip.text=element_text(size=6)) +
    scale_color_manual(values=c("black", hex, hex, hex)) -> gg_cites
  
  # return fig   
  return(gg_cites)
  
}

# generate host figs
cite_fig(ls, "#66C2A5","cite") -> cc_virus
cite_fig(ls, "#66C2A5","vcite") -> vc_virus

# save
png("figs/figure S18.png", width=4,height=5,units="in",res=300)
cc_virus / vc_virus + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

# generate zoonotic host figs
cite_fig(zls, "#8DA0CB","cite") -> cc_zvirus
cite_fig(zls, "#8DA0CB","vcite") -> vc_zvirus

# save
png("figs/figure S19.png", 
    width=4, height=5, units="in", res=300)
cc_zvirus / vc_zvirus + plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 9))
dev.off()

#### Updated figure 4
# shorthands for method names
virus %>% filter(Method %in% c("ObsPrev","MaxSens+Spec","ReqSens95")) %>% 
  mutate(alt=c("MSS","MSS","OP","OP","RS95","RS95")) -> cts

# counts for barplot
vsyn[[1]] %>% pivot_longer(cols= c("with", "without"), 
                           names_to = "anthro", values_to = "count") %>%
  pivot_wider(names_from = Synurbic, values_from = count) %>% 
  replace(is.na(.), 0) %>% rename(Method = method) -> syns

# create an id col for merging
cts %>% mutate(id=paste(Method, anthro, sep = " ")) -> cts
syns %>% mutate(id=paste(Method, anthro, sep = " ")) -> syns

# merge 
merge(cts[c("id","n","alt")], syns, by = "id") -> all_cts

# view
all_cts

# shortened bar plot for main figure
all_cts %>% pivot_longer(cols=no:missing, 
                         names_to = "roosting", values_to = "rn") %>%
  mutate(alt = factor(alt, levels = c("OP","MSS","RS95")),
         anthro = factor(anthro, levels = c("without", "with"))) %>%
  ggplot(aes(rn, anthro, fill = roosting, alpha = anthro)) + 
  geom_col(aes(linetype = alt), color = "black", position = "dodge") +
  facet_grid(rows=vars(alt)) +
  labs(y = "threshold method", 
       x = "number of novel hosts",
       fill = "anthropogenic roosting ability",
       alpha = "roosting variable") +
  theme_bw() +
  theme(legend.position = "top",
        legend.text = element_text(size=9),
        legend.key.size = unit(0.4, "cm"),
        legend.title = element_text(size=9),
        #axis.text=element_text(size=6),
        #axis.title=element_text(size=7),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(),
        # strip.placement = "outside",
        strip.background = element_blank()) +
  scale_fill_manual(labels = c("missing","no","yes"), 
                    values = c("#A0B1BA","#8470ff","#9DD866")) +
  scale_alpha_manual(values = c(0.5, 1)) +
  scale_linetype_manual(values = c("RS95" ="longdash", 
                                   "MSS" ="dashed",
                                   "OP" ="solid")) +
  guides(linetype = "none") -> smol_bar

# pull thresholds for lines in density plot
virus %>% filter(Method %in% c("ObsPrev","MaxSens+Spec","ReqSens95")) %>% 
  mutate(known = "novel") -> tlines

# order the methods
tlines$Method <- factor(tlines$Method, 
                        levels = c("ObsPrev","MaxSens+Spec","ReqSens95"))

# Density plots of probabilities 
vbin_apreds %>% filter(dum_virus == 0) %>% 
  pivot_longer(cols=with:without, names_to = "anthro", values_to = "probs") %>%
  ggplot(aes(probs)) + 
  geom_density(aes(fill=factor(Synurbic),color=factor(Synurbic), alpha = anthro)) +
  facet_wrap(~anthro, ncol = 1) +
  geom_vline(data=tlines, aes(xintercept=t, linetype = Method), show.legend = F) +
  scale_x_sqrt(limits = c(0,1), breaks = c( 0, 0.2, 0.4, 0.6, 0.8)) +
  scale_y_sqrt(breaks = c(0, 2, 4, 6, 8, 10, 12)) +
  theme_bw() +
  theme(legend.position = "top", 
        legend.text = element_text(size = 9), 
        legend.title = element_text(size = 9),
        legend.key.size = unit(0.4, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  #xlim(0,1) +
  labs(x = expression(paste("predicted probability of hosting (",italic(P),")")), 
       fill = "anthropogenic roosting", color = "anthropogenic roosting",
       linetype = "method") +
  scale_color_manual(labels = c("no","yes","missing"), 
                     values = c("#8470ff","#9DD866","#A0B1BA")) +
  scale_fill_manual(labels = c("no","yes","missing"), 
                    values = c("#8470ff","#9DD866","#A0B1BA")) +
  scale_alpha_manual(values = c(0.75, 0.45)) +
  guides(fill="none", color="none", alpha = "none") -> den_virus

# save multiplot
png("figs/figure 4.png", width=7,height=4.5,units="in",res=300)
ggpubr::ggarrange(den_virus, smol_bar, common.legend = TRUE,
                  labels = "AUTO", 
                  font.label = list(size = 9, face = "plain"))
dev.off()

### zoonotic figure for supplement
zvirus %>% filter(Method %in% c("ObsPrev","MaxSens+Spec","ReqSens95")) %>% 
  mutate(alt=c("MSS","MSS","OP","OP","RS95","RS95")) -> zcts

zsyn[[1]] %>% pivot_longer(cols= c("with", "without"), 
                           names_to = "anthro", values_to = "count") %>%
  pivot_wider(names_from = Synurbic, values_from = count) %>% 
  replace(is.na(.), 0) %>% rename(Method = method) -> zsyns

# create an id col for merging
zcts %>% mutate(id=paste(Method, anthro, sep = " ")) -> zcts
zsyns %>% mutate(id=paste(Method, anthro, sep = " ")) -> zsyns

# merge
merge(zcts[c("id","n","alt")], zsyns, by = "id") -> all_zcts

# view
all_zcts

# bar plot 
all_zcts %>% pivot_longer(cols=no:missing, 
                          names_to = "roosting", values_to = "rn") %>%
  mutate(alt = factor(alt, levels = c("OP","MSS","RS95")),
         anthro = factor(anthro, levels = c("without", "with"))) %>%
  ggplot(aes(rn, anthro, fill = roosting, alpha = anthro)) + 
  geom_col(aes(linetype = alt), color = "black", position = "dodge") +
  facet_grid(rows=vars(alt)) +
  labs(y = "threshold method", 
       x = "number of novel hosts",
       fill = "anthropogenic roosting ability",
       alpha = "roosting variable") +
  theme_bw() +
  theme(legend.position = "top",
        legend.text = element_text(size=9),
        legend.key.size = unit(0.4, "cm"),
        legend.title = element_text(size=9),
        #axis.text=element_text(size=6),
        #axis.title=element_text(size=7),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(),
        # strip.placement = "outside",
        strip.background = element_blank()) +
  scale_fill_manual(labels = c("missing","no","yes"), 
                    values = c("#A0B1BA","#8470ff","#9DD866")) +
  scale_alpha_manual(values = c(0.5, 1)) +
  scale_linetype_manual(values = c("RS95" ="longdash", 
                                   "MSS" ="dashed",
                                   "OP" ="solid")) +
  guides(linetype = "none") -> zsmol_bar

# pull thresholds for lines
zvirus %>% filter(Method %in% c("ObsPrev","MaxSens+Spec","ReqSens95")) %>% 
  mutate(known = "novel") -> ztlines

# factor method 
ztlines$Method <- factor(ztlines$Method, 
                         levels = c("ObsPrev","MaxSens+Spec","ReqSens95"))

# density plot of probabilities 
zbin_apreds %>% filter(dum_zvirus == 0) %>% 
  pivot_longer(cols=with:without, names_to = "anthro", values_to = "probs") %>%
  ggplot(aes(probs)) + 
  geom_density(aes(fill=factor(Synurbic),color=factor(Synurbic), alpha = anthro)) +
  facet_wrap(~anthro, ncol = 1) +
  geom_vline(data=tlines, aes(xintercept=t, linetype = Method), show.legend = F) +
  scale_x_sqrt(limits = c(0,1), breaks = c( 0, 0.2, 0.4, 0.6, 0.8)) +
  #scale_y_sqrt(breaks = c(0, 2, 4, 6, 8, 10, 12, 14, 16, 18)) +
  scale_y_sqrt(breaks = c(0,4,8,12,16,20)) +
  theme_bw() +
  theme(legend.position = "top", 
        legend.text = element_text(size = 9), 
        legend.title = element_text(size = 9),
        legend.key.size = unit(0.4, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  #xlim(0,1) +
  labs(x = expression(paste("predicted probability of hosting (",italic(P),")")), 
       fill = "anthropogenic roosting", color = "anthropogenic roosting",
       linetype = "method") +
  scale_color_manual(labels = c("no","yes","missing"), 
                     values = c("#8470ff","#9DD866","#A0B1BA")) +
  scale_fill_manual(labels = c("no","yes","missing"), 
                    values = c("#8470ff","#9DD866","#A0B1BA")) +
  scale_alpha_manual(values = c(0.75, 0.45)) +
  guides(fill="none", color="none", alpha = "none") -> den_zvirus

# save
png("figs/figure S13.png", width=7,height=4.5,units="in",res=300)
ggpubr::ggarrange(den_zvirus, zsmol_bar, common.legend = TRUE,
                  labels = "AUTO", 
                  font.label = list(size = 9, face = "plain"))
dev.off()

# remove
rm(cc_virus, cc_zvirus, den_virus, design, vc_virus, vc_zvirus, smol_bar, 
   zsmol_bar,vfams,vgeos, zfams, zgeos, ls, zls, all_cts, all_zcts, cts, 
   zcts, syns, zsyns, vsyn, zsyn, tlines)

##### Looking at differences within and across threshold methods
# tables
table(OP_traits$commonality)
table(mss_traits$commonality)
table(p95_traits$commonality)

# traits of different species
# op
OP_traits %>% filter(commonality == "with only")
OP_traits %>% filter(commonality == "without only")

# MSS
mss_traits %>% filter(commonality == "with only")
mss_traits %>% filter(commonality == "without only")

# 95 sensitivity
p95_traits %>% filter(commonality == "with only")
p95_traits %>% filter(commonality == "without only")

### commonality between virus and zoonotic
setdiff(preds_MSS, zpreds_MSS) # 33
setdiff(zpreds_MSS, preds_MSS) # 37
intersect(preds_MSS, zpreds_MSS) # 101

setdiff(preds_OP, zpreds_OP) # 21
setdiff(zpreds_OP, preds_OP) # 5
intersect(preds_OP, zpreds_OP) # 17

setdiff(preds_p95, zpreds_p95) # 27
setdiff(zpreds_p95, preds_p95) # 110
intersect(preds_p95, zpreds_p95) # 232

#### Supplementary tables of predictions
## virus hosting
# MSS threshold predictions
mss_traits %>%
  mutate(Synurbic = if_else(is.na(Synurbic), "missing",
                            ifelse(Synurbic == 1, "yes", "no"))) %>%
  mutate(biogeographical_realm = if_else(is.na(biogeographical_realm), "missing",
                                         biogeographical_realm)) %>% 
  rename("anthropogenic_roosting_ability" = "Synurbic", 
         "citation_count" = "cites", "virus_citation_count" = "vcites", 
         "predicted_by" = "commonality") %>%
  select(!c(category, population_trend)) -> t1

# 95% sensitivity predictions
p95_traits %>%
  mutate(Synurbic = if_else(is.na(Synurbic), "missing",
                            ifelse(Synurbic == 1, "yes", "no")))  %>%
  mutate(biogeographical_realm = if_else(is.na(biogeographical_realm), "missing",
                                         biogeographical_realm)) %>% 
  rename("anthropogenic_roosting_ability" = "Synurbic", 
         "citation_count" = "cites", "virus_citation_count" = "vcites", 
         "predicted_by" = "commonality") %>%
  select(!c(category, population_trend)) -> t2

## Zoonotic hosting
# MSS threshold predictions
mss_ztraits %>%
  mutate(Synurbic = if_else(is.na(Synurbic), "missing",
                            ifelse(Synurbic == 1, "yes", "no"))) %>%
  mutate(biogeographical_realm = if_else(is.na(biogeographical_realm), 
                                         "missing", biogeographical_realm)) %>% 
  rename("anthropogenic_roosting_ability" = "Synurbic", 
         "citation_count" = "cites", "virus_citation_count" = "vcites", 
         "predicted_by" = "commonality") %>%
  select(!c(category, population_trend)) -> t3

# 95% sensitivity predictions
p95_ztraits %>%
  mutate(Synurbic = if_else(is.na(Synurbic), "missing",
                            ifelse(Synurbic == 1, "yes", "no"))) %>%
  mutate(biogeographical_realm = if_else(is.na(biogeographical_realm), 
                                         "missing", biogeographical_realm)) %>% 
  rename("anthropogenic_roosting_ability" = "Synurbic", 
         "citation_count" = "cites","virus_citation_count" = "vcites", 
         "predicted_by" = "commonality") %>%
  select(!c(category, population_trend)) -> t4

# Save supplementary tables
write.csv(t1, "flat files/Table S5 predictions.csv", row.names = FALSE)
write.csv(t2, "flat files/Table S6 predictions.csv", row.names = FALSE)
write.csv(t3, "flat files/Table S7 predictions.csv", row.names = FALSE)
write.csv(t4, "flat files/Table S8 predictions.csv", row.names = FALSE)

# clear before mapping
rm(list = ls()[!ls() %in% c("traits","preds")])

###### Make some maps!
# libraries
library(fasterize)
#library(rgdal)
library(raster)
library(sf)
library(geodata) # loads in terra package

# map of novel hosts for with and without anthro
# reading IUCN file
# ranges obtained from https://www.iucnredlist.org/resources/spatial-data-download
iucn <- st_read("MAMMALS_TERRESTRIAL_ONLY/MAMMALS_TERRESTRIAL_ONLY.shp") %>%
  filter(order_=="CHIROPTERA")

# look at the unique names
iucn_names <- data.frame(unique(iucn$sci_name))

# how many mismatches are there for the entire dataset?
# (alt_miss=setdiff(pred$species,iucn_names$unique.iucn.sci_name.)) # 139 mismatches

(alt_miss=setdiff(preds$species,iucn_names$unique.iucn.sci_name.))

# reconcile for entire dataset
iucn$sci_name <- iucn$sci_name %>% # recode("old name" = "new name")
  recode("Thainycteris aureocollaris" = "Arielulus aureocollaris",
         "Mops aloysiisabaudiae" = "Chaerephon aloysiisabaudiae",
         "Mops ansorgei"= "Chaerephon ansorgei",
         "Mops atsinanana"  = "Chaerephon atsinanana",  
         "Mops bemmeleni" = "Chaerephon bemmeleni",
         "Mops bivittatus" = "Chaerephon bivittatus",
         "Mops bregullae" = "Chaerephon bregullae",
         "Mops chapini" = "Chaerephon chapini",
         "Mops gallagheri" = "Chaerephon gallagheri",
         "Mops jobensis" = "Chaerephon jobensis",
         "Mops johorensis" = "Chaerephon johorensis",
         "Mops major" = "Chaerephon major",
         "Mops nigeriae" = "Chaerephon nigeriae",
         "Mops plicatus" = "Chaerephon plicatus", 
         "Mops pumilus" = "Chaerephon pumilus",
         "Mops russatus" = "Chaerephon russatus",
         "Mops solomonis" = "Chaerephon solomonis",
         "Mops tomensis" = "Chaerephon tomensis",
         "Dermanura azteca" = "Dermanura aztecus",
         "Dermanura cinerea" = "Dermanura cinereus",
         "Dermanura glauca" = "Dermanura glaucus",
         "Dermanura gnoma" = "Dermanura gnomus",
         "Dermanura rosenbergi" = "Dermanura rosenbergii",
         "Dermanura tolteca" = "Dermanura toltecus",
         "Diaemus youngii" = "Diaemus youngi",
         "Diclidurus isabella" = "Diclidurus isabellus",
         "Paremballonura atrata" = "Emballonura atrata",
         "Paremballonura tiavato" = "Emballonura tiavato",
         "Epomophorus dobsonii" = "Epomops dobsonii",
         "Rhyneptesicus nasutus" = "Eptesicus nasutus",
         "Hypsugo affinis" = "Falsistrellus affinis",
         #"Glischropus aquilus"
         #"Harpiocephalus harpia" = "Harpiocephalus mordax",
         "Doryrhina camerunensis" = "Hipposideros camerunensis",
         "Macronycteris commersoni"= "Hipposideros commersoni",
         "Doryrhina cyclops" = "Hipposideros cyclops",
         "Macronycteris gigas" = "Hipposideros gigas",
         "Macronycteris thomensis" = "Hipposideros thomensis",
         "Macronycteris vittatus" = "Hipposideros vittatus",
         "Lonchophylla cadenai" = "Hsunycteris cadenai",
         "Lonchophylla pattoni" = "Hsunycteris pattoni",
         #"Lonchophylla thomasi" = "Hsunycteris thomasi",
         "Pipistrellus anchietae" = "Hypsugo anchietae",
         #"Lonchophylla inexpectata"
         "Lophostoma occidentalis" = "Lophostoma aequatorialis",
         # "Lophostoma yasuni"
         "Lyroderma lyra" = "Megaderma lyra",
         "Nesonycteris fardoulisi" = "Melonycteris fardoulisi",
         "Nesonycteris woodfordi" = "Melonycteris woodfordi",
         "Epomophorus intermedius" = "Micropteropus intermedius",
         "Epomophorus pusillus" = "Micropteropus pusillus",
         "Gardnerycteris crenulatum" = "Mimon crenulatum",
         "Gardnerycteris koepckeae"= "Mimon koepckeae",
         #"Miniopterus fuliginosus"
         #"Miniopterus mossambicus"
         "Miniopterus orianae" = "Miniopterus oceanensis",
         #"Molossus barnesi"
         "Ozimops beccarii" = "Mormopterus beccarii",
         "Setirostris eleryi" = "Mormopterus eleryi",
         "Ozimops halli" = "Mormopterus halli",
         "Ozimops kitcheneri" = "Mormopterus kitcheneri",
         "Ozimops loriae" = "Mormopterus loriae",
         "Ozimops lumsdenae" = "Mormopterus lumsdenae",
         "Micronomus norfolkensis" = "Mormopterus norfolkensis",
         "Ozimops planiceps" = "Mormopterus planiceps",
         "Murina cineracea" ="Murina feae",
         # Murina guilleni
         # Murina jaintiana
         "Murina lorelieae" = "Murina loreliae",
         #"Murina pluvialis"
         #"Murina tiensa"
         #"Myotis flavus",
         #"Myotis hajastanicus"
         #"Myotis handleyi"
         #"Myotis simus" = "Myotis midastactus",
         #"Myotis phanluongi"
         #"Natalus lanatus"
         "Notopteris macdonaldii" = "Notopteris macdonaldi",
         "Notopteris neocaledonicus" = "Notopteris neocaledonica",
         # Nycticeius aenobarbus
         "Nyctimene varius" = "Nyctimene minutus",
         "Nyctinomops kalinowskii" = "Mormopterus kalinowskii",
         #"Nyctophilus timoriensis"
         #"Paracoelops megalotis"
         "Paratriaenops furcula" = "Paratriaenops furculus",
         "Hypsugo alaschanicus" = "Pipistrellus alaschanicus",
         "Hypsugo anthonyi" = "Pipistrellus anthonyi",
         "Hypsugo arabicus" = "Pipistrellus arabicus",
         "Hypsugo ariel" = "Pipistrellus ariel",
         "Hypsugo cadornae" = "Pipistrellus cadornae",
         # "Pipistrellus deserti"
         "Hypsugo eisentrauti" = "Pipistrellus eisentrauti",
         "Hypsugo joffrei" = "Pipistrellus joffrei",
         "Hypsugo kitcheneri" = "Pipistrellus kitcheneri",
         "Hypsugo lophurus" = "Pipistrellus lophurus",
         "Hypsugo macrotis" = "Pipistrellus macrotis",
         "Hypsugo musciculus" = "Pipistrellus musciculus",
         "Hypsugo pulveratus" = "Pipistrellus pulveratus",
         "Hypsugo savii" = "Pipistrellus savii",
         "Perimyotis subflavus" = "Pipistrellus subflavus",
         #"Pipistrellus tenuis"
         "Hypsugo vordermanni"="Pipistrellus vordermanni",
         "Ptenochirus jagorii" = "Ptenochirus jagori",
         # "Pteropus argentatus"
         "Pteropus medius" = "Pteropus giganteus",
         "Pteropus vetula" = "Pteropus vetulus",
         #"Pteropus yapensis"
         #Rhinolophus chaseni
         #Rhinolophus francisi
         "Baeodon alleni" = "Rhogeessa alleni",
         "Baeodon gracilis" = "Rhogeessa gracilis",
         "Boneia bidens" = "Rousettus bidens",
         "Pilonycteris celebensis" = "Rousettus celebensis",
         "Austronomus australis" = "Tadarida australis",
         "Mops jobimena" = "Tadarida jobimena",
         "Austronomus kuboriensis" = "Tadarida kuboriensis",
         #"Triaenops parvus"
         #"Triaenops rufus"
         #"Uroderma bakeri"
         "Vampyriscus bidens" = "Vampyressa bidens",
         "Vampyriscus brocki" = "Vampyressa brocki",
         #"Vampyressa elisabethae"
         "Vampyriscus nymphaea" = "Vampyressa nymphaea",
         #Vampyressa sinchi
  )

# account for synonyms retained in the data
# pull names, change to synonym names and bind back
# list the names that need to be filtered and changed
cnames <- c("Harpiocephalus harpia","Lophostoma carrikeri",
            "Lonchophylla thomasi","Lophostoma occidentalis",
            "Miniopterus schreibersii","Myotis formosus",
            "Molossus coibensis","Murina harrisoni","Myotis aurascens",
            "Natalus mexicanus", "Myotis simus","Natalus stramineus",
            "Nyctophilus corbeni","Hipposideros pomona",
            "Pipistrellus kuhlii","Pteropus chrysoproctus",
            "Pteropus pelewensis","Rhinolophus borneensis",
            "Triaenops persicus")

iucn_cnames <- iucn %>% 
  filter(sci_name %in% cnames)

iucn_cnames$sci_name <- iucn_cnames$sci_name %>% 
  recode("Harpiocephalus harpia" = "Harpiocephalus mordax",
         "Lophostoma carrikeri" = "Lophostoma yasuni",
         "Lonchophylla thomasi" = "Hsunycteris thomasi",
         "Lophostoma occidentalis" = "Lophostoma aequatorialis",
         "Miniopterus schreibersii" = "Miniopterus fuliginosus",
         "Myotis formosus" = "Myotis flavus",
         "Molossus coibensis" = "Molossus barnesi",
         "Murina harrisoni" = "Murina tiensa",
         "Myotis aurascens" = "Myotis hajastanicus",
         "Natalus mexicanus" = "Natalus lanatus", 
         "Myotis simus" = "Myotis midastactus",
         "Natalus stramineus" = "Natalus saturatus",
         "Nyctophilus corbeni" = "Nyctophilus timoriensis",
         "Hipposideros pomona" = "Paracoelops megalotis",
         "Pipistrellus kuhlii" = "Pipistrellus deserti",
         "Pteropus chrysoproctus" = "Pteropus argentatus",
         "Pteropus pelewensis"= "Pteropus yapensis",
         "Rhinolophus borneensis" = "Rhinolophus chaseni",
         "Triaenops persicus" = "Triaenops rufus"
  )

# rbind to iucn
iucn <- rbind(iucn, iucn_cnames)

# check mismatches again - 33 
setdiff(preds$species,iucn$sci_name)

### on to the actual maps
## make a blank raster from https://geodata.ucdavis.edu/climate/worldclim/1_4/grid/cur/
#setwd("/Volumes/BETKE 2021/bathaus/alt_2-5m_bil")
r <- disaggregate(raster("alt_2-5m_bil/alt.bil")*0,2)

# pull known hosts
preds %>% filter(dum_virus == 1 & Synurbic == 1) %>% pull(species) -> kn_anth
preds %>% filter(dum_virus == 1 & Synurbic == 0) %>% pull(species) -> kn_nat

# pull novel hosts 
# MSS
preds %>% 
  filter(dum_virus == 0 & bin_with_MSS == T & Synurbic == 1) %>% 
  pull(species) -> nov_anth_w_MSS
preds %>% 
  filter(dum_virus == 0 & bin_without_MSS == T & Synurbic == 0) %>% 
  pull(species) -> nov_nat_w_MSS
preds %>% 
  filter(dum_virus == 0 & bin_without_MSS == T & Synurbic == 1) %>% 
  pull(species) -> nov_anth_wout_MSS

# 95%
preds %>% 
  filter(dum_virus == 0 & bin_with_p95 == T & Synurbic == 1) %>% 
  pull(species) -> nov_anth_w_p95
preds %>% 
  filter(dum_virus == 0 & bin_without_p95 == T & Synurbic == 0) %>% 
  pull(species) -> nov_nat_w_p95
preds %>% 
  filter(dum_virus == 0 & bin_without_p95 == T & Synurbic == 1) %>% 
  pull(species) -> nov_anth_wout_p95

# all bats for scaling by bat diversity
preds %>% pull(species) -> all_bats

# filter by known hosts
iucn_kanth <- iucn[iucn$sci_name %in% kn_anth,] # known anthropogenic
iucn_knat <- iucn[iucn$sci_name %in% kn_nat,] # known natural

# Filter by novel hosts
iucn_anth_w_MSS <- iucn[iucn$sci_name %in% nov_anth_w_MSS,] 
iucn_nat_w_MSS <- iucn[iucn$sci_name %in% nov_nat_w_MSS,] 
iucn_anth_wout_MSS <- iucn[iucn$sci_name %in% nov_anth_wout_MSS,]

# Filter by novel hosts
iucn_anth_w_p95 <- iucn[iucn$sci_name %in% nov_anth_w_p95,] 
iucn_nat_w_p95 <- iucn[iucn$sci_name %in% nov_nat_w_p95,] 
iucn_anth_wout_p95 <- iucn[iucn$sci_name %in% nov_anth_wout_p95,]

# filter to bats in upham
iucn_all <- iucn[iucn$sci_name %in% all_bats,] # all bat species

# pull names again
setdiff(nov_anth_w_MSS, nov_anth_wout_MSS) -> mss_dif
# setdiff(nov_anth_wout, nov_anth_w) # no anth difs
iucn_diff <- iucn[iucn$sci_name %in% mss_dif,]

# create raster layers
# knowns
map_kanth <- fasterize(iucn_kanth, r, fun="sum")
map_knat <- fasterize(iucn_knat, r, fun="sum")

# novels MSS
map_anth_w_MSS <- fasterize(iucn_anth_w_MSS, r, fun="sum")
map_nat_w_MSS <- fasterize(iucn_nat_w_MSS, r, fun="sum")
map_anth_wout_MSS <- fasterize(iucn_anth_wout_MSS, r, fun="sum")

# novels 95
map_anth_w_p95 <- fasterize(iucn_anth_w_p95, r, fun="sum")
map_nat_w_p95 <- fasterize(iucn_nat_w_p95, r, fun="sum")
map_anth_wout_p95 <- fasterize(iucn_anth_wout_p95, r, fun="sum")

# base map
map_all <- fasterize(iucn_all, r, fun="sum")

# clean
rm(iucn, iucn_kanth, iucn_knat, iucn_anth_w_MSS, iucn_nat_w_MSS, 
   iucn_anth_wout_MSS, iucn_anth_w_p95, iucn_nat_w_p95, 
   iucn_anth_wout_p95, iucn_all)

# zero for continental area
fix <- function(x) {sum(x,r,na.rm=TRUE)+r}

# knowns
map_kanth <- fix(map_kanth)
map_knat <- fix(map_knat)

# MSS
map_anth_w_MSS <- fix(map_anth_w_MSS)
map_nat_w_MSS <-fix(map_nat_w_MSS)
map_anth_wout_MSS <- fix(map_anth_wout_MSS)

# p95
map_anth_w_p95 <- fix(map_anth_w_p95)
map_nat_w_p95 <-fix(map_nat_w_p95)
map_anth_wout_p95 <- fix(map_anth_wout_p95)

# all
map_all <- fix(map_all)

# divide rasters for bat diversity
kanth_div <- map_kanth/map_all
knat_div <- map_knat/map_all

# MSS
anth_div_w_MSS <- map_anth_w_MSS/map_all
nat_div_w_MSS <- map_nat_w_MSS/map_all
anth_div_wout_MSS <- map_anth_wout_MSS/map_all

# p95
anth_div_w_p95 <- map_anth_w_p95/map_all
nat_div_w_p95 <- map_nat_w_p95/map_all
anth_div_wout_p95 <- map_anth_wout_p95/map_all

# Fix continent again
kanth_div <- fix(kanth_div)
knat_div <- fix(knat_div)

# MSS
anth_div_w_MSS <- fix(anth_div_w_MSS)
nat_div_w_MSS <- fix(nat_div_w_MSS)
anth_div_wout_MSS <- fix(anth_div_wout_MSS)

# p95
anth_div_w_p95 <- fix(anth_div_w_p95)
nat_div_w_p95 <- fix(nat_div_w_p95)
anth_div_wout_p95 <- fix(anth_div_wout_p95)

# clean 
rm(map_kanth, map_knat, map_anth_w_MSS, map_anth_wout_MSS, map_nat_w_MSS,
   map_anth_w_p95, map_anth_wout_p95, map_nat_w_p95, r, map_all)

# raster stack
# raster::stack(anth_div_w, anth_div_wout) -> comp
# raster::stack(kanth_div, anth_div_w) -> anthro
# raster::stack(knat_div, nat_div_w) -> natural
raster::stack(anth_div_w_MSS, anth_div_wout_MSS,
              anth_div_w_p95, anth_div_wout_p95) -> comp

raster::stack(kanth_div, anth_div_w_MSS) -> anthro_MSS
raster::stack(knat_div, nat_div_w_MSS) -> natural_MSS

raster::stack(kanth_div, anth_div_w_p95) -> anthro_p95
raster::stack(knat_div, nat_div_w_p95) -> natural_p95

# time to map!!
library(rasterVis)
library(RColorBrewer)

# color palettes
mycolors <- colorRampPalette(rev(brewer.pal(10,"Spectral")))(21)
mycolors[1] <- "#C0C0C0"

# anthro color palette 
green <- colorRampPalette(c("#9DD866", "#003300"))(15)
green <- append(green, "#C0C0C0", 0)
# view colors
scales::show_col(green)

# natural color palette
purple <- colorRampPalette(c("#907eff", "#0d0b19"))(15)
purple <- append(purple, "#C0C0C0", 0)
scales::show_col(purple)

# map building function
range_maps <- function(map_name, pal, roost, known=NULL){
  
  if(roost == "anthro"){
    
    if(known == "known"){
      # make the plot with known and novel cols
      rasterVis::levelplot(map_name,  
                           margin = FALSE,
                           col.regions = pal,
                           layout = c(2,1),
                           #at = seq(0, 15, 1),
                           names.attr = c("Known Hosts", "Novel Hosts"),
                           alpha = 0.5, 
                           scales=list(draw=FALSE),
                           par.strip.text=list(cex=0.75),
                           xlab = NULL, 
                           ylab = list("Anthopogenic roosting", cex = 0.75),
                           maxpixels = 5e6)
      
      
    }else{
      # # make the with without comparison plots
      # rasterVis::levelplot(map_name,  
      #                      margin = FALSE,
      #                      col.regions = pal,
      #                      layout = c(2,1),
      #                      #at = seq(0, 15, 1),
      #                      names.attr = c("With Anthropogenic Roosting", 
      #                                     "Without Anthropogenic Roosting"),
      #                      alpha = 0.5, 
      #                      scales=list(draw=FALSE),
      #                      par.strip.text=list(cex=0.75),
      #                      xlab = NULL, ylab = NULL,
      #                      maxpixels = 5e6)
      iucn_diff_poly <- as(st_geometry(iucn_diff), "Spatial")
      
      rasterVis::levelplot(map_name,  
                           margin = FALSE,
                           col.regions = pal,
                           layout = c(2,2),
                           #at = seq(0, 15, 1),
                           # names.attr = c("with roosting ecology",
                           #                "without roosting ecology",
                           #                "RS95 with roosting ecology",
                           #                "RS95 without roosting ecology"),
                           alpha = 0.5, 
                           scales=list(draw=FALSE),
                           par.strip.text=list(cex=0),
                           xlab = list(label = "with roosting ecology                         without roosting ecology", 
                                       just = "left", x = 0.10), # Hack panel labels
                           ylab = "RS95                          MSS", 
                           maxpixels = 5e6) +
        latticeExtra::layer(sp.polygons(iucn_diff_poly), packets = 1)
    }
    
  }else{
    
    rasterVis::levelplot(map_name,  
                         margin = FALSE,
                         col.regions = pal,
                         layout = c(2,1),
                         #at = seq(0, 15, 1),
                         #names.attr = c("With Anthropogenic Roosting", 
                         #"Without Anthropogenic Roosting"),
                         alpha = 0.5, 
                         scales=list(draw=FALSE),
                         par.strip.text=list(cex=0),
                         xlab = NULL, 
                         ylab = list("Natural roosting", cex = 0.75),
                         maxpixels = 5e6)
  }
}

# Knows and novel - MSS threshold
range_maps(anthro_MSS, green, "anthro", "known") -> anth_MSS
range_maps(natural_MSS, purple, "nat") -> nat_MSS

# clean up plots 
anth_MSS$par.settings$layout.heights[
  c('bottom.padding',
    'top.padding',
    'key.sub.padding',
    'axis.xlab.padding',
    'key.axis.padding'
    #'between'
  ) ] <- -0.15

anth_MSS$aspect.fill <- TRUE

nat_MSS$par.settings$layout.heights[
  c( 'bottom.padding',
     'top.padding',
     'key.sub.padding',
     'axis.xlab.padding',
     'key.axis.padding'
  ) ] <- -0.15

nat_MSS$aspect.fill <- TRUE

# save 
png("figs/figure S20.png", width=7,height=3.5,units="in",res=600)
cowplot::plot_grid(anth_MSS, nat_MSS, ncol = 1)
dev.off()

# Knows and novel - 95% sensitivity threshold
range_maps(anthro_p95, green, "anthro", "known") -> anth_p95
range_maps(natural_p95, purple, "nat") -> nat_p95

# clean up plots 
anth_p95$par.settings$layout.heights[
  c('bottom.padding',
    'top.padding',
    'key.sub.padding',
    'axis.xlab.padding',
    'key.axis.padding'
    #'between'
  ) ] <- -0.15

anth_p95$aspect.fill <- TRUE

nat_p95$par.settings$layout.heights[
  c( 'bottom.padding',
     'top.padding',
     'key.sub.padding',
     'axis.xlab.padding',
     'key.axis.padding'
  ) ] <- -0.15

nat_p95$aspect.fill <- TRUE

# save 
png("figs/figure S21.png", width=7,height=3.5,units="in",res=600)
cowplot::plot_grid(anth_p95, nat_p95, ncol = 1)
dev.off()

## new comparison of with and without
range_maps(comp, green, "anthro", "comp") -> comp_only

# clean up plots 
comp_only$par.settings$layout.heights[
  c('bottom.padding',
    'top.padding',
    'key.sub.padding',
    #'axis.xlab.padding',
    'key.axis.padding'#,
    #'between'
  ) ] <- -0.15

comp_only$par.settings$layout.widths[
  c('left.padding')
] <- -0.15

comp_only$par.settings$layout.widths[
  c('between')
] <- 0.45

comp_only$aspect.fill <- TRUE

# save
png("figs/figure 5.png", width=6.5,height=3.5,units="in",res=600)
comp_only
dev.off()


