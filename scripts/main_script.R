

# loading and wrangling ####

## load required packages
pkgs <- c("nlme", "lme4", "MuMIn", "lattice", "glmmTMB",  "dplyr", "car", "visreg", "ggeffects",
          "cowplot", "dotwhisker", "tidyverse", "devtools", "ggplot2", "ggpubr", "DHARMa", "emmeans", "ggarrange", "here") 

lapply(pkgs, library, character.only = TRUE)


## set a plotting theme and load color palettes
theme_set(theme_classic())

#Color palettes
# custom colors for manuscript:
Comps.colors <- c(n = "#e78c51", y = "#349481") #orange and turquoise instead = much better complementary contrast
type.colors <- c(greenhouse = "#8dcfaa", field = "#f6be8b") #green and burnt orange, verified works for all colorblindness and greyscale

source(here("scripts", "env var.R")) #want to run everything in that script to calculate PCA values and produce the biplot for the supplement.

outcome <- read_csv("data/persistence_project_outcome_duplicate8y_removed_newcol.csv") 
original <- read_csv("data/persistence_project_original.csv")

names(outcome)
names(original)

all <- merge(outcome, original, by = "Planting_ID")
names(all)

abiotic <- read_csv("data/env data with site 11.csv")
#This csv has all the ln-transformed variables that were used in the PCA biplot, and the pca1 and pca2 columns are correctly based on that. These pca columns are identical to the pca1.new and pca2.new columns that we added at some point to env.means.all.old.csv, which otherwise has the untransformed data in addition to just three unique variables not currently included in this csv: productivity, lat, and long.

#need to rename col 1 to "population":
colnames(abiotic)[1] = "population"
#need to add a V to every cell in this column, so it matches with the column in all:
abiotic$population<-sub("^","V",abiotic$population)

all_abiotic <- merge(all, abiotic, by = "population") #merging our dataset with the abiotic site data from 2014. THIS MERGE REMOVES THE THREE VS SITES, because they don't have abiotic data!
names(all_abiotic)
head(all_abiotic)

data1 <- all_abiotic
data1$Comps <- factor(data1$Comps, levels=c("n","y"))

data1$Block_unique <- paste(data1$Block, data1$Comps, sep = "")  

data1$Block <- as.factor(data1$Block)
data1$Block_unique <- as.factor(data1$Block_unique)
levels(data1$Block_unique)

unique(data1$population) #DOES NOT INCLUDE VS2, VS31, or VS33.
data1$population<-factor(data1$population, levels=c("V1","V3","V4","V5","V6","V8","V9","V10","V11","V13","V15","V16","V17","V19","V20","V22","V25","V26","V27","V29"))

count(data1, plant_present, sort = T) #says there are 24 instances where the tube was missing ("x")

data1_sub_present <- subset(data1, plant_present !="x") #this removes the instances where the tube was missing

#include all transplanted individuals, even if failed to germinate
data1_sub_present$seeds <- ifelse(is.na(data1_sub_present$seeds)==TRUE,0,data1_sub_present$seeds)
data1_sub_present$seeds<-ifelse(data1_sub_present$Block==1, data1_sub_present$seeds+0.5,data1_sub_present$seeds)

head(data1_sub_present)
str(data1_sub_present)
summary(subset(data1_sub_present,Block==1)) #to check if +0.5 seeds worked




# environmental history - main analysis  ####

data1_sub_present2<-data1_sub_present %>% select(-"seed weight",-notes,-glumes,-undeveloped,-Notes,-present_with_seeds)
data_env<-na.omit(data1_sub_present2) 
data_env<-subset(data_env,type=="greenhouse")
count(data_env, plant_present, sort = T)

data<-subset(data_env,population!="V6") #remove the local population


#lm<-glmmTMB(seeds ~ Comps * poly(pca1,2)  + Comps * poly(pca2,2)  + (1|Block_unique) + (1|population), data = data, family = poisson, ziformula=~1); Anova(lm)
#lm1<-glmmTMB(seeds ~ Comps * poly(pca1,2)  + Comps * poly(pca2,2)  + (1|Block_unique) + (1|population), data = data, family = poisson, ziformula=~Comps); Anova(lm1)
lm2<-glmmTMB(seeds ~ Comps * poly(pca1,2)  + Comps * poly(pca2,2)  + (1|Block_unique) + (1|population), data = data, family = poisson, ziformula=~.)
#lm3<-glmmTMB(seeds ~ Comps * poly(pca1,2)  + Comps * poly(pca2,2)  + (1|Block_unique) + (1|population), data = data, family = poisson, ziformula=~pca1+pca2); Anova(lm3)

#anova(lm,lm1,lm2,lm3)

lm<-lm2 #lm2 is the best model, so using that as "lm" from now forward.

summary(lm)

#use DHARMa to test goodness of fit
library(DHARMa)
simulationOutput<-simulateResiduals(lm)
plot(simulationOutput)
testZeroInflation(simulationOutput)
testDispersion(simulationOutput)

Anova(lm,type = 3, component="cond")
Anova(lm,type = 3, component="zi")

##emtrends 
emt1 <- emtrends(lm, ~ Comps | pca1, "pca1", max.degree = 2)
emt1
contrast(emt1, method = "pairwise")


emt2 <- emtrends(lm, ~ Comps | pca2, "pca2", max.degree = 2) 
emt2


# PCAs max, min, and median ####
PCA1_min <- min(data$pca1)
PCA1_max <- max(data$pca1)
PCA1_med <- median(data$pca1)
PCA2_min <- min(data$pca2)
PCA2_max <- max(data$pca2)
PCA2_med <- median(data$pca2)


#### figure 2 - main results ####
#Figure 2A = 3D plot of the modeled curves
#Figure 2B = fe.zi PCA1 predictions and means+error bars -> population growth
#Figure 2C = fe.zi PCA2 predictions and means+error bars -> population growth


# fig 2A - 3D plot ####
source(here("scripts", "3D plot.R"))



#fig 2B (PCA1 pop growth) ####

vis<-ggpredict(lm, terms = c("pca1[all]", "pca2[all]","Comps"), type="zero_inflated")

PCA1_all <- ggplot(subset(vis,group==-0.12), aes(x = x, y = predicted, color = facet, fill = facet)) + #group ==-0.12 is the median of PCA2
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "") +
  geom_vline(xintercept=0.4659, linetype="dashed", linewidth = 0.8) + #this is the PCA1 value for V6 (the local site)
  labs(x = "PCA axis 1", y = "Per capita population growth") +
  theme(legend.position="none",
        plot.margin = unit(c(0.1,0.5,0.5,1), "cm")); PCA1_all

#code for the means and error bars
PCA1_all_means <- PCA1_all + 
  geom_hline(yintercept=1, linetype='dotted', col = 'black', linewidth = 0.8) +
  stat_summary(mapping = aes(x = pca1, y = seeds, color = Comps), data = subset(data_env, population!= "V6"), inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.5, width = 0.1) + #foreign SE bars
  stat_summary(mapping = aes(x = pca1, y = seeds, color = Comps), data = subset(data_env, population!= "V6"), inherit.aes = F, fun.data = mean_se, geom = "point", alpha = 0.8, size = 2) + #foreign means
  stat_summary(mapping = aes(x = pca1, y = seeds, color = Comps), data = subset(data_env, population == "V6"), inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.9, width = .1) + #local SE bars
  stat_summary(mapping = aes(x = pca1, y = seeds, fill = Comps, color = "black"), data = subset(data_env, population == "V6"), inherit.aes = F, fun.data = mean_se, geom = "point", alpha = 1, size = 3, shape = 23, stroke = 1)+  #local means 
  scale_x_continuous(n.breaks = 6, limits = c(-2.7,5), expand = c(0, 0)) +
  scale_y_continuous(n.breaks = 10, expand = c(0.01, 0))
PCA1_all_means

#ggsave(filename = here::here("figures", "fig2B.png"), plot = PCA1_all_means, width = 6, height = 4)



#fig 2C (PCA2 pop growth) ####

vis<-ggpredict(lm, terms = c("pca2[all]", "pca1[all]","Comps"), type="zero_inflated")

PCA2_all <- ggplot(subset(vis,group==-0.186), aes(x = x, y = predicted, color = facet, fill = facet)) + #group ==-0.186 is the median of PCA1
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "") +
  geom_vline(xintercept=0.5517, linetype="dashed", linewidth = 0.8) + #this is the PCA2 value for V6 (the local site)
  labs(x = "PCA axis 2", y = "Per capita population growth") +
  theme(legend.position="none", plot.margin = unit(c(0.1,0.5,0.5,0.1), "cm")); PCA2_all

#code for the means and error bars
PCA2_all_means <- PCA2_all + 
  geom_hline(yintercept=1, linetype='dotted', col = 'black', linewidth = 0.8) +
  stat_summary(mapping = aes(x = pca2, y = seeds, color = Comps), data = subset(data_env, population!= "V6"), inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.5, width = 0.1) + #foreign SE bars
  stat_summary(mapping = aes(x = pca2, y = seeds, color = Comps), data = subset(data_env, population!= "V6"), inherit.aes = F, fun.data = mean_se, geom = "point", alpha = .8, size = 2) + #foreign means
  stat_summary(mapping = aes(x = pca2, y = seeds, color = Comps), data = subset(data_env, population == "V6"), inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.9, width = .1) + #local SE bars
  stat_summary(mapping = aes(x = pca2, y = seeds, fill = Comps, color = "black"), data = subset(data_env, population == "V6"), inherit.aes = F, fun.data = mean_se, geom = "point", alpha = 1, size = 3, shape = 23, stroke = 1) + #local means  
  scale_x_continuous(n.breaks = 9, expand = c(0, 0)) +
  scale_y_continuous(n.breaks = 10, expand = c(0.01, 0)); 
PCA2_all_means

#ggsave(filename = here::here("figures","fig2C.png"), plot = PCA2_all_means, width = 6, height = 4)




## Text sidenote:to get example values for text ####
vis_table<-ggpredict(lm, terms = c("pca2[-2.069, 4.236]","Comps"), type="zero_inflated")
#math: 
(1.1083621-1)*100 #growth at min PCA2
(1-0.1316358)*100 #shrinkage at max PCA2
#"populations from extremely low PCA2 environments could still grow by ~11%, whereas sites from extremely high PCA2 environments would shrink by ~87%."






#fig 3 (new and simplified) ####
df<-data_env %>% group_by(population, Comps) %>%
  mutate(rank = as.integer(rank(desc(seeds), ties.method = "first")))

V6 <- df %>%
  filter(population == "V6")

means_rank <- df %>% group_by(rank, Comps) %>% summarise(mean_seeds = mean(seeds, na.rm = TRUE), .groups = "drop")

#plot
ra_indivs_NEW <- ggplot(df, aes(x = rank, y = seeds, color = Comps, linetype = type, group = interaction(population, Comps, type))) +
  geom_line(linewidth = 1, alpha = .6) +
  # Add V6 reference line
  geom_line(data = V6, aes(x = rank, y = seeds), color = 'black', linewidth = 1, alpha = .8, linetype = "dotted") +
  # Add overall mean line for each facet
  #geom_hline(data = means, aes(yintercept = mean_seeds), color = "black", linewidth = 0.5, linetype = "dashed") +
  geom_line(data = means_rank, aes(x = rank, y = mean_seeds, group = Comps), color = "black", linewidth = 1.2, alpha = 0.3, linetype = "dashed", inherit.aes = FALSE) +
  geom_point(data = means_rank, aes(x = rank, y = mean_seeds), color = "black", size = 2, alpha = 0.3, inherit.aes = FALSE) +
  facet_wrap(~Comps, nrow = 1, axes = "all_y", labeller = as_labeller(c("n" = "Community cleared", "y" = "Community intact"))) +
  labs(x = "Individual (N=10 per population per treatment)", y = "Individual fitness (number of seeds)", color = "Community treatment") +
  theme_classic() +
  theme(legend.position = "none", #No need to add?
  ) + 
  scale_color_manual(labels = c("cleared", "intact"), values = Comps.colors) +
  scale_y_continuous(n.breaks = 8, expand = c(0, 0), limits = c(-1, 120)) +
  scale_x_continuous(breaks = seq(1, 10, by = 1), expand = c(0, 0))

ra_indivs_NEW


#ggsave(filename = here::here("figures","ra_indivs_NEW.pdf"), plot = ra_indivs_NEW, width = 6, height = 3.5)
#ggsave(filename = here::here("figures","ra_indivs_NEW.png"), plot = ra_indivs_NEW, width = 6, height = 3.5)





# pie charts - calculations ####
#pie charts of no germination, germination but no seed attempt, seed attempt but none viable, successful seed attempt

#all planted data = all

#For 2026 MS, we're only using the 20 populations with abiotic data, so I'm going to remove the other 3:
all20 <- all %>%
  filter(!population %in% c("VS2", "VS31", "VS33")) %>%
  subset(type=="greenhouse") #remove maternal effects treatment

#split into Comps = y/n dfs
comps_y <- all20 %>% 
  filter(Comps =='y')

comps_n <- all20 %>% 
  filter(Comps =='n')
#want total number of rows in each = total # planted
total_compsy <- nrow(comps_y);total_compsy #199 rows total (I lost one individual while planting)
total_compsn <- nrow(comps_n);total_compsn #200 rows total

#want number that did not sprout; plant_present = n
nosprout_compsy <- sum(comps_y$plant_present == "n");nosprout_compsy #146
nosprout_compsn <- sum(comps_n$plant_present == "n");nosprout_compsn #130

#want number that were lost; plant_present = x
lost_compsy <- sum(comps_y$plant_present == "x");lost_compsy #3
lost_compsn <- sum(comps_n$plant_present == "x");lost_compsn #13
#want number sprouted, no seeds; present_with_seeds = NA
comps_y[is.na(comps_y)] <- 0 #note - this replaced all NAs in entire df with 0. 
comps_n[is.na(comps_n)] <- 0
#sum for all rows where plant_present = y and present_with_seeds = 0....
sprout1 <- sum(comps_y$plant_present == "y" & comps_y$present_with_seeds == "0"); sprout1 #1

sprout2<- sum(comps_y$plant_present == "y" & comps_y$present_with_seeds == "n");sprout2 #2

sprout_noseeds_compsy <- sprout1 + sprout2; sprout_noseeds_compsy #this for Compsy

sprout3 <- sum(comps_n$plant_present == "y" & comps_n$present_with_seeds == "0"); sprout3

sprout4<- sum(comps_n$plant_present == "y" & comps_n$present_with_seeds == "n");sprout4

sprout_noseeds_compsn <- sprout3 + sprout4; sprout_noseeds_compsn #this for Compsn

#want number sprouted, with seeds; present_with_seeds = y
withseeds_compsy <- sum(comps_y$present_with_seeds == "y");withseeds_compsy #47
withseeds_compsn <- sum(comps_n$present_with_seeds == "y");withseeds_compsn #56

#Convert all of those into proportions of the total # planted

#With the lost group - currently don't need
# group <-  c("Did not grow", "Lost", "Present with no seeds", "Present with seeds")
# value <-  c(nosprout_compsy, lost_compsy, sprout_noseeds_compsy, withseeds_compsy)
# comps_y_Ns <- data.frame(group, value
#   ) #total numbers of each, in the intact community treatment
# 
# Group <-  c("Did not grow", "Lost", "Present with no seeds", "Present with seeds")
# Value <-  c(nosprout_compsn, lost_compsn, sprout_noseeds_compsn, withseeds_compsn)
# comps_n_Ns <- data.frame(Group, Value
# ) #total numbers of each, in the cleared community treatment

###  Without the Lost group ####
#Convert all of those into proportions of the total # planted
group_noloss <-  c("Did not grow", "Present with no seeds", "Present with seeds")
value <-  c(nosprout_compsy, sprout_noseeds_compsy, withseeds_compsy)
comps_y_Ns <- data.frame(group_noloss, value
) #total numbers of each, in the intact community treatment

Group_noloss <-  c("Did not grow", "Present with no seeds", "Present with seeds")
Value <-  c(nosprout_compsn, sprout_noseeds_compsn, withseeds_compsn)
comps_n_Ns <- data.frame(Group_noloss, Value
) #total numbers of each, in the cleared community treatment

## pie plots ####
#comps = y; intact community treatment:

pie_y <- ggplot(comps_y_Ns, aes(x = "", y = value, fill = group_noloss)) +
  geom_col(width = 1, color = "black", linewidth = 0.5) +
  coord_polar(theta = "y", start = 0) +
  theme_void() +
  theme(legend.position = "none",
        # legend.position.inside = c(0.99, 0.99),
        # legend.justification = c(1, 1),
        # legend.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", linewidth = 0.7)) +
  scale_fill_manual(
    values = c("#D4E6E4","#8EBFAE", "#349481"), name = "") +
  scale_x_discrete(expand = expansion(add = 0.75), limits = c("", " ")) 
pie_y

#ggsave(filename = here::here("figures","pie_y_NEW.png"), plot = pie_y, width = 4.5, height = 3.5)
#ggsave(filename = here::here("figures","pie_y_NEW.pdf"), plot = pie_n, width = 5, height = 3.5)
#save legend seperately 
legend <- get_legend(pie_y + theme(legend.position = "right"))
legend_plot <- plot_grid(legend) + theme(plot.margin = margin(5, 15, 5, 5))
#ggsave(filename = here::here("figures","legend_pie_y.pdf"), legend_plot, width = 4, height = 5)


#comps = n; cleared community treatment:
pie_n <- ggplot(comps_n_Ns, aes(x = "", y = Value, fill = Group_noloss)) +
  geom_col(width = 1, color = "black", linewidth = 0.5) +
  coord_polar(theta = "y", start = 0) +
  theme_void() +
  theme(legend.position = "none",
        # legend.position.inside = c(0.99, 0.99),
        # legend.justification = c(1, 1),
        # legend.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", linewidth = 0.7)) +
  scale_fill_manual(values = c("#FBE8D9", "#F3BA95", "#e78c51"), name = "") +
  scale_x_discrete(expand = expansion(add = 0.75), limits = c("", " ")) 
pie_n

#ggsave(filename = here::here("figures","pie_n_NEW.png"), plot = pie_n, width = 5, height = 3.5)
#ggsave(filename = here::here("figures","pie_n_NEW.pdf"), plot = pie_n, width = 5, height = 3.5)

#save legend seperately 
legend <- get_legend(pie_n + theme(legend.position = "right"))
legend_plot <- plot_grid(legend) + theme(plot.margin = margin(5, 15, 5, 5))
#ggsave(filename = here::here("figures","legend_pie_n.pdf"), legend_plot, width = 4, height = 5)















# fig A3: map of McLaughlin and my sites ####
library(sf)
mclaughlin_shapefile <- st_read("C:/Users/miatw/Downloads/UC_Natural_Reserve_System_Boundaries/UC_Natural_Reserve_System_Boundaries.shp") #move the shapefile into the data folder and update this

McL_map <- ggplot() +
  geom_sf(data = subset(mclaughlin_shapefile, objectid == "21"),
          fill = "seashell2", color = "black", alpha = 0.3) +
  coord_sf() + #plots the outline of the reserve on a white background! How to get more map details?
  theme(
    panel.background = element_rect(fill = 'transparent')
  )
McL_map
##add my sites:
#load datasheet with lat/long for each site
env_data_2 <- read_csv("data/env.means.all.old.csv")
#create new df with just lat and long
sites <- subset(env_data_2, select=c("population", "lat", "long", "pca1.new", "pca2.new"))
#add sites to the map
library(RColorBrewer)
map_sites <- McL_map + geom_point(data=sites, aes(x = long, y = lat, color = pca2.new), size = 3, shape = 16, alpha = .9, inherit.aes = FALSE) + scale_color_viridis_c(option = "plasma") +
  labs(x = "Longitude", y = "Latitude", color = "PCA 2") +
  geom_text_repel(data=subset(sites, population == "V6"), aes(long, lat, label = "garden"), nudge_x = -.005, nudge_y = .005, size = 3) +
  geom_text_repel(data = sites, aes(x= long, y = lat, label=ifelse(lat<40,as.character(population),'')),  size = 3, color = "gray30", check_overlap = F ) +
  theme(
    panel.background = element_rect(fill='transparent'), #transparent panel bg
    plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
    legend.background = element_rect(fill='transparent'), #transparent legend bg
    legend.box.background = element_rect(fill='transparent') #transparent legend panel
  );map_sites #awesome progress. Just needs the geography now

#ggsave("map_sites.png", plot = map_sites, width = 8, height = 7)

map_sites_pca1 <- McL_map + geom_point(data=sites, aes(x = long, y = lat, color = pca1.new), size = 3, shape = 16, alpha = .9, inherit.aes = FALSE) + scale_color_viridis_c(option = "plasma") +
  labs(x = "Longitude", y = "Latitude", color = "PCA 1") +
  geom_text_repel(data=subset(sites, population == "V6"), aes(long, lat, label = "garden"), nudge_x = -.005, nudge_y = .005, size = 3) +
  geom_text_repel(data = sites, aes(x= long, y = lat, label=ifelse(lat<40,as.character(population),'')),  size = 3, color = "gray30", check_overlap = F ) +
  theme(
    panel.background = element_rect(fill='transparent'), #transparent panel bg
    plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
    legend.background = element_rect(fill='transparent'), #transparent legend bg
    legend.box.background = element_rect(fill='transparent') #transparent legend panel
  );map_sites_pca1

#ggsave(filename = here::here("figures","map_sites_pca1.png"), plot = map_sites_pca1, width = 8, height = 7)



#was able to separately get a geographic map this way:
mclaughlin_geo <- get_stamenmap(bbox = c(left = -122.46, bottom = 38.80, 
                                         right = -122.30, top = 38.9), 
                                zoom = 11)

geo <- ggmap(mclaughlin_geo);geo #not the nicest map, but fine

#can't yet figure out how to add this as a layer though:
geo + 
  geom_sf(data = subset(mclaughlin_shapefile, objectid == "21"),
          fill = "seashell2", color = "black", alpha = 0.3) +
  coord_sf()






#fig A4.A (PCA1 reproductive fitness; conditional component of the model) ####
vis<-ggpredict(lm, terms = c("pca1 [all]","Comps"), type="fixed") #pca1 fe
plot2<-plot(vis) + geom_vline(xintercept=0.4659278, linetype="dashed"); plot2

#formatted fig for panel A:
#adjust the axis limits
min(data$pca1) #-2.582
max(data$pca1) #4.904

#add data means 
#calculate means for plants that reproduced only
means_rm0s <- data_env %>%
  group_by(population, Comps) %>%
  filter(seeds>0.5) %>%
  mutate(mean_seeds = mean(seeds))

#calculate means for all
means_all <- data_env %>%
  group_by(population) %>%
  mutate(mean_seeds = mean(seeds, na.rm = TRUE),
         sd_seeds = sd(seeds, na.rm = TRUE))

#formatted: 
PCA1_repro <- ggplot(vis, aes(x = x, y = predicted, color = group, fill = group)) +
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "Community treatment", labels = c("cleared", "intact")) +
  geom_vline(xintercept=0.4659, linetype="dashed", linewidth = 0.8) + #this is the PCA1 value for V6 (the local site)
  labs(x = "PCA axis 1", y = "Mean reproductive fitness \n(number of seeds)") +
  theme(legend.position="none",plot.margin = unit(c(1,0.5,0.5,1), "cm"));PCA1_repro
#scale_fill_discrete(name = "Community treatment", labels = c("cleared", "intact"))
#legend(location = "topright", inset = .05, title = "Community treatment", c("cleared", "intact"), fill = group)

PCA1_repro_means <- PCA1_repro + 
  geom_point(data=means_rm0s, aes(x = pca1, y = mean_seeds, color = Comps), size = 2, alpha = 0.8, inherit.aes = FALSE) +
  geom_point(data=subset(means_rm0s, population == "V6"), aes(x = pca1, y = mean_seeds, fill = Comps, color = "black"), size = 3, shape = 23, stroke = 1,  inherit.aes = FALSE) +
  stat_summary(mapping = aes(x = pca1, y = seeds, color = Comps), data = means_rm0s, inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.5, width = 0.1) +  #foreign SE bars
  scale_x_continuous(n.breaks = 9, limits = c(-2.7,5), expand = c(0, 0)) +
  scale_y_continuous(n.breaks = 8, limits = c(0,120), expand = c(0, 0))
PCA1_repro_means
#this plots the means for each population, from ONLY PLANTS THAT PRODUCED SEEDS (all zeros removed before calculating the means).


#fig A4.B (PCA2 reproductive fitness; conditional component of model) ####
vis<-ggpredict(lm, terms = c("pca2 [all]","Comps"), type="fixed") #pca2 fe - no zeros. This is reproductive fitness only for the plants that grew and produced seeds
#basic plot:
plot1<-plot(vis) + geom_vline(xintercept=0.55167, linetype="dashed"); plot1

#formatted fig for top panel (B):
#adjust the axis limits
min(data$pca2) #-2.069
max(data$pca2) #4.236

PCA2_repro <- ggplot(vis, aes(x = x, y = predicted, color = group, fill = group)) +
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "Community treatment", labels = c("cleared", "intact")) +
  geom_vline(xintercept=0.5517, linetype="dashed", linewidth = 0.8) + #this is the PCA2 value for V6 (the local site)
  labs(x = "PCA axis 2", y = element_blank()) +
  #theme(legend.position="top") 
  theme(
    legend.position = c(1, 1),
    legend.justification = c("right", "top"),
    legend.box.just = "right",
    legend.margin = margin(6, 6, 6, 6), 
    plot.margin = unit(c(1,0.5,0.5,0.1), "cm"))+ 
  scale_x_continuous(n.breaks = 9, limits = c(-1.5,4.55), expand = c(0, 0)) +
  scale_y_continuous(n.breaks = 8, limits = c(0,120), expand = c(0, 0))
PCA2_repro



PCA2_repro_means <- PCA2_repro + 
  geom_point(data=means_rm0s, aes(x = pca2, y = mean_seeds, color = Comps), size = 2, alpha = 0.8, inherit.aes = FALSE) +
  geom_point(data=subset(means_rm0s, population == "V6"), aes(x = pca2, y = mean_seeds, fill = Comps, color = "black"), size = 3, shape = 23, stroke = 1) + #18 is diamond, 8 is asterix
  stat_summary(mapping = aes(x = pca2, y = seeds, color = Comps), data = means_rm0s, inherit.aes = F, fun.data = mean_se, geom = "errorbar", alpha = 0.5, width = 0.1) #SE bars 

PCA2_repro_means
#this plots the means for each population, from ONLY PLANTS THAT PRODUCED SEEDS (all zeros removed before calculating the means). 



figA4.A_B <- plot_grid(PCA1_repro_means, PCA2_repro_means, labels = c('A', 'B'), align = "h", hjust = -.15, rel_widths = c(1, 1));figA4.A_B
#ggsave(filename = here::here("figures","figA4.A-B.png"), plot = figA4.A_B, width = 8, height = 4)



#fig A5: zi.prob visuals ####
# zi.prob is just the zero-inflated probs --> SI figures

vis<-ggpredict(lm, terms = c("pca1 [all]","Comps"), type="zi_prob") #pca1 zi_prob
plot1<-plot(vis) + geom_vline(xintercept=0.4659278, linetype="dashed")
plot1

PCA1_zi <- ggplot(vis, aes(x = x, y = predicted, color = group, fill = group)) +
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "Community treatment", labels = c("cleared", "intact")) +
  geom_vline(xintercept=0.4659, linetype="dashed") + #this is the PCA1 value for V6 (the local site)
  labs(x = "PCA axis 1", y = "Predicted zero-inflated probability") +
  theme(legend.position="none",plot.margin = unit(c(1,0.5,0.5,1), "cm"));PCA1_zi

vis<-ggpredict(lm, terms = c("pca2 [all]","Comps"), type="zi_prob") #pca2 zi_prob
plot2<-plot(vis) + geom_vline(xintercept=0.55167, linetype="dashed")
plot2

PCA2_zi <- ggplot(vis, aes(x = x, y = predicted, color = group, fill = group)) +
  geom_line() +
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low), alpha = 0.2, color = NA) +
  scale_fill_manual(values=Comps.colors, guide = FALSE) +
  scale_color_manual(values=Comps.colors, name = "Community \ntreatment", labels = c("cleared", "intact")) +
  geom_vline(xintercept=0.5517, linetype="dashed") + #this is the PCA2 value for V6 (the local site)
  labs(x = "PCA axis 2", y = element_blank()) +
  #theme(legend.position="top") 
  theme(
    legend.position = "right")+ 
  scale_x_continuous(limits = c(-1.5,4.55), expand = c(0, 0)) +
  scale_y_continuous(n.breaks = 8, expand = c(0, 0))
PCA2_zi

zi_plots <- plot_grid(
  PCA1_zi + theme(legend.position = "none"), 
  PCA2_zi + theme(legend.position = "none"), 
  align = "vh", labels = c('A', 'B'),
  hjust = -2
);zi_plots

legend <- get_legend(
  PCA2_zi + theme(legend.box.margin = margin(0,0,0,12))
)

zi_plots <- plot_grid(zi_plots, legend, rel_widths = c(3, .4)); zi_plots
#ggsave(filename = here::here("figures","figA5.zi_plots.png"), plot = zi_plots, width = 8, height = 4)




#Seeds per pop boxplot: Useful SI visual ####
vis<-ggpredict(lm, terms = c("population","Comps"), type="random") #predicted counts of seeds per pop, colored by comps.
plot1<-plot(vis); plot1

#with actual data:
#seeds per population 
#options for which pops to include:
#(data = only the 19 pops with abiotic data; included in the model)
#(data1_sub_present = all 23 pops used in my experiment)
seeds_pop <- ggplot(data = data, aes(x= population, y = seeds, color = Comps)) +
  geom_boxplot() +
  scale_fill_manual(values=Comps.colors, guide = "none") +
  scale_color_manual(values=Comps.colors, name = "Community treatment", labels = c("cleared", "intact")) +
  labs(x = "Population", y = "Number of seeds produced \nper individual planted") +
  scale_y_continuous(n.breaks = 10)+
  #theme(legend.position = c(1, 1), legend.justification = c("right", "top"), legend.box.just = "right",legend.margin = margin(6, 6, 6, 6))
  theme(legend.position = "top"); seeds_pop

#ggsave(filename = here::here("figures","seeds_pop.png"), plot = seeds_pop, width = 8, height = 5)
