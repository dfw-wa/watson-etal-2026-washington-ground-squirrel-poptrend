## Code to conduct analyze multiseason occupancy data of Washington ground squirrel (Urocitellus washingtoni)
# Code: Staci Amburgey and Ilai Keren
# Survey and field protocol design: Jim Watson and Gerald Hayes

rm(list=ls())

## Libraries.----
library(tidyverse);library(ggplot2);library(cowplot);library(jagsUI);library(abind)

## Read in data.----
locs <- read_csv("Data/WAGS_input_2012.2017.2022_final.csv", show_col_types = FALSE) %>%
  mutate(Year = as.numeric(Year), Survey = as.numeric(Survey), Herb3yr = as.numeric(Herb3yr),
         cHerb3yr = (Herb3yr - mean(Herb3yr))/sd(Herb3yr))  #z-standardize herbaceous covariate

### Details of surveys and format data for analysis.----
narea <- length(unique(locs$Area))
site <- aggregate(Site ~ Area, locs, function(x) length(unique(x)))[,2]
nsite <- sum(aggregate(Site ~ Area, locs, function(x) length(unique(x)))[,2])
nsite2 <- aggregate(Site ~ Area, locs, function(x) length(unique(x)))[,2]
nyr <- length(unique(locs$Year))
nsurv <- locs %>%
  group_by(Area,Site,Year) %>%
  mutate(Obs = if_else(Obs >= 0, Obs, NA)) %>%
  summarize(non_na_count = sum(!is.na(Obs))) %>%
  pivot_wider(id_cols = c("Area","Site"), values_from = non_na_count, names_from = Year)
df <- locs %>%
  mutate(Obs = as.numeric(Obs)) %>%
  mutate(Obs = if_else(Obs >= 0 & !is.na(Obs), Obs, 9999)) %>%
  pivot_wider(id_cols = c(Area,Site,Year,cHerb3yr), values_from = Obs, names_from = Survey) %>%
  rename(Obs1 = `1`, Obs2 = `2`) %>%
  arrange(Area,Site,Year) %>% 
  mutate(Area = as.numeric(as.factor(Area)), Site = as.numeric(as.factor(Site)))
# restructure data to be an array of location (area and site) by survey by year
df2 <- abind(split(df, df$Year), along=3)
area <- c(rep(1,nsite2[1]),rep(2,nsite2[2]),rep(3,nsite2[3]),rep(4,nsite2[4]))

#Model specifications
n.chains <- 4
n.iter <- 150000
n.burnin <- 30000
n.thin <- 30


######### DYNAMIC OCCUPANCY MODEL WITH HERBACEOUS COVARIATE ##########

#Name parameters to save
params <- c("p","meanpsi","meangam","meaneps","alpha0","alpha1","beta0","beta1","delta0","delta1","gamma","epsilon","growthr","turnover","psi")

model.file <- "Models/TraditionalOccupancy_GroundSq_Herb.txt"

sink(model.file)
cat("
data
{
  #index to allow calculation of study-area specific means
  for(s in 1:narea){
    for(i in 1:nsite){
      dummyArea[i,s] <- step(-(area[i] - s)^2)/site[s]
    }
  }
}

model
{

#Initial occupancy
for(i in 1:nsite){
  logit(psi1[i,1]) <- alpha0[area[i]] + alpha1*herb[i,1]
  for(k in 2:nyr){
    logit(gamma[i,k]) <- beta0[area[i]] + beta1*herb[i,k]
    logit(epsilon[i,k]) <- delta0[area[i]] + delta1*herb[i,k]
  } #yr
} #site

for(s in 1:narea){
  for(k in 1:nyr){
    p[s,k] ~ dunif(0,1)
  } #yr
} #area

for(s in 1:narea){
  alpha0[s] ~ dlogis(0,1)
  beta0[s] ~ dlogis(0,1)
  delta0[s] ~ dlogis(0,1)
}
alpha1 ~ dlogis(0,1)
beta1 ~ dlogis(0,1)
delta1 ~ dlogis(0,1)

#Ecological model
for(i in 1:nsite){
  z[i,1] ~ dbern(psi1[i,1])
  for(k in 2:nyr){
    z[i,k] ~ dbern(z[i,k-1]*(1-epsilon[i,k]) + (1-z[i,k-1])*gamma[i,k])  #1-epsilon = persistence
  } #yr
} #site + area

#Observational model
for(i in 1:nsite){
  for(k in 1:nyr){
    for(j in 1:nsurv[i,k]){
      y[i,j,k] ~ dbern(z[i,k]*p[area[i],k])
    } #survey
  } #year
} #site + area

#Derived parameters
for(i in 1:nsite){
  psi[i,1] <- psi1[i,1]
  for(k in 2:nyr){
    psi[i,k] <- psi[i,k-1]*(1-epsilon[i,k]) + (1-psi[i,k-1])*gamma[i,k]
    growthr[i,k] <- psi[i,k]/psi[i,k-1]
    turnover[i,k-1] <- (1-psi[i,k-1])*gamma[i,k]/psi[i,k]
  } #year
} #site + area

for(s in 1:narea){
  for(k in 1:nyr){
    #mean psi per study area and year
    meanpsi[s,k] <- dummyArea[,s] %*% psi[,k]
  } #year
  for(k in 2:nyr){
    #mean gamma and epsilon per study area and year
    meangam[s,k] <- dummyArea[,s] %*% gamma[,k]
    meaneps[s,k] <- dummyArea[,s] %*% epsilon[,k]
  } #year
} #area

}
")
sink()

data = list(y = df2[,5:6,], nsite=dim(df2)[1], nsurv=nsurv[,3:5], nyr=nyr, area=area, narea=narea,
            herb = df2[,4,], site=site)
#Specify initial values
zinit <- df2[,5:6,]
zinit[zinit == 9999] <- NA_real_
inits <- function() list(z = apply(zinit,c(1,3), function(x) max(x, na.rm = TRUE)),
                         p = matrix(runif(12, 0, 1), 4, 3),
                         alpha0 = rnorm(4, 0, 2.5),
                         alpha1 = rnorm(1, 0, 2.5),
                         beta0 = rnorm(4, 0, 2.5),
                         beta1 = rnorm(1, 0, 2.5),
                         delta0 = rnorm(4, 0, 2.5),
                         delta1 = rnorm(1, 0, 2.5))

set.seed(10302025)
#Run model65
out <- jagsUI::jags(data = data, inits = inits, parameters.to.save = params, model.file = model.file, 
                    n.chains = n.chains, n.iter = n.iter, n.burnin = n.burnin, n.thin = n.thin,
                    modules = c("glm","mix"))

## Diagnostic checks.----
traceplot(out)
table(ifelse(unlist(out$Rhat) >= 1.1, "warning","good to go"))
acf(out$sims.list$gamma[,1,2:3])

## Write results to file.----
save(out, file="Results/DynamicOccup_GroundSquirrel_HerbJune2026.RData")


############# HERB-3yr output ##################

## Load results file.----
# load("Results/DynamicOccup_GroundSquirrel_HerbJune2026.RData")

## Detection by study area plot.----
p <- as.data.frame(round(out$mean$p,2)) %>%
  rename("2012" = V1, "2017" = V2, "2022" = V3) %>%
  mutate(Area = c("Coulee","Odessa","Potholes","Wenatchee")) %>%
  pivot_longer(cols = c("2012","2017","2022"), values_to = "Detection Probability", names_to = "Year")

pq2.5 <- as.data.frame(round(out$q2.5$p,2)) %>%
  rename("2012" = V1, "2017" = V2, "2022" = V3) %>%
  mutate(Area = c("Coulee","Odessa","Potholes","Wenatchee")) %>%
  pivot_longer(cols = c("2012","2017","2022"), values_to = "Q2.5", names_to = "Year")

pq97.5 <- as.data.frame(round(out$q97.5$p,2)) %>%
  rename("2012" = V1, "2017" = V2, "2022" = V3) %>%
  mutate(Area = c("Coulee","Odessa","Potholes","Wenatchee")) %>%
  pivot_longer(cols = c("2012","2017","2022"), values_to = "Q97.5", names_to = "Year")

plotp <- merge(p, pq2.5,) %>%
  merge(., pq97.5)

p1 <- ggplot(plotp) + 
  geom_errorbar(aes(x = Year, ymin = Q2.5, ymax = Q97.5), width = 0.2, linewidth = 0.3) +
  geom_point(aes(y = `Detection Probability`, x = Year, shape = Year, fill = Area), cex = 3.5) +
  scale_shape_manual(values = c(22,23,24), breaks = c("2012","2017","2022")) +
  scale_fill_manual(values = c("#2f3e46","#84a98c","#e9d8a6","#bc6c25"), breaks = c("Coulee","Odessa","Potholes","Wenatchee")) +
  ylim(0, 1) +
  theme_bw() +
  theme(legend.position = "none", axis.text.y = element_text(size = 14),
        axis.title.y = element_text(size = 14), axis.text.x = element_blank(), 
        axis.title.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text = element_text(size = 15),
        strip.background = element_blank()) +
  facet_grid(. ~ Area)

## Occupancy by study area plot.----
meanpsi <- cbind(as.data.frame(out$mean$meanpsi),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q2.5psi <- cbind(as.data.frame(out$q2.5$meanpsi),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q97.5psi <- cbind(as.data.frame(out$q97.5$meanpsi),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
names(meanpsi) <- names(q2.5psi) <- names(q97.5psi) <- c("2012","2017","2022","Area")
plotpsi <- meanpsi %>%
  pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "Occupancy Probability") %>%
  left_join((q2.5psi %>%
  pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q2.5"))) %>%
  left_join((q97.5psi %>%
               pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q97.5")))

o1 <- ggplot(plotpsi) + 
  geom_ribbon(aes(x = Year, ymin = q2.5, ymax = q97.5, group = Area), fill = "lightgrey", alpha = 0.5) +
  geom_line(aes(y = `Occupancy Probability`, x = Year, group = Area)) +
  geom_point(aes(y = `Occupancy Probability`, x = Year, fill = Area, group = Area, shape = Year), cex = 3.5) +
  scale_shape_manual(values = c(22,23,24), breaks = c("2012","2017","2022")) +
  scale_fill_manual(values = c("#2f3e46","#84a98c","#e9d8a6","#bc6c25"), breaks = c("Coulee","Odessa","Potholes","Wenatchee")) +
  facet_grid(. ~ Area) +
  theme_bw() +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 14), 
        strip.text.x = element_blank(), legend.position = "none",
        strip.background = element_blank())

## Write combined detection and occupancy figure to file.----
png(filename="Figures/MultipanelDetOccProbs_GSquirrel.png", width = 12, height = 10, units = "in", res = 300)
plot_grid(p1,o1, align = "v", ncol = 1, labels = c("A","B"))
dev.off()

## Colonization by study area plot.----
meangam <- cbind(as.data.frame(out$mean$meangam),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q2.5gam <- cbind(as.data.frame(out$q2.5$meangam),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q97.5gam <- cbind(as.data.frame(out$q97.5$meangam),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
names(meangam) <- names(q2.5gam) <- names(q97.5gam) <- c("2012","2017","2022","Area")
plotgam <- meangam %>%
  pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "Colonization Probability") %>%
  left_join((q2.5gam %>%
               pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q2.5"))) %>%
  left_join((q97.5gam %>%
               pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q97.5")))

g1 <- ggplot(plotgam) + 
  geom_errorbar(aes(x = Year, ymin = q2.5, ymax = q97.5, group = Area), width = 0.2, linewidth = 0.3) +
  geom_point(aes(y = `Colonization Probability`, x = Year, fill = Area, group = Area, shape = Year), cex = 3) +
  scale_shape_manual(values = c(22,23,24), breaks = c("2012","2017","2022")) +
  scale_fill_manual(values = c("#2f3e46","#84a98c","#e9d8a6","#bc6c25"), breaks = c("Coulee","Odessa","Potholes","Wenatchee")) +
  facet_grid(. ~ Area) +
  ylim(0, 1) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14), axis.title.y = element_text(size = 14),
        axis.text.x = element_blank(), axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text.x = element_text(size = 15), legend.position = "none",
        strip.background = element_blank())
#warning of missing data is fine - first time steps don't have colonization probs

## Extinction by study area plot.----
meaneps <- cbind(as.data.frame(out$mean$meaneps),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q2.5eps <- cbind(as.data.frame(out$q2.5$meaneps),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
q97.5eps <- cbind(as.data.frame(out$q97.5$meaneps),as.data.frame(c("Coulee","Odessa","Potholes","Wenatchee")))
names(meaneps) <- names(q2.5eps) <- names(q97.5eps) <- c("2012","2017","2022","Area")
ploteps <- meaneps %>%
  pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "Extinction Probability") %>%
  left_join((q2.5eps %>%
               pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q2.5"))) %>%
  left_join((q97.5eps %>%
               pivot_longer(cols = c("2012","2017","2022"), names_to = "Year", values_to = "q97.5")))

e1 <- ggplot(ploteps) + 
  geom_errorbar(aes(x = Year, ymin = q2.5, ymax = q97.5, group = Area), width = 0.2, linewidth = 0.3) +
  geom_point(aes(y = `Extinction Probability`, x = Year, fill = Area, group = Area, shape = Year), cex = 3.5) +
  scale_shape_manual(values = c(22,23,24), breaks = c("2012","2017","2022")) +
  scale_fill_manual(values = c("#2f3e46","#84a98c","#e9d8a6","#bc6c25"), breaks = c("Coulee","Odessa","Potholes","Wenatchee")) +
  ylim(0,1) +
  facet_grid(. ~ Area) +
  theme_bw() +
  theme(axis.text = element_text(size = 14), axis.title = element_text(size = 14), 
        strip.text.x = element_blank(), legend.position = "none",
        strip.background = element_blank())
#warning of missing data is fine - first time steps don't have extinction probs

## Write combined colonization and extinction figure to file.----
png(filename="Figures/MultipanelColExtProbs_GSquirrel.png", width = 12, height = 10, units = "in", res = 300)
plot_grid(g1,e1, align = "v", ncol = 1, labels = c("A","B"))
dev.off()

## Histogram of r by study areas.----
meangr <- as.data.frame(cbind(rep(c(rep("Coulee",times=site[1]),rep("Odessa",times=site[2]),rep("Potholes",times=site[3]),rep("Wenatchee",times=site[4])), times=2),
                rep(c(1:site[1],1:site[2],1:site[3],1:site[4]),times = 2),
                c(rep("2012-2017", times=199),rep("2017-2022", times=199)),
                c(out$mean$growthr[,2],out$mean$growthr[,3])))
names(meangr) <- c("Area","Site","Year","r")
meangr$r <- round(as.numeric(meangr$r), 2)

r1 <- ggplot(meangr, aes(x = r)) +
  geom_histogram(binwidth = 0.05) +
  facet_grid(Year ~ Area) +
  theme_bw() +
  theme(strip.background = element_blank(),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        strip.text = element_text(size = 15)) +
  xlab("Growth rate (r)") +
  geom_vline(xintercept = 1, colour = "red", linetype = 2)

## Write growth rate figure to file.----
png(filename="Figures/PopulationGrowthRates_GSquirrel.png", width = 12, height = 10, units = "in", res = 300)
r1
dev.off()

## Calculate the proportion of samples of the model’s posterior distribution that have the same sign (- or +) as the estimated mean (probability of direction, pd).----
sum(ifelse(out$sims.list$alpha1 < 0, 1, 0))/length(out$sims.list$alpha1)
sum(ifelse(out$sims.list$beta1 < 0, 1, 0))/length(out$sims.list$beta1)
sum(ifelse(out$sims.list$delta1 < 0, 1, 0))/length(out$sims.list$delta1)