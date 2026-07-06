# Washington Ground Squirrel Population Trend Analysis

## Publication
Watson, J.W., Hayes, G.E., Amburgey, S.M., and Keren, I.N. In review. Washington ground squirrel (<i>Urocitellus washingtoni</i>) population trend analysis in a landscape impacted by agriculture. Journal of Wildlife Management. [DOI link inserted when available]

## Repository Table of Contents
* Scripts
  * <i>WashingtonGroundSquirrels_MultiseasonOccupancy_2012.2017.2022.R</i> - R script for pulling in data, preparing, and running model in jags 
* Models
  * <i>TraditionalOccupancy_GroundSq_Herb.txt</i> - jags model code
* Data
  * <i>WAGS_input_2012.2017.2022_final.csv</i> - data file with detections by study area, site, survey, and year. 3-yr summed herbaceous foliar cover at each site for each year also included.
* Figures - all manuscript figures generated from code in Scripts
* Results - jags output not included but can be run from R code in Scripts

## Package Versions
All code run R Version 4.5.2 and on a PC    
tidyverse 2.0.0    
ggplot2 4.0.1    
cowplot 1.2.0    
jagsUI 1.6.3    
abind 1.4.8
