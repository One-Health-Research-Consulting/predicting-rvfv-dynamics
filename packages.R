######################## LOAD R PACKAGES #######################################

################################################################################
#
#' R packages needed to run any/most {targets} workflows
#
################################################################################

library(targets)
library(tarchetypes)
library(tidyverse)
library(magrittr)
library(here)
library(knitr)
library(rmarkdown)

################################################################################
#
#' Additional R packages needed to run your specific workflow
#'
#' * Delete or hash out lines of code for R packages not needed in your workflow
#' * Insert code here to load additional R packages that your workflow requires
#
################################################################################

library(sf)
library(geosphere)
library(gridExtra)
library(quantreg)
library(tidymodels)
library(gbm)
library(ranger)
library(lightgbm)
library(finetune)
library(bonsai)
library(xgboost)
library(rlang)
library(future)
library(qs)
library(crew)
library(mgcv)
library(fields)
library(mvtnorm)
library(recipes)
library(MASS)
library(arrow)
library(FNN)
library(countrycode)
library(dynamicTreeCut)
library(scam)
library(crosstalk)
library(plotly)
library(leaflet)
library(htmltools)
library(htmlwidgets)
library(h3jsr)
library(RANN)
library(matrixStats)
library(spdep)
library(jsonlite)
library(terra)
library(scales)
library(sobol)
