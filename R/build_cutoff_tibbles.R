##' Define cutoff values for defining regimes for non-human model fit and human model fit
#'
#' @title build_cutoff_tibbles

#' @param fitting_focus
#' @return tibble of values
#' @author Morgan Kain
#' @export

build_cutoff_tibbles <- function(fitting_focus) {

##  lwr -- range for what seroprevalence value defines "low" seroprevalence values
##  mid -- range for what seroprevalence value defines "middle" seroprevalence values
##  upr -- range for what seroprevalence value defines "upper" seroprevalence values
##  lwr_dl -- density cutoff for portion of cdf in "lwr" (see above) for defining low epi prediction regime (see inside function)
##  lwr_dh -- density cutoff for portion of cdf in "lwr" (see above) for defining high epi prediction regime (see inside function)
##  mid_d -- density cutoff for portion of cdf in "mid" (see above) for defining prediction regimes (see inside function)
##  upr_d -- density cutoff for portion of cdf in "upr" (see above) for defining prediction regimes (see inside function)
##  lwr_rl -- similar to argument above but for pixel rank and not raw density within given seroprevalence range
##  lwr_rh -- similar to argument above but for pixel rank and not raw density within given seroprevalence range
##  mid_r -- similar to argument above but for pixel rank and not raw density within given seroprevalence range
##  upr_r -- similar to argument above but for pixel rank and not raw density within given seroprevalence range
##  high_cert_cutoff -- proportion of bootstraps in the same cluster above which the prediction is considered high certainty
##  mid_cert_cutoff -- proportion of bootstraps in the same cluster above which the prediction is considered mid certainty
##  low_cert_cutoff -- proportion of bootstraps in the same cluster below which the prediction is considered high UNcertainty

if (fitting_focus == "non-human") {

tibble(
    lwr    = c(0, 0.10) |> list()
  , mid    = c(0.15, 0.35) |> list()
  , upr    = c(0.40, 1) |> list()
  , lwr_dl = 0.50   ## minimum density lwr for low mean epidemic
  , lwr_dh = 0.30   ## minimum density lwr for high mean epidemic
  , mid_d  = 0.25   ## minimum density mid for endemic
  , upr_d  = 0.05   ## minimum density upr for high mean epidemic
  , lwr_rl = 0.90   ## top 1-X for lwr for low mean epidemic
  , lwr_rh = 0.70   ## top 1-X for lwr for high mean epidemic
  , mid_r  = 0.90   ## top 1-X for mid for endemic
  , upr_r  = 0.80   ## top 1-X for upr for high mean epidemic
  , high_cert_cutoff = 0.80
  , mid_cert_cutoff  = 0.65
  , low_cert_cutoff  = 0.50
)

} else if (fitting_focus == "Human") {

tibble(
    lwr    = c(0, 0.03) |> list()
  , mid    = c(0.18, 0.35) |> list()
  , upr    = c(0.50, 1) |> list()
  , lwr_dl = 0.50   ## minimum density lwr for low mean
  , lwr_dh = 0.30   ## minimum density lwr for high mean
  , mid_d  = 0.25   ## minimum density mid for endemic
  , upr_d  = 0.10   ## minimum density upr for high mean
  , lwr_rl = 0.90   ## top 1-X for lwr for low mean epidemic
  , lwr_rh = 0.70   ## top 1-X for lwr for high mean epidemic
  , mid_r  = 0.90   ## top 1-X for mid for endemic
  , upr_r  = 0.80   ## top 1-X for upr for high mean epidemic
  , high_cert_cutoff = 0.80
  , mid_cert_cutoff  = 0.65
  , low_cert_cutoff  = 0.50
)

} else {
    stop("Choose Human or non-human for fitting_focus")
}

}
