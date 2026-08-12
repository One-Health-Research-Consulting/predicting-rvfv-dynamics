## Load into build_cdf_pdf.R with w/e fit, can find a reasonable example wherever

tar_load(prepared_predictions_evaluation)
tar_load(fitting_scale)

preds             = prepared_predictions_evaluation[2, ]
fitting_scale     = fitting_scale
uni_point_id_name = "raw_id_new"
debugging         = FALSE

smooth_zeros      = preds$smooth_zeros
smoothness_adjust = preds$smoothness_adjust
sero_at_zero      = preds$sero_at_zero
second_sero       = preds$second_sero
start_k           = preds$start_k

preds             = preds %>% dplyr::select(chunk)

## Range on the logit scale over which to predict quantiles
new_preds  <- c(sero_at_zero, seq(second_sero, 0.999, by = 0.001)) %>% qlogis()

this_chunk <- preds$chunk[[1]]

## First part of subsetting down to the specific predictions for fitting cdf
preds.t <- this_chunk %>% 
  filter(Method == "rf") %>%
  group_by(Method, Quantile) %>% 
  mutate(Quantile = sapply(Quantile, FUN = function(x){
    a <- strsplit(x, split = "")[[1]]
    a[c(-1, -length(a))] %>% paste(., collapse = "") 
  }) %>% as.numeric()) %>% 
  ungroup(Quantile)

uni_point_id <- unique(preds.t %>% pull(get(uni_point_id_name)))  

## set preds = prepared_predictions_evaluation[1, ]
## Use 
## i = 193
## i = 73
## i = 133

i = i + 1
uni_point_id
{
dat_to_fit <- preds.t %>% 
  filter(!!sym(uni_point_id_name) == uni_point_id[i]) %>%
  ungroup() %>%
  dplyr::select(Method, Quantile, Prediction) %>%
  mutate(Quantile = Quantile / 100) %>%
  rename(x = Prediction, y = Quantile) %>%
  mutate(x = ifelse(is.infinite(x), min(x[!is.infinite(x)]), x))

#dat_to_fit[7:15, ]$x <- dat_to_fit[7:15, ]$x + c(0.00, 0.00, -0.025, -0.025, 0.0, 0.5, 0.5, 0.5, 0.5)
dat_to_fit.raw <- dat_to_fit

if (fitting_scale == "prob") {
  if (smooth_zeros) {
    dat_to_fit %<>% arrange(desc(y))
    ## Invent some "sensible" spacing for the lower tail for fitting the CDF on the logit scale
    for (z in 3:nrow(dat_to_fit)) {
      if (dat_to_fit[z, ]$x == 0) {
        if (dat_to_fit[z - 2, ]$x > dat_to_fit[z - 1, ]$x) {
          dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 1, ]$x / dat_to_fit[z - 2, ]$x) / smoothness_adjust)
        } else {
          dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 2, ]$x / dat_to_fit[z - 1, ]$x) / smoothness_adjust)
        }
      }
    }
  } else {
    dat_to_fit[dat_to_fit$x == 0, ]$x <- 0.0001
  }
  
  ## And deal with the upper tail as well
  dat_to_fit[dat_to_fit$x >= 1, ]$x <- 0.99999
  dat_to_fit %<>% arrange(y) %>% mutate(x = qlogis(x))
}

no_fit  <- TRUE
while(no_fit) {
  try_fit <- try({
    scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit)
  }, silent = T)
  while (class(try_fit)[1] == "try-error") {
    start_k <- start_k - 1
    try_fit <- try({
      scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit)
    }, silent = T)
    ## Fitting failure
    if (start_k == 0) {no_fit <- FALSE; try_fit <- NA}
  }
  no_fit <- FALSE
}

unc <- try_fit

fv.all  <- predict(unc, data.frame(x = new_preds), se.fit = TRUE)
fv.u    <- fv.all$fit
fv.l    <- fv.all$fit - (fv.all$se.fit * 1.92)
fv.up   <- fv.all$fit + (fv.all$se.fit * 1.92)

predvec    <- new_preds %>% plogis()
predvec[1] <- 0
cdfvec     <- fv.u  %>% plogis()
cdf_l      <- fv.l %>% plogis()
cdf_u      <- fv.up %>% plogis()

## Get the cdf on natural, natural scale
newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = predvec
  , cdf         = cdfvec
  , lwr         = cdf_l
  , upr         = cdf_u
) %>% rename(!!uni_point_id_name := point_id) %>%
  ## pdf by differences
  mutate(
    lp  = lag(cdf, 1)
    , pdf = cdf - lp
    , pdf = ifelse(is.na(pdf), cdf, pdf)
  ) %>% dplyr::select(-lp)

gg.p <- newDF %>% {
  ggplot(., aes(Prediction, cdf)) + 
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.3) +
    geom_line() +
    geom_point(data = dat_to_fit.raw, aes(x, y)) +
    scale_colour_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    xlab("Seroprevalence") +
    ylab("CDF")
}

i
}
gg.p

newDF.31          <- newDF
dat_to_fit.raw.31 <- dat_to_fit.raw

newDF.42          <- newDF
dat_to_fit.raw.42 <- dat_to_fit.raw

newDF.94          <- newDF
dat_to_fit.raw.94 <- dat_to_fit.raw

newDF.f <- rbind(
  newDF.94 %>% mutate(i = "Example 1
Endemic-Like")
, newDF.31 %>% mutate(i = "Example 2
Epidemic-Like, Low Seroprevalence Mean")
, newDF.42 %>% mutate(i = "Example 3
Epidemic-Like, High Seroprevalence Mean"))

dat_to_fit.raw.f <- rbind(
    dat_to_fit.raw.94 %>% mutate(i = "Example 1
Endemic-Like")
  , dat_to_fit.raw.31 %>% mutate(i = "Example 2
Epidemic-Like, Low Seroprevalence Mean")
  , dat_to_fit.raw.42 %>% mutate(i = "Example 3
Epidemic-Like, High Seroprevalence Mean"))

### S6

for_rects <- newDF.f %>% mutate(Prediction = round(Prediction, 3)) %>% 
  filter(Prediction %in% c(0, 0.05)) %>% dplyr::select(i, Prediction, cdf) %>%
  mutate(xx = rep(c("lwrx", "uprx"), 3)) %>%
  mutate(yy = rep(c("lwry", "upry"), 3)) %>%
  pivot_wider(names_from = xx, values_from = Prediction) %>%
  pivot_wider(names_from = yy, values_from = cdf) %>%
  mutate(ww = rep(c("lwr", "upr"), 3))

for_rects %<>% filter(ww == "lwr") %>% 
  dplyr::select(-contains("upr"), -ww) %>%
  left_join(for_rects %>% filter(ww == "upr") %>% dplyr::select(-contains("lwr"), -ww))

for_rects2 <- newDF.f %>% mutate(Prediction = round(Prediction, 3)) %>% 
  filter(Prediction %in% c(0.15, 0.35)) %>% dplyr::select(i, Prediction, cdf) %>%
  mutate(xx = rep(c("lwrx", "uprx"), 3)) %>%
  mutate(yy = rep(c("lwry", "upry"), 3)) %>%
  pivot_wider(names_from = xx, values_from = Prediction) %>%
  pivot_wider(names_from = yy, values_from = cdf) %>%
  mutate(ww = rep(c("lwr", "upr"), 3))

for_rects2 %<>% filter(ww == "lwr") %>% 
  dplyr::select(-contains("upr"), -ww) %>%
  left_join(for_rects2 %>% filter(ww == "upr") %>% dplyr::select(-contains("lwr"), -ww))

for_rects3 <- newDF.f %>% mutate(Prediction = round(Prediction, 3)) %>% 
  filter(Prediction %in% c(0.50, 0.999)) %>% dplyr::select(i, Prediction, cdf) %>%
  mutate(xx = rep(c("lwrx", "uprx"), 3)) %>%
  mutate(yy = rep(c("lwry", "upry"), 3)) %>%
  pivot_wider(names_from = xx, values_from = Prediction) %>%
  pivot_wider(names_from = yy, values_from = cdf) %>%
  mutate(ww = rep(c("lwr", "upr"), 3))

for_rects3 %<>% filter(ww == "lwr") %>% 
  dplyr::select(-contains("upr"), -ww) %>%
  left_join(for_rects3 %>% filter(ww == "upr") %>% dplyr::select(-contains("lwr"), -ww))

newDF.f %>% {
  ggplot(., aes(Prediction, cdf)) + 
    geom_ribbon(aes(ymin = lwr, ymax = upr, fill = i), alpha = 0.3) +
    geom_line(aes(colour = i)) +
    geom_point(data = dat_to_fit.raw.f, aes(x, y, colour = i)) +
#    scale_colour_brewer(palette = "Dark2", name = "Example") +
#    scale_fill_brewer(palette = "Dark2", name = "Example") +
    scale_colour_manual(values = c(
      '#46ef83', '#c04dbd', '#bf111c'
    ), name = "Example") +
    scale_fill_manual(values = c(
      '#46ef83', '#c04dbd', '#bf111c'
    ), name = "Example") +
    xlab("Seroprevalence") +
    ylab("CDF") +
    geom_rect(
      data = for_rects %>% mutate(Prediction = NA, cdf = NA)
    , aes(xmin = lwrx, xmax = uprx, ymin = 0, ymax = upry, fill = i)
    , alpha = 0.1
    ) +
    geom_rect(
      data = for_rects2 %>% mutate(Prediction = NA, cdf = NA)
      , aes(xmin = lwrx, xmax = uprx, ymin = lwry, ymax = upry, fill = i)
      , alpha = 0.1
    ) +
    geom_rect(
      data = for_rects3 %>% mutate(Prediction = NA, cdf = NA)
      , aes(xmin = lwrx, xmax = uprx, ymin = lwry, ymax = upry, fill = i)
      , alpha = 0.1
    ) +
    facet_wrap(~i) +
    theme(
      strip.text.x = element_text(size = 10)
    , axis.text.x = element_text(size = 10)
    , axis.text.y = element_text(size = 10))
}

newDF.f %>% {
  ggplot(., aes(Prediction, cdf)) + 
    geom_ribbon(aes(ymin = lwr, ymax = upr, fill = i), alpha = 0.3) +
    geom_line(aes(colour = i)) +
    geom_point(data = dat_to_fit.raw.f, aes(x, y, colour = i)) +
    #    scale_colour_brewer(palette = "Dark2", name = "Example") +
    #    scale_fill_brewer(palette = "Dark2", name = "Example") +
    scale_colour_manual(values = c(
      '#46ef83', '#c04dbd', '#bf111c'
    ), name = "Example") +
    scale_fill_manual(values = c(
      '#46ef83', '#c04dbd', '#bf111c'
    ), name = "Example") +
    xlab("Seroprevalence") +
    ylab("CDF") +
    theme(
      strip.text.x = element_text(size = 10)
      , axis.text.x = element_text(size = 10)
      , axis.text.y = element_text(size = 10)
      , legend.key.size = unit(1, "cm"))
}
