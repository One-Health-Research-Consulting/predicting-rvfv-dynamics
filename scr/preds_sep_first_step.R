#####
## Do the first step of getting the full-Africa predictions by making the predictions from the model
## Step outside of targets then step back into targets if mirai being a real hassle
#####

source("packages.R")
library(parallel)
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)

nco <- 15

predict_model_all_A <- function(fitted_model_tib, predict_data, chunkid, outpath, overwrite) {
  
  ## Set filenames
  save_filename <- paste(
    outpath
    , "boot_"
    , fitted_model_tib$bootid[1]
    , "_chunk_"
    , chunkid
    , ".parquet"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  ## Add in irrelevant id cols if missing to "master" data
  if ("block_id" %notin% names(predict_data)) { predict_data  %<>% mutate(block_id = NA) }
  if ("lon" %notin% names(predict_data)) { predict_data  %<>% mutate(lon = NA) }
  if ("lat" %notin% names(predict_data)) { predict_data  %<>% mutate(lat = NA) }
  
  all_preds <- purrr::map(1:nrow(fitted_model_tib), .f = function(j) {
    
    ## Read in this model fit
    modfit        <- readRDS(fitted_model_tib$mod_path[j])
    modd          <- modfit$full_fitted_workflow[[1]]
    quantile.t    <- modfit$quantile
    quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
    
    ## Prepare to predict on the new data with the model recipe extracted from the 
    ## full model fitted workflow
    rec_prep <- extract_recipe(modd) 
    x_new    <- bake(rec_prep, new_data = predict_data)
    eng      <- extract_fit_engine(modd)  ## Get the ranger engine
    pred_q   <- predict(eng, data = x_new, type = "quantiles", quantiles = quantile.t, num.threads = 1) ## Call ranger directly for quantiles
    
    cleanedvals <- tibble(
      bootid     = fitted_model_tib$bootid[1]
      , Prediction = pred_q$predictions[, 1]
    ) %>% bind_cols(predict_data %>% dplyr::select(point_id, index, Species_weight), .) %>%
      group_by(index) %>%
      mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
      group_by(index) %>%
      dplyr::slice(1) %>%
      ungroup() %>%
      dplyr::select(Prediction_S) %>%
      rename(!!quantile_name := Prediction_S)
    
    cleanedvals
    
  })
  
  all_preds %<>% bind_cols()
  
  all_preds %<>% 
    mutate(bootid = fitted_model_tib$bootid[1], .before = 1) %>%
    bind_cols(predict_data %>% group_by(index) %>% dplyr::slice(1) %>% ungroup() %>% dplyr::select(point_id, index), .)
  
  write_parquet(all_preds, save_filename, compression = "gzip", compression_level = 5)
  
  return(save_filename)
  
}
run_one_cross       <- function(k, subb, xy_chunked, preds_with_fits_boot_adj) {
  
  i <- subb$chunksval[[k]]
  j <- subb$bootsval[[k]]
  
  xy_row   <- xy_chunked[i, ]$chunk[[1]]
  boot_row <- preds_with_fits_boot_adj[j, ]$fitted_models[[1]]
  
  predict_model_all_A(
    fitted_model_tib = boot_row
    , predict_data     = xy_row
    , chunkid          = subb$chunksval[[k]]
    , outpath          = "outputs/predictions_raw/"
    , overwrite        = FALSE
  )
  
}

preds_with_fits_boot_adj <- readRDS("outputs/pieces_for_serial/preds_with_fits_boot_adj.Rds")
Africa_covariate_set     <- readRDS("outputs/pieces_for_serial/Africa_covariate_set.Rds")
model_data_updated       <- readRDS("outputs/pieces_for_serial/model_data_updated.Rds")

xy_chunked <- tibble(
  chunk = Africa_covariate_set %>%
    # filter(lat <= -22, lon <= 40) %>%
    mutate(Species = factor(Species, levels = levels(model_data_updated$Species))) %>%
    mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
    mutate(y = NA, .after = index) %>%
    ## irrelevant because this is just an index column and it means nothing for out of sample predictions
    mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>% 
    split_tibble(., "chunk_up") %>% unname())

fullset <- expand.grid(
  chunksval = seq(nrow(xy_chunked))
, bootsval  = seq(nrow(preds_with_fits_boot_adj))
) %>% mutate(index = seq(n()), chunk_up = floor(index / nco) + 1, .after = index) %>% 
  split_tibble(., "chunk_up") %>% unname()

allret <- lapply(seq_along(fullset), function(smallset) {
  
  subb <- fullset[[smallset]]
  print(subb)
  checktime <- system.time({
    ttt <- mclapply(
        X                        = seq_len(nrow(subb))
      , FUN                      = run_one_cross
      , subb                     = subb
      , xy_chunked               = xy_chunked
      , preds_with_fits_boot_adj = preds_with_fits_boot_adj
      , mc.cores                 = nco
    )
  })
  print(checktime)
  ttt
  
})
