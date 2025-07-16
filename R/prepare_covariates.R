#' Prepare map covariates
#'
#'
#' @title prepar_covariates

#' @param source_names names of data files (all .parquet)
#'
#' @return Tibble of all covariates
#' @author Morgan Kain
#' @export

prepare_covariates <- function(source_names) {
 
  all_dat <- sapply(source_names, FUN = function(x) {
    
    tf  <- read_parquet(x) %>% mutate(x = round(x, 2), y = round(y, 2))
    ntf <- names(tf)
     
    ## Rather messy way of bringing in the data, could clean up
    if ("value" %in% ntf) {
      tf %>% dplyr::select(-value) %>% rename(landcover = name)
    } else if ("elevation" %in% ntf) {
      tf 
    } else if (("name" %in% ntf) & !("value" %in% ntf)) {
      tf %>% pivot_wider(c(x, y), names_from = name, values_from = contains("_"))
    } else {
      tf
    }
    
  })
  
  ## ndvi coords are a bit off from other coords. Need to resolve the issue at the source, but
   ## for now can work around it to proceed with REMIT workflow by finding nearest neighbor points 
  all_dat.1 <- purrr::reduce(all_dat[-grep("ndvi", names(all_dat))], full_join, by = c("x", "y")) %>%
    filter(landcover != "water") %>% ungroup(x, y) %>%
    mutate(index = seq(n()), .before = 1)
  
  all_dat.2 <- all_dat[grep("ndvi", names(all_dat))][[1]] %>% ungroup(x, y)
  
  ## Join with nearest neighbor. NOTE: see note above about resolving these lat lon issues at the
   ## source in the open rvf cast project
  coords1  <- as.matrix(all_dat.1[, c("x", "y")])
  coords2  <- as.matrix(all_dat.2[, c("x", "y")])
  nn_index <- get.knnx(coords2, coords1, k = 1)$nn.index[,1]
  
  all_dat.3 <- cbind(
    all_dat.1
  , all_dat.2[nn_index, ] %>% dplyr::select(-x, -y)
  )
  
  ## Impute na values for individual layers. 
   ## NOTE: For now doing the extremely simplistic thing of filling in NA values
   ## with the value at the nearest neighbor
  varnames <- names(all_dat.3)
  for (i in seq_along(varnames)) {
    tneeds  <- all_dat.3 %>% filter(is.na(get(varnames[i]))) %>% 
      dplyr::select(index, x, y, varnames[i])
    
    if (nrow(tneeds) > 0) {
      
      notna      <- all_dat.3 %>% filter(!is.na(get(varnames[i]))) %>% 
        dplyr::select(index, x, y, varnames[i])
      coords1    <- as.matrix(notna[, c("x", "y")])
      coords2    <- as.matrix(tneeds[, c("x", "y")])
      nn_index   <- get.knnx(coords1, coords2, k = 1)$nn.index[,1]
      tneeds[, 3] <- notna %>% ungroup() %>% dplyr::slice(nn_index) %>% pull(varnames[i])
      
      all_dat.3[all_dat.3$index %in% tneeds$index, i] <- tneeds[, 3]
      
    }
    
  }
  
  sfunc <- function(x){scale(x)[, 1]}
  
  ## Scale continuous covariates
  all_dat.4 <- all_dat.3 %>%
    mutate(across(!c(index, x, y, soil_drainage, soil_texture, landcover), sfunc)) %>%
    mutate(landcover = as.factor(landcover))
  
  return(all_dat.4)
  
}

