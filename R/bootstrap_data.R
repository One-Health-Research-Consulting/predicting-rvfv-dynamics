#' Bootstrap the data for refitting for quantification of uncertainty
#'
#' @title bootstrap_data

#' @param dat training data with fold ids
#' @param num_boot number of bootstraps
#' @return tibble of bootstrapped data
#' @author Morgan Kain
#' @export 

bootstrap_data <- function(dat, num_boot) {
  
  all_folds <- purrr::map(0:num_boot, .f = function(i) {
    
    if (i > 0) {
      tdat    <- dat[sample(x = seq(nrow(dat)), size = nrow(dat), replace = TRUE), ] %>% arrange(raw_id)
    } else{
      tdat    <- dat
    }
    
    foldids <- unique(tdat$fold_id)
    
    tdat.f  <- purrr::map(1:n_distinct(tdat$fold_id), .f = function(z) {
      tibble::tibble(
        fold_id    = foldids[z]
      , analysis   = which(tdat$fold_id != foldids[z]) %>% list()
      , assessment = which(tdat$fold_id == foldids[z]) %>% list()
      )
    }) %>% bind_rows() %>% arrange(fold_id)
    
     tibble(
       bootid      = i
     , folded_data = as_manual_rset(tdat.f$analysis, tdat.f$assessment, data = tdat, ids = tdat.f$fold_id) %>% list()
     , raw_ids     = tdat$raw_id %>% list()
     )
     
  }) %>% bind_rows()

}
