#' Resort predictions by index for making CDFs and saving full CDF as parquet matrices
#'
#'
#' @title organize_for_CDFs

#' @param all_preds 
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

organize_for_CDFs <- function(all_preds, chunklength) {
  
  raw_files_list.adj <- all_preds %>% ungroup() %>% split_tibble(., "chunkid")
  
  for_cdf_by_index <- purrr::map(1:length(raw_files_list.adj), .f = function(z) {
    
    testchunk <- raw_files_list.adj[[z]]
    
    index_reorg <- purrr::map(1:nrow(testchunk), .f = function(x) {
      testchunk[x, ]$fpath %>% read_parquet()
    }) %>% bind_rows() 
    
    index_reorg 
    
  }) %>% bind_rows()
  
  for_cdf_by_index %<>%
    mutate(chunk_up = floor(index / chunklength) + 1, raw_id = 1, .after = index) %>% 
    split_tibble(., "chunk_up")
  
  return(
    list(
      by_index   = for_cdf_by_index
    , cdf_params = raw_files_list.adj[[1]] %>% dplyr::select(bootid, cdf_params)
    )
  )
  
}
