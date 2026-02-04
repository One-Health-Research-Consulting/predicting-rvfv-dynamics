#' Split data into training and test data considering space
#'
#'
#' @title split_data_spatially

#' @param data full data to be split
#' @param outer_cell_size_km distance to define large spatial areas for chunking up data
#' @param target_prop desired proportion to be in the testing set (wont be prefect, but will be very close)
#' @param buffer_km gap between chunks
#' @param balance_vars variables to represent in approximate similar proportion in both training and testing
#' @param balance_tol tolerance for balance_vars
#' @param x_val name of x covariate (e.g., long / lon / longitude)
#' @param y_val name of y covariate (e.g., lat / latitude)
#' @param seed seed
#' @return Tibble containing training and test data
#' @author Morgan Kain
#' @export
#' 

split_data_spatially <- function(data, outer_cell_size_km, target_prop, buffer_km
                                , balance_vars, balance_tol, x_val, y_val, seed) {
  
  set.seed(seed)
  
  pts     <- to_sf_laea(data, x = x_val, y = y_val)
  ## Build a grid over the region
  grid    <- make_grid(pts, outer_cell_size_km)
  ## Assign points to the grid
  pts_blk <- assign_blocks(pts, grid)
  
  ## Figure out points per block
  block_counts <- pts_blk %>%
    st_drop_geometry() %>%
    count(block_id, name = "n") %>%
    filter(!is.na(block_id)) %>%
    arrange(desc(n))
  
  ## Determine blocks with points
  nonempty_grid <- grid %>% filter(block_id %in% block_counts$block_id)
  
  order_idx      <- farthest_first_order(nonempty_grid)
  ordered_blocks <- nonempty_grid[order_idx, , drop = FALSE]
  
  N           <- nrow(data)
  target_rows <- ceiling(target_prop * N)
  selected    <- integer(0)
  cum_rows    <- 0
  
  i <- 1
  while (cum_rows < target_rows && i <= nrow(ordered_blocks)) {
    bid      <- ordered_blocks$block_id[i]
    selected <- c(selected, bid)
    cum_rows <- pts_blk %>% st_drop_geometry() %>% 
      dplyr::filter(block_id %in% selected) %>% 
      nrow()
    i        <- i + 1
  }
  
  if (length(balance_vars)) {
    prop_diff <- function(df_full, df_sub, var) {
     
      p_full <- df_full %>% count(.data[[var]]) %>% mutate(p = n / sum(n))
      p_sub  <- df_sub  %>% count(.data[[var]]) %>% mutate(p = n / sum(n))
      q      <- dplyr::full_join(
        p_full %>% select(!!sym(var), p_full = p)
      , p_sub  %>% select(!!sym(var), p_sub  = p)
      , by = var
      ) %>%
        mutate(across(c(p_full, p_sub), ~replace_na(., 0))
               , diff = abs(p_full - p_sub))
      max(q$diff)
      
    }
    
    full_tbl   <- data
    test_tbl   <- pts_blk %>% st_drop_geometry() %>% dplyr::filter(block_id %in% selected)
    bal_report <- purrr::map_dbl(balance_vars, ~ prop_diff(full_tbl, test_tbl, .x))
    
    if (any(bal_report > balance_tol)) {
      
      message(sprintf(
        "Note: balance drift exceeded tolerance for %s (max drift = %.2f)",
        paste(balance_vars[which.max(bal_report)], collapse = ", "),
        max(bal_report)
      ))
      
    }
  }
  
  test_blocks <- grid %>% dplyr::filter(block_id %in% selected)
  test_union  <- sf::st_union(test_blocks)
  buf_m       <- buffer_km * 1000
  test_buffer <- sf::st_buffer(test_union, dist = buf_m)
  
  pts_tbl   <- pts_blk %>% mutate(row_id__ = dplyr::row_number())
  in_test   <- sf::st_intersects(pts_tbl, test_union, sparse = FALSE)[, 1]
  in_buffer <- sf::st_intersects(pts_tbl, test_buffer, sparse = FALSE)[, 1]
  
  outer_test_sf  <- pts_tbl %>% dplyr::filter(in_test)
  outer_train_sf <- pts_tbl %>% dplyr::filter(!in_test & !in_buffer)
  
  outer_test  <- outer_test_sf %>% 
    st_transform(4326) %>%
    mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
    st_drop_geometry() %>%
    select(-row_id__) %>%
    mutate(case_wt = frequency_weights(N), .before = 1) %>% 
    dplyr::select(-N)
  
  outer_train <- outer_train_sf %>% 
    st_transform(4326) %>%
    mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
    st_drop_geometry() %>%
    select(-row_id__) %>%
    mutate(case_wt = frequency_weights(N), .before = 1) %>% 
    dplyr::select(-N)
  
  list(
    outer_train        = outer_train
  , outer_test         = outer_test
  , blocks_sf          = grid
  , selected_block_ids = selected
  , buffer_km          = buffer_km
  , crs                = sf::st_crs(pts)
  )
  
}


#' Establish cross validation folds of training data for model tuning considering space
#'
#'
#' @title fold_data_spatially

#' @param outer_train training data to fold
#' @param n_folds number of cv folds
#' @param min_block_n number of spatial blocks. Works well equal to n_folds, haven't tested much if they differ
#' @param buffer_km gap between chunks
#' @param seed seed
#' @param cell_km_min lower bound on cell size (maybe 10 reasonable default)
#' @param cell_km_max upper bound on cell size (maybe 600 reasonable default)
#' @param max_iter how many times to adapt cell size (10 reasonable default)
#' @return Tibble of parsnip recipe and cv folds
#' @author Morgan Kain
#' @export

fold_data_spatially <- function(outer_train, n_folds, min_block_n, buffer_km, seed
                                , cell_km_min, cell_km_max, max_iter) {
  
  set.seed(seed)
  
  ## Stable row key for rset indices
  outer_train_keyed <- outer_train %>% dplyr::mutate(.row = dplyr::row_number())
  
  ## Project to LAEA
  train_sf          <- to_sf_laea(outer_train_keyed, x = "lon", y = "lat")
  
  ## Initial cell-size guess from bbox area
  bb          <- sf::st_bbox(train_sf)
  bb_p        <- sf::st_as_sfc(bb)
  area        <- sf::st_area(sf::st_transform(bb_p, laea_africa()))
  cell_side_m <- sqrt(as.numeric(area) / max(n_folds, 1L))
  cell_km     <- max(cell_km_min, min(cell_km_max, cell_side_m / 1000))
  
  ## Iterate until we get at least n_folds non-empty blocks (after merging)
  K             <- 0L
  grid_best     <- NULL
  assigned_best <- NULL
  
  for (iter in seq_len(max_iter)) {
    
    grid_try     <- make_grid(train_sf, cell_km)
    assigned_try <- assign_blocks(train_sf, grid_try) %>% dplyr::filter(!is.na(block_id))
    assigned_try <- merge_small_blocks(assigned_try, grid_try, min_block_n = min_block_n)
    
    K_try <- assigned_try %>%
      sf::st_drop_geometry() %>%
      dplyr::count(block_id, name = "n") %>%
      nrow()
    
    ## Keep the best so far
    if (K_try > K) {
      K             <- K_try
      grid_best     <- grid_try
      assigned_best <- assigned_try
    }
    
    if (K_try >= n_folds) {
      grid_best     <- grid_try
      assigned_best <- assigned_try
      break
    }
    
    ## If too few blocks shrink cell size (finer grid)
    cell_km <- max(cell_km_min, cell_km * 0.8)
    
  }
  
  if (K < n_folds) {
    msg <- sprintf(
      "Warning: could only realize %d non-empty blocks (post-merge) with min_block_n=%d after %d iters. Consider lowering min_block_n, increasing sample size, or allowing smaller cells.",
      K, min_block_n, max_iter
    )
    message(msg)
  }
  
  ## Use best assignment
  assigned1  <- assigned_best
  
  ## Surviving (post-merge) block ids
  blk_counts <- assigned1 %>% sf::st_drop_geometry() %>%
    dplyr::filter(!is.na(block_id)) %>%
    dplyr::count(block_id, name = "n")
  
  nonempty_blocks <- blk_counts$block_id
  grid1           <- grid_best %>% dplyr::filter(block_id %in% nonempty_blocks)
  
  ## If we have more blocks than desired, cluster to n_folds groups; otherwise keep 1:K
  if (nrow(grid1) > n_folds) {
    cents       <- sf::st_centroid(grid1) %>% sf::st_coordinates() %>% as.data.frame()
    set.seed(seed)
    km          <- stats::kmeans(cents, centers = n_folds, iter.max = 50)
    block_group <- tibble::tibble(block_id = grid1$block_id, fold_block = km$cluster)
  } else {
    block_group <- tibble::tibble(block_id = grid1$block_id, fold_block = seq_len(nrow(grid1)))
  }
  
  assigned2 <- assigned1 %>%
    sf::st_drop_geometry() %>%
    dplyr::left_join(block_group, by = "block_id")
  
  fold_ids <- sort(unique(assigned2$fold_block))
  buf_m    <- buffer_km * 1000
  
  folds_tbl_list       <- vector("list", length(fold_ids))
  analysis_idx_list    <- vector("list", length(fold_ids))
  assessment_idx_list  <- vector("list", length(fold_ids))
  
  for (i in seq_along(fold_ids)) {
    fid <- fold_ids[i]
    
    ## polygons for this fold (may be multiple blocks if clustered)
    fold_blocks <- grid1 %>%
      dplyr::filter(block_id %in% (block_group %>% dplyr::filter(fold_block == fid) %>% dplyr::pull(block_id)))
    fold_union  <- sf::st_union(fold_blocks) %>% sf::st_buffer(dist = 0)
    fold_buffer <- sf::st_buffer(fold_union, dist = buf_m)
    
    pts_sf    <- train_sf %>% dplyr::mutate(.row_id__ = dplyr::row_number())
    in_assess <- sf::st_intersects(pts_sf, fold_union,  sparse = FALSE)[, 1]
    in_buffer <- sf::st_intersects(pts_sf, fold_buffer, sparse = FALSE)[, 1]
    
    assess_sf <- pts_sf %>% dplyr::filter(in_assess)
    anal_sf   <- pts_sf %>% dplyr::filter(!in_assess & !in_buffer)
    
    assessment_idx_list[[i]] <- assess_sf$.row
    analysis_idx_list[[i]]   <- anal_sf$.row
    
    assess <- assess_sf %>% 
      sf::st_transform(4326) %>%
      dplyr::mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
      sf::st_drop_geometry() %>%
      dplyr::select(-.row, -.row_id__)
    
    analysis <- anal_sf %>% 
      sf::st_transform(4326) %>%
      dplyr::mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
      sf::st_drop_geometry() %>%
      dplyr::select(-.row, -.row_id__)
    
    folds_tbl_list[[i]] <- tibble::tibble(
      fold_id    = fid
    , analysis   = list(analysis)
    , assessment = list(assessment)
    )
  }
  
  folds_tbl <- dplyr::bind_rows(folds_tbl_list)
  
  ## Build rset from indices (exported constructors)
  rset <- as_manual_rset(analysis_idx_list, assessment_idx_list, data = outer_train_keyed)
  
  list(
    folds_tbl = folds_tbl
  , rset      = rset
  , blocks_sf = grid1
  , buffer_km = buffer_km
  , crs       = sf::st_crs(train_sf)
  )
}

## Above function but with less consideration for equal space and more consideration for sample size
fold_data_spatially_ss <- function(outer_train, n_folds, min_block_n, buffer_km, seed,
                                cell_km_min, cell_km_max, max_iter) {
  
  set.seed(seed)
  
  ## Stable row key for rset indices
  outer_train_keyed <- outer_train %>% dplyr::mutate(.row = dplyr::row_number())
  
  ## Project to LAEA
  train_sf <- to_sf_laea(outer_train_keyed, x = "lon", y = "lat")
  
  ## ---- NEW: build count-balanced spatial blocks via recursive kd-splitting ----
  make_kd_blocks <- function(train_sf, n_folds, min_block_n, seed) {
    set.seed(seed)
    
    xy <- sf::st_coordinates(train_sf)
    df <- train_sf %>%
      sf::st_drop_geometry() %>%
      dplyr::mutate(.x = xy[,1], .y = xy[,2], .idx = dplyr::row_number())
    
    # Each node keeps indices into df
    nodes <- list(list(id = 1L, idx = df$.idx))
    
    can_split_node <- function(node_idx) {
      n <- length(nodes[[node_idx]]$idx)
      # require both children to have at least min_block_n
      n >= (2L * min_block_n)
    }
    
    # choose split dimension by larger spread (robust to outliers using IQR)
    choose_dim <- function(idx) {
      xs <- df$.x[idx]; ys <- df$.y[idx]
      dx <- stats::IQR(xs, na.rm = TRUE)
      dy <- stats::IQR(ys, na.rm = TRUE)
      if (is.na(dx) || is.na(dy)) return("x")
      if (dx >= dy) "x" else "y"
    }
    
    # split by median to balance counts
    do_split <- function(idx, dim) {
      if (dim == "x") {
        vals <- df$.x[idx]
      } else {
        vals <- df$.y[idx]
      }
      # median split (ties handled by <=)
      cut <- stats::median(vals, na.rm = TRUE)
      left  <- idx[vals <= cut]
      right <- idx[vals >  cut]
      
      # If median produces an empty side due to ties, fall back to rank split
      if (length(left) == 0L || length(right) == 0L) {
        ord <- idx[order(vals, na.last = NA)]
        k <- floor(length(ord) / 2)
        left  <- ord[seq_len(k)]
        right <- ord[(k + 1L):length(ord)]
      }
      
      list(left = left, right = right)
    }
    
    # split the “worst” node repeatedly until we hit n_folds or can’t split
    while (length(nodes) < n_folds) {
      
      # candidate nodes that can split
      splittable <- which(vapply(seq_along(nodes), function(j) can_split_node(j), logical(1)))
      
      if (length(splittable) == 0L) break
      
      # pick the largest node to split (most points)
      sizes <- vapply(splittable, function(j) length(nodes[[j]]$idx), numeric(1))
      j <- splittable[which.max(sizes)]
      
      idx <- nodes[[j]]$idx
      dim <- choose_dim(idx)
      sp <- do_split(idx, dim)
      
      # enforce min_block_n; if split fails, mark unsplittable by shrinking idx temporarily
      if (length(sp$left) < min_block_n || length(sp$right) < min_block_n) {
        # Try splitting on the other axis
        dim2 <- if (dim == "x") "y" else "x"
        sp2 <- do_split(idx, dim2)
        if (length(sp2$left) < min_block_n || length(sp2$right) < min_block_n) {
          # cannot split this node; remove it from future consideration by setting min_block_n too high effectively
          # simplest: set its idx length below 2*min_block_n by tagging it
          nodes[[j]]$idx <- idx[seq_len(min(length(idx), (2L * min_block_n - 1L)))]
          next
        } else {
          sp <- sp2
        }
      }
      
      # Replace node j with left; append right
      nodes[[j]]$idx <- sp$left
      nodes[[length(nodes) + 1L]] <- list(id = length(nodes) + 1L, idx = sp$right)
    }
    
    if (length(nodes) < n_folds) {
      message(sprintf(
        "Warning: could only create %d blocks with min_block_n=%d. Consider lowering min_block_n or n_folds.",
        length(nodes), min_block_n
      ))
    }
    
    # Build sf rectangles for each node using bounding boxes of the points in that node
    rects <- lapply(seq_along(nodes), function(k) {
      idx <- nodes[[k]]$idx
      xs <- df$.x[idx]; ys <- df$.y[idx]
      bb <- c(xmin = min(xs), ymin = min(ys), xmax = max(xs), ymax = max(ys))
      poly <- sf::st_as_sfc(sf::st_bbox(bb), crs = sf::st_crs(train_sf))
      sf::st_sf(block_id = k, geometry = poly)
    })
    
    blocks_sf <- do.call(rbind, rects)
    
    # Assign each point to the unique rectangle it lies in (should be unique by construction)
    # Use coordinates comparisons for speed / determinism
    bbs <- sf::st_bbox(blocks_sf) # global; we need per-block bbox
    per_bb <- lapply(sf::st_geometry(blocks_sf), sf::st_bbox)
    
    block_id_for_point <- integer(nrow(df))
    for (k in seq_along(per_bb)) {
      bb <- per_bb[[k]]
      inside <- df$.x >= bb["xmin"] & df$.x <= bb["xmax"] & df$.y >= bb["ymin"] & df$.y <= bb["ymax"]
      block_id_for_point[inside] <- k
    }
    
    assigned <- train_sf %>%
      dplyr::mutate(block_id = block_id_for_point)
    
    list(blocks_sf = blocks_sf, assigned = assigned)
  }
  ## ---- END NEW ----
  
  kd <- make_kd_blocks(train_sf, n_folds = n_folds, min_block_n = min_block_n, seed = seed)
  grid1      <- kd$blocks_sf
  assigned1  <- kd$assigned
  
  ## block_group is now 1:K (K ~= n_folds)
  block_group <- tibble::tibble(block_id = grid1$block_id, fold_block = grid1$block_id)
  
  assigned2 <- assigned1 %>%
    sf::st_drop_geometry() %>%
    dplyr::left_join(block_group, by = "block_id")
  
  fold_ids <- sort(unique(assigned2$fold_block))
  buf_m    <- buffer_km * 1000
  
  folds_tbl_list      <- vector("list", length(fold_ids))
  analysis_idx_list   <- vector("list", length(fold_ids))
  assessment_idx_list <- vector("list", length(fold_ids))
  
  for (i in seq_along(fold_ids)) {
    fid <- fold_ids[i]
    
    fold_blocks <- grid1 %>% dplyr::filter(block_id == fid)
    
    fold_union  <- sf::st_union(fold_blocks) %>% sf::st_buffer(dist = 0)
    fold_buffer <- sf::st_buffer(fold_union, dist = buf_m)
    
    pts_sf <- train_sf %>% dplyr::mutate(.row_id__ = dplyr::row_number())
    
    # If union/buffer dropped CRS, re-attach it (no coordinate change)
    if (is.na(sf::st_crs(fold_union)))  sf::st_crs(fold_union)  <- sf::st_crs(pts_sf)
    if (is.na(sf::st_crs(fold_buffer))) sf::st_crs(fold_buffer) <- sf::st_crs(pts_sf)
    
    in_assess <- sf::st_intersects(pts_sf, fold_union,  sparse = FALSE)[, 1]
    in_buffer <- sf::st_intersects(pts_sf, fold_buffer, sparse = FALSE)[, 1]
    
    assess_sf <- pts_sf %>% dplyr::filter(in_assess)
    anal_sf   <- pts_sf %>% dplyr::filter(!in_assess & !in_buffer)
    
    assessment_idx_list[[i]] <- assess_sf$.row
    analysis_idx_list[[i]]   <- anal_sf$.row
    
    assess <- assess_sf %>%
      sf::st_transform(4326) %>%
      dplyr::mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
      sf::st_drop_geometry() %>%
      dplyr::select(-.row, -.row_id__)
    
    analysis <- anal_sf %>%
      sf::st_transform(4326) %>%
      dplyr::mutate(lon = sf::st_coordinates(.)[,1], lat = sf::st_coordinates(.)[,2]) %>%
      sf::st_drop_geometry() %>%
      dplyr::select(-.row, -.row_id__)
    
    folds_tbl_list[[i]] <- tibble::tibble(
      fold_id    = fid,
      analysis   = list(analysis),
      assessment = list(assessment)
    )
  }
  
  folds_tbl <- dplyr::bind_rows(folds_tbl_list)
  
  rset <- as_manual_rset(analysis_idx_list, assessment_idx_list, data = outer_train_keyed)
  
  list(
    folds_tbl = folds_tbl,
    rset      = rset,
    blocks_sf = grid1,
    buffer_km = buffer_km,
    crs       = sf::st_crs(train_sf)
  )
}


### Helper functions for spatial splitting and folding -------------------------------

laea_africa          <- function() {
  sf::st_crs("+proj=laea +lat_0=0 +lon_0=25 +datum=WGS84 +units=m +no_defs")
}
to_sf_laea           <- function(df, x = "x", y = "y") {
  sf::st_as_sf(df, coords = c(x, y), crs = 4326) %>% sf::st_transform(laea_africa())
}
make_grid            <- function(sf_pts, cell_size_km) {
  
  cell    <- cell_size_km * 1000
  bb      <- sf::st_bbox(sf_pts)
  bb_poly <- sf::st_as_sfc(bb)
  bb_poly <- sf::st_buffer(sf::st_transform(bb_poly, laea_africa()), dist = 1)
  grid    <- sf::st_make_grid(bb_poly, cellsize = c(cell, cell), what = "polygons", square = TRUE)
  sf::st_sf(block_id = seq_along(grid), geometry = grid)
  
}
assign_blocks        <- function(sf_pts, grid) {
  
  ## list of integer indices
  hits <- sf::st_intersects(sf_pts, grid)  
  bid  <- vapply(hits, function(ix) if (length(ix)) grid$block_id[ix[1]] else NA_integer_, integer(1))
  
  sf_pts$block_id <- bid
  
  sf_pts
  
}
farthest_first_order <- function(block_polys) {
  
  cents     <- sf::st_centroid(block_polys)
  dmat      <- as.matrix(sf::st_distance(cents))
  start     <- which.max(rowMeans(dmat))
  order     <- start
  remaining <- setdiff(seq_len(nrow(block_polys)), start)
  
  while (length(remaining) > 0) {
    nearest_to_selected <- apply(dmat[remaining, order, drop = FALSE], 1, min)
    pick_idx            <- remaining[which.max(nearest_to_selected)]
    order               <- c(order, pick_idx)
    remaining           <- setdiff(remaining, pick_idx)
  }
  
  order
  
}
merge_small_blocks   <- function(points_with_blocks, grid, min_block_n = 20) {
  
  ## Count points per block_id (allow NA, then drop)
  counts <- points_with_blocks %>%
    sf::st_drop_geometry() %>%
    dplyr::filter(!is.na(block_id)) %>%
    dplyr::count(block_id, name = "n")
  
  ## If everything is large enough, nothing to do
  small <- counts %>% dplyr::filter(n < min_block_n)
  if (nrow(small) == 0) return(points_with_blocks)
  
  ## Neighbor list
  nb <- sf::st_touches(grid)
  
  ## Map: current block_id 
  id_map <- seq_len(nrow(grid))
  
  ## Build a fast lookup with default 0 for missing neighbors
  block_counts        <- counts$n
  names(block_counts) <- as.character(counts$block_id)
  get_count <- function(id) {
    id_chr <- as.character(id)
    ifelse(id_chr %in% names(block_counts), block_counts[[id_chr]], 0L)
  }
  
  ## For each small block, merge into the touching neighbor with the largest count
  for (bid in small$block_id) {
    neighbors <- nb[[bid]]
    if (length(neighbors) == 0) next
     tgt         <- neighbors[which.max(vapply(neighbors, get_count, integer(1)))]
     id_map[bid] <- id_map[tgt]
  }
  
  new_block_map <- tibble::tibble(block_id = seq_along(id_map), merged_block = id_map)
  
  points_with_blocks %>%
    dplyr::left_join(new_block_map, by = "block_id") %>%
    dplyr::mutate(block_id = merged_block) %>%
    dplyr::select(-merged_block)
  
}
as_manual_rset       <- function(analysis_idx_list, assessment_idx_list, data) {
  
  ## Each element becomes an rsplit
  splits <- purrr::map2(
    analysis_idx_list, assessment_idx_list,
    ~rsample::make_splits(list(analysis = .x, assessment = .y), data = data)
  )
  
  ## rsample expects a tibble of IDs; name the column "id"
  ids <- tibble::tibble(id = paste0("Fold", seq_along(splits)))
  
  ## Construct a proper rset; give it a subclass label
  rsample::new_rset(
    splits   = splits
  , ids      = ids
  , attrib   = list(v = length(splits), repeats = 1, apparent = FALSE)
  , subclass = "manual_rset"
  )
  
}

