


remove_duplicate_genes_fast <- function(data, column_of_symbol = "gene_name", method = "mean") {
  dt <- as.data.table(data)
  if (!column_of_symbol %in% names(dt)) {stop(sprintf("列 '%s' 不存在", column_of_symbol))}
  fun <- switch(method,mean   = function(x) mean(x, na.rm = TRUE),
                max    = function(x) max(x, na.rm = TRUE),
                min    = function(x) min(x, na.rm = TRUE),
                median = function(x) median(x, na.rm = TRUE),stop("不支持的方法: ", method))
  num_cols <- setdiff(names(dt)[sapply(dt, is.numeric)], column_of_symbol)
  dt_result <- dt[, lapply(.SD, fun), by = column_of_symbol, .SDcols = num_cols]
  return(dt_result)}



zero_pro <- function(x){
  x <- length(which(x == 0))/length(x)
  return(x)
}

Signature_to_markers_no_self <- function(signature_list, celltypes = names(signature_list)) {
  marker_rows <- map2(
    .x = names(signature_list),
    .y = signature_list,
    ~ expand.grid(
      V1 = .x,
      V2 = celltypes,
      marker.unique = .y,
      stringsAsFactors = FALSE
    ) %>% 
      filter(V1 != V2) %>%
      as_tibble())
  
  markers_mat <- bind_rows(marker_rows) %>% as.matrix()
  return(markers_mat)
}

scale_rows = function(x){
  m = apply(x, 1, mean, na.rm = T)
  s = apply(x, 1, sd, na.rm = T)
  return((x - m) / s)
}

sem <- function(x, na.rm = TRUE) {
  x <- if (na.rm) x[!is.na(x)] else x
  if (length(x) <= 1) return(NA_real_)
  sd(x) / sqrt(length(x))
}


theme_clean_xy <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    
    axis.line.y = element_line(color = "black"),
    axis.line.x = element_line(color = "black"),
    
    axis.ticks.y = element_line(color = "black"),
    axis.ticks.x = element_line(color = "black"),
    
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    
    strip.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )
