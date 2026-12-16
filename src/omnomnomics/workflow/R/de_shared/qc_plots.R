build_pca_scores <- function(vst_mat, metadata_df, top_n = 1000) {
  if (is.null(vst_mat) || nrow(vst_mat) < 2 || ncol(vst_mat) < 2 || is.null(metadata_df) || !nrow(metadata_df)) {
    return(NULL)
  }
  sample_col <- if ("sample_id" %in% colnames(metadata_df)) "sample_id" else colnames(metadata_df)[[1]]
  sample_ids <- as.character(metadata_df[[sample_col]])
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_ids <- intersect(sample_ids, colnames(vst_mat))
  if (length(sample_ids) < 2) {
    return(NULL)
  }

  mat <- vst_mat[, sample_ids, drop = FALSE]
  vars <- apply(mat, 1, stats::var)
  eligible <- which(is.finite(vars) & vars > 0)
  if (length(eligible) < 2L) return(NULL)
  ord <- eligible[order(vars[eligible], decreasing = TRUE)]
  top_n <- as.integer(min(top_n, length(ord)))
  mat <- mat[ord[seq_len(max(2, top_n))], , drop = FALSE]
  pca <- stats::prcomp(t(mat), center = TRUE, scale. = TRUE)

  scores <- as.data.frame(pca$x, stringsAsFactors = FALSE)
  scores$sample_id <- rownames(scores)
  md_idx <- match(scores$sample_id, as.character(metadata_df[[sample_col]]))
  md_sub <- metadata_df[md_idx, , drop = FALSE]
  if (sample_col %in% colnames(md_sub)) {
    md_sub[[sample_col]] <- NULL
  }
  out <- cbind(scores, md_sub)
  colnames(out) <- make.unique(colnames(out))
  rownames(out) <- NULL
  out
}

plot_pca_scores <- function(scores_df, pc_x = "PC1", pc_y = "PC2", color_by = NULL, shape_by = NULL, point_size = 6, color_palette = NULL) {
  if (is.null(scores_df) || !(pc_x %in% colnames(scores_df)) || !(pc_y %in% colnames(scores_df))) {
    return(NULL)
  }
  map_color <- !is.null(color_by) && nzchar(color_by) && color_by %in% colnames(scores_df) &&
    any(!is.na(scores_df[[color_by]]) & nzchar(as.character(scores_df[[color_by]])))
  plot_df <- scores_df
  if (map_color) {
    plot_df[[color_by]] <- as.factor(as.character(plot_df[[color_by]]))
  }
  shape_levels <- character()
  has_missing_shape <- FALSE
  if (!is.null(shape_by) && nzchar(shape_by) && shape_by %in% colnames(scores_df)) {
    groups <- as.character(scores_df[[shape_by]])
    groups[!nzchar(trimws(groups), keepNA = FALSE)] <- NA_character_
    plot_df[[shape_by]] <- factor(groups)
    shape_levels <- levels(plot_df[[shape_by]])
    has_missing_shape <- anyNA(groups)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[pc_x]], y = .data[[pc_y]]))
  if (map_color) p <- p + ggplot2::aes(colour = .data[[color_by]])
  if (map_color && !is.null(color_palette)) {
    p <- p + ggplot2::scale_color_manual(values = color_palette)
  }

  # R accepts printable ASCII codes as plotting symbols alongside the standard shapes.
  symbols <- c(19L, 17L, 15L, 3L, 7L, 8L, 18L, 6L, 4L, 0L, 1L, 2L, 5L, 9L,
               10L, 11L, 12L, 13L, 14L, utf8ToInt(paste0(LETTERS, collapse = "")))
  if (length(shape_levels) > length(symbols)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = ifelse(is.na(.data[[shape_by]]), "(Missing)", as.character(.data[[shape_by]]))),
      vjust = -0.5, size = point_size * 0.65, show.legend = FALSE
    ) + ggplot2::labs(subtitle = paste("Point labels show", shape_by))
  } else if (length(shape_levels) + has_missing_shape > 1L) {
    p <- p + ggplot2::aes(shape = .data[[shape_by]]) +
      ggplot2::scale_shape_manual(
        values = stats::setNames(symbols[seq_along(shape_levels)], shape_levels),
        na.value = utf8ToInt("?"),
        labels = function(values) replace(values, is.na(values), "(Missing)"),
        guide = ggplot2::guide_legend(
          ncol = ceiling((length(shape_levels) + has_missing_shape) / 12L),
          override.aes = list(size = min(point_size, 4))
        )
      )
  }
  p +
    ggplot2::geom_point(size = point_size, alpha = 0.95) +
    ggplot2::theme_light() +
    ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::xlab(pc_x) +
    ggplot2::ylab(pc_y)
}

build_distance_matrix <- function(vst_mat, metadata_df, top_n = 1000) {
  if (is.null(vst_mat) || nrow(vst_mat) < 2 || ncol(vst_mat) < 2 || is.null(metadata_df) || !nrow(metadata_df)) {
    return(NULL)
  }
  sample_col <- if ("sample_id" %in% colnames(metadata_df)) "sample_id" else colnames(metadata_df)[[1]]
  sample_ids <- as.character(metadata_df[[sample_col]])
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_ids <- intersect(sample_ids, colnames(vst_mat))
  if (length(sample_ids) < 2) {
    return(NULL)
  }

  mat <- vst_mat[, sample_ids, drop = FALSE]
  vars <- apply(mat, 1, stats::var, na.rm = TRUE)
  vars[is.na(vars)] <- 0
  ord <- order(vars, decreasing = TRUE)
  top_n <- as.integer(min(top_n, nrow(mat)))
  mat <- mat[ord[seq_len(max(2, top_n))], , drop = FALSE]
  as.matrix(stats::dist(t(mat)))
}

build_topvar_heatmap_matrix <- function(vst_mat, metadata_df, top_n = 1000) {
  if (is.null(vst_mat) || nrow(vst_mat) < 2 || ncol(vst_mat) < 2 || is.null(metadata_df) || !nrow(metadata_df)) {
    return(NULL)
  }
  sample_col <- if ("sample_id" %in% colnames(metadata_df)) "sample_id" else colnames(metadata_df)[[1]]
  sample_ids <- as.character(metadata_df[[sample_col]])
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  sample_ids <- intersect(sample_ids, colnames(vst_mat))
  if (length(sample_ids) < 2) {
    return(NULL)
  }
  mat <- vst_mat[, sample_ids, drop = FALSE]
  vars <- apply(mat, 1, stats::var, na.rm = TRUE)
  vars[is.na(vars)] <- 0
  ord <- order(vars, decreasing = TRUE)
  top_n <- as.integer(min(top_n, nrow(mat)))
  mat[ord[seq_len(max(2, top_n))], , drop = FALSE]
}

read_qc_table_if_exists <- function(qc_dir, file_name) {
  path <- file.path(qc_dir, file_name)
  if (!file.exists(path)) {
    return(NULL)
  }
  utils::read.table(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
