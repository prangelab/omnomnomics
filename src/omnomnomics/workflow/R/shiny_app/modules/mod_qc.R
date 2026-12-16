mod_qc_ui <- function(id) {
  ns <- shiny::NS(id)
  metadata_input <- function(input_id) {
    shiny::selectizeInput(ns(input_id), "Metadata annotations", choices = character(0), multiple = TRUE,
      options = list(plugins = list("remove_button"), placeholder = "Choose metadata columns"))
  }
  shiny::tagList(
    shiny::h3("Shared QC"),
    shiny::fluidRow(
      shiny::column(3, shiny::numericInput(ns("top_n"), "Top variable features", value = 1000, min = 2, step = 1)),
      shiny::column(3, shiny::selectInput(ns("pc_x"), "X axis", choices = c("PC1", "PC2", "PC3"), selected = "PC1")),
      shiny::column(3, shiny::selectInput(ns("pc_y"), "Y axis", choices = c("PC1", "PC2", "PC3"), selected = "PC2")),
      shiny::column(3, shiny::downloadButton(ns("download_pca"), "Download PCA PDF"))
    ),
    shiny::fluidRow(
      shiny::column(6, shiny::selectInput(ns("color_by"), "Color by", choices = character(0))),
      shiny::column(6, shiny::selectInput(ns("shape_by"), "Shape by", choices = character(0)))
    ),
    shiny::verbatimTextOutput(ns("status")),
    shiny::plotOutput(ns("pca_plot"), height = "560px"),
    shiny::h4("Sample Distance Heatmap"),
    metadata_input("distance_annotation_cols"),
    shiny::tags$div(class = "explorer-heatmap-scroll", shiny::plotOutput(ns("distance_plot"), height = "auto")),
    shiny::h4("Top Variable Features Heatmap"),
    metadata_input("topvar_annotation_cols"),
    shiny::tags$div(class = "explorer-heatmap-scroll", shiny::plotOutput(ns("topvar_heatmap"), height = "auto")),
    shiny::h4("Filtering Summary"),
    shiny::tableOutput(ns("filtering_tbl")),
    shiny::h4("Cook's Global Summary"),
    shiny::tableOutput(ns("cooks_global_tbl")),
    shiny::h4("Cook's Sample Summary"),
    shiny::tableOutput(ns("cooks_sample_tbl")),
    shiny::h4("Cook's Outlier Counts"),
    shiny::plotOutput(ns("cooks_counts_plot"), height = "420px"),
    shiny::h4("Cook's q99 per Sample"),
    shiny::plotOutput(ns("cooks_q99_plot"), height = "420px")
  )
}

mod_qc_server <- function(id, project_index, metadata, plot_settings = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    top_n <- explorer_number(input, "top_n", 1000, min = 2)
    appearance <- if (is.null(plot_settings)) default_heatmap_appearance else plot_settings$heatmap_appearance
    vst_matrix <- shiny::reactive(load_vst_matrix(project_index()))
    metadata_choices <- shiny::reactive({
      md <- metadata()
      if (is.null(md) || !ncol(md)) return(character(0))
      sample_col <- if ("sample_id" %in% colnames(md)) "sample_id" else colnames(md)[[1]]
      choices <- setdiff(colnames(md), sample_col)
      choices[vapply(choices, function(one_col) {
        vals <- as.character(md[[one_col]])
        any(!is.na(vals) & nzchar(vals))
      }, logical(1))]
    })
    observe_metadata_cols <- shiny::observe({
      choices <- metadata_choices()
      preferred <- if (is.null(plot_settings)) character(0) else plot_settings$group_by()
      selected <- head(c(intersect(preferred, choices), choices, ""), 1)
      options <- c(setNames("", ""), choices)
      shiny::updateSelectInput(session, "color_by", choices = options, selected = selected)
      shiny::updateSelectInput(session, "shape_by", choices = options, selected = "")
    })

    shiny::observeEvent(metadata_choices(), {
      choices <- metadata_choices()
      default <- head(intersect(c("de_group", "condition", "sample_type", choices), choices), 1)
      for (input_id in c("distance_annotation_cols", "topvar_annotation_cols")) {
        selected <- input[[input_id]]
        selected <- if (is.null(selected)) default else intersect(selected, choices)
        shiny::updateSelectizeInput(session, input_id, choices = choices, selected = selected)
      }
    })

    annotations_for <- function(selected, samples) {
      columns <- intersect(selected, metadata_choices())
      if (!length(columns) || !length(samples)) return(NULL)
      md <- metadata()
      sample_col <- if ("sample_id" %in% colnames(md)) "sample_id" else colnames(md)[[1]]
      annotation <- md[match(samples, as.character(md[[sample_col]])), columns, drop = FALSE]
      rownames(annotation) <- samples
      annotation[] <- lapply(annotation, function(values) {
        missing <- if (is.numeric(values)) !is.finite(values) else !nzchar(trimws(as.character(values)), keepNA = FALSE)
        replace(values, missing, NA)
      })
      annotation <- annotation[vapply(annotation, function(values) any(!is.na(values)), logical(1))]
      if (ncol(annotation)) annotation else NULL
    }

    pca_scores <- shiny::reactive({
      tryCatch(build_pca_scores(vst_matrix(), metadata(), top_n = top_n()), error = identity)
    })

    pca_payload <- shiny::reactive({
      project_obj <- project_index()
      md <- metadata()
      if (is.null(project_obj) || is.null(md)) {
        return(NULL)
      }
      scores <- pca_scores()
      if (inherits(scores, "error")) {
        return(list(scores = NULL, plot = NULL, error = conditionMessage(scores)))
      }
      if (is.null(scores)) {
        return(NULL)
      }
            p <- tryCatch(
              plot_pca_scores(
                scores_df = scores,
                pc_x = input$pc_x,
                pc_y = input$pc_y,
                color_by = input$color_by,
                shape_by = input$shape_by,
                point_size = if (is.null(plot_settings)) 6 else plot_settings$pca_size(),
                color_palette = if (is.null(plot_settings) || !length(input$color_by) || !nzchar(input$color_by)) NULL else plot_settings$colors_for(md[[input$color_by]], input$color_by)
              ),
              error = function(e) e
            )
            if (inherits(p, "error")) {
              return(list(scores = scores, plot = NULL, error = conditionMessage(p)))
            }
            list(scores = scores, plot = p, error = "")
        })

    observe_pc_choices <- shiny::observeEvent(pca_scores(), {
      scores <- pca_scores()
      if (inherits(scores, "error") || is.null(scores)) {
        return(invisible(NULL))
      }
      pc_choices <- grep("^PC[0-9]+$", colnames(scores), value = TRUE)
      if (length(pc_choices) < 2) {
        return(invisible(NULL))
      }
      selected_x <- input$pc_x
      selected_y <- input$pc_y
      if (!length(selected_x) || !(selected_x %in% pc_choices)) {
        selected_x <- pc_choices[[1]]
      }
      if (!length(selected_y) || !(selected_y %in% pc_choices) || identical(selected_y, selected_x)) {
        selected_y <- if (length(pc_choices) > 1) pc_choices[[2]] else pc_choices[[1]]
      }
      shiny::updateSelectInput(session, "pc_x", choices = pc_choices, selected = selected_x)
      shiny::updateSelectInput(session, "pc_y", choices = pc_choices, selected = selected_y)
      invisible(NULL)
    })

        output$status <- shiny::renderText({
            payload <- pca_payload()
            if (is.null(payload)) {
                return("PCA unavailable. Requires qc/vst_matrix.tsv and metadata sample overlap.")
            }
            if (is.null(payload$plot)) {
              return(paste0("PCA render error: ", payload$error))
            }
            paste0("PCA rendered for ", nrow(payload$scores), " samples.")
        })

        output$pca_plot <- shiny::renderPlot({
            payload <- pca_payload()
            shiny::req(payload)
            shiny::req(payload$plot)
            tryCatch(
              print(payload$plot),
              error = function(e) {
                graphics::plot.new()
                graphics::text(0.5, 0.5, paste0("PCA render error: ", conditionMessage(e)))
              }
            )
        })

    output$download_pca <- shiny::downloadHandler(
      filename = function() {
        paste0("qc.pca.", input$pc_x, "_", input$pc_y, ".pdf")
      },
      content = function(file) {
        payload <- pca_payload()
        if (is.null(payload) || is.null(payload$plot)) {
          grDevices::pdf(file, width = 8, height = 6)
          graphics::plot.new()
          graphics::text(0.5, 0.5, "No PCA available.")
          grDevices::dev.off()
          return(invisible(NULL))
        }
        ggplot2::ggsave(file, payload$plot, width = 8, height = 6)
        invisible(NULL)
      }
    )

    distance_matrix <- shiny::reactive({
      build_distance_matrix(vst_matrix(), metadata(), top_n = top_n())
    })
    distance_annotations <- shiny::reactive({
      annotations_for(input$distance_annotation_cols, colnames(distance_matrix()))
    })
    distance_appearance <- shiny::reactive({
      style <- appearance()
      configured <- c(style$cellheight, style$cellwidth)
      size <- if (all(is.na(configured))) min(10, 3000 / max(1, nrow(distance_matrix()))) else min(configured, na.rm = TRUE)
      style$cellheight <- size
      style$cellwidth <- size
      style
    })
    output$distance_plot <- shiny::renderPlot({
      dmat <- distance_matrix()
      shiny::req(dmat)
      annotation_df <- distance_annotations()
      sample_distances <- stats::as.dist(dmat)
      do.call(pheatmap::pheatmap, c(list(
        mat = dmat,
        color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Blues")))(255),
        clustering_distance_rows = sample_distances,
        clustering_distance_cols = sample_distances,
        annotation_row = annotation_df,
        annotation_col = annotation_df,
        annotation_colors = if (is.null(plot_settings)) NA else plot_settings$annotation_colors(annotation_df),
        show_colnames = TRUE,
        show_rownames = TRUE
      ), distance_appearance()))
    }, width = function() heatmap_plot_size(ncol(distance_matrix()), distance_appearance()$cellwidth, "auto"),
       height = function() heatmap_plot_size(nrow(distance_matrix()), distance_appearance()$cellheight, 620))

    topvar_matrix <- shiny::reactive({
      build_topvar_heatmap_matrix(vst_matrix(), metadata(), top_n = top_n())
    })
    topvar_annotations <- shiny::reactive({
      annotations_for(input$topvar_annotation_cols, colnames(topvar_matrix()))
    })
    output$topvar_heatmap <- shiny::renderPlot({
      top_mat <- topvar_matrix()
      shiny::req(top_mat)
      annotation_df <- topvar_annotations()
      do.call(pheatmap::pheatmap, c(list(
        mat = row_zscore(top_mat),
        annotation_col = annotation_df,
        annotation_colors = if (is.null(plot_settings)) NA else plot_settings$annotation_colors(annotation_df),
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        show_colnames = FALSE,
        show_rownames = FALSE
      ), appearance()))
    }, width = function() heatmap_plot_size(ncol(topvar_matrix()), appearance()$cellwidth, "auto"),
       height = function() heatmap_plot_size(nrow(topvar_matrix()), appearance()$cellheight, 700))

    output$filtering_tbl <- shiny::renderTable({
      project_obj <- project_index()
      shiny::req(project_obj)
      tbl <- read_qc_table_if_exists(project_obj$qc_dir, "filtering_summary.tsv")
      shiny::req(tbl)
      tbl
    })

    output$cooks_global_tbl <- shiny::renderTable({
      project_obj <- project_index()
      shiny::req(project_obj)
      tbl <- read_qc_table_if_exists(project_obj$qc_dir, "cooks_distance_global_summary.tsv")
      shiny::req(tbl)
      tbl
    })

        output$cooks_sample_tbl <- shiny::renderTable({
            project_obj <- project_index()
            shiny::req(project_obj)
            tbl <- read_qc_table_if_exists(project_obj$qc_dir, "cooks_distance_sample_summary.tsv")
            shiny::req(tbl)
            utils::head(tbl, 40)
        })

        output$cooks_counts_plot <- shiny::renderPlot({
          project_obj <- project_index()
          shiny::req(project_obj)
          tbl <- read_qc_table_if_exists(project_obj$qc_dir, "cooks_distance_sample_summary.tsv")
          shiny::req(tbl)
          shiny::req(all(c("sample", "genes_cooks_gt_10") %in% colnames(tbl)))
          plot_tbl <- tbl[order(tbl$genes_cooks_gt_10, decreasing = TRUE), , drop = FALSE]
          plot_tbl$sample <- factor(plot_tbl$sample, levels = plot_tbl$sample)
          ggplot2::ggplot(plot_tbl, ggplot2::aes(x = sample, y = genes_cooks_gt_10)) +
            ggplot2::geom_col(fill = "steelblue") +
            ggplot2::coord_flip() +
            ggplot2::theme_light() +
            ggplot2::theme(panel.grid = ggplot2::element_blank()) +
            ggplot2::xlab("Sample") +
            ggplot2::ylab("Features with Cook's distance > 10")
        })

        output$cooks_q99_plot <- shiny::renderPlot({
          project_obj <- project_index()
          shiny::req(project_obj)
          tbl <- read_qc_table_if_exists(project_obj$qc_dir, "cooks_distance_sample_summary.tsv")
          shiny::req(tbl)
          shiny::req(all(c("sample", "q99_cooks") %in% colnames(tbl)))
          plot_tbl <- tbl[order(tbl$q99_cooks, decreasing = TRUE), , drop = FALSE]
          plot_tbl$sample <- factor(plot_tbl$sample, levels = plot_tbl$sample)
          ggplot2::ggplot(plot_tbl, ggplot2::aes(x = sample, y = q99_cooks)) +
            ggplot2::geom_col(fill = "darkorange3") +
            ggplot2::coord_flip() +
            ggplot2::theme_light() +
            ggplot2::theme(panel.grid = ggplot2::element_blank()) +
            ggplot2::xlab("Sample") +
            ggplot2::ylab("99th percentile Cook's distance")
        })

        session$onSessionEnded(function() {
            observe_metadata_cols$destroy()
            observe_pc_choices$destroy()
        })
  })
}
