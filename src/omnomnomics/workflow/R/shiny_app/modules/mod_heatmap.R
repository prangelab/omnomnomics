mod_heatmap_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Heatmap"),
    shiny::p("Uses the features selected by the DE Table filters. Adjust cell dimensions and the grid in Settings."),
    shiny::fluidRow(
      shiny::column(3, shiny::numericInput(ns("top_n"), "Top features", value = 50, min = 2, step = 1)),
      shiny::column(3, shiny::checkboxInput(ns("zscore_rows"), "Row z-score", value = TRUE)),
      shiny::column(6, shiny::downloadButton(ns("download_heatmap"), "Download Heatmap PDF"))
    ),
    shiny::selectInput(ns("annotation_cols"), "Annotation columns", choices = character(0), multiple = TRUE),
    shiny::verbatimTextOutput(ns("status")),
    shiny::tags$div(class = "explorer-heatmap-scroll", shiny::plotOutput(ns("heatmap_plot"), height = "auto"))
  )
}

mod_heatmap_server <- function(id, project_index, selected_contrast, filtered_table, metadata, plot_settings = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    top_n <- explorer_number(input, "top_n", 50, min = 2)
    appearance <- if (is.null(plot_settings)) default_heatmap_appearance else plot_settings$heatmap_appearance
    vst_matrix <- shiny::reactive(load_vst_matrix(project_index()))
    observe_annotation_choices <- shiny::observe({
      md <- metadata()
      if (is.null(md) || !ncol(md)) {
        shiny::updateSelectInput(session, "annotation_cols", choices = character(0), selected = character(0))
        return(invisible(NULL))
      }
      sample_col <- if ("sample_id" %in% colnames(md)) "sample_id" else colnames(md)[[1]]
      candidates <- setdiff(colnames(md), sample_col)
      candidates <- candidates[vapply(candidates, function(one_col) {
        vals <- as.character(md[[one_col]])
        vals <- vals[!is.na(vals) & nzchar(vals)]
        length(unique(vals)) >= 2
      }, logical(1))]
      selected <- input$annotation_cols
      selected <- selected[selected %in% candidates]
      shiny::updateSelectInput(session, "annotation_cols", choices = candidates, selected = selected)
      invisible(NULL)
    })

    heatmap_data <- shiny::reactive({
      contrast_obj <- selected_contrast()
      project_obj <- project_index()
      tbl <- filtered_table()
      md <- metadata()
      if (is.null(contrast_obj) || nrow(contrast_obj) == 0 || is.null(project_obj) || is.null(tbl) || !nrow(tbl)) {
        return(NULL)
      }

      vst_mat <- vst_matrix()
      if (is.null(vst_mat) || !nrow(vst_mat)) {
        return(NULL)
      }

      labels <- resolve_heatmap_genes(tbl, vst_mat, top_n = top_n(), include_singleton = TRUE)
      if (length(labels) < 2) {
        reason <- if (length(labels) == 1L) {
          paste("Only one selected feature matches the VST matrix. A heatmap requires at least two features.",
                "Relax the DE Table filters to include more features.")
        } else {
          "No overlap between selected DE rows and qc/vst_matrix.tsv row names."
        }
        return(list(mat = NULL, n_genes = length(labels), n_samples = 0L, reason = reason))
      }

      sub <- vst_mat[labels, , drop = FALSE]
      label_map <- resolve_gene_display_labels(tbl, labels)
      rownames(sub) <- make.unique(as.character(label_map[labels]))
      if (isTRUE(input$zscore_rows)) {
        sub <- row_zscore(sub)
      }

      annotation_df <- NULL
      selected_ann_cols <- input$annotation_cols
      if (!is.null(md) && nrow(md) > 0 && length(selected_ann_cols) > 0) {
        sample_col <- if ("sample_id" %in% colnames(md)) "sample_id" else colnames(md)[[1]]
        md_samples <- as.character(md[[sample_col]])
        md_idx <- match(colnames(sub), md_samples)
        valid <- !is.na(md_idx)
        if (any(valid)) {
          sub <- sub[, valid, drop = FALSE]
          md_idx <- md_idx[valid]
          ann_cols <- selected_ann_cols[selected_ann_cols %in% colnames(md)]
          if (length(ann_cols) > 0) {
            annotation_df <- md[md_idx, ann_cols, drop = FALSE]
            rownames(annotation_df) <- colnames(sub)
          }
        }
      }

      if (ncol(sub) < 2) {
        return(list(mat = NULL, n_genes = 0L, n_samples = 0L, reason = "Not enough samples after metadata annotation matching."))
      }

      list(mat = sub, annotation_df = annotation_df, n_genes = nrow(sub), n_samples = ncol(sub), reason = "")
    })

    output$status <- shiny::renderText({
      hmd <- heatmap_data()
      if (is.null(hmd)) {
        return("Heatmap unavailable. Requires qc/vst_matrix.tsv and overlapping gene labels in selected table.")
      }
      if (is.null(hmd$mat) || !nrow(hmd$mat)) {
        return(hmd$reason)
      }
      paste0("Rendering ", hmd$n_genes, " features across ", hmd$n_samples, " samples.")
    })

    plot_heatmap <- function(hmd, destination = NA) {
      do.call(pheatmap::pheatmap, c(list(
        mat = hmd$mat,
        scale = "none",
        annotation_col = hmd$annotation_df,
        annotation_colors = if (is.null(plot_settings)) NA else plot_settings$annotation_colors(hmd$annotation_df),
        show_colnames = FALSE,
        show_rownames = TRUE,
        filename = destination
      ), appearance()))
    }

    output$heatmap_plot <- shiny::renderPlot({
      hmd <- heatmap_data()
      shiny::req(hmd$mat)
      plot_heatmap(hmd)
    }, width = function() heatmap_plot_size(ncol(heatmap_data()$mat), appearance()$cellwidth, "auto"),
       height = function() heatmap_plot_size(nrow(heatmap_data()$mat), appearance()$cellheight, 700))

    output$download_heatmap <- shiny::downloadHandler(
      filename = function() {
        contrast_obj <- selected_contrast()
        label <- if (is.null(contrast_obj) || nrow(contrast_obj) == 0) "contrast" else as.character(contrast_obj$contrast_id[[1]])
        paste0(label, ".sig_heatmap.shiny.pdf")
      },
      content = function(file) {
        hmd <- heatmap_data()
        if (is.null(hmd) || is.null(hmd$mat) || !nrow(hmd$mat)) {
          grDevices::pdf(file, width = 8, height = 6)
          graphics::plot.new()
          graphics::text(0.5, 0.5, "No heatmap data available.")
          grDevices::dev.off()
          return(invisible(NULL))
        }
        # Shiny's temporary download path may have no PDF extension.
        pdf <- tempfile(fileext = ".pdf")
        on.exit(unlink(pdf), add = TRUE)
        plot_heatmap(hmd, destination = pdf)
        if (!file.copy(pdf, file, overwrite = TRUE)) stop("Could not write the heatmap PDF.")
        invisible(NULL)
      }
    )

    session$onSessionEnded(function() {
      observe_annotation_choices$destroy()
    })
  })
}
