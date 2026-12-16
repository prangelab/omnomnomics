mod_enrichment_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Enrichment"),
    shiny::fluidRow(
      shiny::column(4, shiny::numericInput(ns("cp_top_n"), "Top terms per plot", value = 10, min = 5, step = 1)),
      shiny::column(4, shiny::numericInput(ns("dc_top_n"), "Top decoupleR regulators", value = 20, min = 5, step = 1)),
      shiny::column(4, shiny::downloadButton(ns("download_cp_plot"), "Download CP Plot PDF"))
    ),
    shiny::verbatimTextOutput(ns("status")),
    shiny::h4("clusterProfiler (Hallmark/Reactome/etc.)"),
    shiny::uiOutput(ns("cp_plots_ui")),
    shiny::tableOutput(ns("cp_table")),
    shiny::h4("decoupleR"),
    shiny::checkboxInput(ns("dc_include_all_genes"), "Include decoupleR all-genes outputs", value = FALSE),
    shiny::uiOutput(ns("dc_plots_ui")),
    shiny::uiOutput(ns("dc_sample_heatmaps_ui")),
    shiny::tableOutput(ns("dc_table"))
  )
}

mod_enrichment_server <- function(id, selected_contrast, plot_settings = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    cp_top_n <- explorer_number(input, "cp_top_n", 10, min = 1)
    dc_top_n <- explorer_number(input, "dc_top_n", 20, min = 1)
    sanitize_id <- function(x) {
      gsub("[^A-Za-z0-9_]+", "_", tolower(as.character(x)))
    }

    annotate_categories <- function(tbl, contrast_id, kind = c("cp", "dc")) {
      kind <- match.arg(kind)
      if (is.null(tbl) || !nrow(tbl) || !("source_file" %in% colnames(tbl))) {
        return(tbl)
      }
      out <- tbl
      base <- sub("\\.tsv$", "", basename(as.character(out$source_file)))
      prefix <- paste0(contrast_id, ".")
      has_prefix <- startsWith(base, prefix)
      base[has_prefix] <- substring(base[has_prefix], nchar(prefix) + 1L)
      if (kind == "cp") {
        out$method <- ifelse(grepl("\\.GSEA$", base), "GSEA", "ORA")
        out$direction <- ifelse(grepl("\\.up\\.ORA$", base), "up", ifelse(grepl("\\.down\\.ORA$", base), "down", ifelse(out$method == "GSEA", "ranked", "all")))
        category <- ifelse(
          grepl("\\.(up|down)\\.ORA$", base),
          sub("\\.(up|down)\\.ORA$", "", base),
          ifelse(grepl("\\.GSEA$", base), sub("\\.GSEA$", "", base), "other")
        )
      } else {
        scope <- ifelse(grepl("^all_genes\\.", base), "all_genes", "DE_genes")
        category <- sub("^(all_genes|DE_genes)\\.", "", base)
        out$scope <- scope
      }
      out$category <- category
      out
    }

    enrichment_payload <- shiny::reactive({
      contrast_obj <- selected_contrast()
      if (is.null(contrast_obj) || nrow(contrast_obj) == 0) {
        return(NULL)
      }
      contrast_id <- as.character(contrast_obj$contrast_id[[1]])
      contrast_dir <- as.character(contrast_obj$contrast_dir[[1]])
      raw <- read_enrichment_tables(contrast_dir)
      raw$clusterprofiler <- annotate_categories(raw$clusterprofiler, contrast_id, kind = "cp")
      raw$decoupler <- annotate_categories(raw$decoupler, contrast_id, kind = "dc")
      raw
    })

    cp_split <- shiny::reactive({
      payload <- enrichment_payload()
      if (is.null(payload) || is.null(payload$clusterprofiler) || !nrow(payload$clusterprofiler)) {
        return(list())
      }
      tbl <- payload$clusterprofiler
      split(tbl, interaction(tbl$category, tbl$method, tbl$direction, drop = TRUE, sep = "/"))
    })

    cp_colors <- shiny::reactive({
      colors <- c(positive = "#14796F", negative = "#D77A63")
      contrast <- selected_contrast()
      if (is.null(plot_settings) || is.null(contrast) || !all(c("numerator", "denominator", "factor") %in% colnames(contrast))) return(colors)
      groups <- c(as.character(contrast$numerator[[1]]), as.character(contrast$denominator[[1]]))
      selected <- plot_settings$colors_for(groups, as.character(contrast$factor[[1]]))
      if (all(groups %in% names(selected))) colors[] <- unname(selected[groups])
      colors
    })

    dc_contrast_split <- shiny::reactive({
      payload <- enrichment_payload()$decoupler
      if (is.null(payload) || !nrow(payload)) {
        return(list())
      }
      payload <- payload[payload$scope == "DE_genes", , drop = FALSE]
      split(payload, payload$category)
    })

    decoupler_payload <- shiny::reactive({
      payload <- enrichment_payload()
      if (is.null(payload) || is.null(payload$decoupler) || !nrow(payload$decoupler)) {
        return(NULL)
      }
      dc_tbl <- payload$decoupler
      include_all <- isTRUE(input$dc_include_all_genes)
      if (!include_all && ("scope" %in% colnames(dc_tbl))) {
        dc_tbl <- dc_tbl[dc_tbl$scope == "DE_genes", , drop = FALSE]
      }
      dc_tbl
    })

    dc_sample_heatmaps <- shiny::reactive({
      tbl <- decoupler_payload()
      if (is.null(tbl)) return(list())
      tbl <- tbl[tbl$scope == "all_genes", , drop = FALSE]
      matrices <- lapply(split(tbl, tbl$category), decoupler_sample_matrix, top_n = dc_top_n())
      Filter(Negate(is.null), matrices)
    })

    heatmap_appearance <- shiny::reactive({
      style <- if (is.null(plot_settings)) default_heatmap_appearance() else plot_settings$heatmap_appearance()
      if (is.na(style$cellheight)) style$cellheight <- 14
      if (is.na(style$cellwidth)) style$cellwidth <- 12
      style
    })

    output$status <- shiny::renderText({
      payload <- enrichment_payload()
      if (is.null(payload)) {
        return("Select a contrast to load enrichment outputs.")
      }
      cp_n <- if (is.null(payload$clusterprofiler)) 0 else nrow(payload$clusterprofiler)
      dc_tbl <- decoupler_payload()
      dc_n <- if (is.null(dc_tbl)) 0 else nrow(dc_tbl)
      dc_mode <- if (isTRUE(input$dc_include_all_genes)) "all_genes+DE_genes" else "DE_genes_only"
      paste0("Loaded enrichment rows: clusterProfiler=", cp_n, ", decoupleR=", dc_n, " (", dc_mode, ")")
    })

    output$cp_plots_ui <- shiny::renderUI({
      split_list <- cp_split()
      if (length(split_list) == 0) {
        return(shiny::tags$em("No clusterProfiler enrichment tables found for this contrast."))
      }
      ui_items <- lapply(seq_along(split_list), function(index) {
        plot_id <- paste0("cp_plot_", index)
        shiny::tags$section(
          class = "explorer-enrichment-plot",
          shiny::h5(explorer_enrichment_title(split_list[[index]])),
          shiny::plotOutput(session$ns(plot_id), height = paste0(max(360, 80 + cp_top_n() * 38), "px"))
        )
      })
      do.call(shiny::tagList, ui_items)
    })

    observe_cp_plots <- shiny::observe({
      split_list <- cp_split()
      if (length(split_list) == 0) {
        return(invisible(NULL))
      }
      for (index in seq_along(split_list)) {
        local({
          one_df <- split_list[[index]]
          plot_id <- paste0("cp_plot_", index)
          output[[plot_id]] <- shiny::renderPlot({
            p <- plot_cp_top_terms(one_df, top_n = cp_top_n(), colors = cp_colors())
            shiny::req(p)
            p
          })
        })
      }
      invisible(NULL)
    })

    output$cp_table <- shiny::renderTable({
      payload <- enrichment_payload()
      shiny::req(payload)
      shiny::req(payload$clusterprofiler)
      utils::head(payload$clusterprofiler, 40)
    })

    output$dc_plots_ui <- shiny::renderUI({
      split_list <- dc_contrast_split()
      if (length(split_list) == 0) {
        return(shiny::tags$em("No decoupleR DE-genes activity scores found for this contrast."))
      }
      ui_items <- lapply(names(split_list), function(cat_name) {
        plot_id <- paste0("dc_plot_", sanitize_id(cat_name))
        shiny::tagList(
          shiny::h5(gsub("_", " ", cat_name, fixed = TRUE), "(DE genes)"),
          shiny::plotOutput(session$ns(plot_id), height = "420px")
        )
      })
      do.call(shiny::tagList, ui_items)
    })

    observe_dc_plots <- shiny::observe({
      split_list <- dc_contrast_split()
      if (length(split_list) == 0) {
        return(invisible(NULL))
      }
      for (cat_name in names(split_list)) {
        local({
          one_cat <- cat_name
          one_df <- split_list[[one_cat]]
          plot_id <- paste0("dc_plot_", sanitize_id(one_cat))
          output[[plot_id]] <- shiny::renderPlot({
            p <- plot_decoupler_top(one_df, top_n = dc_top_n())
            shiny::req(p)
            p
          })
        })
      }
      invisible(NULL)
    })

    output$dc_sample_heatmaps_ui <- shiny::renderUI({
      if (!isTRUE(input$dc_include_all_genes)) return(NULL)
      matrices <- dc_sample_heatmaps()
      if (!length(matrices)) {
        return(shiny::tags$em("No decoupleR all-genes sample activity scores found for this contrast."))
      }
      shiny::tagList(
        shiny::h5("Activity by sample (all genes)"),
        lapply(names(matrices), function(category) {
          plot_id <- paste0("dc_samples_", sanitize_id(category))
          shiny::tags$section(
            shiny::h6(gsub("_", " ", category, fixed = TRUE)),
            shiny::tags$div(class = "explorer-heatmap-scroll",
              shiny::plotOutput(session$ns(plot_id), height = "auto"))
          )
        })
      )
    })

    observe_dc_sample_heatmaps <- shiny::observe({
      matrices <- dc_sample_heatmaps()
      for (category in names(matrices)) {
        local({
          mat <- matrices[[category]]
          plot_id <- paste0("dc_samples_", sanitize_id(category))
          output[[plot_id]] <- shiny::renderPlot({
            limit <- max(abs(mat), na.rm = TRUE)
            if (limit == 0) limit <- 1
            complete <- !anyNA(mat)
            do.call(pheatmap::pheatmap, c(list(
              mat = mat,
              color = grDevices::colorRampPalette(c("#5479A2", "#F7FAFC", "#D77A63"))(101),
              breaks = seq(-limit, limit, length.out = 102),
              cluster_rows = complete && nrow(mat) > 1L,
              cluster_cols = complete && ncol(mat) > 1L
            ), heatmap_appearance()))
          }, width = function() heatmap_plot_size(ncol(mat), heatmap_appearance()$cellwidth, "auto"),
             height = function() heatmap_plot_size(nrow(mat), heatmap_appearance()$cellheight, 420))
        })
      }
    })

    output$dc_table <- shiny::renderTable({
      dc_tbl <- decoupler_payload()
      shiny::req(dc_tbl)
      utils::head(dc_tbl, 40)
    })

    output$download_cp_plot <- shiny::downloadHandler(
      filename = function() {
        contrast_obj <- selected_contrast()
        label <- if (is.null(contrast_obj) || nrow(contrast_obj) == 0) "contrast" else as.character(contrast_obj$contrast_id[[1]])
        paste0(label, ".clusterprofiler.shiny.pdf")
      },
      content = function(file) {
        split_list <- cp_split()
        if (length(split_list) == 0) {
          grDevices::pdf(file, width = 8, height = 6)
          graphics::plot.new()
          graphics::text(0.5, 0.5, "No clusterProfiler plot available.")
          grDevices::dev.off()
          return(invisible(NULL))
        }
        grDevices::pdf(file, width = 11, height = max(6, 2 + cp_top_n() * 0.4))
        on.exit(grDevices::dev.off(), add = TRUE)
        for (one_df in split_list) {
          p <- plot_cp_top_terms(one_df, top_n = cp_top_n(), colors = cp_colors())
          if (!is.null(p)) print(p + ggplot2::ggtitle(explorer_enrichment_title(one_df)))
        }
        invisible(NULL)
      }
    )

    session$onSessionEnded(function() {
      observe_cp_plots$destroy()
      observe_dc_plots$destroy()
      observe_dc_sample_heatmaps$destroy()
    })
  })
}
