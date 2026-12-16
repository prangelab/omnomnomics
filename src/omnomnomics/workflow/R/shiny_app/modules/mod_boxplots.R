mod_boxplots_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Feature Boxplots"),
    shiny::p("Features come from the filtered DE Table."),
    shiny::fluidRow(
      shiny::column(4, shiny::radioButtons(ns("gene_mode"), "Feature source",
        choices = c("Top N" = "top_n", "Custom features" = "custom"), inline = TRUE)),
      shiny::column(4, shiny::selectInput(ns("group_col"), "Group column", choices = character(0))),
      shiny::column(4, shiny::downloadButton(ns("download_boxplot"), "Download Boxplots PDF"))
    ),
    shiny::conditionalPanel("input.gene_mode === 'top_n'", ns = ns,
      shiny::fluidRow(
        shiny::column(4, shiny::numericInput(ns("top_n"), "Top features", value = 10, min = 1, step = 1)),
        shiny::column(8, shiny::radioButtons(ns("direction"), "Direction",
          choices = c("All" = "all", "Only up" = "up", "Only down" = "down"), inline = TRUE))
      )
    ),
    shiny::conditionalPanel("input.gene_mode === 'custom'", ns = ns,
      shiny::selectizeInput(ns("gene_pick"), "Features", choices = character(0), multiple = TRUE,
        options = list(placeholder = "Search and select features", plugins = list("remove_button")))
    ),
    shiny::uiOutput(ns("page_control")),
    shiny::verbatimTextOutput(ns("status")),
    shiny::plotOutput(ns("boxplot"), height = "auto")
  )
}

mod_boxplots_server <- function(id, project_index, selected_contrast, filtered_table, metadata, plot_settings = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    top_n <- explorer_number(input, "top_n", 10, min = 1)
    vst_matrix <- shiny::reactive(load_vst_matrix(project_index()))

    grouping <- shiny::reactive({
      md <- metadata()
      if (is.null(md) || !ncol(md)) return(list(choices = character(0), preferred = character(0)))
      choices <- colnames(md)[vapply(md, function(col) {
        !is.numeric(col) && length(unique(as.character(col[!is.na(col)]))) >= 2
      }, logical(1))]
      if (!length(choices)) choices <- colnames(md)
      preferred <- if (is.null(plot_settings)) character(0) else plot_settings$group_by()
      if (length(preferred) && preferred %in% colnames(md)) choices <- unique(c(preferred, choices))
      list(choices = choices, preferred = preferred)
    })

    shiny::observeEvent(grouping(), {
      groups <- grouping()
      preferred <- intersect(groups$preferred, groups$choices)
      selected <- head(c(preferred, intersect(input$group_col, groups$choices), groups$choices), 1)
      shiny::updateSelectInput(session, "group_col", choices = groups$choices, selected = selected)
    })

    resolve_features <- function(tbl) {
      vst <- vst_matrix()
      ids <- resolve_heatmap_genes(tbl, vst, top_n = nrow(tbl), include_singleton = TRUE)
      labels <- make.unique(unname(resolve_gene_display_labels(tbl, ids)[ids]))
      stats::setNames(ids, labels)
    }
    features <- shiny::reactive(resolve_features(filtered_table()))
    top_direction <- shiny::reactive({
      if (identical(input$direction, "up")) return(1L)
      if (identical(input$direction, "down")) return(-1L)
      0L
    })

    shiny::observeEvent(list(input$gene_mode, features()), {
      if (!identical(input$gene_mode, "custom")) return()
      choices <- features()
      shiny::updateSelectizeInput(session, "gene_pick", choices = choices,
        selected = intersect(input$gene_pick, choices), server = TRUE)
    })

    selected_features <- shiny::reactive({
      if (identical(input$gene_mode, "custom")) {
        choices <- features()
        return(choices[match(intersect(input$gene_pick, choices), choices)])
      }
      direction <- top_direction()
      if (direction == 0L) return(utils::head(features(), top_n()))
      tbl <- filtered_table()
      lfc <- suppressWarnings(as.numeric(tbl[["log2FoldChange"]]))
      matches <- which(direction * lfc > 0)
      if (!length(matches)) return(character())
      utils::head(resolve_features(tbl[matches, , drop = FALSE]), top_n())
    })

    boxplot_df <- shiny::reactive({
      md <- metadata()
      group_col <- input$group_col
      picked <- selected_features()
      if (is.null(md) || !length(picked) || !length(group_col) || !(group_col %in% colnames(md))) return(NULL)

      vst <- vst_matrix()
      sample_col <- if ("sample_id" %in% colnames(md)) "sample_id" else colnames(md)[[1]]
      sample_ids <- intersect(as.character(md[[sample_col]]), colnames(vst))
      groups <- as.character(md[[group_col]][match(sample_ids, md[[sample_col]])])
      valid <- !is.na(groups) & nzchar(groups)
      sample_ids <- sample_ids[valid]
      groups <- groups[valid]
      if (length(sample_ids) < 2L) return(NULL)
      labels <- names(picked)
      data.frame(
        expression = as.vector(t(vst[unname(picked), sample_ids, drop = FALSE])),
        group = rep(groups, times = length(picked)),
        gene_label = factor(rep(labels, each = length(sample_ids)), levels = labels)
      )
    })

    make_boxplot <- function(df) {
      group_col <- input$group_col
      title_color <- if (is.null(plot_settings)) "#000000" else plot_settings$boxplot_title_color()
      p <- ggplot2::ggplot(df, ggplot2::aes(x = group, y = expression, color = group)) +
        ggplot2::geom_boxplot(outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
        ggplot2::facet_wrap(ggplot2::vars(gene_label), ncol = 3, scales = "free_y") +
        ggplot2::xlab(group_col) +
        ggplot2::ylab("VST abundance") +
        ggplot2::theme_light() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "none",
          strip.background = ggplot2::element_rect(fill = "#EDF2F5", colour = "#CBD7DF"),
          strip.text = ggplot2::element_text(colour = title_color))
      if (!is.null(plot_settings)) {
        p <- p + ggplot2::scale_color_manual(values = plot_settings$colors_for(df$group, group_col))
      }
      p
    }

    features_per_page <- 12L
    page_count <- shiny::reactive(ceiling(length(selected_features()) / features_per_page))
    output$page_control <- shiny::renderUI({
      count <- page_count()
      if (count < 2L) return(NULL)
      shiny::selectInput(session$ns("page"), "Grid page", choices = seq_len(count), selectize = FALSE)
    })
    current_page <- shiny::reactive({
      page <- as.integer(input$page)
      if (length(page) != 1L || is.na(page) || page < 1L || page > page_count()) 1L else page
    })
    displayed_boxplots <- shiny::reactive({
      df <- boxplot_df()
      if (is.null(df)) return(NULL)
      start <- (current_page() - 1L) * features_per_page + 1L
      stop <- min(start + features_per_page - 1L, nlevels(df$gene_label))
      labels <- levels(df$gene_label)[seq.int(start, stop)]
      droplevels(df[df$gene_label %in% labels, , drop = FALSE])
    })

    output$status <- shiny::renderText({
      if (identical(input$gene_mode, "custom") && !length(selected_features())) {
        return("Select one or more features from the filtered DE Table.")
      }
      if (top_direction() != 0L && !length(selected_features())) {
        if (!("log2FoldChange" %in% names(filtered_table()))) {
          return("Direction filtering requires log2FoldChange in the DE Table.")
        }
        direction <- if (top_direction() > 0L) "upregulated" else "downregulated"
        return(paste("No", direction, "features match the current DE Table filters and VST matrix."))
      }
      df <- boxplot_df()
      if (is.null(df)) {
        return("Boxplots unavailable. Check the DE Table filters, VST matrix and sample grouping.")
      }
      count <- nlevels(df$gene_label)
      status <- paste0(count, if (count == 1L) " feature" else " features", " across ",
        nrow(df) / count, " samples and ", length(unique(df$group)), " groups.")
      if (page_count() > 1L) {
        status <- paste0(status, " Showing grid page ", current_page(), " of ", page_count(), ".")
      }
      status
    })

    plot_height <- function() max(360, ceiling(nlevels(displayed_boxplots()$gene_label) / 3) * 260)
    output$boxplot <- shiny::renderPlot({
      df <- displayed_boxplots()
      shiny::req(df)
      make_boxplot(df)
    }, height = plot_height)

    output$download_boxplot <- shiny::downloadHandler(
      filename = function() {
        contrast_obj <- selected_contrast()
        contrast_label <- if (is.null(contrast_obj) || !nrow(contrast_obj)) "contrast" else contrast_obj$contrast_id[[1]]
        paste0(contrast_label, ".boxplots.shiny.pdf")
      },
      content = function(file) {
        df <- boxplot_df()
        grDevices::pdf(file, width = 10, height = 8)
        on.exit(grDevices::dev.off(), add = TRUE)
        if (is.null(df)) {
          graphics::plot.new()
          graphics::text(0.5, 0.5, "No boxplot data available.")
          return(invisible(NULL))
        }
        labels <- levels(df$gene_label)
        pages <- split(labels, (seq_along(labels) - 1L) %/% 9L)
        for (page in pages) {
          print(make_boxplot(df[df$gene_label %in% page, , drop = FALSE]))
        }
      }
    )
  })
}
