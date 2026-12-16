mod_settings_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Plot settings"),
    shiny::h4("Heatmaps"),
    shiny::p("These settings apply to the Heatmap tab, QC heatmaps and heatmap PDF exports. Use 0 for automatic sizing."),
    shiny::fluidRow(
      shiny::column(3, shiny::numericInput(ns("cell_height"), "Row height (pt)", 0, min = 0)),
      shiny::column(3, shiny::numericInput(ns("cell_width"), "Column width (pt)", 0, min = 0)),
      shiny::column(3, shiny::checkboxInput(ns("show_borders"), "Show cell grid", TRUE)),
      shiny::column(3, explorer_color_input(ns("border_color"), "Grid colour", default_heatmap_appearance()$border_color))
    ),
    shiny::h4("Sample group colours"),
    shiny::p("Group colours are shared by PCA, boxplots and heatmap annotations."),
    shiny::fluidRow(
      shiny::column(6, shiny::selectInput(ns("group_by"), "Sample grouping", choices = character(0))),
      shiny::column(6, shiny::selectInput(ns("preset"), "Palette preset", choices = c(
        "Teal & coral" = "coastal", "Okabe–Ito" = "okabe_ito", "Muted" = "muted", "Custom gradient" = "gradient"
      )))
    ),
    shiny::conditionalPanel(
      condition = "input.preset === 'gradient'", ns = ns,
      shiny::tags$div(
        class = "explorer-gradient-controls",
        explorer_color_input(ns("gradient_start"), "Gradient start", "#175A81"),
        explorer_color_input(ns("gradient_end"), "Gradient end", "#DA845C")
      ),
      shiny::textOutput(ns("generator"))
    ),
    shiny::h4("Colours per group"),
    shiny::uiOutput(ns("group_colors"), class = "explorer-color-grid"),
    shiny::actionButton(ns("reset_palette"), "Reset to preset"),
    shiny::h4("PCA points"),
    shiny::numericInput(ns("pca_size"), "Point size", value = 6, min = 2, max = 10, step = 0.5),
    shiny::h4("Boxplots"),
    explorer_color_input(ns("boxplot_title_color"), "Panel title colour", "#000000")
  )
}

mod_settings_server <- function(id, metadata) {
  shiny::moduleServer(id, function(input, output, session) {
    pca_size <- explorer_number(input, "pca_size", 6, min = 2, max = 10)
    boxplot_title_color <- shiny::reactive({
      color <- input$boxplot_title_color
      if (length(color) == 1L && grepl("^#[0-9A-Fa-f]{6}$", color)) color else "#000000"
    })
    cell_height <- explorer_number(input, "cell_height", 0, min = 0)
    cell_width <- explorer_number(input, "cell_width", 0, min = 0)
    heatmap_appearance <- shiny::reactive({
      style <- default_heatmap_appearance()
      if (cell_height() > 0) style$cellheight <- cell_height()
      if (cell_width() > 0) style$cellwidth <- cell_width()
      color <- input$border_color
      if (length(color) == 1L && grepl("^#[0-9A-Fa-f]{6}$", color)) style$border_color <- color
      if (identical(input$show_borders, FALSE)) style$border_color <- NA_character_
      style
    })
    group_choices <- shiny::reactive({
      md <- metadata()
      if (is.null(md)) return(character())
      choices <- colnames(md)[vapply(md, function(values) {
        any(!is.na(values) & nzchar(as.character(values)))
      }, logical(1))]
      unique(c(intersect(c("condition", "de_group", "sample_type", "sample_color"), choices), choices))
    })
    observe_group_choices <- shiny::observeEvent(group_choices(), {
      choices <- group_choices()
      shiny::updateSelectInput(session, "group_by", choices = choices, selected = head(choices, 1))
    })

    group_definition <- shiny::reactive({
      md <- metadata()
      column <- input$group_by
      if (is.null(md) || !length(column) || !(column %in% colnames(md))) {
        return(list(column = "", groups = character(0)))
      }
      values <- as.character(md[[column]])
      list(column = column, groups = sort(unique(values[!is.na(values) & nzchar(values)])))
    })

    palette_for <- function(n, column) {
      preset <- input$preset
      if (!length(preset)) preset <- "coastal"
      start <- input$gradient_start
      end <- input$gradient_end
      if (!length(start) || !grepl("^#[0-9A-Fa-f]{6}$", start)) start <- "#175A81"
      if (!length(end) || !grepl("^#[0-9A-Fa-f]{6}$", end)) end <- "#DA845C"
      offset <- match(column, group_choices(), nomatch = 1L) - 1L
      explorer_palette(n, preset, start, end, offset = offset)
    }

    colors_for <- function(values, column) {
      md <- metadata()
      groups <- as.character(values)
      if (!is.null(md) && column %in% colnames(md)) {
        groups <- as.character(md[[column]])
      }
      groups <- sort(unique(groups[!is.na(groups) & nzchar(groups)]))
      colors <- stats::setNames(palette_for(length(groups), column), groups)
      for (group in groups) {
        picked <- input[[explorer_color_id(column, group)]]
        if (length(picked) && grepl("^#[0-9A-Fa-f]{6}$", picked)) colors[[group]] <- picked
      }
      colors
    }

    output$group_colors <- shiny::renderUI({
      definition <- group_definition()
      if (!length(definition$groups)) return(shiny::tags$em("Load a project to choose group colours."))
      colors <- shiny::isolate(colors_for(definition$groups, definition$column))
      shiny::tagList(lapply(definition$groups, function(group) {
        explorer_color_input(session$ns(explorer_color_id(definition$column, group)), group, colors[[group]])
      }))
    })

    observe_preset <- shiny::observeEvent(list(input$preset, input$gradient_start, input$gradient_end, input$reset_palette), {
      definition <- group_definition()
      colors <- palette_for(length(definition$groups), definition$column)
      for (index in seq_along(definition$groups)) {
        session$sendInputMessage(explorer_color_id(definition$column, definition$groups[[index]]), list(value = colors[[index]]))
      }
    }, ignoreInit = TRUE)

    output$generator <- shiny::renderText({
      if (requireNamespace("coloRspacer", quietly = TRUE)) {
        paste("Gradient generator: coloRspacer", utils::packageVersion("coloRspacer"))
      } else {
        "Gradient generator: R colorRampPalette. Uses coloRspacer when installed."
      }
    })

    annotation_colors <- function(annotation) {
      if (is.null(annotation) || !ncol(annotation)) return(NA)
      columns <- names(annotation)
      colors <- lapply(columns, function(column) {
        values <- annotation[[column]]
        if (!is.numeric(values)) return(colors_for(values, column))
        end <- palette_for(2L, column)[[1L]]
        grDevices::colorRampPalette(c("#F7FAFC", end))(4L)
      })
      stats::setNames(colors, columns)
    }

    session$onSessionEnded(function() {
      observe_group_choices$destroy()
      observe_preset$destroy()
    })

    list(
      group_by = shiny::reactive(input$group_by),
      colors_for = colors_for,
      annotation_colors = annotation_colors,
      pca_size = pca_size,
      heatmap_appearance = heatmap_appearance,
      boxplot_title_color = boxplot_title_color
    )
  })
}
