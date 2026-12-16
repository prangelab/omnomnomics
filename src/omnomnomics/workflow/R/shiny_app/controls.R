explorer_number <- function(input, name, default, min = -Inf, max = Inf) {
  current <- shiny::reactiveVal(default)
  shiny::observeEvent(input[[name]], {
    value <- input[[name]]
    if (is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value >= min && value <= max) {
      current(value)
    }
  })
  current
}

default_heatmap_appearance <- function() {
  list(cellheight = NA_real_, cellwidth = NA_real_, border_color = "#DDDDDD")
}

heatmap_plot_size <- function(cells, cell_points, auto) {
  if (!length(cells) || is.na(cell_points)) return(auto)
  ceiling(cells * cell_points * 96 / 72 + 240)
}
