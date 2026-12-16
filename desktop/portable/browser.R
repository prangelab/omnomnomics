args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
asset_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
app_dir <- file.path(asset_dir, "shiny_app")
session_dir <- getwd()
token <- Sys.getenv("OMNOMNOMICS_BROWSER_TOKEN")
project <- Sys.getenv("OMNOMNOMICS_BROWSER_PROJECT")
Sys.unsetenv(c("OMNOMNOMICS_BROWSER_TOKEN", "OMNOMNOMICS_BROWSER_PROJECT"))
stopifnot(grepl("^[0-9a-f]{64}$", token))

options(omnomnomics.asset.prefix = "explorer-assets/", omnomnomics.project.default = "",
        shiny.autoreload = FALSE)
startup_log <- function(stage) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%OS3"), " ", stage)
}
startup_log("Loading Shiny and R packages")
if (.Platform$OS.type == "windows") {
  stopifnot(file.create(file.path(session_dir, "loading-shiny")))
}
source(file.path(app_dir, "app.R"), chdir = TRUE)
shiny::addResourcePath("explorer-assets", file.path(app_dir, "www"))
shiny::addResourcePath("explorer-launch", file.path(asset_dir, "web"))

host <- NULL
visited <- FALSE
active <- 0L
last_disconnect <- 0L
app_loop <- later::current_loop()

ui <- function(request) {
  if (!identical(request$HTTP_HOST, host)) {
    return(shiny::httpResponse(403L, content = "Open Explorer from its launcher."))
  }
  shiny::tagList(
    shiny::tags$head(
      shiny::tags$meta(name = "referrer", content = "no-referrer"),
      shiny::tags$meta(`http-equiv` = "Content-Security-Policy",
        content = paste("default-src 'self'; script-src 'self' 'unsafe-inline' 'unsafe-eval';",
                        "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:;",
                        "object-src 'none'; frame-src 'none'; base-uri 'none';",
                        "form-action 'none'; connect-src 'self'", paste0("ws://", host))),
      shiny::tags$script(src = "explorer-launch/browser.js")
    ),
    shiny::tags$p(id = "portable-status", "Connecting to the local Explorer…"),
    shiny::tags$div(
      id = "portable-content", hidden = NA,
      app_ui,
      shiny::actionButton("portable_stop", "Stop Explorer")
    )
  )
}

server <- function(input, output, session) {
  request <- session$request
  if (!identical(request$HTTP_HOST, host) ||
      !identical(request$HTTP_ORIGIN, paste0("http://", host))) {
    return(session$close())
  }

  shiny::observeEvent(input$portable_token, {
    if (!identical(input$portable_token, token)) {
      return(session$close())
    }
    if (!visited) {
      stopifnot(file.create(file.path(session_dir, "joined")))
      startup_log("Browser connected")
      visited <<- TRUE
    }
    active <<- active + 1L
    session$onSessionEnded(function() {
      active <<- active - 1L
      last_disconnect <<- last_disconnect + 1L
      disconnect <- last_disconnect
      later::later(function() {
        if (active == 0L && identical(disconnect, last_disconnect)) shiny::stopApp()
      }, 15, loop = app_loop)
    })
    app_server(input, output, session)
    if (nzchar(project)) shiny::updateTextInput(session, "project_loader-de_root", value = project)
    shiny::observeEvent(input$portable_stop, shiny::stopApp(), once = TRUE)
    session$sendCustomMessage("portable-ready", TRUE)
  }, once = TRUE, ignoreNULL = TRUE)
}

ready <- function(url) {
  stopifnot(grepl("^http://127[.]0[.]0[.]1:[0-9]+/?$", url))
  host <<- sub("/$", "", sub("^http://", "", url))
  staged <- file.path(session_dir, "starting")
  writeLines(url, staged)
  stopifnot(file.rename(staged, file.path(session_dir, "ready")))
  startup_log("Loopback listener ready")
}

shiny::runApp(shiny::shinyApp(ui, server), host = "127.0.0.1", port = NULL,
              launch.browser = ready, quiet = TRUE)
