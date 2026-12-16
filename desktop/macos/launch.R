args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- Sys.getenv("OMNOMNOMICS_DE_APP_PROJECT")
session_dir <- getwd()
app_dir <- args[[1]]
token <- Sys.getenv("OMNOMNOMICS_SESSION")
stopifnot(nzchar(token), nzchar(project))
Sys.unsetenv("OMNOMNOMICS_SESSION")

source(file.path(app_dir, "..", "de_shared", "io.R"))
index <- discover_de_calling(project)
if (!any(vapply(index$analyses, function(a) any(!is.na(a$contrast_index$de_table)), logical(1)))) {
  stop("No readable differential result tables in ", index$de_root)
}
options(omnomnomics.desktop.index = index, omnomnomics.asset.prefix = "explorer-assets/",
        shiny.autoreload = FALSE, shiny.deprecation.messages = FALSE)
source(file.path(app_dir, "app.R"), chdir = TRUE)
shiny::addResourcePath("explorer-assets", file.path(app_dir, "www"))

authorized <- function(request) {
  cookies <- strsplit(as.character(request$HTTP_COOKIE), "; *")[[1L]]
  paste0("omnom_session=", token) %in% cookies
}
ui <- function(request) {
  if (is.null(request$HTTP_COOKIE) || !authorized(request)) return(shiny::h3("Open this project in the desktop app."))
  shiny::tagList(shiny::tags$head(shiny::tags$meta(
    `http-equiv` = "Content-Security-Policy",
    content = paste("default-src 'self'; script-src 'self' 'unsafe-inline' 'unsafe-eval';",
                    "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:;",
                    "font-src 'self' data:; object-src 'none'; frame-src 'none';",
                    "base-uri 'none'; form-action 'none'; connect-src 'self'",
                    paste0("ws://", request$HTTP_HOST))
  )), app_ui)
}
server <- function(input, output, session) {
  request <- session$request
  if (is.null(request$HTTP_COOKIE) || !authorized(request) ||
      !identical(request$HTTP_ORIGIN, paste0("http://", request$HTTP_HOST))) {
    return(session$close())
  }
  app_server(input, output, session)
}
ready <- function(url) {
  pending <- file.path(session_dir, "starting")
  writeLines(url, pending)
  stopifnot(file.rename(pending, file.path(session_dir, "ready")))
}
# A killed window owner cannot run its normal termination handler.
parent_pid <- as.integer(args[[2]])
check_parent <- function() {
  if (!tools::pskill(parent_pid, signal = 0L)) {
    setwd(dirname(session_dir))
    unlink(session_dir, recursive = TRUE)
    quit(save = "no", status = 0L)
  }
  later::later(check_parent, 1)
}
check_parent()
shiny::runApp(shiny::shinyApp(ui, server), host = "127.0.0.1", port = NULL,
              launch.browser = ready, quiet = TRUE)
