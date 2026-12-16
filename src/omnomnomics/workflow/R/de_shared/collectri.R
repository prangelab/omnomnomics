# Load the pinned TF-target network once per analysis and settings combination.
collectri_network_loader <- function(references) {
  cache <- new.env(parent = emptyenv())
  function(species, split_complexes) {
    key <- paste(species, split_complexes)
    if (exists(key, envir = cache, inherits = FALSE)) {
      return(cache[[key]])
    }
    reference <- references[[species]]
    if (is.null(reference) || !file.exists(reference$path)) {
      stop("CollecTRI reference for ", species, " is unavailable. Run `omnomnomics collectri install` before submitting DE.")
    }
    if (!identical(getOption("omnipathr.license", "academic"), "academic")) {
      stop("The bundled CollecTRI reference definition uses OmniPath's academic data terms.")
    }
    sha256 <- digest::digest(file = reference$path, algo = "sha256")
    if (!identical(sha256, reference$sha256)) {
      stop("CollecTRI reference SHA-256 mismatch: ", reference$path)
    }

    raw <- readr::read_tsv(reference$path, show_col_types = FALSE, progress = FALSE)
    raw$evidences <- lapply(raw$evidences, jsonlite::fromJSON, simplifyVector = FALSE)
    interactions <- OmnipathR::only_from(raw, datasets = "collectri", .keep = FALSE)
    complexes <- grepl("COMPLEX", interactions$source, fixed = TRUE)
    source <- interactions$source_genesymbol
    if (!split_complexes) {
      source[complexes] <- ifelse(
        grepl("JUN|FOS", source[complexes]), "AP1",
        ifelse(grepl("REL|NFKB", source[complexes]), "NFKB", NA_character_)
      )
    }
    network <- data.frame(
      source = source,
      target = interactions$target_genesymbol,
      mor = ifelse(interactions$is_stimulation == 1L, 1, -1),
      stringsAsFactors = FALSE
    )
    network <- network[c(which(!complexes), which(complexes)), , drop = FALSE]
    network <- network[!duplicated(network[c("source", "target")]) & stats::complete.cases(network), , drop = FALSE]
    if (!nrow(network)) stop("The verified CollecTRI reference is empty.")

    message("CollecTRI ", species, " static snapshot: ", reference$url,
            " | SHA-256 ", sha256, " | split_complexes=", split_complexes,
            " | ", nrow(network), " signed TF-target pairs")
    cache[[key]] <- network
    network
  }
}
