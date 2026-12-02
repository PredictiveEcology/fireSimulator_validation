## One self-contained HTML page of the validation: scores table, observed rank, overview, a figure per metric and per ELF.

## one ratio cell of the page's tables: the ratio, the low and high of the single runs (or of the ELFs), and the observed rank
ratioCell <- function(ratio, lo, hi, obsRank) round(c(ratio, lo, hi, obsRank), 3)

#' The validation page
#'
#' Draws the figures of [plotELFPanel()], [plotOverview()] and [plotMetricPanel()] and writes one HTML file with the images
#' inside it (no other files to publish): a sortable table (default: burn rate, highest first) of the burn rate and the five gate ratios with the spread of single runs and the
#' observed rank, a chart of the observed ranks, the overview, one figure per metric and one per ELF, the ELFs ordered by burn rate ([elfOrder()]). The layout is
#' `pageTemplate.html` of the module.
#'
#' @param elfs List of ELF inputs ([runWave1()]); `elf` is the id shown on the page.
#' @param gates The `gates` table of [runWave1()] (its `ELF` values are the ids of `elfs`). Only G2, G4 and G6 are used.
#' @param climate The `climate` table of [runWave1()], for the climate-response table of the page; `NULL`: none.
#' @param climatePooled The `climatePooled` table of [runWave1()] ([climatePooledYears()]): the pooled ELF-years row of the climate table; `NULL`: none.
#' @param results The `results` table of [runWave1()], for the table of S6 and S7 (where ignitions and burns occur) and the table of S8 and S9 (what a fire does once it has escaped, in-sample runs); `NULL` or without such rows: no such table.
#' @param slopeSplit The `slopeSplit` table of [runWave1()], for the table of the climate slope's three parts under the climate table; `NULL`: none.
#' @param bias The `bias` table of [runWave1()] (per ELF and pooled), for the bias table of the page; `NULL`: no bias table.
#' @param file Where to write the page. @param template Path of `pageTemplate.html`.
#' @param title The page title (browser tab and heading). @param subtitle One line under the title. @param label Name of the simulated series in the figures. @param minHa Escape size.
#' @param dpi Resolution of the inlined figures (80 keeps a 16-ELF page near 9 MB).
#' @return `file`, invisibly.
buildValidationPage <- function(elfs, gates, file, template, title = "Hindcast validation", subtitle = "", label = "simulated", minHa, dpi = 80, bias = NULL, climate = NULL, slopeSplit = NULL, climatePooled = NULL, results = NULL) {
  ids <- vapply(elfs, `[[`, "", "elf"); names(elfs) <- ids
  summ <- summariseGates(gates); summ$ELF <- as.character(summ$ELF)
  summ$burnRate <- vapply(elfs[summ$ELF], function(e) e$burnRate %||% NA_real_, 0)      # for elfOrder(); an ELF input without one sorts last
  pl <- lapply(elfs, elfPlots, label = label, minHa = minHa)
  tmp <- tempfile("page"); dir.create(tmp)
  save <- function(p, name, size) {
    size$dpi <- dpi; f <- file.path(tmp, paste0(name, ".png")); do.call(ggplot2::ggsave, c(list(f, p), size))
    paste0("data:image/png;base64,", gsub("\n", "", jsonlite::base64_enc(readBin(f, "raw", file.size(f))), fixed = TRUE))
  }
  img <- c(stats::setNames(lapply(ids, function(id) save(plotELFPanel(elfs[[id]], summ, label, minHa, plots = pl[[id]]), paste0("panel_", id), panelSize)), paste0("panel_", ids)),
           stats::setNames(lapply(names(metrics), function(m) save(plotMetricPanel(pl, summ, m), paste0("metric_", m), metricSize(length(pl)))), paste0("metric_", names(metrics))))
  overview <- save(plotOverview(summ), "overview", overviewSize)
  key <- c(area = "area", top10 = "top10_median", ign = "ignitions", esc = "escapeRate", ape = "areaPerEscape")
  g <- gates[gates$gate %in% c("G2", "G4", "G6"), ]
  rows <- lapply(ids, function(id) {
    z <- summ[summ$ELF == id, ]; gi <- g[g$ELF == id, ]
    r <- list(elf = id, burnRate = z$burnRate, gates = sum(gi$pass %in% TRUE), failed = paste(gi$gate[gi$pass %in% FALSE], collapse = " "))
    for (k in names(key)) r[[k]] <- ratioCell(z[[paste0(key[k], "_ratio")]], z[[paste0(key[k], "_runLo")]], z[[paste0(key[k], "_runHi")]], z[[paste0(key[k], "_obsRank")]])
    r })
  biasRows <- biasPageRows(bias)
  climateRows <- climatePageRows(climate, climatePooled)
  slopeSplitRows <- slopeSplitPageRows(slopeSplit)
  locationRows <- if (!is.null(results)) locationPageRows(results) else list()
  escapeRows <- if (!is.null(results)) escapePageRows(results) else list()
  tpl <- paste(readLines(template, warn = FALSE), collapse = "\n")
  fill <- function(pat, val) tpl <<- sub(pat, val, tpl, fixed = TRUE)
  fill("/*ROWS*/[]", as.character(jsonlite::toJSON(rows, auto_unbox = TRUE, na = "null")))
  fill("/*BIAS*/[]", as.character(jsonlite::toJSON(biasRows, auto_unbox = TRUE, na = "null")))
  fill("/*CLIMATE*/[]", as.character(jsonlite::toJSON(climateRows, auto_unbox = TRUE, na = "null")))
  fill("/*LOCATION*/[]", as.character(jsonlite::toJSON(locationRows, auto_unbox = TRUE, na = "null")))
  fill("/*ESCAPE*/[]", as.character(jsonlite::toJSON(escapeRows, auto_unbox = TRUE, na = "null")))
  fill("/*SLOPESPLIT*/[]", as.character(jsonlite::toJSON(slopeSplitRows, auto_unbox = TRUE, na = "null")))
  fill("/*IMG*/{}", as.character(jsonlite::toJSON(img, auto_unbox = TRUE)))
  tpl <- gsub("__OVERVIEW__", overview, tpl, fixed = TRUE)
  tpl <- gsub("__TITLE__", title, tpl, fixed = TRUE)
  tpl <- gsub("__SUBTITLE__", subtitle, tpl, fixed = TRUE); tpl <- gsub("__NGATES__", "3", tpl, fixed = TRUE)
  tpl <- gsub("__UPDATED__", format(Sys.time(), "%b %d, %H:%M"), tpl, fixed = TRUE)
  writeLines(tpl, file)
  invisible(file)
}
