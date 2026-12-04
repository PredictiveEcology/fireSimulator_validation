## Tests S8 and S9, for in-sample hindcasts: what a fire does once it has escaped.
## An in-sample run spreads the OBSERVED escapes from their real start points and years, so S7's whole-ELF AUC is high only because the fires start where the observed ones did (S7 is not scored there).
## S8 asks how big each seeded fire gets, S9 what shape it takes. Nothing here knows a simulator: the adapter (readFireSenseHindcast.R) builds the plain tables below.
## An ELF input carries `inSample = TRUE` and, in `location`, `burn$grid` and `burn$gridCell` (the grid and the grid cell of each scored cell 1..nCells; see the top of spatialTests.R) and
##   seeded: `fires` (`data.frame(year, start, obsHa)`: one row per observed escape that the run seeded, `start` its start as a grid cell, `obsHa` the observed size of the whole fire),
##           `sizes` (`data.frame(year, run, start, ha)`: the final size of the fire that grew from each seeded start, in every run; the fireSense reader adds `fire`, the fire's burn ID in its run),
##           `obsCells` (`data.frame(year, start, cell)`: the scored cells the observed fire burned).

## Squared distance of each cell of `xy` (list x, y) to `centre` (c(x, y))
sqDist <- function(xy, centre) (xy$x - centre[1])^2 + (xy$y - centre[2])^2

#' The `k` cells nearest to a centre: the circle that holds `k` cells
#'
#' @param xy `list(x, y)`, the coordinates of the candidate cells ([gridXY()]). @param centre `c(x, y)`. @param k Cells wanted.
#' @return Indices into `xy` of the `k` nearest cells (fewer if there are fewer); ties at the edge go to the lower index, so the circle always holds exactly `k`.
circleCells <- function(xy, centre, k) {
  d <- sqDist(xy, centre)
  k <- min(k, length(d))
  cand <- which(d <= sort.int(d, partial = k)[k])
  if (length(cand) > k) cand <- cand[order(d[cand], cand)][seq_len(k)]
  cand
}

#' S8: size given escape
#'
#' For each observed escape the run seeded: the final size of the fire that grew from it, the median over runs, against the fire's observed size. Per fire `log2ratio` is `log2(simMedian / obsHa)`.
#' `runs` has each run's own Spearman correlation (`rho`) and median `log2ratio` over the fires, for the single-run range.
#' @param elf ELF input list with `location$seeded` (see the top of this file). @return `NULL` without it, else `list(scores, runs)`: `scores` has `year, start, obsHa, simMedian, log2ratio`, `runs` has `run, rho, log2ratio`.
scoreS8 <- function(elf) {
  sd <- elf$location$seeded
  if (is.null(sd)) return(NULL)
  f <- sd$fires[sd$fires$year %in% scoredYears(elf), c("year", "start", "obsHa"), drop = FALSE]
  key <- paste(f$year, f$start); z <- sd$sizes; zkey <- paste(z$year, z$start)
  f$simMedian <- as.numeric(tapply(z$ha, zkey, stats::median)[key])
  f$log2ratio <- log2(f$simMedian / f$obsHa)
  f <- f[is.finite(f$log2ratio), , drop = FALSE]; key <- paste(f$year, f$start)
  runs <- do.call(rbind, lapply(split(z, z$run), function(r) {
    ha <- r$ha[match(key, paste(r$year, r$start))]
    data.frame(run = r$run[1], rho = rankCor(f$obsHa, ha), log2ratio = stats::median(log2(ha / f$obsHa), na.rm = TRUE)) }))
  list(scores = f, runs = runs)
}

#' S9: shape given escape
#'
#' For each seeded observed fire with `N` observed cells: the circle centred on its start that holds `2N` scored cells ([circleCells()]). In the circle the positives are the cells the fire burned, the negatives the others;
#' each cell is scored by the share of runs that burned it, and the fire's AUC is [aucOf()] (ties count half). Observed cells outside the circle (an elongated fire) are not counted; `shareInside` is the share of the fire's cells that are inside.
#' The baseline, `aucDist`, scores each cell of the circle by its closeness to the start (minus its distance) and takes the same AUC: how much of the model's AUC is just "near the start". The headline is the model's AUC minus the baseline's (`aucDiff`).
#' `runs` has each run's AUC per fire (the cell is the run's 0/1 map), summarised as the median over fires per run, `auc` and `aucDiff`, for the single-run range.
#' @param elf ELF input list with `location$seeded` and `location$burn` (see the top of this file). @return `NULL` without them, else `list(scores, runs)`: `scores` has `year, start, nObs, nCircle, shareInside, auc, aucDist`, `runs` has `run, auc, aucDiff`.
scoreS9 <- function(elf) {
  sd <- elf$location$seeded; b <- elf$location$burn
  if (is.null(sd) || is.null(b)) return(NULL)
  xy <- gridXY(b$grid, b$gridCell); nRuns <- b$nRuns
  f <- sd$fires[sd$fires$year %in% intersect(scoredYears(elf), as.integer(names(b$sim))), c("year", "start"), drop = FALSE]
  burned <- lapply(stats::setNames(unique(f$year), unique(f$year)), function(y) { s <- b$sim[[as.character(y)]]; list(p = tabulate(s$cell, b$nCells) / nRuns, byRun = split(s$cell, factor(s$run, seq_len(nRuns)))) })
  one <- lapply(seq_len(nrow(f)), function(i) {
    oc <- sd$obsCells$cell[sd$obsCells$year == f$year[i] & sd$obsCells$start == f$start[i]]
    if (!length(oc)) return(NULL)
    s0 <- gridXY(b$grid, f$start[i]); circ <- circleCells(xy, c(s0$x, s0$y), 2L * length(oc)); o <- as.integer(circ %in% oc); by <- burned[[as.character(f$year[i])]]
    aucDist <- aucOf(-sqDist(list(x = xy$x[circ], y = xy$y[circ]), c(s0$x, s0$y)), o)        # the baseline: closer to the start is more likely burned
    list(row = data.frame(year = f$year[i], start = f$start[i], nObs = length(oc), nCircle = length(circ), shareInside = sum(o) / length(oc), auc = aucOf(by$p[circ], o), aucDist = aucDist),
         runAuc = vapply(by$byRun, function(cells) aucOf(as.integer(circ %in% cells), o), 0), dist = aucDist)
  })
  one <- Filter(Negate(is.null), one)
  runAuc <- do.call(cbind, lapply(one, `[[`, "runAuc")); runDiff <- sweep(runAuc, 2, vapply(one, `[[`, 0, "dist"))
  list(scores = do.call(rbind, lapply(one, `[[`, "row")),
       runs = data.frame(run = seq_len(nRuns), auc = apply(runAuc, 1, stats::median, na.rm = TRUE), aucDiff = apply(runDiff, 1, stats::median, na.rm = TRUE)))
}

## What each measure of S8 and S9 is on one ELF's fires (a table of `scores`)
escapeStats <- list(S8 = list(rho = function(x) rankCor(x$obsHa, x$simMedian), log2ratio = function(x) stats::median(x$log2ratio)),
                    S9 = list(aucDiff = function(x) stats::median(x$auc - x$aucDist, na.rm = TRUE), auc = function(x) stats::median(x$auc, na.rm = TRUE),
                              aucDist = function(x) stats::median(x$aucDist, na.rm = TRUE), shareInside = function(x) stats::median(x$shareInside)))

#' The `results` rows of S8 and S9
#'
#' Per ELF the measure on its fires, with the 2.5-97.5% range over single runs (`rho`, `log2ratio`, `auc`; the single runs' own values of `runs`), and `nFires`; pooled, the median over ELFs of the ELF values with a
#' bootstrap over ELFs and, within each, over fires ([bootstrapPooled()]).
#' @param scores,runs Named lists (`S8`, `S9`) of the tables of [scoreS8()] and [scoreS9()], each bound over ELFs with an `ELF` column; a test that is `NULL` has no rows. @param nBoot,seed Bootstrap.
#' @return `data.frame(test, null, level, ELF, measure, value, lo, hi, nELF, nUnits, verdict)`, `NULL` without either test.
escapeResultRows <- function(scores, runs, nBoot, seed) {
  rows <- lapply(names(Filter(Negate(is.null), scores)), function(tst) {
    d <- scores[[tst]]; st <- escapeStats[[tst]]; g <- split(d, d$ELF)
    fin <- function(x) x[is.finite(x[[if (tst == "S8") "log2ratio" else "auc"]]), , drop = FALSE]     # a fire with no AUC (no observed cell in its circle) is left out, as it has no score
    g <- lapply(g, fin); d <- do.call(rbind, g)
    p <- bootstrapPooled(d, function(df) vapply(st, function(f) stats::median(vapply(split(df, df$ELF), f, 0), na.rm = TRUE), 0), nBoot, seed)
    pooled <- data.frame(level = "pooled", ELF = "all", measure = names(st), value = p$est, lo = p$lo, hi = p$hi, nELF = length(g), nUnits = nrow(d))
    range <- function(r, m, i) if (m %in% names(r)) quantRange(r[[m]])[i] else NA_real_            # the single runs' range, where the measure has one
    perE <- do.call(rbind, lapply(names(g), function(id) {
      r <- runs[[tst]]; r <- r[r$ELF == id, ]
      data.frame(level = "ELF", ELF = id, measure = names(st), value = vapply(st, function(f) f(g[[id]]), 0),
                 lo = vapply(names(st), range, 0, r = r, i = 1), hi = vapply(names(st), range, 0, r = r, i = 2), nELF = 1L, nUnits = nrow(g[[id]])) }))
    vals <- rbind(pooled, perE)
    n <- vals[!duplicated(vals[c("level", "ELF")]), ]; n$measure <- "nFires"; n$value <- n$nUnits; n$lo <- n$hi <- NA_real_
    vals <- rbind(vals, n)
    longRows(vals, tst, NA_character_, vals$measure, vals$value, vals$lo, vals$hi, nUnits = vals$nUnits)
  })
  if (length(rows)) do.call(rbind, rows)
}

## The rows of the page's "Given an escape" table: the pooled row, then one per ELF; cells are `c(value, low, high, NA)` ([ratioCell()]) of S8 rho and size log ratio, S9 AUC minus the distance-only AUC, the AUC, the distance-only AUC and the share of the fire inside the circle; `n8`, `n9` the fires
escapePageRows <- function(results) {
  n <- function(z, tst) { r <- z[z$test == tst & z$measure == "nFires", ]; if (nrow(r)) r$value[1] }
  pageRowsOf(results, c("S8", "S9"), function(label, z)
    list(elf = label, rho = resultCell(z, "S8", "rho"), size = resultCell(z, "S8", "log2ratio"), n8 = n(z, "S8"), diff = resultCell(z, "S9", "aucDiff"), auc = resultCell(z, "S9", "auc"),
         dist = resultCell(z, "S9", "aucDist"), inside = resultCell(z, "S9", "shareInside"), n9 = n(z, "S9")))
}

#' The seeded fires as maps: each observed fire and the runs' fires grown from its start
#'
#' For other scores of the same fires (e.g. a fractions skill score): per seeded observed escape, the cells S8 and S9 score, as GeoTIFFs on the hindcast grid, cropped to the observed and
#' simulated fire plus `margin` cells. A cell is 1 where the fire burned it, 0 where it is a scored cell (the ELF's burnable core) that did not burn, and NA where it is not scored (not burnable,
#' or outside the core), as in S9. `observed.tif` has one layer; `predicted.tif` one per run, named `set<paramSet>_rep<rep>`, holding only the fire that grew from this start in that run
#' (its burn ID), not the other fires of the year. Files go to `<dir>/<ELF>/<year>_<start>/`, with `<dir>/<ELF>/fires.csv` (`fireId`, `year`, `start`: the start cell of the grid, `obsHa`:
#' the observed size of the whole fire on burnable cells, as S8, `obsCells`: its scored cells, as in `observed.tif`).
#' @param elf ELF input list with `location$seeded` (with `fire` in `sizes`) and `location$burn` (with `runIds`, `fire` in `sim` and `crs` in `grid`), as [readFireSenseHindcast()] builds it.
#' @param dir Folder. @param margin Cells around the fires. @return The `fires.csv` table, invisibly; `NULL` for an ELF without them.
writeSeededFires <- function(elf, dir, margin = 10L) {
  sd <- elf$location$seeded; b <- elf$location$burn
  if (is.null(sd) || is.null(b$runIds) || !"fire" %in% names(sd$sizes)) return(invisible(NULL))
  g <- b$grid; tmpl <- terra::rast(nrows = g$nrow, ncols = g$ncol, extent = terra::ext(g$xmin, g$xmax, g$ymin, g$ymax), crs = g$crs)
  scored <- rep(NA_integer_, terra::ncell(tmpl)); scored[b$gridCell] <- 0L
  bands <- with(hindcastRunParts(b$runIds), paste0("set", paramSet, "_rep", rep))
  out <- file.path(dir, elf$elf); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  rows <- lapply(seq_len(nrow(sd$fires)), function(i) {
    y <- sd$fires$year[i]; st <- sd$fires$start[i]; s <- b$sim[[as.character(y)]]
    obs <- b$gridCell[sd$obsCells$cell[sd$obsCells$year == y & sd$obsCells$start == st]]
    if (!length(obs) || is.null(s)) return(NULL)
    z <- sd$sizes[sd$sizes$year == y & sd$sizes$start == st, , drop = FALSE]
    sim <- lapply(seq_len(b$nRuns), function(r) b$gridCell[s$cell[s$run == r & s$fire %in% z$fire[z$run == b$runIds[r]]]])
    all <- c(obs, unlist(sim)); rr <- range(terra::rowFromCell(tmpl, all)); cc <- range(terra::colFromCell(tmpl, all))
    r <- terra::crop(tmpl, terra::ext(tmpl, cells = terra::cellFromRowColCombine(tmpl, c(max(1L, rr[1] - margin), min(g$nrow, rr[2] + margin)),
                                                                                   c(max(1L, cc[1] - margin), min(g$ncol, cc[2] + margin)))))
    win <- terra::cells(tmpl, terra::ext(r))                                        # the window's cells of the grid, in the order of r's values
    layer <- function(cells) { v <- scored[win]; v[match(cells, win)] <- 1L; v }
    id <- paste0(y, "_", st); d <- file.path(out, id); dir.create(d, showWarnings = FALSE)
    wr <- function(x, nm, f) { names(x) <- nm; terra::writeRaster(x, file.path(d, f), datatype = "INT1U", gdal = "COMPRESS=DEFLATE", overwrite = TRUE) }
    wr(terra::setValues(r, layer(obs)), "observed", "observed.tif")
    wr(terra::rast(lapply(sim, function(cl) terra::setValues(r, layer(cl)))), bands, "predicted.tif")
    data.frame(fireId = id, year = y, start = st, obsHa = sd$fires$obsHa[i], obsCells = length(obs))
  })
  fires <- do.call(rbind, rows)
  utils::write.csv(fires, file.path(out, "fires.csv"), row.names = FALSE)
  invisible(fires)
}
