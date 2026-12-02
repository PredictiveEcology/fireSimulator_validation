## Spatial skill tests S6 and S7: WHERE ignitions and burns occur, per ELF-year, against historical nulls that leave the scored year out.
## S1-S5 score per-year totals, so they cannot see a model that moves fire without changing how much. Nothing here knows a simulator:
## the functions take cell indices of one grid and, for the model, probabilities per cell; the adapter (readFireSenseHindcast.R) builds them from files.
## An ELF input carries `location = list(ign = ..., burn = ...)` (either part optional); ELFs without it are not scored here.
##   ign:  `grid` (list nrow, ncol, xmin, xmax, ymin, ymax: cells numbered row by row from the top left, as terra), `points` (list by year, as character, of the cells of the
##         observed ignition points: every year of the record), `sim` (list by scored year of `list(domain, cells, p)`: the cells the model gives a probability, the cells
##         of the observed points inside `domain`, and `p`, a matrix cells x runs of the model's probability at them, each run's map normalised to sum 1 over `domain`; see [ignitionYear()]).
##   burn: `nCells` (the scored cells: the ELF's burnable core, numbered 1..nCells), `nRuns`, `obs` (list by year, as character, of the scored cells observed burned: every year of the record),
##         `sim` (list by scored year of `data.frame(cell, run)`: the scored cells a run burned).

## N1 of S6 mixes the smoothed history with a uniform density, so no cell has zero density
ignNullFloor <- 0.1
## Gaussian kernel sd (map units, m) that smooths the historical ignition points into N1 of S6
ignNullBandwidth <- 25000

## The centre of each cell of `grid` listed in `cells`
gridXY <- function(grid, cells) {
  row <- (cells - 1L) %/% grid$ncol; col <- (cells - 1L) %% grid$ncol
  list(x = grid$xmin + (col + 0.5) * (grid$xmax - grid$xmin) / grid$ncol, y = grid$ymax - (row + 0.5) * (grid$ymax - grid$ymin) / grid$nrow)
}

#' A year's ignition map as S6 needs it
#'
#' @param maps A `SpatRaster` with one layer per run: the model's ignition probability per cell (NA where no ignition can occur). @param pts `SpatVector` of the year's observed ignition points.
#' @return `list(domain, cells, p)`: the cells of `maps` that are not NA in every run, the cells of `pts` in `domain` (points where the model has no probability are left out), and the matrix (points x runs)
#'   of each run's probability at them after normalising the run's map to sum 1 over `domain`.
ignitionYear <- function(maps, pts) {
  v <- terra::values(maps)
  domain <- which(rowSums(is.na(v)) == 0)
  cells <- if (NROW(pts)) terra::cellFromXY(maps, terra::crds(pts)) else integer(0)
  cells <- cells[!is.na(cells) & cells %in% domain]
  p <- sweep(v[cells, , drop = FALSE], 2, colSums(v[domain, , drop = FALSE]), "/")
  list(domain = domain, cells = cells, p = p)
}

## The per-year lists `list(scores, runs, ...)` of S6/S7 as one list of tables (years without a result are NULL and dropped); NULL when none
bindYears <- function(out) {
  out <- Filter(Negate(is.null), out)
  if (length(out)) lapply(stats::setNames(names(out[[1]]), names(out[[1]])), function(n) do.call(rbind, lapply(out, `[[`, n)))
}

## The Gaussian kernel of each point of `cells`, summed over every cell of the grid (a vector of length nrow x ncol)
kernelSum <- function(grid, cells, bandwidth) {
  all <- gridXY(grid, seq_len(grid$nrow * grid$ncol)); xy <- gridXY(grid, cells)
  k <- numeric(grid$nrow * grid$ncol)
  for (i in seq_along(cells)) k <- k + exp(-((all$x - xy$x[i])^2 + (all$y - xy$y[i])^2) / (2 * bandwidth^2))
  k
}

#' S6: ignition location
#'
#' Per scored year with observed ignitions in the model's domain: the mean negative log-likelihood per observed ignition point under the model's per-cell ignition probability, each run's map
#' normalised to sum 1 over the ELF (location only: the totals are S1's), averaged over runs. Loss `-log(p)`; skill is `1 - sum(lossModel) / sum(lossNull)` ([skillScore()]) as in S1-S5.
#' N1: the ELF's ignition density from the observed points of all OTHER years (the scored year is left out), smoothed with a Gaussian kernel of sd `bandwidth` (map units, m), mixed
#' with a uniform density (weight `ignNullFloor`) so no cell has zero density, and normalised to sum 1 over the same cells as the model. N0 does not apply.
#' @param elf ELF input list with `location$ign` (see the top of this file). @param bandwidth Kernel sd of N1. @param floor Uniform share of N1.
#' @return `NULL` without `location$ign`, else `list(scores, runs)`: `scores` has `year, null` ("N1"), `lossModel, lossNull`, `runs` has `year, run, lossModel` (each run's own loss).
scoreS6 <- function(elf, bandwidth = ignNullBandwidth, floor = ignNullFloor) {
  g <- elf$location$ign
  if (is.null(g)) return(NULL)
  pts <- g$points; yrs <- intersect(scoredYears(elf), as.integer(names(g$sim)))
  K <- lapply(pts, function(cells) if (length(cells)) kernelSum(g$grid, cells, bandwidth))
  total <- Reduce(`+`, Filter(Negate(is.null), K), 0)
  out <- lapply(yrs, function(y) {
    s <- g$sim[[as.character(y)]]
    if (!length(s$cells)) return(NULL)
    d <- total - (K[[as.character(y)]] %||% 0)
    dens <- d[s$domain]
    nul <- if (sum(dens) > 0) (1 - floor) * dens / sum(dens) + floor / length(s$domain) else rep(1 / length(s$domain), length(s$domain))
    lossRun <- colMeans(-log(s$p))
    list(scores = data.frame(year = y, null = "N1", lossModel = mean(lossRun), lossNull = mean(-log(nul[match(s$cells, s$domain)]))),
         runs = data.frame(year = y, run = seq_along(lossRun), lossModel = lossRun))
  })
  bindYears(out)
}

## Brier score of the probabilities `p` (a vector over the scored cells) against the 0/1 vector `o`
brier <- function(p, o) mean((p - o)^2)
## Area under the ROC curve of the scores `p` for the 0/1 vector `o` (ties count half); NA without both classes
aucOf <- function(p, o) {
  n1 <- sum(o == 1); n0 <- length(o) - n1
  if (n1 == 0 || n0 == 0) NA_real_ else (sum(rank(p)[o == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' S7: burn location
#'
#' Per scored year: the Brier score of the model's per-cell burn probability (the share of runs in which the cell burned) against the cells observed burned, over the scored cells (the ELF's burnable
#' core, the area the other tests count in). Skill is `1 - sum(lossModel) / sum(lossNull)`. N1: the cell's burn frequency over the OTHER years of the record (the scored year is left out), as a probability.
#' The AUC of the model's probability is reported per year (`cal$auc`; NA in a year with no observed burn). Each run alone, as a 0/1 map, gives `runs`.
#' Not scored for an in-sample run (`elf$inSample`, see [scoreS8()]): its fires start where the observed ones did, so the map says nothing of where the model puts fire.
#' @param elf ELF input list with `location$burn` (see the top of this file).
#' @return `NULL` without `location$burn` or for an in-sample run, else `list(scores, runs, cal)`: `scores` has `year, null` ("N1"), `lossModel, lossNull`; `runs` has `year, run, lossModel`; `cal` has `year, auc`.
scoreS7 <- function(elf) {
  b <- elf$location$burn
  if (is.null(b) || isTRUE(elf$inSample)) return(NULL)
  N <- b$nCells; nRuns <- b$nRuns; yrs <- intersect(scoredYears(elf), as.integer(names(b$sim)))
  tot <- tabulate(unlist(b$obs, use.names = FALSE), N); nYr <- length(b$obs)
  out <- lapply(yrs, function(y) {
    oc <- b$obs[[as.character(y)]]; s <- b$sim[[as.character(y)]]
    if (is.null(oc) || nYr < 2) return(NULL)
    o <- tabulate(oc, N); p <- tabulate(s$cell, N) / nRuns; f <- (tot - o) / (nYr - 1)
    lossRun <- vapply(seq_len(nRuns), function(r) { sr <- s$cell[s$run == r]; (length(sr) - 2 * sum(sr %in% oc) + length(oc)) / N }, 0)   # a 0/1 map's Brier score
    list(scores = data.frame(year = y, null = "N1", lossModel = brier(p, o), lossNull = brier(f, o)),
         runs = data.frame(year = y, run = seq_len(nRuns), lossModel = lossRun), cal = data.frame(year = y, auc = aucOf(p, o)))
  })
  bindYears(out)
}

## The 2.5-97.5% range of the skill of each single run: 1 - (the run's losses summed over years) / (the null's)
runSkillRange <- function(runs, scores) {
  nul <- scores$lossNull[match(runs$year, scores$year)]
  s <- vapply(split(seq_len(nrow(runs)), runs$run), function(i) skillScore(runs$lossModel[i], nul[i]), 0)
  quantRange(s[is.finite(s)])
}

## The rows of the page's location table: the pooled row, then one per ELF; cells are `c(value, low, high, NA)` of S6 skill, S7 skill (low, high: range of single runs, or bootstrap for the pooled row) and S7 AUC (median over years)
locationPageRows <- function(results) {
  x <- results[results$test %in% c("S6", "S7"), ]
  if (!nrow(x)) return(list())
  cell <- function(z, tst, m) { r <- z[z$test == tst & z$measure == m, ]; if (nrow(r)) ratioCell(r$value[1], r$lo[1], r$hi[1], NA_real_) else NULL }
  rowOf <- function(label, z) list(elf = label, s6 = cell(z, "S6", "skill"), s7 = cell(z, "S7", "skill"), auc = cell(z, "S7", "auc"))
  c(list(rowOf("all: pooled", x[x$level == "pooled", ])),
    lapply(unique(x$ELF[x$level == "ELF"]), function(id) rowOf(id, x[x$level == "ELF" & x$ELF == id, ])))
}
