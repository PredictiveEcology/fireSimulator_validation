## Climate response: does simulated annual area burned respond to the year's climate as the observed does?
## The fits' spread climate covariate (`elf$covariate`: the ELF median of the year's value, higher = drier, e.g. CMD) is standardised over the scored years.
## Definitions are those of the climate comparison of the extreme-fire-years analysis (climCompare.R); a run is one simulated history of the scored years.

climateMetrics <- c(slope = "climate slope", dry10 = "driest 10% of years", wetHalf = "wetter half of years")
## How each metric is compared with the observed, defined once: a "difference" (sim - obs, 0 is the observed) or a "ratio" (sim / obs, 1 is the observed).
## The per-run value, the observed rank, the `measure` of the results rows and the page's shading all come from this.
climateKind <- c(slope = "difference", dry10 = "ratio", wetHalf = "ratio")
climateRef <- c(difference = 0, ratio = 1)[climateKind]; names(climateRef) <- names(climateKind)

## The scored years of an ELF split by its own climate: `z` (covariate standardised over the scored years), `dry` (z at or above its 90% quantile: the driest 10%), `wet` (z at or below its median: the wetter half).
## NULL without a covariate of every scored year, with fewer than 3 years or no variation. The one place the dry and wet years are chosen (the ELF's own climate and threshold).
climateYears <- function(elf) {
  years <- scoredYears(elf)
  cv <- covariateOf(elf, years)
  if (is.null(elf$covariate) || anyNA(cv) || length(years) < 3 || stats::sd(cv) == 0) return(NULL)
  z <- (cv - mean(cv)) / stats::sd(cv)
  list(years = years, z = z, dry = z >= stats::quantile(z, 0.9), wet = z <= stats::median(z))
}

#' Climate response of one ELF
#'
#' Three comparisons of the simulated with the observed record over the scored years, each computed for every run alone. Area is `area50` (fires of the escape size or
#' more, as the area row of the page); a year a run (or the record) lacks counts as no area. The covariate (`elf$covariate`, higher = drier) is standardised over the scored years,
#' so the observed slope is per standard deviation of the covariate over the scored years.
#' \itemize{
#'   \item `slope`: the slope of log annual area burned on the standardised covariate, years with fire only; reported as the difference sim - obs, in the units of the slope (change in log annual area per standard deviation of the covariate; 0 is the observed response). A ratio of slopes is unstable when the observed slope is near 0, so there is none.
#'   \item `dry10`: the area burned in the driest 10% of the scored years (years at or above the 90% quantile of the covariate over the scored years); sim / obs.
#'   \item `wetHalf`: the area burned in the wetter half of the scored years (covariate at or below its median); sim / obs.
#' }
#' The area ratios use [zeroSafeRatio()]. A slope is NA with fewer than 3 years with fire (the difference is then NA); an observed slope of 0 gives a finite difference. The single runs are summarised by [runSummary()]; the observed rank of the slope is the share of runs with a slope below the observed (difference below 0).
#'
#' @param elf An ELF input list ([runWave1()]); without a `covariate` of the scored years there is no result (`NULL`).
#' @return `data.frame`, one row per metric: `level` ("ELF"), `ELF`, `metric`, `observed` (the observed slope, or area in ha), `simMedian`, `simLo`, `simHi` (median, 2.5% and 97.5% over runs of the run's value), `ratio` (median over runs of the
#'   run's value relative to the observed: the difference sim - obs for the slope, the ratio for the areas), `runLo`, `runHi` (2.5% and 97.5% of the single runs' `ratio`), `obsRank` (share of runs below the observed), `elfLo`, `elfHi` (NA here), `nELF` (1), `nNonFinite` (0), `nRuns`, `nYears`.
scoreClimateResponse <- function(elf) {
  g <- climateYears(elf)
  if (is.null(g)) return(NULL)
  years <- g$years; z <- g$z; dry <- g$dry; wet <- g$wet
  slopeOf <- function(area) { k <- !is.na(area) & area > 0; if (sum(k) < 3) NA_real_ else unname(stats::coef(stats::lm(log(area[k]) ~ z[k]))[2]) }
  values <- function(area) c(slope = slopeOf(area), dry10 = sum(area[dry], na.rm = TRUE), wetHalf = sum(area[wet], na.rm = TRUE))   # area: per scored year, in `years` order
  obs <- values(obsBy(elf, "area50", years))
  ratioTo <- function(v) vapply(names(climateKind), function(m) if (climateKind[[m]] == "difference") v[[m]] - obs[[m]] else zeroSafeRatio(v[[m]], obs[[m]]), 0)
  runs <- lapply(split(elf$simYears, elf$simYears$run), function(r) values(r$area50[match(years, r$year)]))
  v <- do.call(rbind, runs); single <- vapply(runs, ratioTo, numeric(3)); rs <- runSummary(single, at = climateRef); sr <- runSummary(t(v))
  data.frame(level = "ELF", ELF = elf$elf, metric = names(climateMetrics), observed = unname(obs), simMedian = apply(v, 2, stats::median, na.rm = TRUE),
             simLo = sr$runLo, simHi = sr$runHi,
             ratio = apply(single, 1, medFinite), runLo = rs$runLo, runHi = rs$runHi, obsRank = rs$obsRank,
             elfLo = NA_real_, elfHi = NA_real_, nELF = 1L, nNonFinite = 0L, nRuns = length(runs), nYears = length(years), row.names = NULL)
}

#' Climate response of every ELF, and pooled
#'
#' @param elfs List of ELF inputs ([runWave1()]). @return The rows of [scoreClimateResponse()] of every ELF with a covariate, then per metric a pooled row (`level` "pooled", `ELF` "all") from [poolRatios()]:
#'   `ratio` the median over ELFs of the ELF values (the slope's difference, the area ratios), `elfLo`, `elfHi` their 2.5-97.5% range over ELFs, `nELF` the ELFs, `nNonFinite` those left out as not finite. `NULL` when no ELF has a covariate.
climateTable <- function(elfs) {
  x <- do.call(rbind, lapply(elfs, scoreClimateResponse))
  if (is.null(x)) return(NULL)
  pooled <- do.call(rbind, lapply(names(climateMetrics), function(m) {
    pr <- poolRatios(x[x$metric == m, ])
    data.frame(level = "pooled", ELF = "all", metric = m, observed = NA_real_, simMedian = NA_real_, simLo = NA_real_, simHi = NA_real_, ratio = pr$ratio, runLo = NA_real_, runHi = NA_real_, obsRank = pr$obsRank,
               elfLo = pr$elfLo, elfHi = pr$elfHi, nELF = pr$nELF, nNonFinite = pr$nNonFinite, nRuns = NA_integer_, nYears = pr$nYears)
  }))
  out <- rbind(x, pooled); rownames(out) <- NULL
  out
}

## `climate` as rows of the long `results` table of runWave1(): test "C", the metric in `null`, measure "ratio" ("difference" for the slope); `lo` and `hi` are the single-run range (ELF rows) or the range over ELFs (pooled rows)
climateResultRows <- function(climate) {
  if (is.null(climate)) return(NULL)
  p <- climate$level == "pooled"
  longRows(climate, "C", climate$metric, unname(climateKind[climate$metric]), climate$ratio, ifelse(p, climate$elfLo, climate$runLo), ifelse(p, climate$elfHi, climate$runHi))
}

## the rows of the page's climate table: the median of the ELFs, the pooled ELF-years ([climatePooledYears()]: `dry10` and `wetHalf` only), then one per ELF; `slope` is the difference sim - obs, `simSlope` the simulated slope (median, single-run range; no rank), `obsSlope` the observed slope; the areas are ratio cells
climatePageRows <- function(climate, pooled = NULL) {
  if (is.null(climate)) return(list())
  rowOf <- function(label, x) {
    r <- list(elf = label)
    for (m in names(climateMetrics)) { z <- x[x$metric == m, ]; r[[m]] <- rangeCell(z, z$level == "pooled") }
    s <- x[x$metric == "slope", ]
    r$simSlope <- ratioCell(s$simMedian, s$simLo, s$simHi, NA_real_)       # no pooled simulated slope: the cell is empty
    r$ref <- as.list(c(climateRef, simSlope = NA_real_))                    # what each cell is compared with, for the page's shading
    r$obsSlope <- signif(s$observed, 3)
    r
  }
  pooledRow <- if (!is.null(pooled)) {            # the pooled ELF-years: the ratio and the bootstrap range over ELFs, no rank; only the area ratios
    cell <- function(m) { z <- pooled[pooled$metric == m & pooled$measure == "ratio", ]; ratioCell(z$value, z$lo, z$hi, NA_real_) }
    list(list(elf = "all: pooled ELF-years", dry10 = cell("dry10"), wetHalf = cell("wetHalf"), ref = as.list(c(slope = NA_real_, dry10 = 1, wetHalf = 1, simSlope = NA_real_))))
  }
  c(list(rowOf("all: median of ELFs", climate[climate$level == "pooled", ])), pooledRow,
    lapply(unique(climate$ELF[climate$level == "ELF"]), function(id) rowOf(id, climate[climate$level == "ELF" & climate$ELF == id, ])))
}

## What the pooled-years score compares: dry10 and wetHalf, each over the years of its group.
climateGroups <- c(dry10 = "dry", wetHalf = "wet")

#' Driest-years score pooled over ELFs
#'
#' The per-ELF `dry10` rests on about 4 years, so its single-run range is wide, and its pooled row ([climateTable()]) is the median of ELF ratios. This pools the ELF-years instead:
#' every ELF's driest 10% of years (its own covariate and threshold, [climateYears()]) form one set; `wetHalf` is pooled the same way over each ELF's wetter half. For each ELF-year the simulated
#' area is the median over runs of the run's `area50` (a year a run lacks counts as no area) and the observed area is the record's `area50`.
#' Two numbers: `ratio`, the headline, sum(simulated) / sum(observed) over the ELF-years: the area the model burns in those years over the area burned, so large ELFs weigh most, as they do in area;
#' `medianRatio`, exp(median over ELF-years of log((sim + 1) / (obs + 1))) with areas in ha, where every ELF-year counts once (the +1 ha keeps years with no fire finite). `ratio` is the headline because
#' most ELF-years of the wetter half, and some of the driest, have no fire in the model and the record, so `medianRatio` is then exactly 1 and cannot tell a model that burns 2x from one that burns 0.5x.
#' The interval of both is a cluster bootstrap over ELFs: ELFs are drawn with replacement, each with all its years of the group
#' (`nBoot` draws, 2.5% and 97.5% quantiles); years are not resampled apart from their ELF.
#' @param elfs List of ELF inputs ([runWave1()]); ELFs without a usable covariate are left out. @param nBoot Bootstrap draws. @param seed Seed.
#' @return `data.frame`, one row per `metric` (`dry10`, `wetHalf`) and `measure` (`ratio`, `medianRatio`): `value`, `lo`, `hi` (bootstrap), `nELF`, `nYears` (ELF-years). `NULL` when no ELF has a covariate.
climatePooledYears <- function(elfs, nBoot = 999, seed = 1) {
  yrs <- do.call(rbind, lapply(elfs, function(e) {
    g <- climateYears(e)
    if (is.null(g)) return(NULL)
    sim <- vapply(g$years, function(y) { a <- e$simYears$area50[e$simYears$year == y]; if (length(a)) stats::median(a) else 0 }, 0)
    data.frame(ELF = e$elf, year = g$years, sim = sim, obs = obsBy(e, "area50", g$years), dry = g$dry, wet = g$wet)
  }))
  if (is.null(yrs)) return(NULL)
  stat <- function(d) c(ratio = if (sum(d$obs) > 0) sum(d$sim) / sum(d$obs) else NA_real_, medianRatio = exp(stats::median(log((d$sim + 1) / (d$obs + 1)))))
  do.call(rbind, lapply(names(climateGroups), function(m) {
    d <- yrs[yrs[[climateGroups[[m]]]], ]
    if (!nrow(d)) return(NULL)
    byElf <- split(d, d$ELF)
    boot <- withSeed(seed, vapply(seq_len(nBoot), function(b)
      stat(do.call(rbind, byElf[sample(names(byElf), length(byElf), replace = TRUE)])), numeric(2)))
    est <- stat(d); q <- apply(boot, 1, quantRange)
    data.frame(metric = m, measure = names(est), value = unname(est), lo = q[1, ], hi = q[2, ], nELF = length(byElf), nYears = nrow(d), row.names = NULL)
  }))
}

## `climatePooledYears()` as rows of the long `results` table: test "C", the metric + "Pooled" in `null` (`dry10Pooled`, `wetHalfPooled`), level "pooled", ELF "all"; `nUnits` is the ELF-years
climatePooledResultRows <- function(pooled) {
  if (is.null(pooled)) return(NULL)
  data.frame(test = "C", null = paste0(pooled$metric, "Pooled"), level = "pooled", ELF = "all", measure = pooled$measure, value = pooled$value, lo = pooled$lo, hi = pooled$hi,
             nELF = pooled$nELF, nUnits = pooled$nYears, verdict = NA_character_)
}
