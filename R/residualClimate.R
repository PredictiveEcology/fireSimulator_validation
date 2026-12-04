## Residual climate signal: do the simulation-vs-observation residuals still trend with the year's climate? If a climate variable the
## simulator uses is still related to what it gets wrong, the simulator is missing something.
## Per ELF and scored year the residual is log(simulated / observed), the simulated value being the median over runs, for the annual area burned,
## the mean fire size and the median fire size (fires of `minHa` or more). It is regressed on the within-ELF z-score of each annual climate covariate
## in `elf$covariates` (`data.frame(year, value)` each, named by variable; `elf$covariate` alone is read as one covariate) and on the ELF's own spread-fit climate variable.
## Everything fireSense-specific (the spread coefficients of `elf$fit$params`, their `yearSpreadSD`) is optional: without it those columns are NA.

residualResponses <- c(area = "annual area burned", areaOffset = "annual area burned, offset by minHa", meanSize = "mean fire size", medianSize = "median fire size")

## the covariates of an ELF: `covariates`, else the single `covariate` (named "covariate"), else NULL
covariatesOf <- function(elf) if (!is.null(elf$covariates)) elf$covariates else if (!is.null(elf$covariate)) list(covariate = elf$covariate)

## log(sim / obs) with an offset added to both (0: none); NA where it is not finite (a quantity of 0 without offset)
logRatio <- function(sim, obs, offset = 0) { r <- log((sim + offset) / (obs + offset)); r[!is.finite(r)] <- NA_real_; r }

## The climate variable the spread fit uses (the first of `elf$fit$params` that is a climate term, plain or `_yr`/`_dev`/`_curve`); NA without a fit
ownClimate <- function(elf) {
  p <- elf$fit$params
  if (is.null(p)) return(NA_character_)
  b <- fireSenseUtils::climateTermBase(names(p), fireSenseUtils::climateTermSuffixes)
  b <- b[b %in% names(fireSenseUtils::climateCovRanges)]
  if (length(b)) b[1] else NA_character_
}

#' Residuals of the simulation against the observation, per scored year
#'
#' The residual of a response is `log(simulated / observed)`, the simulated value being the median over runs of the year. Responses: `area` (annual area of the fires of `minHa` or more),
#' `areaOffset` (the same with `minHa` added to both, defined in a year without fire too), `meanSize` and `medianSize` (per run over its fires of `minHa` or more, then the median over runs).
#' Rule for years without fire: a year with observed area 0 has no `area` residual, and no `meanSize` or `medianSize` residual (no observed fire to size); it keeps its `areaOffset`.
#' A simulated size is the median over the runs that have a fire, and is NA with fewer than `minReps` of them. Columns `z_<variable>` are the covariates standardised over the scored years,
#' `z_own` the one of the spread-fit climate variable ([ownClimate()]).
#' @param elf ELF input list ([runWave1()]). @param minHa Smallest fire (ha) scored. @param minReps Fewest runs with a fire a simulated size is taken from.
#' @return `data.frame(ELF, year, obsArea, simArea, obsMeanSize, simMeanSize, obsMedianSize, simMedianSize, r_<response>, z_<variable>, z_own)`, one row per scored year; attribute `own` the spread-fit climate variable.
residualYears <- function(elf, minHa, minReps = 10L) {
  yrs <- scoredYears(elf)
  at <- function(v, y) { x <- v[match(as.character(yrs), as.character(y))]; as.numeric(x) }     # a value per scored year, NA for a year without
  ss <- elf$simSizes[elf$simSizes$ha >= minHa, ]; os <- elf$obsSizes[elf$obsSizes$ha >= minHa, ]
  simSize <- function(f) {
    if (!NROW(ss)) return(rep(NA_real_, length(yrs)))
    run <- tapply(ss$ha, list(ss$year, ss$run), f)                                                  # year x run, NA where the run has no fire
    at(apply(run, 1, function(x) if (sum(!is.na(x)) >= minReps) stats::median(x, na.rm = TRUE) else NA_real_), rownames(run))
  }
  obsSize <- function(f) if (NROW(os)) at(tapply(os$ha, os$year, f), sort(unique(os$year))) else rep(NA_real_, length(yrs))
  d <- data.frame(ELF = elf$elf, year = yrs, obsArea = obsBy(elf, "area50", yrs), simArea = at(tapply(elf$simYears$area50, elf$simYears$year, stats::median), sort(unique(elf$simYears$year))),
                  obsMeanSize = obsSize(mean), simMeanSize = simSize(mean), obsMedianSize = obsSize(stats::median), simMedianSize = simSize(stats::median))
  d$r_area <- logRatio(d$simArea, d$obsArea)
  d$r_areaOffset <- logRatio(d$simArea, d$obsArea, offset = minHa)
  d$r_meanSize <- logRatio(d$simMeanSize, d$obsMeanSize)
  d$r_medianSize <- logRatio(d$simMedianSize, d$obsMedianSize)
  cv <- covariatesOf(elf)
  for (v in names(cv)) d[[paste0("z_", v)]] <- zScore(cv[[v]]$value[match(yrs, cv[[v]]$year)])
  own <- ownClimate(elf)
  d$z_own <- if (!is.na(own) && !is.null(d[[paste0("z_", own)]])) d[[paste0("z_", own)]] else NA_real_
  attr(d, "own") <- own
  d
}

## the slope of `y` on `z` (and its standard error and the n of years), with `z2` also in the model when given; NA with fewer than `minN` finite years or a constant covariate
olsSlope <- function(y, z, z2 = NULL, minN = 8L) {
  d <- data.frame(y = y, z = z); if (!is.null(z2)) d$z2 <- z2
  d <- d[stats::complete.cases(d) & is.finite(d$y), , drop = FALSE]
  out <- c(slope = NA_real_, se = NA_real_, n = nrow(d))
  if (nrow(d) < minN || any(vapply(d[-1], stats::sd, 0) == 0)) return(out)
  f <- stats::coef(summary(stats::lm(if (is.null(z2)) y ~ z else y ~ z + z2, d)))
  if ("z" %in% rownames(f)) out[c("slope", "se")] <- f["z", 1:2]
  out
}

#' Slope of the residuals on each climate covariate, per ELF
#'
#' For each response of [residualYears()] and each covariate (and `own`, the spread-fit climate variable, for an ELF that has one): the slope of the residual on the within-ELF z-score, its standard error and the number of years;
#' `slopeAfterOwn` and `seAfterOwn` are the slope of the covariate with the ELF's own variable also in the model (NA for the own variable itself and for an ELF without one).
#' @param ry [residualYears()]. @param minN Fewest finite years a slope is fitted on.
#' @return `data.frame(ELF, response, covariate, ownVariable, slope, se, n, slopeAfterOwn, seAfterOwn)`; NULL without a covariate.
residualSlopes <- function(ry, minN = 8L) {
  own <- attr(ry, "own"); zs <- grep("^z_", names(ry), value = TRUE)
  if (is.na(own)) zs <- setdiff(zs, "z_own")                      # no spread-fit climate variable: no own-variable rows
  if (!length(zs)) return(NULL)
  do.call(rbind, lapply(names(residualResponses), function(r) do.call(rbind, lapply(zs, function(zc) {
    v <- sub("^z_", "", zc)
    s <- olsSlope(ry[[paste0("r_", r)]], ry[[zc]], minN = minN)
    a <- if (is.na(own) || v %in% c("own", own)) c(slope = NA_real_, se = NA_real_) else olsSlope(ry[[paste0("r_", r)]], ry[[zc]], ry$z_own, minN = minN)
    data.frame(ELF = ry$ELF[1], response = r, covariate = v, ownVariable = own, slope = s[["slope"]], se = s[["se"]], n = as.integer(s[["n"]]),
               slopeAfterOwn = a[["slope"]], seAfterOwn = a[["se"]], row.names = NULL)
  }))))
}

## random-effects (DerSimonian-Laird) summary of slopes `b` with standard errors `se`: c(estimate, se, tau); NAs with none
metaSlope <- function(b, se) {
  k <- length(b)
  if (!k) return(c(est = NA_real_, se = NA_real_, tau = NA_real_))
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  tau2 <- if (k > 1) max(0, (sum(w * (b - fixed)^2) - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  wr <- 1 / (se^2 + tau2)
  c(est = sum(wr * b) / sum(wr), se = sqrt(1 / sum(wr)), tau = sqrt(tau2))
}

#' Pooled residual slope over ELFs
#'
#' Per response and covariate, the median of the ELFs' slopes and the random-effects summary of them (weights from the ELFs' standard errors; [metaSlope()]) with its 95% interval and the between-ELF SD `tau`.
#' `afterOwn` TRUE pools the slopes with the ELF's own variable in the model. The covariate `own` is each ELF's own spread-fit variable.
#' @param slopes [residualSlopes()] of every ELF.
#' @return `data.frame(response, covariate, afterOwn, nELF, medianSlope, metaSlope, metaSE, metaLo, metaHi, tau, nNegative)`; NULL for NULL.
poolResidualSlopes <- function(slopes) {
  if (is.null(slopes)) return(NULL)
  do.call(rbind, lapply(split(slopes, list(slopes$response, slopes$covariate), drop = TRUE), function(x) do.call(rbind, lapply(c(FALSE, TRUE), function(after) {
    b <- if (after) x$slopeAfterOwn else x$slope; se <- if (after) x$seAfterOwn else x$se
    k <- is.finite(b) & is.finite(se) & se > 0
    m <- metaSlope(b[k], se[k])
    data.frame(response = x$response[1], covariate = x$covariate[1], afterOwn = after, nELF = sum(k), medianSlope = if (any(k)) stats::median(b[k]) else NA_real_,
               metaSlope = m[["est"]], metaSE = m[["se"]], metaLo = m[["est"]] - 1.96 * m[["se"]], metaHi = m[["est"]] + 1.96 * m[["se"]], tau = m[["tau"]], nNegative = sum(b[k] < 0), row.names = NULL)
  }))))
}

#' The fitted spread climate term against the fitted year effect
#'
#' For each parameter set of the spread fit (`elf$fit$params`, one row per set) and each climate term that is the year's ELF-median value (`<variable>`, `<variable>_yr`): the SD over the scored years of
#' `coefficient * (value - min) / (max - min)`, the term on the linear-predictor scale as the spread fit uses it (the range from `elf$fit$covMinMax`, else `fireSenseUtils::climateCovRanges`),
#' next to the set's `yearSpreadSD`. `_dev` and `_curve` terms need the pixels' values, which the ELF input does not hold, and are left out. Rows with `level` "ELF" are the medians over the sets.
#' @param elf ELF input list. @return `data.frame(level, ELF, set, term, coefficient, climateSD, yearSpreadSD, ratio)`; NULL for an ELF without spread coefficients or climate terms.
spreadClimateSD <- function(elf) {
  p <- elf$fit$params
  if (is.null(p) || !NROW(p)) return(NULL)
  terms <- names(p)[fireSenseUtils::climateTermBase(names(p), fireSenseUtils::climateSplitYrSuffix) %in% names(fireSenseUtils::climateCovRanges)]
  if (!length(terms)) return(NULL)
  yrs <- scoredYears(elf); cv <- covariatesOf(elf); cmm <- elf$fit$covMinMax
  ysd <- if ("yearSpreadSD" %in% names(p)) p$yearSpreadSD else rep(NA_real_, NROW(p))
  sets <- do.call(rbind, lapply(terms, function(tm) {
    v <- fireSenseUtils::climateTermBase(tm, fireSenseUtils::climateSplitYrSuffix); d <- cv[[v]]
    rg <- if (!is.null(cmm) && tm %in% names(cmm)) range(cmm[[tm]]) else fireSenseUtils::climateCovRanges[[v]]
    x <- if (!is.null(d)) d$value[match(yrs, d$year)] else rep(NA_real_, length(yrs))
    data.frame(level = "set", ELF = elf$elf, set = seq_len(NROW(p)), term = tm, coefficient = p[[tm]],
               climateSD = vapply(p[[tm]], function(b) stats::sd(b * (x - rg[1]) / diff(rg)), 0), yearSpreadSD = ysd, row.names = NULL)
  }))
  sets$ratio <- sets$climateSD / sets$yearSpreadSD
  med <- do.call(rbind, lapply(split(sets, sets$term), function(x)
    data.frame(level = "ELF", ELF = x$ELF[1], set = NA_integer_, term = x$term[1], coefficient = stats::median(x$coefficient), climateSD = stats::median(x$climateSD),
               yearSpreadSD = stats::median(x$yearSpreadSD), ratio = stats::median(x$ratio), row.names = NULL)))
  rbind(sets, med)
}

#' Residual climate signal of a set of ELFs
#'
#' @param elfs List of ELF inputs ([runWave1()]). @param minHa Smallest fire (ha) scored.
#' @return List: `years` ([residualYears()] of every ELF; a covariate an ELF lacks is NA), `slopes` ([residualSlopes()]), `pooled` ([poolResidualSlopes()]),
#'   `spreadSD` ([spreadClimateSD()]); each NULL when no ELF has what it needs.
residualClimateTables <- function(elfs, minHa) {
  ry <- lapply(elfs, residualYears, minHa = minHa)
  slopes <- do.call(rbind, lapply(ry, residualSlopes))
  list(years = as.data.frame(data.table::rbindlist(ry, fill = TRUE)), slopes = slopes, pooled = poolResidualSlopes(slopes),
       spreadSD = do.call(rbind, lapply(elfs, spreadClimateSD)))
}

#' Write the tables of [residualClimateTables()]
#'
#' Each is written to a temporary file in `outDir` and renamed, so a reader never sees a half-written csv. A NULL table is not written.
#' @param res A [residualClimateTables()] list. @param outDir Folder of the csv files.
#' @return `res`, invisibly. Written: `residualClimate_years.csv`, `residualClimate_slopes.csv`, `residualClimate_pooled.csv`, `residualClimate_spreadSD.csv`.
writeResidualClimate <- function(res, outDir) {
  dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
  for (n in names(res)) if (!is.null(res[[n]])) {
    tmp <- tempfile(paste0("residualClimate_", n, "_"), outDir, ".csv")
    utils::write.csv(res[[n]], tmp, row.names = FALSE)
    file.rename(tmp, file.path(outDir, paste0("residualClimate_", n, ".csv")))
  }
  invisible(res)
}
