## Residual climate signal: log(sim / obs) of area and fire sizes against the year's climate. Synthetic ELFs with a known climate response of the observation.

## An ELF over the years 1986-2024 whose observed fires respond to `zObs` with slope `b` (log scale) and whose runs do not. Two observed fires a year (100 and 200 ha times the response),
## so the observed mean and median size are 150 times it. `noFire` years have no observed fire. `cov` are the covariates (named list of z-score-like values).
residToy <- function(b = 0.5, noFire = integer(0), nRuns = 12L, cov = NULL, own = NULL, seed = 1, years = 1986:2024) {
  set.seed(seed)
  z <- as.numeric(scale(sin(seq_along(years) * 1.7) + seq_along(years) / 40 + rnorm(length(years), sd = 0.3)))
  f <- exp(b * z + rnorm(length(years), sd = 0.05)); has <- !years %in% noFire
  obsSizes <- do.call(rbind, lapply(which(has), function(i) data.frame(year = years[i], ha = c(100, 200) * f[i])))
  obsYears <- data.frame(year = years, ignitions = 2, escapes = 2L * has, area50 = ifelse(has, 300 * f, 0))
  g <- expand.grid(year = years, run = seq_len(nRuns))
  simSizes <- do.call(rbind, lapply(1:2, function(k) data.frame(g, ha = c(100, 200)[k] * exp(rnorm(nrow(g), sd = 0.05)))))
  simYears <- data.frame(g, ignitions = 2, escapes = 2L, area50 = tapply(simSizes$ha, paste(simSizes$year, simSizes$run), sum)[paste(g$year, g$run)])
  cv <- if (is.null(cov)) list(CMDsm = data.frame(year = years, value = 100 + 20 * z)) else lapply(cov(z), function(v) data.frame(year = years, value = v))
  list(elf = "resid", simYears = simYears, simSizes = simSizes, obsYears = obsYears, obsSizes = obsSizes, covariate = cv[[1]], covariates = cv,
       fit = if (!is.null(own)) own, z = z)
}
slopeOf <- function(sl, response, covariate) sl[sl$response == response & sl$covariate == covariate, ]

test_that("the injected climate slope is recovered for area and both sizes (the residual is sim over obs, so the slope is minus the response)", {
  e <- residToy(b = 0.5); ry <- residualYears(e, minHa = toyMinHa); sl <- residualSlopes(ry)
  for (r in c("area", "meanSize", "medianSize")) {
    s <- slopeOf(sl, r, "CMDsm")
    expect_equal(s$slope, -0.5, tolerance = 0.06); expect_gt(s$se, 0); expect_equal(s$n, 39L)
  }
  so <- slopeOf(sl, "areaOffset", "CMDsm"); expect_equal(so$n, 39L); expect_true(so$slope < -0.35 && so$slope > -0.5)   # the offset (50 ha on ~300 ha) dilutes it
  expect_equal(slopeOf(sl, "area", "CMDsm")$slope / slopeOf(sl, "area", "CMDsm")$se < -10, TRUE)
  e0 <- residToy(b = 0); expect_lt(abs(slopeOf(residualSlopes(residualYears(e0, toyMinHa)), "area", "CMDsm")$slope), 0.06)
})

test_that("years with no observed fire: no area or size residual, but the offset area residual is defined; they are left out of n", {
  nf <- c(1990L, 2000L, 2010L)
  e <- residToy(noFire = nf); ry <- residualYears(e, toyMinHa)
  expect_true(all(is.na(ry$r_area[ry$year %in% nf]))); expect_true(all(is.na(ry$r_meanSize[ry$year %in% nf]))); expect_true(all(is.na(ry$r_medianSize[ry$year %in% nf])))
  expect_true(all(is.finite(ry$r_areaOffset)))
  expect_equal(ry$r_areaOffset[ry$year == 1990L], log((ry$simArea[ry$year == 1990L] + toyMinHa) / toyMinHa))
  sl <- residualSlopes(ry)
  expect_equal(slopeOf(sl, "area", "CMDsm")$n, 36L); expect_equal(slopeOf(sl, "areaOffset", "CMDsm")$n, 39L)
  expect_equal(slopeOf(sl, "meanSize", "CMDsm")$slope, -0.5, tolerance = 0.07)
})

test_that("a simulated size from fewer than minReps runs with a fire is NA; fires under minHa are ignored", {
  e <- residToy(nRuns = 5L)
  expect_true(all(is.na(residualYears(e, toyMinHa)$r_meanSize))); expect_true(all(is.finite(residualYears(e, toyMinHa, minReps = 5L)$r_meanSize)))
  big <- residualYears(e, 150, minReps = 5L)                                    # only the 200 ha fires count: observed size is 200 times the response
  expect_equal(big$obsMeanSize[1], 200 * residToy(nRuns = 5L)$obsSizes$ha[2] / 200, tolerance = 1e-8)
})

test_that("the slope after the ELF's own variable: a covariate that only follows the own one has none left, the own one has no after-own row", {
  own <- list(params = data.frame(CMDsm = c(1, 2), yearSpreadSD = c(0.1, 0.2)))
  set.seed(2)
  e <- residToy(b = 0.5, cov = function(z) list(CMDsm = 100 + 20 * z, CMD = 500 + 40 * (0.8 * z + 0.6 * rnorm(length(z))), PPTsm = 50 + 10 * rnorm(length(z))), own = own)
  sl <- residualSlopes(residualYears(e, toyMinHa))
  expect_equal(slopeOf(sl, "area", "own")$slope, slopeOf(sl, "area", "CMDsm")$slope)
  expect_equal(unique(sl$ownVariable), "CMDsm")
  cmd <- slopeOf(sl, "area", "CMD")
  expect_lt(cmd$slope, -0.2)                                             # CMD follows the own variable, so the residual trends with it too ...
  expect_lt(abs(cmd$slopeAfterOwn), 0.2); expect_lt(abs(cmd$slopeAfterOwn), abs(cmd$slope))   # ... and does not once the own variable is in the model
  expect_true(is.na(slopeOf(sl, "area", "CMDsm")$slopeAfterOwn)); expect_true(is.na(slopeOf(sl, "area", "own")$slopeAfterOwn))
})

test_that("a model without spread coefficients (or one covariate only) gives NA own-variable columns and no spread table", {
  e <- residToy(); e$covariates <- NULL; e$covariate <- data.frame(year = 1986:2024, value = e$z)
  ry <- residualYears(e, toyMinHa); sl <- residualSlopes(ry)
  expect_true(is.na(attr(ry, "own"))); expect_equal(unique(sl$covariate), "covariate")
  expect_true(all(is.na(sl$slopeAfterOwn)))
  expect_equal(slopeOf(sl, "area", "covariate")$slope, -0.5, tolerance = 0.06)
  expect_null(spreadClimateSD(e))
  expect_null(residualSlopes(residualYears({ x <- residToy(); x$covariates <- NULL; x$covariate <- NULL; x }, toyMinHa)))
})

test_that("a constant covariate or too few years give an NA slope, not an error", {
  e <- residToy(cov = function(z) list(CMDsm = rep(3, length(z)), PPTsm = z))
  sl <- residualSlopes(residualYears(e, toyMinHa))
  expect_true(is.na(slopeOf(sl, "area", "CMDsm")$slope)); expect_equal(slopeOf(sl, "area", "PPTsm")$slope, -0.5, tolerance = 0.06)
  expect_true(is.na(olsSlope(1:5, c(1, 3, 2, 5, 4))[["slope"]]))          # 5 years < minN
})

test_that("spreadClimateSD: SD of coefficient x scaled covariate next to yearSpreadSD, medians over sets; _dev and _curve terms are left out", {
  p <- data.frame(CMDsm = c(2, 4, 6), CMDsm_dev = 1, yearSpreadSD = c(0.2, 0.5, 1))
  e <- residToy(own = list(params = p, covMinMax = data.frame(CMDsm = c(0, 200))))
  x <- 100 + 20 * e$z; sd1 <- stats::sd(x) / 200
  s <- spreadClimateSD(e)
  expect_equal(unique(s$term), "CMDsm"); expect_equal(s$climateSD[s$level == "set"], c(2, 4, 6) * sd1)
  expect_equal(s$ratio[s$level == "set"], c(2, 4, 6) * sd1 / c(0.2, 0.5, 1))
  m <- s[s$level == "ELF", ]; expect_equal(m$climateSD, 4 * sd1); expect_equal(m$yearSpreadSD, 0.5); expect_equal(m$ratio, median(c(2, 4, 6) * sd1 / c(0.2, 0.5, 1)))
  e$fit$covMinMax <- NULL                                              # fixed range of fireSenseUtils::climateCovRanges (0-100)
  expect_equal(spreadClimateSD(e)$climateSD[1], 2 * stats::sd(x) / 100)
  e$fit$params$yearSpreadSD <- NULL; expect_true(all(is.na(spreadClimateSD(e)$yearSpreadSD)))
  e$fit$params <- data.frame(PPT = 1); expect_null(spreadClimateSD(e))
})

test_that("poolResidualSlopes: median and random-effects slope over ELFs; an ELF without a slope is left out", {
  sl <- data.frame(ELF = LETTERS[1:5], response = "area", covariate = "CMD", ownVariable = NA, slope = c(-0.4, -0.5, -0.6, -0.5, NA), se = c(0.1, 0.1, 0.2, 0.1, NA), n = 30L,
                   slopeAfterOwn = c(0.1, NA, NA, NA, NA), seAfterOwn = c(0.1, NA, NA, NA, NA))
  p <- poolResidualSlopes(sl); a <- p[!p$afterOwn, ]
  expect_equal(a$nELF, 4L); expect_equal(a$medianSlope, -0.5); expect_equal(a$nNegative, 4L)
  expect_equal(a$metaSlope, -155 / 325)                   # inverse-variance weighted, no heterogeneity beyond chance (tau 0)
  expect_equal(a$tau, 0); expect_lt(a$metaLo, a$metaSlope); expect_gt(a$metaHi, a$metaSlope)
  expect_equal(p$nELF[p$afterOwn], 1L)
  het <- metaSlope(c(-1, 0, 1, 2), rep(0.1, 4)); expect_equal(het[["est"]], 0.5); expect_equal(het[["tau"]], sqrt(var(c(-1, 0, 1, 2)) - 0.01), tolerance = 1e-8)
  expect_null(poolResidualSlopes(NULL))
})

test_that("residualClimateTables and the writer: four csv tables, written whole; a NULL table is not written", {
  es <- list(residToy(seed = 1, own = list(params = data.frame(CMDsm = 2, yearSpreadSD = 0.3))), { x <- residToy(seed = 2, b = 0.3); x$elf <- "resid2"; x })
  res <- residualClimateTables(es, toyMinHa)
  expect_equal(names(res), c("years", "slopes", "pooled", "spreadSD"))
  expect_equal(sort(unique(res$years$ELF)), c("resid", "resid2")); expect_equal(unique(res$slopes$ELF), c("resid", "resid2"))
  expect_equal(unique(res$spreadSD$ELF), "resid"); expect_equal(res$pooled$nELF[res$pooled$response == "area" & res$pooled$covariate == "CMDsm" & !res$pooled$afterOwn], 2L)
  out <- file.path(withr::local_tempdir(), "o")
  writeResidualClimate(res, out)
  expect_setequal(list.files(out), paste0("residualClimate_", c("years", "slopes", "pooled", "spreadSD"), ".csv"))
  expect_equal(nrow(utils::read.csv(file.path(out, "residualClimate_slopes.csv"))), nrow(res$slopes))
  out2 <- withr::local_tempdir(); res$spreadSD <- NULL; writeResidualClimate(res, out2)
  expect_false(file.exists(file.path(out2, "residualClimate_spreadSD.csv"))); expect_length(list.files(out2), 3L)
})

test_that("readLedgerRow returns the kept sets' coefficients and the covariate ranges; runWave1 returns the residual climate tables", {
  f <- withr::local_tempfile(fileext = ".rds")
  sp <- data.frame(polygonID = "9.9"); sp$params <- list(data.frame(maxAsymptote = c(0.2, 0.21), CMDsm = c(1, 2), yearSpreadSD = c(0.1, 0.2)))
  sp$objFunVal <- list(c(100, 101)); sp$covMinMax_spread <- list(data.frame(CMDsm = c(0, 200)))
  saveRDS(sp, f)
  r <- readLedgerRow(f, "9.9"); expect_equal(r$params$CMDsm, c(1, 2)); expect_equal(r$covMinMax$CMDsm, c(0, 200))
  sp$covMinMax_spread <- NULL; saveRDS(sp, f); expect_null(readLedgerRow(f, "9.9")$covMinMax)
  w <- runWave1(list(toyElf("a", seed = 1), toyElf("b", seed = 2)), toyMinHa, nBoot = 5, nNull = 5, nPerm = 20)
  expect_equal(names(w$residualClimate), c("years", "slopes", "pooled", "spreadSD")); expect_null(w$residualClimate$spreadSD)
  expect_equal(unique(w$residualClimate$slopes$covariate), "covariate")
})
