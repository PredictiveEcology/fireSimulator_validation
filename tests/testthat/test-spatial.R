## S6 (ignition location), S7 (burn location) and the pooled driest-years score. Synthetic ELFs with a known truth.

## An ELF input with `location`: a 40 x 40 grid of 1 km cells, ignitions drawn from `truth` (cell intensity), the model's map `model` in every run
spatialToy <- function(model, truth, years = 1986:2024, nPer = 8, seed = 1) {
  set.seed(seed)
  grid <- list(nrow = 40L, ncol = 40L, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000)
  n <- grid$nrow * grid$ncol; p <- model / sum(model)
  pts <- lapply(stats::setNames(years, years), function(y) sample.int(n, nPer, replace = TRUE, prob = truth / sum(truth)))
  sim <- lapply(stats::setNames(years, years), function(y) {
    cells <- pts[[as.character(y)]]
    list(domain = seq_len(n), cells = cells, p = matrix(p[cells], length(cells), 3L))
  })
  list(elf = "sp", simYears = data.frame(year = rep(years, each = 3L), run = rep(1:3, length(years))), location = list(ign = list(grid = grid, points = pts, sim = sim)))
}
hotspot <- function() { x <- rep(seq(500, 39500, 1000), 40); y <- rep(seq(39500, 500, -1000), each = 40); 0.02 + exp(-((x - 12000)^2 + (y - 28000)^2) / (2 * 4000^2)) }

test_that("S6: a map that matches the true ignition intensity beats a flat null by a positive skill; a shuffled map does not", {
  truth <- hotspot(); e <- spatialToy(truth, truth)
  r <- scoreS6(e, bandwidth = 4000)
  expect_gt(skillScore(r$scores$lossModel, r$scores$lossNull), 0)
  set.seed(2); shuf <- spatialToy(sample(truth), truth)
  s <- scoreS6(shuf, bandwidth = 4000)
  expect_lt(skillScore(s$scores$lossModel, s$scores$lossNull), 0.02)
  expect_equal(unique(r$scores$null), "N1")
  expect_equal(sort(unique(r$runs$run)), 1:3)
})

test_that("S6: the null of a year leaves that year's points out, and uses every other year's", {
  truth <- hotspot(); e <- spatialToy(truth, truth)
  a <- scoreS6(e, bandwidth = 4000)$scores
  e$location$ign$points[["2000"]] <- rep(1L, 50)                     # change the record of one year only
  b <- scoreS6(e, bandwidth = 4000)$scores
  expect_equal(b$lossNull[b$year == 2000], a$lossNull[a$year == 2000])          # its own null did not see it
  expect_false(isTRUE(all.equal(b$lossNull[b$year == 2001], a$lossNull[a$year == 2001])))   # the other years' nulls did
})

test_that("S6: years without observed ignitions are skipped", {
  truth <- hotspot(); e <- spatialToy(truth, truth)
  e$location$ign$sim[["1990"]]$cells <- integer(0); e$location$ign$sim[["1990"]]$p <- matrix(numeric(0), 0, 3)
  expect_false(1990L %in% scoreS6(e, bandwidth = 4000)$scores$year)
})

## burn toy: 1000 cells; the truth burns a block of cells with probability `pBurn` each year; the model is that probability (or shuffled)
burnToy <- function(model, truth, years = 1986:2024, nRuns = 20L, seed = 1) {
  set.seed(seed); n <- length(truth)
  obs <- lapply(stats::setNames(years, years), function(y) which(stats::runif(n) < truth))
  sim <- lapply(stats::setNames(years, years), function(y) do.call(rbind, lapply(seq_len(nRuns), function(r) { k <- which(stats::runif(n) < model); data.frame(cell = k, run = rep(r, length(k))) })))
  list(elf = "bt", simYears = data.frame(year = rep(years, each = nRuns), run = rep(seq_len(nRuns), length(years))), location = list(burn = list(nCells = n, nRuns = nRuns, obs = obs, sim = sim)))
}

test_that("S7: a model whose burn probability is the truth has positive skill and AUC well above 0.5; a shuffled one has skill about 0 or below", {
  truth <- c(rep(0.3, 100), rep(0.01, 900))
  r <- scoreS7(burnToy(truth, truth, nRuns = 200L))   # many runs: the model's own sampling noise is small beside the 38-year frequency
  expect_gt(skillScore(r$scores$lossModel, r$scores$lossNull), 0)
  expect_gt(stats::median(r$cal$auc), 0.7)
  set.seed(3); s <- scoreS7(burnToy(sample(truth), truth, nRuns = 200L))
  expect_lt(skillScore(s$scores$lossModel, s$scores$lossNull), 0.02)
  expect_lt(stats::median(s$cal$auc), 0.6)
  expect_equal(unique(r$scores$null), "N1"); expect_equal(sort(unique(r$runs$run)), 1:200)
})

test_that("S7: a year's null is the burn frequency of the other years, not its own", {
  truth <- c(rep(0.3, 100), rep(0.01, 900)); e <- burnToy(truth, truth)
  a <- scoreS7(e)$scores
  e$location$burn$obs[["2000"]] <- 1:1000                           # every cell burns in 2000: only the other years' nulls see it
  b <- scoreS7(e)$scores
  expect_equal(b$lossNull[b$year == 2000], 0.0 + brier((tabulate(unlist(e$location$burn$obs[names(e$location$burn$obs) != "2000"]), 1000)) / 38, rep(1, 1000)))
  expect_false(isTRUE(all.equal(b$lossNull[b$year == 2001], a$lossNull[a$year == 2001])))
})

test_that("runWave1 adds S6 and S7 rows (pooled and per ELF, single-run range on the ELF row) when the ELFs have `location`, and none otherwise", {
  skip_if_not_installed("kSamples")
  truth <- hotspot(); bt <- c(rep(0.3, 100), rep(0.01, 900))
  mk <- function(nm, seed) { e <- toyElf(name = nm, perfect = TRUE, seed = seed); e$location <- c(spatialToy(truth, truth, seed = seed)$location, burnToy(bt, bt, seed = seed)$location); e }
  r <- runWave1(list(mk("a", 1), mk("b", 2)), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)
  x <- r$results
  expect_true(all(c("S6", "S7") %in% x$test))
  expect_equal(sort(unique(x$measure[x$test == "S7"])), c("auc", "skill"))
  e7 <- x[x$test == "S7" & x$measure == "skill" & x$level == "ELF", ]
  expect_equal(nrow(e7), 2); expect_true(all(is.finite(e7$lo) & is.finite(e7$hi)))
  expect_equal(x$null[x$test == "S6" & x$level == "pooled"], "N1")
  plain <- runWave1(list(toyElf(name = "c", perfect = TRUE)), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results
  expect_false(any(c("S6", "S7") %in% plain$test))
})

## pooled driest years: ELFs with 20 scored years; the model is the observed area times `k` in every year, so the true pooled ratio is `k`
pooledToy <- function(name, k, seed) {
  set.seed(seed); years <- 1986:2005; cv <- rnorm(20)
  area <- rlnorm(20, 5, 1)
  list(elf = name, covariate = data.frame(year = years, value = cv), obsYears = data.frame(year = years, area50 = area),
       simYears = data.frame(year = rep(years, each = 3L), run = rep(1:3, 20), area50 = rep(area * k, each = 3L)))
}

test_that("pooled driest years: the ratio of a model that is k times the observed is k, for dry and wet years, with an interval from a bootstrap over ELFs", {
  elfs <- lapply(1:6, function(i) pooledToy(paste0("e", i), 2, i))
  p <- climatePooledYears(elfs, nBoot = 50)
  d <- p[p$metric == "dry10", ]
  expect_equal(d$value[d$measure == "ratio"], 2)
  expect_equal(d$value[d$measure == "medianRatio"], 2, tolerance = 0.05)         # the +1 ha moves a log ratio of areas of hundreds of ha by about 0.001
  expect_true(all(d$lo <= 2.05 & d$hi >= 1.95))
  expect_equal(d$nELF[1], 6L); expect_equal(d$nYears[1], 6L * 2L)          # the driest 10% of 20 years: 2 each
  expect_equal(p$value[p$metric == "wetHalf" & p$measure == "ratio"], 2)
  r <- climatePooledResultRows(p)
  expect_equal(unique(r$null), c("dry10Pooled", "wetHalfPooled")); expect_true(all(r$level == "pooled" & r$ELF == "all" & r$test == "C"))
})

test_that("pooled driest years: the bootstrap resamples whole ELFs, and the dry years are those the per-ELF dry10 uses", {
  e <- pooledToy("x", 1, 4); g <- climateYears(e)
  expect_equal(sum(g$dry), 2L)
  elfs <- list(pooledToy("a", 1, 1), pooledToy("b", 4, 2))           # two ELFs with different ratios: a draw of two copies of one ELF gives that ELF's ratio
  p <- climatePooledYears(elfs, nBoot = 200)
  d <- p[p$metric == "dry10" & p$measure == "ratio", ]
  expect_equal(d$lo, 1); expect_equal(d$hi, 4)
  expect_equal(scoreClimateResponse(elfs[[1]])$observed[2], sum(elfs[[1]]$obsYears$area50[match(1986:2005, elfs[[1]]$obsYears$year)][climateYears(elfs[[1]])$dry]))
})

test_that("the page carries the location table and the pooled ELF-years row of the climate table", {
  skip_if_not_installed("jsonlite"); skip_if_not_installed("kSamples")
  truth <- hotspot(); bt <- c(rep(0.3, 100), rep(0.01, 900))
  mk <- function(nm, seed) { e <- toyElf(name = nm, perfect = TRUE, seed = seed); e$location <- c(spatialToy(truth, truth, seed = seed)$location, burnToy(bt, bt, seed = seed)$location); e }
  elfs <- list(mk("a-x", 1), mk("b-y", 2))
  r <- runWave1(elfs, toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)
  f <- tempfile(fileext = ".html")
  buildValidationPage(elfs, r$gates, f, testthat::test_path("..", "..", "pageTemplate.html"), minHa = toyMinHa, dpi = 30, bias = r$bias,
                      climate = r$climate, climatePooled = r$climatePooled, results = r$results)
  h <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_false(grepl("/\\*LOCATION\\*/\\[\\]", h))
  loc <- jsonlite::fromJSON(sub(";.*", "", sub(".*const LOCATION = ", "", h)), simplifyVector = FALSE)
  expect_equal(vapply(loc, `[[`, "", "elf"), c("all: pooled", "a-x", "b-y"))
  cl <- jsonlite::fromJSON(sub(";.*", "", sub(".*const CLIMATE = ", "", h)), simplifyVector = FALSE)
  expect_true("all: pooled ELF-years" %in% vapply(cl, `[[`, "", "elf"))
})

test_that("a year with no observed burn (AUC NA) does not make the ELF's AUC row NA", {
  skip_if_not_installed("kSamples")
  bt <- c(rep(0.3, 100), rep(0.01, 900))
  e <- toyElf(name = "a", perfect = TRUE, seed = 1); e$location <- burnToy(bt, bt, seed = 1)$location
  e$location$burn$obs[["1991"]] <- integer(0)                         # nothing burned in 1991: its AUC is NA
  r <- runWave1(list(e), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results
  a <- r[r$test == "S7" & r$measure == "auc", ]
  expect_true(all(is.finite(a$value)))
})
