## S8 (size given escape), S9 (shape given escape) and the S7 switch-off for in-sample runs. Synthetic ELFs with a known truth.

test_that("S8: a perfect size model has rho 1 and log ratio 0; a model that sizes fires at random has rho near 0", {
  p <- scoreS8(seedToy("perfect", seed = 2))
  expect_equal(rankCor(p$scores$obsHa, p$scores$simMedian), 1); expect_equal(stats::median(p$scores$log2ratio), 0)
  expect_equal(nrow(p$scores), 39L); expect_equal(nrow(p$runs), 20L); expect_true(all(p$runs$rho == 1 & p$runs$log2ratio == 0))
  s <- scoreS8(seedToy("shuffled", seed = 2))
  expect_lt(abs(rankCor(s$scores$obsHa, s$scores$simMedian)), 0.35)
})

test_that("S8: the simulated size of a fire is the median over runs; the log ratio is sim over observed", {
  e <- seedToy("perfect", nRuns = 3L); e$location$seeded$sizes$ha[e$location$seeded$sizes$run == 3L] <- 4 * e$location$seeded$fires$obsHa     # runs: 1, 1, 4 times observed
  expect_equal(unique(scoreS8(e)$scores$log2ratio), 0)
  e$location$seeded$sizes$ha[e$location$seeded$sizes$run == 2L] <- 4 * e$location$seeded$fires$obsHa                                              # runs: 1, 4, 4
  expect_equal(unique(scoreS8(e)$scores$log2ratio), 2)
})

test_that("S9: the circle holds 2N cells, at the nearest cells to the start", {
  grid <- list(nrow = 40L, ncol = 40L, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000); xy <- gridXY(grid, 1:1600)
  for (k in c(1L, 20L, 80L)) {
    cc <- circleCells(xy, c(xy$x[820], xy$y[820]), k)
    expect_length(cc, k); expect_equal(length(unique(cc)), k)
    d <- (xy$x - xy$x[820])^2 + (xy$y - xy$y[820])^2
    expect_lte(max(d[cc]), min(d[-cc]) + 1e-9)
  }
  expect_length(circleCells(xy, c(0, 0), 5000L), 1600L)              # a circle that holds more than the grid is the grid
})

test_that("S9: a perfect shape has AUC 1 and all its cells inside the circle; a random shape has AUC near 0.5", {
  p <- scoreS9(seedToy("perfect", seed = 3))
  expect_true(all(p$scores$auc == 1)); expect_true(all(p$scores$shareInside == 1)); expect_true(all(p$runs$auc == 1))
  expect_equal(p$scores$nCircle, pmin(2 * p$scores$nObs, 1600L))
  r <- scoreS9(seedToy("random", seed = 3))
  expect_lt(abs(stats::median(r$scores$auc) - 0.5), 0.1)
  expect_true(all(r$scores$shareInside == 1))
})

test_that("S9: the distance-only baseline is 1 for a compact fire, so a perfect model has difference 0 and a random one about -0.5; a fire off its start is 0, so the model that knows it gains 1", {
  p <- scoreS9(seedToy("perfect", seed = 3))
  expect_true(all(p$scores$aucDist > 0.97)); expect_true(all(abs(p$runs$aucDiff) < 0.03))      # ties at the circle's edge count half
  r <- scoreS9(seedToy("random", seed = 3))
  expect_lt(abs(stats::median(r$scores$auc - r$scores$aucDist) + 0.5), 0.1)
  e <- seedToy("perfect", nFires = 5L, seed = 5); xy <- gridXY(e$location$burn$grid, 1:1600)
  ring <- Map(function(s, n) { near <- circleCells(xy, c(xy$x[s], xy$y[s]), 2 * n); setdiff(near, circleCells(xy, c(xy$x[s], xy$y[s]), n)) }, e$location$seeded$fires$start, vapply(split(e$location$seeded$obsCells$cell, e$location$seeded$obsCells$year), length, 0L))
  e$location$seeded$obsCells <- do.call(rbind, Map(function(y, s, b) data.frame(year = y, start = s, cell = b), e$location$seeded$fires$year, e$location$seeded$fires$start, ring))
  e$location$burn$sim <- lapply(stats::setNames(e$location$seeded$fires$year, e$location$seeded$fires$year), function(y) do.call(rbind, lapply(1:20, function(r) data.frame(cell = ring[[match(y, e$location$seeded$fires$year)]], run = r))))
  s <- scoreS9(e)
  expect_true(all(s$scores$aucDist < 0.03)); expect_true(all(s$scores$auc == 1)); expect_true(all(s$runs$aucDiff > 0.97))
})

test_that("S9: the share of the fire inside the circle is reported when the fire is elongated, and its cells outside are not counted", {
  e <- seedToy("perfect", nFires = 1L, seed = 4); n <- 1600L
  e$location$seeded$obsCells <- data.frame(year = 1986L, start = e$location$seeded$fires$start, cell = c(e$location$seeded$obsCells$cell, 1L, 1600L))   # two far cells, burned in every run
  e$location$burn$sim[["1986"]] <- rbind(e$location$burn$sim[["1986"]], data.frame(cell = c(1L, 1600L), run = rep(1:20, each = 2)))
  e$location$seeded$fires$obsHa <- 100 * (e$location$seeded$fires$obsHa / 100 + 2)
  s <- scoreS9(e)$scores
  expect_lt(s$shareInside, 1); expect_equal(s$shareInside, (s$nObs - 2) / s$nObs)
})

test_that("S7 is absent for an in-sample run and present for a normal one; S8 and S9 are the other way round", {
  skip_if_not_installed("kSamples")
  mk <- function(model, inSample) { e <- toyElf(name = "t", perfect = TRUE); s <- seedToy(model, inSample = inSample); e$inSample <- inSample; e$location <- s$location; e }
  expect_null(scoreS7(mk("perfect", TRUE))); expect_false(is.null(scoreS7(mk("perfect", FALSE))))
  a <- runWave1(list(mk("perfect", TRUE)), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results
  expect_false("S7" %in% a$test); expect_true(all(c("S8", "S9") %in% a$test))
  expect_equal(sort(unique(a$measure[a$test == "S8"])), c("log2ratio", "nFires", "rho"))
  expect_equal(sort(unique(a$measure[a$test == "S9"])), c("auc", "aucDiff", "aucDist", "nFires", "shareInside"))
  expect_equal(a$value[a$test == "S8" & a$measure == "rho" & a$level == "ELF"], 1)
  expect_equal(a$value[a$test == "S9" & a$measure == "auc" & a$level == "pooled"], 1)
  expect_equal(a$value[a$test == "S8" & a$measure == "nFires" & a$level == "ELF"], 8)  # the toy ELF scores every fifth year: 8 fires
  b <- runWave1(list(mk("perfect", FALSE)), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results     # the same data, flagged as a normal run
  expect_true("S7" %in% b$test)
  n <- mk("perfect", FALSE); n$location$seeded <- NULL
  expect_false(any(c("S8", "S9") %in% runWave1(list(n), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results$test))
})

test_that("S8 and S9 rows: pooled over ELFs by a bootstrap, the ELF row's range is the single runs'", {
  skip_if_not_installed("kSamples")
  mk <- function(seed) { e <- toyElf(name = paste0("t", seed), perfect = TRUE, seed = seed); s <- seedToy("random", seed = seed); e$inSample <- TRUE; e$location <- s$location; e }
  a <- runWave1(list(mk(1), mk(2), mk(3)), toyMinHa, nBoot = 30, nNull = 19, nPerm = 99)$results
  p <- a[a$test == "S9" & a$measure == "auc" & a$level == "pooled", ]
  expect_equal(p$nELF, 3L); expect_equal(p$nUnits, 3L * 8L); expect_true(is.finite(p$lo) && p$lo <= p$value && p$value <= p$hi)
  e <- a[a$test == "S9" & a$measure == "auc" & a$level == "ELF", ]
  expect_equal(nrow(e), 3L); expect_true(all(e$lo < e$hi))
  expect_equal(a$nUnits[a$test == "S8" & a$measure == "rho" & a$level == "ELF"], rep(8L, 3))
})

test_that("the page's `Given an escape` rows: pooled first, then one per ELF; none without S8 and S9", {
  skip_if_not_installed("kSamples")
  mk <- function(seed) { e <- toyElf(name = paste0("t", seed), perfect = TRUE, seed = seed); s <- seedToy("perfect", seed = seed); e$inSample <- TRUE; e$location <- s$location; e }
  a <- runWave1(list(mk(1), mk(2)), toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)$results
  r <- escapePageRows(a)
  expect_equal(vapply(r, `[[`, "", "elf"), c("all: pooled", "t1", "t2"))
  expect_equal(r[[2]]$rho[1], 1); expect_equal(r[[2]]$auc[1], 1); expect_equal(r[[2]]$diff[1], 0, tolerance = 0.03); expect_equal(r[[2]]$dist[1], 1, tolerance = 0.03); expect_equal(r[[2]]$n8, 8)
  expect_length(escapePageRows(a[!a$test %in% c("S8", "S9"), ]), 0)
})

test_that("the reader: a run is in-sample when every run of every year starts the same fires, from the data", {
  starts <- data.frame(year = rep(c(1986L, 1991L), each = 6), run = rep(rep(1:3, each = 2), 2), fire = 1:2, start = rep(c(11L, 12L), 6), ha = 1)
  sy <- data.frame(year = rep(c(1986L, 1991L), each = 3), run = 1:3)
  expect_true(hindcastInSample(starts, sy))
  starts$start[starts$year == 1991 & starts$run == 2 & starts$fire == 1] <- 99L                       # one run drew another start
  expect_false(hindcastInSample(starts, sy))
  expect_false(hindcastInSample(starts[starts$run != 3, ], sy))                                       # a run with no fire in a year with fires: not the same set of fires
  expect_false(hindcastInSample(NULL, sy)); expect_false(hindcastInSample(starts[integer(0), , drop = FALSE], sy))
})

test_that("readHindcastStarts ties each fire of a rep to its start by order, and stops when the sizes of the two files differ", {
  root <- withr::local_tempdir(); d <- file.path(root, "9.9", 2000, 1); dir.create(d, recursive = TRUE)
  write.csv(data.frame(rep = 1:2, paramSet = 1:2, year = 2000, time = c(2000, 2000.001), ignitions = 2, escapes = 2), file.path(d, "hindcast_reps.csv"), row.names = FALSE)
  write.csv(data.frame(rep = rep(1:2, each = 2), paramSet = rep(1:2, each = 2), fire_id = 1:2, ha = c(10, 20, 30, 40)), file.path(d, "hindcast_sizes.csv"), row.names = FALSE)
  write.csv(data.frame(igLoc = c(5, 7, 5, 7), N = 1, year = rep(c(2000, 2000.001), each = 2), areaBurnedHa = c(10, 20, 30, 40)), file.path(d, "fireSense_burnSummary.csv"), row.names = FALSE)
  s <- readHindcastStarts(root, "9.9", 2000L, sets = 1L)
  expect_equal(s$run, c(1001, 1001, 2002, 2002)); expect_equal(s$fire, c(1, 2, 1, 2)); expect_equal(s$start, c(5, 7, 5, 7)); expect_equal(s$ha, c(10, 20, 30, 40))
  expect_true(hindcastInSample(s, data.frame(year = 2000L, run = c(1001, 2002))))
  write.csv(data.frame(igLoc = c(5, 7, 5, 7), N = 1, year = rep(c(2000, 2000.001), each = 2), areaBurnedHa = c(10, 21, 30, 40)), file.path(d, "fireSense_burnSummary.csv"), row.names = FALSE)
  expect_error(readHindcastStarts(root, "9.9", 2000L, sets = 1L), "do not match")
  expect_null(readHindcastStarts(root, "9.9", 1999L, sets = 1L))                          # no file: no starts, so not in-sample
  write.csv(data.frame(igLoc = numeric(0), N = numeric(0), year = numeric(0), areaBurnedHa = numeric(0)), file.path(d, "fireSense_burnSummary.csv"), row.names = FALSE)
  expect_null(readHindcastStarts(root, "9.9", 2000L, sets = 1L))                          # a year without a fire has a header only
})

test_that("the page has the `Given an escape` table only when S8 and S9 rows exist", {
  skip_if_not_installed("jsonlite"); skip_if_not_installed("kSamples")
  mk <- function(seed) { e <- toyElf(name = paste0("t", seed), perfect = TRUE, seed = seed); s <- seedToy("perfect", seed = seed); e$inSample <- TRUE; e$location <- s$location; e }
  elfs <- list(mk(1), mk(2)); r <- runWave1(elfs, toyMinHa, nBoot = 20, nNull = 19, nPerm = 99)
  page <- function(res) { f <- tempfile(fileext = ".html"); buildValidationPage(elfs, r$gates, f, testthat::test_path("..", "..", "pageTemplate.html"), minHa = toyMinHa, dpi = 30, results = res); paste(readLines(f, warn = FALSE), collapse = "\n") }
  expect_match(page(r$results), 'const ESCAPE = [{"elf":"all: pooled"', fixed = TRUE)
  expect_match(page(r$results[!r$results$test %in% c("S8", "S9"), ]), "const ESCAPE = [];", fixed = TRUE)
})

test_that("writeSeededFires: one observed and one predicted GeoTIFF per seeded fire; only the fire grown from the start, NA off the scored cells", {
  grid <- list(nrow = 20L, ncol = 20L, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = terra::crs("EPSG:3978"))
  gridCell <- setdiff(seq_len(400L), c(42L, 43L))                           # two cells not scored (a lake)
  sc <- function(cells) match(cells, gridCell)                              # grid cell -> scored cell
  obsGrid <- c(41L, 44L, 61L, 62L); st <- 61L
  e <- list(elf = "9.9", inSample = TRUE, location = list(
    burn = list(nCells = length(gridCell), nRuns = 2L, runIds = c(1003L, 2004L), grid = grid, gridCell = gridCell,
                sim = list(`1986` = data.frame(cell = sc(c(61L, 81L, 300L, 61L, 62L)), run = c(1L, 1L, 1L, 2L, 2L), fire = c(1L, 1L, 2L, 2L, 2L)))),
    seeded = list(fires = data.frame(year = 1986L, start = st, obsHa = 7),
                  sizes = data.frame(year = 1986L, run = c(1003L, 2004L), start = st, ha = c(2, 2), fire = c(1L, 2L)),   # in run 2 the fire from this start is fire 2
                  obsCells = data.frame(year = 1986L, start = st, cell = sc(obsGrid)))))
  dir <- withr::local_tempdir()
  f <- writeSeededFires(e, dir, margin = 1L)
  expect_equal(f, data.frame(fireId = "1986_61", year = 1986L, start = 61L, obsHa = 7, obsCells = 4L))
  expect_equal(read.csv(file.path(dir, "9.9", "fires.csv"))$fireId, "1986_61")
  o <- terra::rast(file.path(dir, "9.9", "1986_61", "observed.tif")); p <- terra::rast(file.path(dir, "9.9", "1986_61", "predicted.tif"))
  expect_equal(names(p), c("set1_rep3", "set2_rep4")); expect_true(terra::compareGeom(o, p)); expect_equal(terra::crs(o), grid$crs)
  ## in grid coordinates: cell 41 is row 3, col 1; the window is rows 2-6 (cell 300, row 15, is the other fire of run 1, left out), cols 1-5
  at <- function(r, cells) terra::extract(r, cbind((((cells - 1L) %% 20L) + 0.5) * 100, 2000 - ((cells - 1L) %/% 20L + 0.5) * 100))
  expect_equal(at(o, c(41L, 44L, 61L, 62L, 63L))[, 1], c(1, 1, 1, 1, 0))
  expect_true(all(is.na(at(o, c(42L, 43L))[, 1])))                         # not scored: NA, not 0
  expect_equal(at(p, c(61L, 81L, 62L))$set1_rep3, c(1, 1, 0)); expect_equal(at(p, c(61L, 81L, 62L))$set2_rep4, c(1, 0, 1))
  expect_equal(terra::nrow(o), 5L); expect_equal(terra::ncol(o), 5L)        # rows 2-6, cols 1-5: the fires plus one cell
  e$location$burn$runIds <- NULL
  expect_null(writeSeededFires(e, dir))                                     # no run ids: the fires cannot be tied to their runs
})
