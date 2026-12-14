## Shared climate folder, and scoring per parameter set. Synthetic hindcast folders, no fit inputs.

## a CMD raster stack of `vals` (one layer per year of `years`) written to `dir`
writeToyClimate <- function(dir, elf, years, vals, variable = "CMD", prefix = paste0(variable, "_")) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  g <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3978", vals = 0)
  terra::writeRaster(terra::rast(lapply(vals, function(v) terra::setValues(g, v))) |> stats::setNames(paste0(prefix, years)),
                     file.path(dir, paste0(variable, "_historical_", elf, ".tif")))
  g
}

## the record a hindcast run writes: which climate file it read
writeClimateRecord <- function(root, elf, sourceFile, year = 1986L, set = 1L, variable = "CMD") {
  d <- file.path(root, elf, year, set); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write.csv(data.frame(simYear = 1986:1987, climateYear = 1986:1987, source = c("historical", "historical"),
                       variable = variable, sourceFile = sourceFile, sourceMd5 = "x", layer = 1:2, yearFile = 1986:1987),
            file.path(d, "climateYearsUsed.csv"), row.names = FALSE)
}

test_that("readHindcastCovariate reads the file the run recorded, in a release subfolder", {
  root <- withr::local_tempdir()
  cdir <- file.path(root, "9.9", "climate", "cna-v7.70-1arcmin")
  g <- writeToyClimate(cdir, "9.9", 1986:1987, c(5, 7))
  writeClimateRecord(root, "9.9", file.path(cdir, "CMD_historical_9.9.tif"))
  r <- readHindcastCovariate(root, "9.9", terra::setValues(g, 1))
  expect_equal(r$year, 1986:1987); expect_equal(r$value, c(5, 7))
})

test_that("readHindcastCovariate reads layers named year<YYYY> (canClimateData 1.2.0) and stops on layers with no year", {
  root <- withr::local_tempdir()
  cdir <- file.path(root, "13.1", "climate", "cna-v7.70-1arcmin")
  g <- writeToyClimate(cdir, "13.1", 1986:1987, c(5, 7), prefix = "year")
  writeClimateRecord(root, "13.1", file.path(cdir, "CMD_historical_13.1.tif"))
  r <- readHindcastCovariate(root, "13.1", terra::setValues(g, 1))
  expect_equal(r$year, 1986:1987); expect_equal(r$value, c(5, 7))
  writeToyClimate(file.path(root, "14.1", "climate"), "14.1", c("aa", "bb"), c(5, 7), prefix = "layer_")
  writeClimateRecord(root, "14.1", file.path(root, "14.1", "climate", "CMD_historical_14.1.tif"))
  expect_error(readHindcastCovariate(root, "14.1", terra::setValues(g, 1)), "no year at the end of the layer names layer_aa")
})

test_that("readHindcastCovariate re-anchors a recorded path of another machine at hindcastDir", {
  root <- withr::local_tempdir()
  g <- writeToyClimate(file.path(root, "9.9", "climate", "cna-v7.70-1arcmin"), "9.9", 1986:1987, c(5, 7))
  writeClimateRecord(root, "9.9", "/gpfs/elsewhere/hindcast_X/9.9/climate/cna-v7.70-1arcmin/CMD_historical_9.9.tif")
  expect_equal(readHindcastCovariate(root, "9.9", terra::setValues(g, 1))$value, c(5, 7))
  ## the ELF id is a folder name, not a regex: "9x9" must not match "9.9"
  writeClimateRecord(root, "9.9", "/elsewhere/9x9/9.9/climate/cna-v7.70-1arcmin/CMD_historical_9.9.tif")
  expect_equal(readHindcastCovariate(root, "9.9", terra::setValues(g, 1))$value, c(5, 7))
  ## the older campaigns recorded a file in the year folder
  root2 <- withr::local_tempdir()
  writeToyClimate(file.path(root2, "9.9", 1986, 1, "climate"), "9.9", 1986:1987, c(50, 70))
  writeClimateRecord(root2, "9.9", "/elsewhere/9.9/1986/1/climate/CMD_historical_9.9.tif")
  expect_equal(readHindcastCovariate(root2, "9.9", terra::setValues(g, 1))$value, c(50, 70))
})

test_that("readHindcastCovariate stops with a clear message when the record or the file is missing", {
  root <- withr::local_tempdir()
  g <- writeToyClimate(file.path(root, "9.9", "climate", "cna-v7.70-1arcmin"), "9.9", 1986:1987, c(5, 7))
  expect_error(readHindcastCovariate(root, "9.9", terra::setValues(g, 1)), "climateYearsUsed.csv")
  writeClimateRecord(root, "9.9", "/x/9.9/climate/nope/CMD_historical_9.9.tif", variable = "CMD")
  expect_error(readHindcastCovariate(root, "9.9", terra::setValues(g, 1)), "not there")
  expect_error(readHindcastCovariate(root, "9.9", terra::setValues(g, 1), variable = "Tmax"), "variable 'Tmax'")
})

## One year, two parameter sets in one folder (paramSet column), 3 reps each; set 2 has twice the area of set 1
mkTwoSets <- function(root, elf, years = c(1986L, 1991L)) {
  for (y in years) {
    d <- file.path(root, elf, y, 1); dir.create(d, recursive = TRUE)
    reps <- data.frame(paramSet = rep(1:2, each = 3), rep = rep(1:3, 2), year = y, time = y, ignitions = 10, escapes = 3)
    write.csv(reps, file.path(d, "hindcast_reps.csv"), row.names = FALSE)
    z <- data.frame(paramSet = reps$paramSet, rep = reps$rep, fire_id = 1, ha = 100 * reps$paramSet * (1 + reps$rep))
    write.csv(z, file.path(d, "hindcast_sizes.csv"), row.names = FALSE)
  }
}

test_that("readHindcastSim keeps the paramSet column: a run is paramSet x rep", {
  root <- withr::local_tempdir(); mkTwoSets(root, "9.9", 1986L)
  r <- readHindcastSim(root, "9.9", 1986L, sets = 1L, minHa = toyMinHa)
  expect_equal(sort(unique(r$simYears$run)), c(1001, 1002, 1003, 2001, 2002, 2003))
  expect_equal(r$simYears$paramSet, rep(1:2, each = 3)); expect_equal(r$simSizes$paramSet, rep(1:2, each = 3))
})

test_that("scoreBySet: one row per paramSet x ELF, medians with single-run ranges; the set with more area has the bigger ratio", {
  e <- toyElf(nRuns = 3L, scored = c(1986L, 1991L))
  root <- withr::local_tempdir(); mkTwoSets(root, e$elf)
  s <- readHindcastSim(root, e$elf, c(1986L, 1991L), sets = 1L, minHa = toyMinHa)
  e$simYears <- s$simYears; e$simSizes <- s$simSizes
  out <- scoreBySet(e, nBoot = 20)
  expect_equal(nrow(out), 2L); expect_equal(out$ELF, rep(e$elf, 2)); expect_equal(out$paramSet, 1:2)
  expect_true(all(c("area_ratio", "area_runLo", "area_runHi", "top10_median_ratio", "ignitions_ratio", "escapeRate_ratio",
                    "areaPerEscape_ratio", "annualArea_skillN1", "annualArea_skillN2", "G2", "G4", "G6", "nRuns") %in% names(out)))
  expect_gt(out$area_ratio[2], out$area_ratio[1])
  expect_equal(out$area_ratio[1], gateG2(e$simYears[e$simYears$paramSet == 1, ], e$obsYears, nBoot = 20)$value)   # the module's own gate, on that set's runs
  expect_equal(out$nRuns, c(3L, 3L))
})

## An in-sample ELF with two sets of 2 runs: set 1 sizes and shapes the fires as observed, set 2 is seedToy's "random" model (test-escapes.R)
twoSetSeeded <- function() {
  e <- toyElf(nRuns = 4L, perfect = TRUE)
  setOf <- function(run) ifelse(run <= 2L, 1L, 2L); idOf <- function(run) setOf(run) * 1000L + (run - 1L) %% 2L + 1L
  e$simYears$paramSet <- setOf(e$simYears$run); e$simYears$run <- idOf(e$simYears$run)
  e$simSizes$paramSet <- setOf(e$simSizes$run); e$simSizes$run <- idOf(e$simSizes$run)
  p <- seedToy("perfect", nRuns = 2L, seed = 2); r <- seedToy("random", nRuns = 2L, seed = 2)     # same seed: the same observed fires
  r$location$seeded$sizes$ha <- r$location$seeded$sizes$ha * stats::runif(nrow(r$location$seeded$sizes), 0.1, 10)
  loc <- p$location
  loc$seeded$sizes <- rbind(transform(p$location$seeded$sizes, run = 1000L + run), transform(r$location$seeded$sizes, run = 2000L + run))
  loc$burn$sim <- Map(function(a, b) rbind(a, transform(b, run = run + 2L)), p$location$burn$sim, r$location$burn$sim)
  loc$burn$nRuns <- 4L; loc$burn$runIds <- c(1001L, 1002L, 2001L, 2002L)
  e$location <- loc; e$inSample <- TRUE
  e
}

test_that("elfOfSet keeps the set's seeded sizes and burns, and numbers the burn runs 1..n", {
  e <- twoSetSeeded(); s2 <- elfOfSet(e, 2L)
  expect_equal(sort(unique(s2$location$seeded$sizes$run)), c(2001L, 2002L))
  expect_equal(s2$location$burn$nRuns, 2L); expect_equal(s2$location$burn$runIds, c(2001L, 2002L))
  expect_equal(sort(unique(unlist(lapply(s2$location$burn$sim, `[[`, "run")))), 1:2)
  expect_equal(nrow(s2$location$burn$sim[[1]]), sum(e$location$burn$sim[[1]]$run > 2L))
  e$location$burn$runIds <- NULL
  expect_null(elfOfSet(e, 1L)$location$burn)                     # burns that cannot be split by set are dropped, not scored as the set's
})

test_that("scoreBySet scores S8 and S9 per set for an in-sample ELF: the set that sizes and shapes fires as observed ranks first", {
  out <- scoreBySet(twoSetSeeded(), nBoot = 20)
  expect_true(all(c("S8_rho", "S8_rho_runLo", "S8_rho_runHi", "S8_log2ratio", "S8_nFires", "S9_aucDiff", "S9_auc", "S9_aucDiff_runLo") %in% names(out)))
  expect_equal(out$S8_rho[1], 1); expect_equal(out$S8_log2ratio[1], 0)
  expect_lt(out$S8_rho[2], 0.9)
  expect_gt(out$S9_aucDiff[1], out$S9_aucDiff[2])
  expect_equal(out$S9_auc[1], escapeStats$S9$auc(scoreS9(elfOfSet(twoSetSeeded(), 1L))$scores))   # the module's own S9, on that set's runs
  expect_false("S8_rho" %in% names(scoreBySet({ e <- twoSetSeeded(); e$inSample <- FALSE; e }, nBoot = 20)))   # not in-sample: no S8, S9
})

test_that("burnRunIds: each burn map's run is paramSet x 1000 + rep of the hindcast_reps.csv beside it", {
  d <- file.path(withr::local_tempdir(), "1"); dir.create(d)
  write.csv(data.frame(rep = 1:4, paramSet = c(1L, 2L, 1L, 2L), time = 1986 + (0:3) / 1000), file.path(d, "hindcast_reps.csv"), row.names = FALSE)
  expect_equal(burnRunIds(file.path(d, sprintf("hindcast_burnID_rep%02d.tif", c(1, 2, 4)))), c(1001, 2002, 2004))
  expect_error(burnRunIds(file.path(d, "hindcast_burnID_rep09.tif")), "no rep")
})
