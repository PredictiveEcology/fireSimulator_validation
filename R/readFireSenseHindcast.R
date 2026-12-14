## fireSense-specific reader. Everything else in R/ takes plain tables; this file turns FireSenseTesting hindcast outputs
## (/mnt/fast/outputs/hindcast<ledgerSuffix>/<ELF>/<year>/<set>/), the fit ledger and NFDB/NBAC observations into the ELF input
## list that runWave1() takes. Observed fire uses fireSenseUtils::hindcastObserved(coreStart = TRUE), the fit's own escape
## definition (escapeSizeHa, fireCauses) and start rule: a fire belongs to the ELF when its start is in the core, at its whole extent.

fread0 <- function(f) if (file.exists(f)) data.table::fread(f)

#' Which scored years of an ELF have every set finished?
#'
#' A set is finished when `hindcast_reps.csv`, `hindcast_sizes.csv`, `hindcast_observed.csv` and `hindcast_observedSizes.csv` exist.
#' @param hindcastDir,elf,years,sets Where to look. @return Integer years with all `sets` finished.
hindcastFinishedYears <- function(hindcastDir, elf, years = seq(1986L, 2021L, 5L), sets = 1:5) {
  need <- c("hindcast_reps.csv", "hindcast_sizes.csv", "hindcast_observed.csv", "hindcast_observedSizes.csv")
  years[vapply(years, function(y) all(vapply(sets, function(s) all(file.exists(file.path(hindcastDir, elf, y, s, need))), TRUE)), TRUE)]
}

## The parameter set of the rows of a hindcast file (its `paramSet` column when it has one, else the set folder `s`) and the run (`set * 1000 + rep`)
hindcastSet <- function(x, s) if ("paramSet" %in% names(x)) as.integer(x$paramSet) else rep(as.integer(s), NROW(x))
hindcastRun <- function(x, s) hindcastSet(x, s) * 1000L + x$rep
## The set and rep of runs numbered by hindcastRun()
hindcastRunParts <- function(run) data.frame(paramSet = run %/% 1000L, rep = run %% 1000L)

## The reps and the fire sizes of one set folder `d`
readHindcastSetFiles <- function(d) list(reps = fread0(file.path(d, "hindcast_reps.csv")), sizes = fread0(file.path(d, "hindcast_sizes.csv")))

## The values of the raster of the polygons `v` (field `field`) on `template`: NA where no polygon is
rasterizedValues <- function(v, template, field = 1) terra::values(terra::rasterize(v, template, field = field, background = NA))[, 1]

#' Simulated side: one row per run-year, and the simulated fire sizes
#'
#' Reads `hindcast_reps.csv` and `hindcast_sizes.csv` of every set. A run is a rep of a set (`run = set * 1000 + rep`). The set is the
#' `paramSet` column of the files when they have one (several parameter sets in one folder), else the set folder. `simYears` and `simSizes` carry it as `paramSet`.
#' `area50` is the area of the run's fires of `minHa` or more. An escape is a fire of `minHa` or more, so `escapes` counts the
#' fires of `hindcast_sizes.csv` of that size (not the hindcast's `escapes` column, which is the fit's ignition-point definition
#' and differs from the count of fires by size). A run-year with no such fire has 0 escapes.
#' @param hindcastDir,elf,years,sets As [hindcastFinishedYears()]. @param minHa Escape size.
#' @return `list(simYears, simSizes)`.
readHindcastSim <- function(hindcastDir, elf, years, sets = 1:5, minHa) {
  both <- lapply(years, function(y) lapply(sets, function(s) {
    d <- file.path(hindcastDir, elf, y, s)
    f <- readHindcastSetFiles(d); r <- f$reps; z <- f$sizes
    list(reps = data.frame(year = y, run = hindcastRun(r, s), paramSet = hindcastSet(r, s), ignitions = r$ignitions),
         sizes = data.frame(year = rep(y, NROW(z)), run = if (NROW(z)) hindcastRun(z, s) else integer(0), paramSet = if (NROW(z)) hindcastSet(z, s) else integer(0),
                            ha = if (NROW(z)) z$ha else numeric(0)))
  }))
  flat <- unlist(both, recursive = FALSE)
  simYears <- do.call(rbind, lapply(flat, `[[`, "reps")); simSizes <- do.call(rbind, lapply(flat, `[[`, "sizes"))
  big <- simSizes[simSizes$ha >= minHa, ]
  key <- paste(simYears$year, simYears$run); a <- tapply(big$ha, paste(big$year, big$run), sum)
  simYears$area50 <- ifelse(is.na(a[key]), 0, a[key])
  n <- table(paste(big$year, big$run)); simYears$escapes <- ifelse(is.na(n[key]), 0L, as.integer(n[key]))
  list(simYears = simYears, simSizes = simSizes)
}

#' The hindcast burn map: NA where the simulation cannot burn, over the whole simulated landscape
#' @param hindcastDir,elf As above. @return `SpatRaster`, read once for [hindcastCore()] and [hindcastFlammable()].
hindcastBurnMap <- function(hindcastDir, elf) terra::rast(Sys.glob(file.path(hindcastDir, elf, "*", "*", "hindcast_burnMap.tif"))[1])

#' The ELF core on the hindcast grid (1 where the simulation can burn, NA elsewhere)
#'
#' The core is the cells of the ELF's `rtml` raster that [fireSenseUtils::inELFCore()] puts in the core (the rule of the fit and the burn).
#' @param hindcastDir,elf As above. @param inputsDir Where the ELF inputs are (`<inputsDir>/<ELF>/rtml_<ELF>.tif` on the GPSC, `<inputsDir>/<ELF>/NRV/370/1/rtml_<ELF>.tif` where an NRV run has been made).
#' @param burnMap [hindcastBurnMap()].
#' @return `SpatRaster`.
hindcastCore <- function(hindcastDir, elf, inputsDir = "/mnt/fast/inputs", burnMap = hindcastBurnMap(hindcastDir, elf)) {
  rtml <- file.path(inputsDir, elf, c("", "NRV/370/1"), paste0("rtml_", elf, ".tif"))
  core <- fireSenseUtils::inELFCore(seq_len(terra::ncell(burnMap)), terra::rast(rtml[file.exists(rtml)][1]), grid = burnMap)
  terra::setValues(burnMap, ifelse(core & !is.na(terra::values(burnMap)[, 1]), 1, NA))
}

#' The burnable cells of the hindcast grid, core and buffer (1 where the simulation can burn, NA elsewhere)
#'
#' @param burnMap [hindcastBurnMap()]. @return `SpatRaster`, the `flammableRTM` [observedRecord()] needs.
hindcastFlammable <- function(burnMap) terra::ifel(is.na(burnMap), NA, 1)

#' Observed fire of every year of the record, with the fit's definitions
#'
#' [fireSenseUtils::hindcastObserved()] (`coreStart = TRUE`) for each year on NFDB points and NBAC polygons: the fires that
#' start in the core, each at its whole extent (core and buffer); escapes are the polygons of `fireCauses` of `escapeSizeHa` or more
#' (whole polygon). A [reproducible::Cache()] in `cachePath`: a record made by another set of arguments, or by older escape code of
#' fireSenseUtils ([fireSenseUtils::escapeFireSetDeps()]), is not read.
#' @param core [hindcastCore()]. @param flammableRTM The burnable cells of the core AND the buffer ([hindcastFlammable()]); fires are
#'   started and measured on them.
#' @param nfdbPath,nbacPath The NFDB point shapefile and the NBAC polygon shapefile.
#' @param years The record. @param cachePath The cache folder (`NULL`: reproducible's default).
#' @param cores Forked workers (not part of the cache key).
#' @param fireCauses Cause groups (`fireSenseUtils::fireCauseCodes()`) whose fires are counted (labelled `"natural"` in `sizes`);
#'   default `fireSenseUtils::fireSenseFireCauses` (`c("natural", "unknown")`), the default of `fireSense_dataPrepFit` and `fireSense_summary`. Use the `fireCauses` the fit
#'   and the hindcast ran with.
#' @param escapeSizeHa Smallest whole polygon (ha) that is an escape; default `fireSenseUtils::fireSenseEscapeSizeHa`. Use the one the fit and
#'   the hindcast ran with.
#' @return `list(counts, sizes, polys, points, escapeSizeHa, fireCauses)`: counts per year (`escapes` is the number of escape polygons), sizes with
#'   `cause` and `year`, polygons and the natural ignition points of each year (wrapped; `NULL` for a year without), and the escape definition the record was made with.
observedRecord <- function(core, flammableRTM, nfdbPath, nbacPath, years = 1986:2024, cachePath = NULL, cores = 1L,
                           fireCauses = fireSenseUtils::fireSenseFireCauses, escapeSizeHa = fireSenseUtils::fireSenseEscapeSizeHa) {
  reproducible::Cache(buildObservedRecord, core, flammableRTM, nfdbPath, nbacPath, years, cores, fireCauses, escapeSizeHa,
                      omitArgs = "cores", .cacheExtra = fireSenseUtils::escapeFireSetDeps(), cachePath = cachePath)
}

buildObservedRecord <- function(core, flammableRTM, nfdbPath, nbacPath, years, cores, fireCauses, escapeSizeHa) {
  sa <- terra::as.polygons(terra::ext(core), crs = terra::crs(core))
  pts <- fireregimetools::load_nfdb_points(nfdbPath, sa, years, min_size_ha = 0)
  pol <- fireregimetools::load_nbac_polys(nbacPath, sa, years)
  o <- parallel::mclapply(years, function(y) { x <- fireSenseUtils::hindcastObserved(core, pts, pol, y, escapeSizeHa = escapeSizeHa, flammableRTM = flammableRTM,
                                                  fireCauses = fireCauses, coreStart = TRUE)
    x$polys <- if (!is.null(x$polys) && NROW(x$polys)) terra::wrap(x$polys) else NULL   # SpatVectors cannot leave a fork unwrapped
    x$points <- if (!is.null(x$points) && NROW(x$points)) terra::wrap(x$points) else NULL
    x }, mc.cores = cores)
  list(counts = data.table::rbindlist(lapply(o, `[[`, "counts")),
       sizes = data.table::rbindlist(Map(function(x, y) cbind(year = y, x$sizes), o, years)),
       polys = stats::setNames(lapply(o, `[[`, "polys"), years), points = stats::setNames(lapply(o, `[[`, "points"), years), escapeSizeHa = escapeSizeHa, fireCauses = fireCauses)
}

#' Observed side in the ELF input format
#'
#' For the scored years the hindcast's own observed files are used (their core is year-specific); the other years come from
#' [observedRecord()].
#' @param rec [observedRecord()]. @param hindcastDir,elf,scored Where the hindcast's own observed files are, and for which years.
#' @param minHa Escape size scored. When it is the record's `escapeSizeHa`, `escapes` are the record's escape polygons (the escape set,
#'   one per core-start escape, no cap by ignitions); otherwise the natural fires of `minHa` or more.
#' @return `list(obsYears, obsSizes, nbacAreaHa, fitAreaHa, escapeSizeHa, fireCauses)`; `nbacAreaHa` and `fitAreaHa` are the area (ha) of all-cause
#'   observed fires and of those of `minHa` or more (the fires the fit used), over the record; the last two are the record's escape definition.
readHindcastObserved <- function(rec, hindcastDir, elf, scored, minHa) {
  own <- function(y) list(counts = fread0(file.path(hindcastDir, elf, y, 1, "hindcast_observed.csv")),
                          sizes = fread0(file.path(hindcastDir, elf, y, 1, "hindcast_observedSizes.csv")))
  oc <- lapply(scored, own)
  cols <- c("year", "ignitions", "escapes")
  counts <- rbind(as.data.frame(rec$counts)[!rec$counts$year %in% scored, cols],
                  do.call(rbind, lapply(oc, function(x) as.data.frame(x$counts)[, cols])))
  sizes <- rbind(as.data.frame(rec$sizes)[!rec$sizes$year %in% scored, c("year", "cause", "ha")],
                 do.call(rbind, Map(function(x, y) data.frame(year = rep(y, NROW(x$sizes)), cause = x$sizes$cause, ha = x$sizes$ha), oc, scored)))
  sizes <- sizes[!is.na(sizes$ha), ]                      # a year without fire is one NA row in the record
  nat <- sizes[sizes$cause == "natural" & sizes$ha >= minHa, ]
  counts <- counts[order(counts$year), ]
  if (!isTRUE(minHa == rec$escapeSizeHa))                           # another size than the escape set's: count the fires
    counts$escapes <- as.integer(table(factor(nat$year, counts$year)))
  counts$area50 <- as.numeric(tapply(nat$ha, factor(nat$year, counts$year), sum)); counts$area50[is.na(counts$area50)] <- 0
  all <- sizes[sizes$cause == "allCause", ]
  list(obsYears = counts, obsSizes = nat[, c("year", "ha")], nbacAreaHa = sum(all$ha), fitAreaHa = sum(all$ha[all$ha >= minHa]),
       escapeSizeHa = rec$escapeSizeHa, fireCauses = rec$fireCauses)
}

## A raster's grid as the `grid` of the ELF input (see the top of R/spatialTests.R)
gridOf <- function(r) list(nrow = terra::nrow(r), ncol = terra::ncol(r), xmin = terra::xmin(r), xmax = terra::xmax(r), ymin = terra::ymin(r), ymax = terra::ymax(r), crs = terra::crs(r))
## For each cell of a grid of `n` cells, its number among the scored cells `scoredCells` (0 where it is not scored)
toScoredIndex <- function(scoredCells, n) { i <- integer(n); i[scoredCells] <- seq_along(scoredCells); i }

#' Where the hindcast ignited and burned, in the `location` of the ELF input (S6, S7)
#'
#' Per scored year, over every set: the runs' `hindcast_ignitionProb_rep*.tif` and `hindcast_burnID_rep*.tif` (a cell burned where the burn ID is not NA) and the year's own
#' `hindcast_observedPoints.gpkg` and `hindcast_observedPolys.gpkg`; the other years' observed points and polygons come from the record `rec` (as [readHindcastObserved()]). Each year is reduced as
#' it is read ([ignitionYear()], the burned cells of each run), so no stack of maps is held. Burns are on the cells of `core` (the burnable core, as the other tests count them).
#' @param rec [observedRecord()]. @param hindcastDir,elf,scored,sets As [readHindcastSim()]. @param core [hindcastCore()].
#' @return `list(ign, burn)`, see the top of `R/spatialTests.R` (`burn` also has `grid` and `gridCell`, the grid of `core` and the grid cell of each scored cell: the burn maps' grid, which can be finer than the ignition maps', `runIds`, the run of [readHindcastSim()] of each burn run,
#'   and in `sim` a `fire` column, the fire's number in its run: its burn ID); `NULL` when the hindcast has no ignition maps.
readHindcastLocation <- function(rec, hindcastDir, elf, scored, sets, core) {
  dirs <- function(y) file.path(hindcastDir, elf, y, sets)
  maps <- function(y, what) unlist(lapply(dirs(y), function(d) Sys.glob(file.path(d, paste0("hindcast_", what, "_rep*.tif")))))
  if (!length(maps(scored[1], "ignitionProb"))) return(NULL)
  template <- terra::rast(maps(scored[1], "ignitionProb")[1])
  grid <- gridOf(template)
  own <- function(y, f) { x <- file.path(hindcastDir, elf, y, sets[1], f); if (file.exists(x)) x }
  years <- sort(unique(c(as.integer(names(rec$polys)), scored)))
  asVect <- function(y, what, f) {                    # the hindcast's own file for a scored year, else the record's
    x <- if (y %in% scored) own(y, f)
    if (!is.null(x)) terra::vect(x) else if (!is.null(rec[[what]][[as.character(y)]])) terra::unwrap(rec[[what]][[as.character(y)]])
  }
  pointsOf <- lapply(stats::setNames(years, years), function(y) { v <- asVect(y, "points", "hindcast_observedPoints.gpkg"); if (!is.null(v) && NROW(v)) { cl <- terra::cellFromXY(template, terra::crds(v)); cl[!is.na(cl)] } else integer(0) })
  scoredCells <- which(!is.na(terra::values(core)[, 1])); toScored <- toScoredIndex(scoredCells, terra::ncell(core))
  burnedBy <- function(v) { if (is.null(v) || !NROW(v)) return(integer(0)); i <- toScored[which(!is.na(rasterizedValues(v, core)))]; i[i > 0] }
  obsBurn <- lapply(stats::setNames(years, years), function(y) burnedBy(asVect(y, "polys", "hindcast_observedPolys.gpkg")))
  perYear <- lapply(stats::setNames(scored, scored), function(y) {
    ign <- ignitionYear(terra::rast(maps(y, "ignitionProb")), { f <- own(y, "hindcast_observedPoints.gpkg"); if (!is.null(f)) terra::vect(f) })
    ids <- maps(y, "burnID")
    burn <- do.call(rbind, lapply(seq_along(ids), function(r) {
      v <- terra::values(terra::rast(ids[r]))[, 1]; g <- which(!is.na(v)); i <- toScored[g]
      data.frame(cell = i[i > 0], run = rep(r, sum(i > 0)), fire = as.integer(v[g][i > 0])) }))
    list(ign = ign, burn = burn, nRuns = length(ids), runIds = burnRunIds(ids))
  })
  runIds <- perYear[[1]]$runIds
  if (!all(vapply(perYear, function(x) identical(x$runIds, runIds), TRUE))) stop(elf, ": the burn maps of the scored years are not of the same runs")
  list(ign = list(grid = grid, points = pointsOf, sim = lapply(perYear, `[[`, "ign")),
       burn = list(nCells = length(scoredCells), nRuns = perYear[[1]]$nRuns, runIds = runIds, obs = obsBurn, sim = lapply(perYear, `[[`, "burn"), grid = gridOf(core), gridCell = scoredCells))
}

## The run (as `run` of [readHindcastSim()]) of each `hindcast_burnID_rep<NN>.tif` of `files`: rep NN of the `hindcast_reps.csv` beside it
burnRunIds <- function(files) unsplit(lapply(split(files, dirname(files)), function(f) {
  r <- readHindcastSetFiles(dirname(f[1]))$reps; i <- match(as.integer(sub("^hindcast_burnID_rep(\\d+)\\.tif$", "\\1", basename(f))), r$rep)
  if (anyNA(i)) stop(paste(f[is.na(i)], collapse = ", "), " has no rep in hindcast_reps.csv")
  hindcastRun(r[i, , drop = FALSE], as.integer(basename(dirname(f[1]))))
}), dirname(files))

#' Where each simulated fire started
#'
#' `fireSense_burnSummary.csv` of every set has one row per fire: its start cell `igLoc` (a cell of the hindcast grid), its time `year` (year + 0.001 x the rep's index, the `time` of `hindcast_reps.csv`) and its size.
#' The fires of a rep are in the order of `fire_id` in `hindcast_sizes.csv` and of the values of that rep's `hindcast_burnID_rep*.tif`; the sizes of the two files are compared, and a set whose fires do not match stops the read.
#' @param hindcastDir,elf,years,sets As [readHindcastSim()]. @return `data.frame(year, run, fire, start, ha)`, `run` as in [readHindcastSim()]; `NULL` when no set has the file.
readHindcastStarts <- function(hindcastDir, elf, years, sets = 1:5) {
  out <- lapply(years, function(y) lapply(sets, function(s) {
    d <- file.path(hindcastDir, elf, y, s)
    bs <- fread0(file.path(d, "fireSense_burnSummary.csv")); f <- readHindcastSetFiles(d); r <- f$reps; z <- f$sizes
    if (is.null(bs) || is.null(r) || is.null(z) || !NROW(bs)) return(NULL)       # a year without a fire has a header only
    t0 <- round(bs$year * 1000); i <- match(t0, round(r$time * 1000))
    if (anyNA(i)) stop("fireSense_burnSummary.csv of ", d, " has a time that no rep of hindcast_reps.csv has")
    x <- data.frame(year = y, run = hindcastRun(r, s)[i], fire = stats::ave(seq_along(t0), t0, FUN = seq_along), start = bs$igLoc, ha = bs$areaBurnedHa)
    zz <- data.frame(run = hindcastRun(z, s), fire = z$fire_id, ha = z$ha)
    j <- match(paste(x$run, x$fire), paste(zz$run, zz$fire))
    if (anyNA(j) || nrow(zz) != nrow(x) || !isTRUE(all.equal(zz$ha[j], x$ha))) stop("the fires of fireSense_burnSummary.csv and hindcast_sizes.csv of ", d, " do not match, so a fire cannot be tied to its start")
    x
  }))
  out <- Filter(Negate(is.null), unlist(out, recursive = FALSE))
  if (length(out)) do.call(rbind, out)
}

#' Is a hindcast in-sample: does it spread the observed escapes?
#'
#' An in-sample hindcast (`FS_HC_IGNITIONS=observedEscapes`) seeds the observed escapes, so every run of a year starts the same fires, from the same cells. The hindcast's files record no setting for it (only the folder name does), so it is read from the data:
#' TRUE when, in every year with a fire, every run of the year started the same fires in the same order, and there are two runs or more.
#' @param starts [readHindcastStarts()]. @param simYears The `simYears` of [readHindcastSim()] (the runs of each year, with or without a fire).
hindcastInSample <- function(starts, simYears) {
  if (is.null(starts) || !nrow(starts) || length(unique(simYears$run)) < 2L) return(FALSE)
  all(vapply(split(starts, starts$year), function(z) {
    seqs <- tapply(z$start[order(z$fire)], z$run[order(z$fire)], paste, collapse = ",")
    length(seqs) == sum(simYears$year == z$year[1]) && length(unique(seqs)) == 1L
  }, TRUE))
}

#' The seeded observed escapes: S8 and S9's input
#'
#' Each distinct start of `starts` is an observed escape that the run seeded. Its observed fire is the polygon of the year's `hindcast_observedPolys.gpkg` that holds the start cell (a start in no polygon is dropped, and counted in a message); its whole
#' extent, rasterized on the burnable cells (`flammable`, core and buffer, as the simulated fire spreads), gives the observed size, and the cells of it that are scored (`gridCell`) the observed burned cells.
#' @param starts [readHindcastStarts()]. @param hindcastDir,elf,scored,sets As [readHindcastLocation()]. @param flammable [hindcastFlammable()]. @param gridCell `location$burn$gridCell`.
#' @return `list(fires, sizes, obsCells)`, see the top of `R/escapeTests.R`; `NULL` when no start is in a polygon.
readHindcastSeeded <- function(starts, hindcastDir, elf, scored, sets, flammable, gridCell) {
  toScored <- toScoredIndex(gridCell, terra::ncell(flammable)); cellHa <- prod(terra::res(flammable)) / 1e4
  one <- lapply(scored, function(y) {
    st <- unique(starts$start[starts$year == y]); f <- file.path(hindcastDir, elf, y, sets[1], "hindcast_observedPolys.gpkg")
    if (!length(st) || !file.exists(f)) return(NULL)
    v <- terra::vect(f); v$idx <- seq_len(NROW(v))
    id <- rasterizedValues(v, flammable, "idx")
    k <- id[st]
    list(fires = data.frame(year = y, start = st[!is.na(k)], obsHa = vapply(k[!is.na(k)], function(p) sum(id == p, na.rm = TRUE) * cellHa, 0)),
         obsCells = do.call(rbind, lapply(which(!is.na(k)), function(j) { i <- toScored[which(id == k[j])]; data.frame(year = y, start = st[j], cell = i[i > 0]) })),
         dropped = sum(is.na(k)))
  })
  one <- Filter(Negate(is.null), one)
  if (!length(one)) return(NULL)
  if (sum(vapply(one, `[[`, 0, "dropped"))) message(elf, ": ", sum(vapply(one, `[[`, 0, "dropped")), " seeded escapes start in no observed polygon and are not scored in S8 and S9")
  fires <- do.call(rbind, lapply(one, `[[`, "fires"))
  list(fires = fires, obsCells = do.call(rbind, lapply(one, `[[`, "obsCells")),
       sizes = merge(starts[starts$year %in% scored, c("year", "run", "start", "ha", "fire")], fires[c("year", "start")], by = c("year", "start"))[c("year", "run", "start", "ha", "fire")])
}

#' ELF median of the fit's climate covariate (CMD) for every year of the record
#'
#' Reads the climate file the hindcast used and takes its median over the core (one layer per year). Where the file is is not guessed:
#' every hindcast run writes `<hindcastDir>/<ELF>/<year>/<set>/climateYearsUsed.csv`, whose `sourceFile` (rows with `source == "historical"`
#' and this `variable`) is the path of the file it read. If that path does not exist (the hindcast folder was moved or copied to
#' another machine), the part after `/<ELF>/` is looked for under `<hindcastDir>/<ELF>`.
#' @param hindcastDir,elf As above. @param core [hindcastCore()]. @param variable Climate variable of the fit.
#' @return `data.frame(year, value)`.
readHindcastCovariate <- function(hindcastDir, elf, core, variable = "CMD") {
  elfDir <- file.path(hindcastDir, elf)
  rec <- Sys.glob(file.path(elfDir, "*", "*", "climateYearsUsed.csv"))
  if (!length(rec)) stop("no climateYearsUsed.csv in ", file.path(elfDir, "<year>", "<set>"), ": cannot tell which climate file the hindcast used")
  used <- data.table::fread(rec[1])
  f <- unique(used$sourceFile[used$source == "historical" & used$variable == variable])
  if (!length(f)) stop(rec[1], " has no row with source 'historical' and variable '", variable, "'")
  if (!file.exists(f[1])) {
    parts <- strsplit(f[1], "/", fixed = TRUE)[[1]]                    # the ELF id is matched as a folder name, not a regex
    f <- do.call(file.path, as.list(c(elfDir, parts[-seq_len(max(c(0L, which(parts == elf))))])))
    if (!file.exists(f)) stop("the climate file recorded in ", rec[1], " is not there, nor under ", elfDir, ": ", f)
  }
  f <- f[1]
  r <- terra::rast(f)
  cr <- terra::crop(r, terra::ext(core))
  m <- if (terra::compareGeom(cr, core, stopOnError = FALSE)) core else terra::resample(core, cr, "near")
  v <- apply(terra::values(terra::mask(cr, m)), 2, stats::median, na.rm = TRUE)
  year <- suppressWarnings(as.integer(sub("^.*?(\\d{4})$", "\\1", names(r))))     # CMD_1986 (older files) or year1986 (canClimateData 1.2.0)
  if (anyNA(year)) stop(f, ": no year at the end of the layer names ", toString(utils::head(names(r)[is.na(year)], 3)))
  data.frame(year = year, value = v)
}

#' The ledger row of an ELF: what the gates need
#'
#' @param ledgerFile A spread-fit ledger `.rds` (`fireSenseParams_*.rds`; the caller downloads it). @param elf ELF (`polygonID`).
#' @return List: `objective` (`objFunVal` of the kept sets), `pc` (`maxAsymptote` of each kept set) and `p50`
#'   (`NULL` when the ledger has no power-law columns).
readLedgerRow <- function(ledgerFile, elf) {
  sp <- readRDS(ledgerFile); i <- which(sp$polygonID == elf)[1]
  p <- sp$params[[i]]
  list(objective = as.numeric(unlist(sp$objFunVal[[i]])), pc = as.numeric(p[["maxAsymptote"]]),
       p50 = if ("powerLawPc50_spread" %in% names(sp)) sp$powerLawPc50_spread[[i]] else NULL)
}

#' Burnable area and burn rate of an ELF
#'
#' The burn rate is the mean annual observed area burned over the record divided by the burnable area, in % per year (the
#' conventional fire-cycle rate; its inverse is the fire cycle in years). The area is `area50` of `obsYears`, the area of
#' the natural fires of `minHa` or more, the quantity the area plots and the area gate use; smaller fires are not in the record's annual area.
#' @param core Burnable-cell raster ([hindcastCore()]; NA = not burnable). @param obsYears `data.frame(year, area50)`, every observed year.
#' @return `list(burnableHa, burnRate)`: area (ha) of the non-NA cells and the rate (% per year).
burnRate <- function(core, obsYears) {
  ha <- as.numeric(terra::global(!is.na(core), "sum")) * prod(terra::res(core)) / 1e4          # non-NA cells x cell area (the cores are projected, in m)
  list(burnableHa = ha, burnRate = 100 * mean(obsYears$area50) / ha)
}

#' One ELF's hindcast as the input of [runWave1()]
#'
#' @param elf ELF name. @param hindcastDir `/mnt/fast/outputs/hindcast<ledgerSuffix>`. @param ledgerFile See [readLedgerRow()].
#' @param nfdbPath,nbacPath Observation shapefiles. @param obsCacheDir Cache folder of [observedRecord()].
#' @param years Scored years (only those with every set finished are used). @param sets Sets. @param inputsDir See [hindcastCore()].
#' @param cores Forked workers for the observed record. @param fireCauses,escapeSizeHa See [observedRecord()]; use the ones the hindcast ran with.
#' @param covariateDir Hindcast folder the climate covariate is read from ([readHindcastCovariate()]); a replay hindcast has none of its own.
#' @param minHa Escape size scored (the simulated and observed `escapes`, `area50` and sizes); default `escapeSizeHa`.
#' @param inSample Is the hindcast in-sample (it spreads the observed escapes; [hindcastInSample()])? `NA` (default): read it from the data; `TRUE`/`FALSE`: as given.
#' @return The list [runWave1()] documents, with `burnableHa` and `burnRate` ([burnRate()]) and the escape definition of the observed record
#'   (`escapeSizeHa`, `fireCauses`); `NULL` if no year is finished.
readFireSenseHindcast <- function(elf, hindcastDir, ledgerFile = NULL, nfdbPath, nbacPath, obsCacheDir,
                                  years = seq(1986L, 2021L, 5L), sets = 1:5, inputsDir = "/mnt/fast/inputs", cores = 1L,
                                  fireCauses = fireSenseUtils::fireSenseFireCauses, escapeSizeHa = fireSenseUtils::fireSenseEscapeSizeHa,
                                  minHa = escapeSizeHa, covariateDir = hindcastDir, inSample = NA) {
  done <- hindcastFinishedYears(hindcastDir, elf, years, sets)
  if (!length(done)) return(NULL)
  sim <- readHindcastSim(hindcastDir, elf, done, sets, minHa)
  burnMap <- hindcastBurnMap(hindcastDir, elf)
  core <- hindcastCore(hindcastDir, elf, inputsDir, burnMap)
  rec <- observedRecord(core, hindcastFlammable(burnMap), nfdbPath, nbacPath, cachePath = obsCacheDir,
                        cores = cores, fireCauses = fireCauses, escapeSizeHa = escapeSizeHa)
  obs <- readHindcastObserved(rec, hindcastDir, elf, done, minHa)
  location <- readHindcastLocation(rec, hindcastDir, elf, done, sets, core)
  starts <- readHindcastStarts(hindcastDir, elf, done, sets)
  if (is.na(inSample)) inSample <- hindcastInSample(starts, sim$simYears)
  if (inSample && !is.null(location) && !is.null(starts)) location$seeded <- readHindcastSeeded(starts, hindcastDir, elf, done, sets, hindcastFlammable(burnMap), location$burn$gridCell)
  fit <- if (is.null(ledgerFile)) list() else readLedgerRow(ledgerFile, elf)
  fit$fitAreaHa <- obs$fitAreaHa; fit$totalAreaHa <- obs$nbacAreaHa
  c(list(elf = elf), sim, obs[c("obsYears", "obsSizes", "escapeSizeHa", "fireCauses")], burnRate(core, obs$obsYears),
    list(covariate = readHindcastCovariate(covariateDir, elf, core), fit = fit, location = location, inSample = inSample))
}

#' The files [readFireSenseHindcast()] reads for one ELF
#'
#' The hindcast's csv, burn map and climate files, the ELF's `rtml` raster, the ledger and the NFDB and NBAC shapefiles (with their
#' sidecar files) of the scored `years` and `sets`. @param elf,hindcastDir,inputsDir,covariateDir,ledgerFile,nfdbPath,nbacPath,years,sets As [readFireSenseHindcast()].
#' @return Character vector of the files that exist.
hindcastReadFiles <- function(elf, hindcastDir, inputsDir, covariateDir, ledgerFile, nfdbPath, nbacPath, years, sets) {
  hc <- function(d) list.files(file.path(d, elf, c("climate", outer(years, sets, file.path))), "^hindcast_.*\\.(csv|tif|gpkg)$|^[A-Za-z]+_historical_.*\\.tif$|^climateYearsUsed\\.csv$|^fireSense_burnSummary\\.csv$", recursive = TRUE, full.names = TRUE)
  shp <- unlist(lapply(c(nfdbPath, nbacPath), function(f) Sys.glob(paste0(tools::file_path_sans_ext(f), ".*"))))
  f <- c(hc(hindcastDir), hc(covariateDir), Sys.glob(file.path(inputsDir, elf, c("", "NRV/370/1"), paste0("rtml_", elf, ".tif"))), ledgerFile, shp)
  sort(unique(f[file.exists(f)]))
}

## the inner functions readFireSenseHindcast() calls: Cache() sees the body of the function it is given, not of these
readerCallees <- c("hindcastFinishedYears", "readHindcastSim", "hindcastBurnMap", "hindcastCore", "hindcastFlammable", "observedRecord",
                   "buildObservedRecord", "readHindcastObserved", "readLedgerRow", "burnRate", "readHindcastCovariate", "fread0",
                   "readHindcastLocation", "ignitionYear", "hindcastSet", "hindcastRun", "gridOf", "toScoredIndex", "readHindcastSetFiles", "rasterizedValues", "readHindcastStarts", "hindcastInSample", "readHindcastSeeded", "burnRunIds", "hindcastRunParts")

#' Read every finished ELF's hindcast, each read cached
#'
#' [readFireSenseHindcast()] for each ELF of `elfs` in forked workers, in a [reproducible::Cache()] in `elfCacheDir` (as [observedRecord()]):
#' an ELF is read again only when one of the files it reads ([hindcastReadFiles()]: path, size, modification time), its arguments or
#' the code of the reader and of the functions it calls ([fireSenseUtils::escapeFireSetDeps()] too) changed.
#' A read that failed (error, or a worker that died) stops the call, naming the ELFs and the errors; no ELF is left out silently.
#' @param elfs ELF names. @param hindcastDir,inputsDir,covariateDir,years,sets,fireCauses,escapeSizeHa,minHa,obsCacheDir As [readFireSenseHindcast()].
#' @param ledgerSuffix Suffix of the ledger file `fireSenseParams_*<ledgerSuffix>.rds` of each ELF in `inputsDir`.
#' @param elfCacheDir Cache folder of the ELF reads. @param nCores Forked workers. @param reader The function that reads one ELF.
#' @return List of [readFireSenseHindcast()] results, in the order of `elfs`.
readHindcastELFs <- function(elfs, hindcastDir, years, sets, inputsDir, ledgerSuffix, covariateDir = hindcastDir, obsCacheDir, elfCacheDir,
                             fireCauses, escapeSizeHa, minHa, nCores = 1L, reader = readFireSenseHindcast) {
  deps <- c(lapply(readerCallees, get, envir = environment(readFireSenseHindcast)), list(fireSenseUtils::escapeFireSetDeps()))
  res <- parallel::mclapply(stats::setNames(elfs, elfs), mc.cores = nCores, mc.preschedule = FALSE, function(e) {
    ledger <- Sys.glob(file.path(inputsDir, e, paste0("fireSenseParams_*", ledgerSuffix, ".rds")))[1]
    nfdb <- tail(Sys.glob(file.path(inputsDir, e, "NFDB_point_*.shp")), 1); nbac <- tail(Sys.glob(file.path(inputsDir, e, "NBAC_merged_*.shp")), 1)
    f <- hindcastReadFiles(e, hindcastDir, inputsDir, covariateDir, ledger, nfdb, nbac, years, sets)
    stamp <- file.info(f)[, c("size", "mtime")]; stamp$mtime <- as.numeric(stamp$mtime)
    rownames(stamp) <- sub(paste0("^(", paste(unique(c(hindcastDir, inputsDir, covariateDir)), collapse = "|"), ")/?"), "", f)   # the key holds no absolute path
    asPath <- reproducible::asPath                      # a path in the key is its last element only, so the key is the same wherever the folders are
    reproducible::Cache(reader, e, asPath(hindcastDir), years = years, sets = sets, inputsDir = asPath(inputsDir), covariateDir = asPath(covariateDir),
                        ledgerFile = asPath(ledger), nfdbPath = asPath(nfdb), nbacPath = asPath(nbac), obsCacheDir = obsCacheDir, fireCauses = fireCauses, escapeSizeHa = escapeSizeHa, minHa = minHa,
                        omitArgs = "obsCacheDir", .cacheExtra = list(files = stamp, callees = deps), cachePath = elfCacheDir)
  })
  res <- lapply(res, function(x) { attr(x, ".Cache") <- NULL; x })     # Cache() marks a result as new or loaded; Cache() returns a NULL result as the string "NULL"
  bad <- vapply(res, function(x) !is.list(x), TRUE)
  if (any(bad))
    stop("failed to read the hindcast of ", sum(bad), " of ", length(res), " ELFs, which would be left out of the score:\n",
         paste(names(res)[bad], vapply(res[bad], function(x) if (!inherits(x, "try-error")) "returned NULL (worker died, or no finished year)" else trimws(as.character(x)), ""),
               sep = ": ", collapse = "\n"))
  unname(res)
}
