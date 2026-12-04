## Scoring per parameter set: the indicators of the gates and of the annual-area test for each set on its own.

#' One ELF's input restricted to one parameter set
#'
#' @param elf An ELF input list ([runWave1()]) whose `simYears` and `simSizes` have a `paramSet` column ([readHindcastSim()]). Its `location`, when there is one, keeps the set's runs too:
#'   `seeded$sizes` by `run`, and `burn$sim` by `burn$runIds` (the run of each burn run), renumbered 1..n; without `burn$runIds` the burns cannot be split by set, and `burn` is dropped.
#' @param set The `paramSet` to keep. @return The same list with only that set's runs.
elfOfSet <- function(elf, set) {
  elf$simYears <- elf$simYears[elf$simYears$paramSet == set, , drop = FALSE]
  elf$simSizes <- elf$simSizes[elf$simSizes$paramSet == set, , drop = FALSE]
  runs <- unique(elf$simYears$run); loc <- elf$location
  if (!is.null(loc$seeded)) loc$seeded$sizes <- loc$seeded$sizes[loc$seeded$sizes$run %in% runs, , drop = FALSE]
  if (!is.null(loc$burn)) loc$burn <- if (!is.null(loc$burn$runIds)) {
    keep <- which(loc$burn$runIds %in% runs)
    loc$burn$sim <- lapply(loc$burn$sim, function(x) { x <- x[x$run %in% keep, , drop = FALSE]; x$run <- match(x$run, keep); x })
    loc$burn$runIds <- loc$burn$runIds[keep]; loc$burn$nRuns <- length(keep); loc$burn
  }
  elf$location <- loc
  elf
}

#' Score each parameter set of an ELF on its own
#'
#' For every `paramSet` of `elf$simYears`: the gates ([runGates()]) and the annual-area skill ([scoreS3()], [skillScore()]), on that set's runs only.
#' The ratios are those of [summariseGates()]: the median run over the observation (area, median of the 10 largest fires, ignitions, escape rate,
#' area per escape), each with the 2.5% and 97.5% of single runs (`_runLo`, `_runHi`). An in-sample ELF also has the ELF values of S8 and S9
#' ([scoreS8()], [scoreS9()]) on the set's runs, as the `results` rows of [escapeResultRows()].
#'
#' @param elf An ELF input list with a `paramSet` column in `simYears` and `simSizes`. @param nBoot,seed As [runGates()].
#' @return `data.frame`, one row per set: `ELF`, `paramSet`, `nRuns`, the ratio columns of [summariseGates()], `annualArea_skillN1`,
#'   `annualArea_skillN2` (skill of the set's annual area against the null N1 and N2), and `G2`, `G4`, `G6` (pass); in-sample, also
#'   `<test>_<measure>` with `_runLo`, `_runHi` for each ELF measure of S8 and S9 (e.g. `S8_rho`, `S9_aucDiff`, `S8_nFires`; NA where it has no range).
scoreBySet <- function(elf, nBoot = 1000, seed = 1) {
  do.call(rbind, lapply(sort(unique(elf$simYears$paramSet)), function(s) {
    e <- elfOfSet(elf, s)
    g <- cbind(ELF = e$elf, runGates(e, nBoot = nBoot, seed = seed))
    sk <- scoreS3(e)$scores
    skill <- function(nl) { x <- sk[sk$null == nl, ]; skillScore(x$lossModel, x$lossNull) }
    pass <- stats::setNames(lapply(c("G2", "G4", "G6"), function(id) g$pass[g$gate == id]), c("G2", "G4", "G6"))
    cbind(summariseGates(g), paramSet = s, nRuns = length(unique(e$simYears$run)),
          annualArea_skillN1 = skill("N1"), annualArea_skillN2 = skill("N2"), as.data.frame(pass), escapeBySetColumns(e, nBoot, seed))
  }))
}

## The ELF rows of S8 and S9 ([escapeResultRows()]) of one set as one row of columns `<test>_<measure>`, `_runLo`, `_runHi`; a 0-column data.frame for an ELF that is not in-sample
escapeBySetColumns <- function(e, nBoot, seed) {
  if (!isTRUE(e$inSample)) return(data.frame(row.names = 1L))
  tag <- function(x) if (!is.null(x)) cbind(ELF = e$elf, x)
  s8 <- scoreS8(e); s9 <- scoreS9(e)
  r <- escapeResultRows(list(S8 = tag(s8$scores), S9 = tag(s9$scores)), list(S8 = tag(s8$runs), S9 = tag(s9$runs)), nBoot, seed)
  r <- r[r$level == "ELF", , drop = FALSE]
  if (is.null(r) || !nrow(r)) return(data.frame(row.names = 1L))
  nm <- paste(r$test, r$measure, sep = "_")
  as.data.frame(as.list(stats::setNames(c(r$value, r$lo, r$hi), c(nm, paste0(nm, "_runLo"), paste0(nm, "_runHi")))))
}
