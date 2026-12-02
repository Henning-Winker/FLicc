# Readers for length-frequency data and life-history parameters from other tools
# (CSV tables, FLQuants, FLOSS exports, LBSPR objects) and raising of length samples to the catch.

# column aliases (first match wins)
.io_alias <- list(
  len    = c("len", "len_cm", "length", "length_cm", "lenclass", "lmids", "lmid", "lbin"),
  len_mm = c("len_mm", "length_mm", "lenclass_mm"),
  gear   = c("gear", "qname", "fleet", "source", "gear_name", "fleet_name"),
  year   = c("year", "yr", "years"),
  n      = c("n", "data", "count", "counts", "freq", "frequency", "number", "numbers", "obs"),
  sex    = c("sex", "gender"),
  unit   = c("unit"),
  species = c("species", "sp", "stock"),
  iter   = c("iter", "iteration", "sim")
)
.io_find <- function(nms, key) {
  hit <- match(.io_alias[[key]], tolower(nms))
  hit <- hit[!is.na(hit)]
  if (length(hit)) nms[hit[1]] else NULL
}

#' Read length-frequency data for FLicc from tables, files or FLR objects
#'
#' One entry point for length compositions from other tools: long tables (CSV files or data frames, e.g. the
#' `lfd.csv` of a FLOSS export), wide tables (`len`, `gear`, one column per year, as for [FLQuantLen()]),
#' `FLQuant`/`FLQuants` (e.g. `FLOSS::as_flr()$lfd` or `FLOSS::lfd_sex()`) and LBSPR `LB_lengths` objects.
#' The result is an `FLQuants` with one element per gear (len x year, `unit` = sex when sexed), ready for
#' [stocklen()] and [fiticc()].
#'
#' The checks address the common problems when moving data between tools:
#' * **Length units.** FLicc works in cm. A `len_mm` column (FLOSS), or `FLQuant` units `"mm"`, is divided by 10.
#'   With `lhpar`, the largest length class is compared with `linf`; a ratio above 3 stops (lengths probably in
#'   mm), below 0.3 warns.
#' * **Gear column.** `gear`, `qname`, `fleet` or `source` (FLOSS) name the gear.
#' * **Extra dimensions.** Columns other than length, gear, year, counts, sex, species and iteration (e.g.
#'   `season`, `quarter`, `area`) are summed over, with a message, so no rows are lost. An `FLQuant` with
#'   several seasons or areas is summed in the same way.
#' * **Species and iterations.** Several species (or simulation iterations) in one table stop unless `species`
#'   (`iter`) selects one: pooling them would mix growth and selectivity.
#' * **Sex.** A `sex` column, or a `unit` column/dimension holding sex codes (F, M, U; female, male, unsexed;
#'   SS3 codes 1, 2, 0), goes into the `unit` dimension. FLicc uses `unit` only for sex: a `unit` holding other
#'   labels (e.g. gear names) stops with a message.
#' * **Surveys.** Gears named like a survey are reported; give them to [fiticc()] in `settings$surveys` (no
#'   catch, not part of F) or drop them with `drop`.
#'
#' Length classes are lower bounds (FLicc and FLR convention). Use `len_type = "mid"` for mid-points (e.g.
#' LBSPR `LMids`): they are shifted down by half a class width.
#'
#' @param x a CSV file name, a `data.frame` (long or wide), an `FLQuant`, an `FLQuants`, or an LBSPR
#'   `LB_lengths` object.
#' @param species species to keep when `x` holds several (column `species`).
#' @param iter iteration to keep when `x` holds several (column `iter`, or the `iter` dimension).
#' @param len_units `"auto"` (mm for `len_mm` columns or `FLQuant` units `"mm"`, else cm), `"cm"` or `"mm"`.
#' @param len_type `"lower"` (default) or `"mid"` (class mid-points).
#' @param lhpar optional `FLPar` with `linf`, for the length-unit check.
#' @param drop gears to drop (e.g. a survey that should not be fitted).
#' @param gear name of the gear for a single `FLQuant` or LBSPR object, or for a table without a gear column.
#' @param verbose print a summary of what was done.
#' @return `FLQuants` by gear, with attribute `"surveys"` (gears that look like surveys).
#' @seealso [FLQuantLen()], [lfd_long_to_wide()], [lhpar_flicc()], [lbspr_flicc()], [raise_lfd()]
#' @examples
#' \dontrun{
#' # FLOSS export (one folder per iteration)
#' lfd <- lfd_flicc("iter_01/lfd.csv", species = "Lutjanus bohar")
#' # FLOSS FLR objects
#' f <- FLOSS::as_flr(sim$data, "Lutjanus bohar")
#' lfd <- lfd_flicc(f$lfd, lhpar = f$lhpar, drop = "survey")
#' }
#' @export
lfd_flicc <- function(x, species = NULL, iter = NULL, len_units = c("auto", "cm", "mm"),
                      len_type = c("lower", "mid"), lhpar = NULL, drop = NULL, gear = "gear",
                      verbose = TRUE) {
  len_units <- match.arg(len_units); len_type <- match.arg(len_type)
  msg <- character(0)
  if (is.character(x) && length(x) == 1) {
    if (!file.exists(x)) stop("file not found: ", x)
    x <- utils::read.csv(x, check.names = FALSE, stringsAsFactors = FALSE)
  }
  if (methods::is(x, "LB_lengths")) return(lbspr_flicc(lengths = x, gear = gear)$lfd)
  if (inherits(x, "FLQuant")) x <- FLCore::FLQuants(stats::setNames(list(x), gear))
  if (inherits(x, "FLQuants")) {
    out <- lfd_from_flqs(x, iter = iter, len_units = len_units, len_type = len_type)
    msg <- attr(out, "msg")
  } else {
    x <- as.data.frame(x)
    out <- lfd_from_table(x, species = species, iter = iter, len_units = len_units, len_type = len_type,
                          gear = gear)
    msg <- attr(out, "msg")
  }
  if (length(drop)) {
    x <- out
    miss <- setdiff(drop, names(out))
    if (length(miss)) warning("drop: no gear ", paste(miss, collapse = ", "), call. = FALSE)
    out <- out[setdiff(names(out), drop)]
    msg <- c(msg, paste0("dropped: ", paste(intersect(drop, names(x)), collapse = ", ")))
  }
  if (!length(out)) stop("no gears left.")
  # length-unit check against Linf
  lmax <- max(vapply(out, function(q) {
    L <- as.numeric(dimnames(q)$len); s <- apply(q@.Data, 1, sum, na.rm = TRUE)
    if (any(s > 0)) max(L[s > 0]) else NA_real_ }, 0), na.rm = TRUE)
  if (!is.null(lhpar)) {
    linf <- as.numeric(if (length(dim(lhpar)) > 2 && "F" %in% dimnames(lhpar)[[2]]) lhpar["linf", "F"][1]
                       else lhpar["linf"][1])
    r <- lmax / linf
    if (is.finite(r) && r > 3) stop(sprintf("largest length class %.1f is %.1f x Linf (%.1f): lengths in mm? Use len_units = \"mm\".",
                                            lmax, r, linf))
    if (is.finite(r) && r < 0.3) warning(sprintf("largest length class %.1f is only %.2f x Linf (%.1f): check units (cm) and Linf.",
                                                 lmax, r, linf), call. = FALSE)
  }
  sv <- names(out)[grepl("surv|^svy|^sv_|index", names(out), ignore.case = TRUE)]
  if (length(sv)) msg <- c(msg, paste0("survey-like gear(s): ", paste(sv, collapse = ", "),
                                       " - pass to fiticc() as settings$surveys, or drop"))
  attr(out, "surveys") <- sv
  if (verbose) {
    info <- do.call(rbind, lapply(names(out), function(g) { q <- out[[g]]; dn <- dimnames(q)
      data.frame(gear = g, years = paste(range(as.numeric(dn$year)), collapse = "-"), n_years = length(dn$year),
                 len = paste(range(as.numeric(dn$len)), collapse = "-"), bin = if (length(dn$len) > 1)
                   diff(as.numeric(dn$len)[1:2]) else NA, sex = paste(dn$unit, collapse = ","),
                 n = round(sum(q, na.rm = TRUE))) }))
    for (m in msg) message("lfd_flicc: ", m)
    print(info, row.names = FALSE)
  }
  out
}

# long or wide table to FLQuants
lfd_from_table <- function(x, species, iter, len_units, len_type, gear) {
  msg <- character(0)
  nms <- names(x)
  # wide table: len, gear, then year columns
  yc <- grepl("^[0-9]{4}$", nms)
  if (any(yc) && is.null(.io_find(nms, "year"))) {
    idc <- nms[!yc]
    x <- do.call(rbind, lapply(nms[yc], function(y) { d <- x[, idc, drop = FALSE]; d$year <- as.integer(y)
      d$n <- x[[y]]; d }))
    nms <- names(x)
    msg <- c(msg, "wide table (one column per year) converted to long")
  }
  cl <- .io_find(nms, "len"); cm <- .io_find(nms, "len_mm")
  cg <- .io_find(nms, "gear"); cy <- .io_find(nms, "year"); cn <- .io_find(nms, "n")
  cs <- .io_find(nms, "sex"); cu <- .io_find(nms, "unit")
  csp <- .io_find(nms, "species"); ci <- .io_find(nms, "iter")
  if (is.null(cl) && is.null(cm)) stop("no length column (len, len_cm, length or len_mm).")
  if (is.null(cy)) stop("no year column.")
  if (is.null(cn)) stop("no count column (n, data, count or freq).")
  # species and iterations
  if (!is.null(csp)) {
    sps <- unique(as.character(x[[csp]]))
    if (!is.null(species)) {
      if (!all(species %in% sps)) stop("species ", paste(setdiff(species, sps), collapse = ", "), " not in the data (",
                                       paste(sps, collapse = ", "), ").")
      x <- x[x[[csp]] %in% species, ]
    } else if (length(sps) > 1) stop("the table holds ", length(sps), " species (", paste(sps, collapse = ", "),
                                     "): select one with species = .")
  }
  if (!is.null(ci)) {
    its <- unique(x[[ci]])
    if (!is.null(iter)) x <- x[x[[ci]] %in% iter, ]
    else if (length(its) > 1) stop("the table holds ", length(its), " iterations: select one with iter = .")
  }
  # sex: 'sex', or 'unit' only when it holds sex codes
  sexv <- NULL
  if (!is.null(cs)) sexv <- sex_code_flicc(x[[cs]])
  else if (!is.null(cu)) {
    sc <- sex_code_flicc(x[[cu]], strict = FALSE)
    if (anyNA(sc)) stop("column 'unit' holds ", paste(utils::head(unique(x[[cu]][is.na(sc)]), 5), collapse = ", "),
                        ": FLicc uses 'unit' for sex (F, M, U). Name the gear column 'gear'.")
    sexv <- sc
  }
  # lengths in cm
  if (!is.null(cm)) { L <- as.numeric(x[[cm]]) / 10; msg <- c(msg, paste0("'", cm, "' converted from mm to cm")) }
  else {
    L <- as.numeric(x[[cl]])
    if (len_units == "mm" || grepl("_mm$", cl)) { L <- L / 10; msg <- c(msg, "lengths converted from mm to cm") }
  }
  G <- if (is.null(cg)) rep(gear, nrow(x)) else as.character(x[[cg]])
  d <- data.frame(len = L, gear = G, year = as.integer(x[[cy]]), n = as.numeric(x[[cn]]),
                  sex = if (is.null(sexv)) "U" else sexv, stringsAsFactors = FALSE)
  other <- setdiff(nms, c(cl, cm, cg, cy, cn, cs, cu, csp, ci))
  if (length(other)) msg <- c(msg, paste0("summed over column(s) ", paste(other, collapse = ", ")))
  d <- d[is.finite(d$len) & is.finite(d$n), ]
  d <- stats::aggregate(n ~ len + gear + year + sex, d, sum)
  lens <- sort(unique(d$len))
  bw <- if (length(lens) > 1) min(diff(lens)) else 1
  if (len_type == "mid") { d$len <- d$len - bw / 2; lens <- lens - bw / 2; msg <- c(msg, "mid-points shifted to lower bounds") }
  grid <- round(seq(min(lens), max(lens), by = bw), 6)
  off <- abs(d$len - grid[pmax(1, pmin(length(grid), round((d$len - grid[1]) / bw) + 1))])
  if (any(off > 1e-6)) stop("length classes are not on a regular grid of width ", bw, ".")
  gears <- unique(G); gears <- gears[gears %in% d$gear]
  sx_all <- c("U", "F", "M")
  out <- lapply(gears, function(g) {
    dg <- d[d$gear == g, ]
    yrs <- sort(unique(dg$year))
    us <- sx_all[sx_all %in% dg$sex]
    if (identical(us, "U")) us <- "unique"
    z <- FLQuant(0, dimnames = list(len = as.character(grid), year = as.character(yrs), unit = us), units = "cm")
    ui <- if (identical(us, "unique")) rep(1L, nrow(dg)) else match(dg$sex, us)
    li <- round((dg$len - grid[1]) / bw) + 1
    z@.Data[cbind(li, match(dg$year, yrs), ui, 1, 1, 1)] <- dg$n
    z
  })
  out <- FLCore::FLQuants(stats::setNames(out, gears))
  attr(out, "msg") <- msg
  out
}

# FLQuants: units, extra dimensions, sex in unit, common length grid
lfd_from_flqs <- function(x, iter, len_units, len_type) {
  msg <- character(0)
  gears <- names(x)
  if (is.null(gears) || any(!nzchar(gears))) gears <- names(x) <- paste0("gear", seq_along(x))
  out <- lapply(gears, function(g) {
    q <- x[[g]]
    if (names(dimnames(q))[1] != "len") stop("gear ", g, ": the first dimension must be 'len'.")
    if (dim(q)[6] > 1) {
      if (is.null(iter)) stop("gear ", g, " has ", dim(q)[6], " iterations: select one with iter = .")
      q <- FLCore::iter(q, iter)
    }
    if (dim(q)[4] > 1) { q <- FLCore::seasonSums(q); msg <<- c(msg, paste0(g, ": summed over seasons")) }
    if (dim(q)[5] > 1) { q <- FLCore::areaSums(q); msg <<- c(msg, paste0(g, ": summed over areas")) }
    un <- dimnames(q)$unit
    if (!identical(un, "unique")) {
      sc <- sex_code_flicc(un, strict = FALSE)
      if (anyNA(sc)) stop("gear ", g, ": unit holds ", paste(un[is.na(sc)], collapse = ", "),
                          "; FLicc uses unit for sex (F, M, U): give one FLQuant per gear.")
      dimnames(q)$unit <- sc
    }
    L <- as.numeric(dimnames(q)$len)
    mm <- len_units == "mm" || (len_units == "auto" && identical(tolower(units(q)), "mm"))
    if (mm) { L <- L / 10; msg <<- c(msg, paste0(g, ": lengths converted from mm to cm")) }
    if (len_type == "mid") L <- L - (if (length(L) > 1) min(diff(L)) else 1) / 2
    dimnames(q)$len <- as.character(round(L, 6)); units(q) <- "cm"
    q@.Data[!is.finite(q@.Data)] <- 0
    q
  })
  # common length grid over gears (FLicc needs the same classes for every gear)
  Ls <- lapply(out, function(q) as.numeric(dimnames(q)$len))
  bw <- min(vapply(Ls, function(L) if (length(L) > 1) min(diff(L)) else Inf, 0))
  if (!is.finite(bw)) bw <- 1
  grid <- round(seq(min(unlist(Ls)), max(unlist(Ls)), by = bw), 6)
  if (any(vapply(Ls, function(L) any(!round(L, 6) %in% grid), TRUE))) stop("gears have different length grids that cannot be aligned.")
  if (any(vapply(Ls, length, 0) != length(grid))) {
    msg <- c(msg, "length classes aligned across gears (zeros added)")
    out <- lapply(out, function(q) {
      dn <- dimnames(q); dn$len <- as.character(grid)
      z <- FLQuant(0, dimnames = dn[c("len", "year", "unit")], units = "cm")
      z[dimnames(q)$len, ] <- q
      z })
  }
  out <- FLCore::FLQuants(stats::setNames(out, gears))
  attr(out, "msg") <- msg
  out
}

#' Life-history parameters for FLicc from tables or LBSPR
#'
#' Builds the `lhpar` `FLPar` of FLicc (`linf`, `k`, `t0`, `M`, `L50`, `L95`, `a`, `b`; lengths in cm, weight
#' in kg) from a table of parameters (e.g. the `lhpars.csv` of a FLOSS export: `linf_cm`, `l50_cm`, `a` in g),
#' a named list or vector, or an LBSPR `LB_pars` object (see [lbspr_flicc()]).
#'
#' Weight units: FLicc uses kg (W = a L^b, L in cm). With `a_units = "auto"`, `a` is taken as grams when the
#' table comes from FLOSS (columns ending in `_cm`) or when a fish at Linf would weigh more than 1000 (kg), and
#' converted with a / 1000; a message says so.
#'
#' Maturity: `L50`/`L95` are taken from `l50_cm`/`l95_cm` (FLOSS, the maturity ogive used by the OM) or
#' `L50`/`L95`; `lm_cm` (length at maturity of the species library) is used for L50 only when `l50_cm` is missing,
#' with L95 = 1.1 x L50 unless given.
#'
#' @param x a `data.frame` (one row, or one row per species), a named list/vector, a CSV file name, or an
#'   LBSPR `LB_pars`.
#' @param species species to use when `x` has several rows.
#' @param a_units `"auto"`, `"g"` or `"kg"`.
#' @param k,M for LBSPR, which only identifies M/K: give one of them (see [lbspr_flicc()]).
#' @return `FLPar`.
#' @export
lhpar_flicc <- function(x, species = NULL, a_units = c("auto", "g", "kg"), k = NULL, M = NULL) {
  a_units <- match.arg(a_units)
  if (methods::is(x, "LB_pars")) return(lbspr_flicc(pars = x, k = k, M = M)$lhpar)
  if (is.character(x) && length(x) == 1) x <- utils::read.csv(x, stringsAsFactors = FALSE)
  x <- as.data.frame(as.list(x), stringsAsFactors = FALSE)
  csp <- .io_find(names(x), "species")
  if (nrow(x) > 1) {
    if (is.null(species) || is.null(csp)) stop("several rows: give species = .")
    x <- x[x[[csp]] == species, ]
    if (nrow(x) != 1) stop("species ", species, " not found (once) in x.")
  }
  nm <- tolower(names(x))
  get <- function(...) { for (k in c(...)) { i <- match(tolower(k), nm); if (!is.na(i)) return(as.numeric(x[[i]])) }; NA_real_ }
  floss <- any(grepl("_cm$", nm))
  linf <- get("linf_cm", "linf"); L50 <- get("l50_cm", "L50", "lm_cm", "lm"); L95 <- get("l95_cm", "L95")
  if (!is.finite(L95) && is.finite(L50)) { L95 <- 1.1 * L50; message("lhpar_flicc: L95 not given, set to 1.1 x L50") }
  a <- get("a", "walpha"); b <- get("b", "wbeta")
  tog <- switch(a_units, g = TRUE, kg = FALSE, auto = floss || (is.finite(a * linf^b) && a * linf^b > 1000))
  if (tog) { a <- a / 1000; message("lhpar_flicc: weight parameter a converted from g to kg (a / 1000)") }
  p <- c(linf = linf, k = get("k"), t0 = get("t0"), M = get("M"), L50 = L50, L95 = L95, a = a, b = b)
  if (!is.finite(p["t0"])) p["t0"] <- 0
  miss <- names(p)[!is.finite(p)]
  if (length(miss)) stop("missing parameter(s): ", paste(miss, collapse = ", "))
  FLPar(p, units = "NA")
}

#' Convert LBSPR inputs to FLicc
#'
#' LBSPR (Hordyk et al. 2015) is a special case of FLicc: one gear, logistic selectivity, equilibrium within
#' each year. This converts an `LB_pars` (life history) and an `LB_lengths` (length compositions) object into
#' the `lhpar` and `lfd` of FLicc, with the settings that mimic LBSPR.
#'
#' * **Length classes.** LBSPR stores class mid-points (`LMids`); FLicc uses lower bounds, so the classes are
#'   shifted down by half a class width (`BinWidth`). LBSPR computes selectivity at the mid-points
#'   but integrates growth from the lower bounds; FLicc is consistent (lower bounds throughout), which explains
#'   small differences in the selectivity parameters (about half a class).
#' * **M and k.** LBSPR only identifies M/K. FLicc needs both; give `M` (or `k`), or set `M` in `LB_pars`.
#'   SPR and the selectivity estimates do not depend on the choice, F (and F/M) does not either, as long as
#'   M/K is kept.
#' * **Weight.** `Walpha` with `Walpha_units = "g"` is converted to kg.
#' * **Length units.** `L_units = "mm"` is converted to cm.
#'
#' @param pars an LBSPR `LB_pars` object (or a list with its slot names).
#' @param lengths an LBSPR `LB_lengths` object (or a list with `LMids`, `LData`, `Years`), optional.
#' @param k,M von Bertalanffy k or natural mortality (one of them, unless `pars@M` is set).
#' @param gear gear name.
#' @return a list with `lfd` (`FLQuants`), `lhpar` (`FLPar`), `sel_fun` (`"logistic"`), `settings` for
#'   [fiticc()] (LBSPR's configuration: `pop_model = "gtg"`, `obs_model = "mn"`, `ngtg = 13`, `maxsd` =
#'   `MaxSD` (default 2), `CVL` = `CVLinf`) and `by_year = TRUE` (LBSPR fits each
#'   year separately).
#' @examples
#' \dontrun{
#' library(LBSPR)
#' pars <- new("LB_pars"); pars@Linf <- 100; pars@L50 <- 66; pars@L95 <- 70; pars@MK <- 1.5; pars@L_units <- "cm"
#' len <- new("LB_lengths", LB_pars = pars, file = system.file("LRaw_MultiYr.csv", package = "LBSPR"),
#'            dataType = "raw")
#' x <- lbspr_flicc(pars, len, M = 0.3)
#' fit <- fiticc(x$lfd, stocklen(x$lfd, x$lhpar), sel_fun = x$sel_fun, catch_by_gear = 1,
#'               settings = x$settings, by_year = x$by_year)
#' }
#' @export
lbspr_flicc <- function(pars = NULL, lengths = NULL, k = NULL, M = NULL, gear = "fishery") {
  sl <- function(o, s) {
    v <- if (isS4(o)) { if (s %in% methods::slotNames(o)) methods::slot(o, s) else NULL } else o[[s]]
    if (length(v)) v else NULL }
  lhpar <- NULL
  if (!is.null(pars)) {
    mk <- sl(pars, "MK"); linf <- sl(pars, "Linf")
    if (is.null(mk) || is.null(linf)) stop("LB_pars needs Linf and MK.")
    Mp <- M %||% sl(pars, "M")
    if (!is.null(Mp) && !is.na(Mp)) { M <- Mp; k <- M / mk }
    else if (!is.null(k)) M <- mk * k
    else stop("LBSPR only identifies M/K: give M or k (FLicc needs both).")
    f <- if (identical(sl(pars, "L_units"), "mm")) 0.1 else 1
    a <- sl(pars, "Walpha") %||% NA_real_; b <- sl(pars, "Wbeta") %||% 3
    if (is.na(a)) { a <- 1e-5; message("lbspr_flicc: Walpha not set: a = 1e-5 (only yield is affected)") }
    au <- sl(pars, "Walpha_units") %||% "g"
    if (identical(au, "g")) a <- a / 1000
    if (f != 1) a <- a * 10^b        # W = a (10 L_cm)^b with a for mm
    lhpar <- FLPar(c(linf = linf * f, k = k, t0 = 0, M = M, L50 = sl(pars, "L50") * f, L95 = sl(pars, "L95") * f,
                     a = a, b = b), units = "NA")
  }
  lfd <- NULL
  if (!is.null(lengths)) {
    mids <- as.numeric(sl(lengths, "LMids")); ld <- as.matrix(sl(lengths, "LData"))
    yrs <- sl(lengths, "Years") %||% seq_len(ncol(ld))
    lu <- sl(lengths, "L_units")
    if (!length(lu) || !nzchar(lu)) lu <- if (!is.null(pars)) sl(pars, "L_units") else "cm"
    if (!length(lu) || !nzchar(lu)) lu <- "cm"
    f <- if (identical(lu, "mm")) 0.1 else 1
    bw <- if (length(mids) > 1) diff(mids[1:2]) else 1
    lb <- round((mids - bw / 2) * f, 6)
    lfd <- FLCore::FLQuants(stats::setNames(list(FLQuant(ld, dimnames = list(len = as.character(lb), year = as.character(yrs)),
                                                         units = "cm")), gear))
  }
  cvl <- if (!is.null(pars)) sl(pars, "CVLinf") else NULL
  list(lfd = lfd, lhpar = lhpar, sel_fun = "logistic",
       settings = c(list(pop_model = "gtg", obs_model = "mn", ngtg = 13, maxsd = sl(pars %||% list(), "MaxSD") %||% 2),
                    list(CVL = if (length(cvl) && is.finite(cvl)) cvl else 0.1)),
       by_year = TRUE,
       note = "LBSPR mid-points shifted to lower bounds; M/K kept")
}

#' Raise length samples to the catch, by gear
#'
#' Scales each gear's length sample in each year to the catch numbers at length: \eqn{N_g(L) = n_g(L)\,C_g /
#' \sum_L n_g(L) W(L)}, with the catch \eqn{C_g} in weight and \eqn{W(L) = aL^b} at the class mid-point (or
#' \eqn{N_g(L) = n_g(L)\,C_g/\sum_L n_g(L)} for catch in numbers). Sexes in the `unit` dimension are raised
#' jointly, so the sex ratio is kept.
#'
#' Raising is needed when a sample is not proportional to the catch, e.g. samples taken by season or market
#' category that are combined over the year, or to pool gears ([combine_lfd()]). For a multi-gear FLicc fit the
#' gears are kept apart and weighted by `catch_by_gear`, so raising by gear does not change the shape of the
#' compositions; it changes their totals, which the multinomial likelihood reads as sample sizes. Rescale
#' raised compositions to an effective sample size with [lfdess()] before fitting.
#'
#' @param lfd `FLQuants` of length samples by gear.
#' @param catch catch by gear: `FLQuants` (by year) or a named numeric vector (constant over years).
#' @param lhpar `FLPar` with `a` and `b` (kg, cm); not needed for `catch_units = "numbers"`.
#' @param catch_units `"weight"` (t or kg; the units of the result follow) or `"numbers"`.
#' @return `FLQuants` of catch numbers at length by gear (gear-years without catch or sample: 0), with
#'   attribute `"raising"` (raising factor by gear and year).
#' @seealso [combine_lfd()] (raise and pool gears), [lfdess()]
#' @export
raise_lfd <- function(lfd, catch, lhpar = NULL, catch_units = c("weight", "numbers")) {
  catch_units <- match.arg(catch_units)
  if (!inherits(lfd, "FLQuants")) stop("lfd must be an FLQuants by gear.")
  rf <- list()
  out <- lapply(names(lfd), function(g) {
    q <- lfd[[g]]; dn <- dimnames(q)
    L <- as.numeric(dn$len); bw <- if (length(L) > 1) L[2] - L[1] else 1
    W <- if (catch_units == "weight") {
      if (is.null(lhpar)) stop("lhpar with a and b is needed for catch in weight.")
      un <- dn$unit
      if (length(dim(lhpar)) > 2 && all(un %in% dimnames(lhpar)[[2]]))
        sapply(un, function(u) as.numeric(lhpar["a", u][1]) * (L + bw / 2)^as.numeric(lhpar["b", u][1]))
      else matrix(as.numeric(lhpar["a"][1]) * (L + bw / 2)^as.numeric(lhpar["b"][1]), length(L), length(un))
    } else matrix(1, length(L), length(dn$unit))
    cy <- if (inherits(catch, "FLQuants")) {
      if (!g %in% names(catch)) stop("no catch for gear ", g)
      cq <- catch[[g]]; v <- rep(NA_real_, length(dn$year))
      ok <- dn$year %in% dimnames(cq)$year
      v[ok] <- apply(cq[, dn$year[ok]]@.Data, 2, sum, na.rm = TRUE); v
    } else {
      if (!g %in% names(catch)) stop("catch must be named by gear (missing ", g, ")")
      rep(as.numeric(catch[[g]]), length(dn$year))
    }
    a <- q@.Data; a[!is.finite(a)] <- 0
    f <- vapply(seq_along(dn$year), function(j) {
      sw <- sum(a[, j, , , , 1] * W)
      if (sw > 0 && is.finite(cy[j])) cy[j] / sw else 0 }, 0)
    rf[[g]] <<- data.frame(gear = g, year = as.numeric(dn$year), catch = cy, raising = f)
    for (j in seq_along(f)) a[, j, , , , ] <- a[, j, , , , ] * f[j]
    q@.Data[] <- a
    units(q) <- if (catch_units == "weight") "catch numbers (catch units / W units)" else "catch numbers"
    q
  })
  out <- FLCore::FLQuants(stats::setNames(out, names(lfd)))
  attr(out, "raising") <- do.call(rbind, rf)
  out
}
