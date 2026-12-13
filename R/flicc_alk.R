# Growth from age-length keys (conditional age at length)

#' Age-length key for growth estimation in FLicc
#'
#' Aged fish of one gear and year, used in [fiticc()] (`alk = `) to estimate von Bertalanffy growth (Linf, k)
#' jointly with the length compositions. The likelihood is conditional on length, P(age | length), so fish can be
#' selected for ageing at random, stratified by length class or opportunistically by length: the selection drops out.
#' The predicted P(age | length) accounts for length-based selectivity (it cancels at a given length) and for the
#' removal of fast growers by fishing (Rosa Lee effect) through the survival along the length classes. It carries
#' growth information, not information on total mortality.
#'
#' @param data aged fish in one of these formats:
#'   * data frame with `age` and `len` (one row per fish), or `age`, `len` and `n` (counts); optional `sex`
#'     (F, M, U) and `year` (then `year` may be omitted if the frame holds one year);
#'   * `FLPar` of counts with dimensions age x len (x unit) (x iter), as an age-length key sample of FLRef
#'     (`alk.sample()`); a `unit` (or `sex`) dimension holds sexes (F, M, U);
#'   * `FLPars` of such `FLPar`s named by year (FLRef format): one key per year;
#'   * a list named by sex (`F`, `M`, `U`) of `FLPar` or `FLPars` (keys by sex, e.g. of a sex-structured OM);
#'   * a CSV file or table of other tools, e.g. FLOSS `bio.csv` (one row per fish with `len_mm`, `age` (NA when
#'     not aged), `source`, `year`): `len_mm` is converted to cm, rows are kept for `gears` when a gear column
#'     (`gear`, `source`, `fleet`) is present, unaged fish are dropped, `unit` with sex codes is read as `sex`,
#'     and a table with several years gives one key per year.
#'   Lengths are lower limits of the length classes (as in FLRef and FLicc).
#' @param gears gear(s) the fish were sampled from (for diagnostics; P(age | length) does not depend on the gear
#'   when selectivity is length-based).
#' @param year year of the sample (one of the fitted years); taken from the names of an `FLPars`.
#' @param timing sampling time within the year (fraction of the year; 0.5 = mid-year, the mean of year-round sampling).
#' @param iter iteration of an `FLPar`/`FLPars` with several iterations (simulations); default 1.
#' @param species species to keep when the table holds several (column `species`).
#' @param sex sexes to use (any of "F", "M", "U"); default all. A one-sex fit pools the selected sexes (common
#'   growth). A two-sex fit ([stocklen_sex()]) estimates growth by sex: each key is split into its female and male
#'   fish (unsexed fish are left out), and each part is predicted from the growth and survival of its sex, so male
#'   Linf, k and t0 are estimated from the male fish (start values from the male life history, `settings$alk_t0_m`;
#'   priors `t0.prior` and `linf_m.prior`, default `linf.prior`). Keys by sex can also be an FLPar with a unit
#'   dimension F/M.
#' @return an object of class `flicc_alk`, or a list of them (one per year) for an `FLPars`.
#' @examples
#' \dontrun{
#' # data frame, one row per fish
#' key <- alk_flicc(data.frame(age = c(1, 2, 2, 3), len = c(18, 24, 26, 30)), gears = "traps", year = 2025)
#' # FLRef: sampled keys by year (FLPars), iteration 5 of a simulation
#' keys <- alk_flicc(alk.sample(lfds, alks), gears = "handline", iter = 5)
#' fit <- fiticc(lfd, stklen, sel_fun, catch_by_gear, alk = keys, settings = list(alk_t0 = -0.5))
#' }
#' @export
alk_flicc <- function(data, gears, year = NULL, timing = 0.5, iter = 1, sex = NULL, species = NULL) {
  if (is.character(data) && length(data) == 1) data <- utils::read.csv(data, stringsAsFactors = FALSE)
  # keys by sex: a list named F, M, U of FLPar or FLPars (e.g. FLRef keys of a sex-structured OM)
  if (is.list(data) && !inherits(data, "FLPars") && !is.data.frame(data) && !is.null(names(data)) &&
      all(!is.na(sex_code_flicc(names(data), strict = FALSE)))) {
    sx <- sex_code_flicc(names(data))
    tag <- function(z, s) { d <- if (inherits(z, "FLPar")) alk_flpar_df(z, iter) else as.data.frame(z); d$sex <- s; d }
    parts <- Map(function(z, s) {
      if (inherits(z, "FLPars")) {
        yy <- names(z); if (is.null(yy)) stop("an FLPars of age-length keys needs year names.")
        do.call(rbind, Map(function(zz, y) { d <- tag(zz, s); if (nrow(d)) d$year <- as.numeric(y); d }, z, yy))
      } else tag(z, s)
    }, data, sx)
    return(alk_flicc(do.call(rbind, parts), gears = gears, year = year, timing = timing, sex = sex))
  }
  if (inherits(data, "FLPars")) {
    yrs <- names(data)
    if (is.null(yrs) || any(!nzchar(yrs))) stop("an FLPars of age-length keys needs year names.")
    if (!is.null(year)) { keep <- yrs %in% as.character(year); data <- data[keep]; yrs <- yrs[keep] }
    keys <- lapply(seq_along(data), function(j) alk_flicc(data[[j]], gears = gears, year = as.numeric(yrs[j]),
                                                          timing = timing, iter = iter, sex = sex))
    keys <- keys[!vapply(keys, is.null, TRUE)]
    if (!length(keys)) stop("no aged fish in any year.")
    return(keys)
  }
  if (inherits(data, "FLPar")) data <- alk_flpar_df(data, iter)
  data <- alk_table_flicc(as.data.frame(data), gears = gears, iter = iter, species = species)
  if (!all(c("age", "len") %in% names(data))) stop("data needs columns 'age' and 'len'.")
  if (!"n" %in% names(data)) data$n <- 1
  if ("year" %in% names(data)) {
    if (is.null(year)) {
      year <- sort(unique(data$year))
      if (length(year) > 1) {     # one key per year
        keys <- lapply(year, function(y) alk_flicc(data[data$year == y, ], gears = gears, year = y,
                                                   timing = timing, sex = sex))
        keys <- keys[!vapply(keys, is.null, TRUE)]
        if (!length(keys)) stop("no aged fish in any year.")
        return(keys)
      }
    }
    data <- data[data$year %in% year, ]
  }
  if ("sex" %in% names(data)) {
    data$sex <- as.character(data$sex)
    if (!is.null(sex)) data <- data[data$sex %in% sex, ]
  } else if (!is.null(sex)) warning("data have no sex information: 'sex' ignored.", call. = FALSE)
  cols <- intersect(c("age", "len", "n", "sex"), names(data))
  data <- data[is.finite(data$age) & is.finite(data$len) & data$n > 0, cols]
  if (is.null(year) || length(year) != 1) stop("give one 'year' per key: use a list of keys for several years or gears.")
  if (!nrow(data)) { warning("no aged fish in ", year, ".", call. = FALSE); return(NULL) }
  structure(list(data = data, gears = gears, year = as.numeric(year), timing = as.numeric(timing)),
            class = "flicc_alk")
}

# per-fish or count tables from other tools (FLOSS bio.csv: len_mm, source, iter, species, age NA for unaged
# fish; sex or unit with sex codes) to columns age, len (cm), n, sex, year
alk_table_flicc <- function(d, gears = NULL, iter = 1, species = NULL) {
  nms <- names(d)
  csp <- .io_find(nms, "species"); ci <- .io_find(nms, "iter"); cg <- .io_find(nms, "gear")
  if (!is.null(csp)) {
    sps <- unique(as.character(d[[csp]]))
    if (!is.null(species)) d <- d[d[[csp]] %in% species, ]
    else if (length(sps) > 1) stop("the table holds several species (", paste(sps, collapse = ", "), "): give species = .")
  }
  if (!is.null(ci) && length(unique(d[[ci]])) > 1) d <- d[d[[ci]] == unique(d[[ci]])[iter], ]
  if (!is.null(cg) && !is.null(gears) && any(d[[cg]] %in% gears)) d <- d[d[[cg]] %in% gears, ]
  if (!"len" %in% names(d)) {
    cm <- .io_find(nms, "len_mm"); cl <- .io_find(nms, "len")
    if (!is.null(cm)) d$len <- as.numeric(d[[cm]]) / 10 else if (!is.null(cl)) d$len <- as.numeric(d[[cl]])
  }
  cy <- .io_find(names(d), "year"); if (!is.null(cy) && cy != "year") d$year <- d[[cy]]
  cn <- .io_find(names(d), "n"); if (!is.null(cn) && cn != "n") d$n <- d[[cn]]
  if (!"sex" %in% names(d)) {
    cs <- .io_find(names(d), "sex") %||% .io_find(names(d), "unit")
    if (!is.null(cs)) {
      sc <- sex_code_flicc(d[[cs]], strict = FALSE)
      if (anyNA(sc)) stop("column '", cs, "' holds ", paste(utils::head(unique(d[[cs]][is.na(sc)]), 5), collapse = ", "),
                          ": FLicc uses unit/sex for F, M, U only.")
      if (any(sc != "U")) d$sex <- sc
    }
  } else d$sex <- sex_code_flicc(d$sex)
  if ("age" %in% names(d)) d <- d[!is.na(d[["age"]]), ]                     # unaged fish (FLOSS bio.csv)
  d
}

# FLPar of counts (age x len [x unit/sex] [x iter]) to a long data frame of one iteration
alk_flpar_df <- function(x, iter = 1) {
  dn <- dimnames(x)
  if (!all(c("age", "len") %in% names(dn))) stop("an FLPar age-length key needs dimensions 'age' and 'len'.")
  if ("iter" %in% names(dn)) {
    ni <- length(dn$iter)
    if (iter > ni) stop("iter ", iter, " requested, the key has ", ni, " iteration(s).")
  }
  d <- as.data.frame(x)
  if ("iter" %in% names(d)) d <- d[as.character(d$iter) == dn$iter[iter], ]
  sx <- intersect(c("unit", "sex"), names(d))
  out <- data.frame(age = as.numeric(as.character(d$age)), len = as.numeric(as.character(d$len)), n = d$data)
  if (length(sx)) {
    s <- as.character(d[[sx[1]]])
    if (!all(s %in% c("unique", "all"))) {
      sc <- sex_code_flicc(s, strict = FALSE)
      if (anyNA(sc)) stop("FLPar age-length key: unit holds ", paste(unique(s[is.na(sc)]), collapse = ", "),
                          "; FLicc uses unit for sex (F, M, U).")
      out$sex <- sc
    }
  }
  out[is.finite(out$n) & out$n > 0, ]
}

# one flat list of flicc_alk keys
alk_list_flicc <- function(alk) {
  if (inherits(alk, "flicc_alk")) alk <- list(alk)
  alk <- unlist(lapply(alk, function(k) if (inherits(k, "flicc_alk")) list(k) else k), recursive = FALSE)
  alk <- alk[!vapply(alk, is.null, TRUE)]
  if (!length(alk) || !all(vapply(alk, inherits, TRUE, "flicc_alk")))
    stop("alk must be an alk_flicc() object or a list of them.")
  alk
}

# keys split by sex (two-sex fits): one key per sex F and M, unsexed fish left out
alk_by_sex_flicc <- function(alk) {
  unlist(lapply(alk_list_flicc(alk), function(k) {
    sx <- as.character(k$data$sex %||% rep("U", nrow(k$data)))
    lapply(intersect(c("F", "M"), unique(sx)), function(s) { k$data <- k$data[sx == s, , drop = FALSE]; k })
  }), recursive = FALSE)
}

# TMB data of the ALK block (defaults when there is no ALK)
alk_tmb_data_flicc <- function(alk, LLB, years, lhpar, settings, nsex = 1L, lhpar_m = NULL) {
  none <- list(alk_on = 0L, alk_mkk = 0L, alk_logM = 0, alk_t0 = 0, alk_maxsd = 3,
               alk_gl_x = 0, alk_gl_w = 2, alk_age = 0, alk_year = 0L, alk_tau = 0.5,
               alk_obs = array(0, c(1, 1, 1)), alk_param = 0L, alk_aref = c(0, 1), alk_spread = 0L, alk_robust = 0,
               alk_sex = 0L, alk_two = 0L, alk_logM_m = 0, alk_t0_m = 0)
  if (is.null(alk)) return(none)
  alk <- alk_list_flicc(alk)
  # sex of each key: one-sex fits pool the sexes (common growth). Two-sex fits predict each key from the growth and
  # survival of its sex (male Linf, k and t0 estimated from the male keys); a key holding both sexes (a data frame
  # with a sex column, or an FLPar with a unit dimension F/M) is split into its female and male parts, and unsexed
  # fish (U) are left out
  two <- nsex == 2L
  if (two) {
    alk <- alk_by_sex_flicc(alk)
    if (!length(alk)) stop("two-sex fit with an ALK: the keys hold no sexed fish (sex F or M).", call. = FALSE)
    ksex <- vapply(alk, function(k) as.character(k$data$sex[1]), "")
    if (!all(c("F", "M") %in% ksex))
      stop("two-sex fit with an ALK: give aged fish of both sexes (growth of each sex is estimated from its keys).",
           call. = FALSE)
    if (!is.null(settings$alk_spread) && settings$alk_spread != "none")
      stop("alk_spread is not available for two-sex ALKs.", call. = FALSE)
  } else ksex <- rep("U", length(alk))
  nlen <- length(LLB)
  bw <- if (nlen > 1) LLB[nlen] - LLB[nlen - 1] else 1
  ub <- c(LLB[-1], LLB[nlen] + bw)
  amax <- max(vapply(alk, function(k) max(k$data$age), 0)) + 2
  ages <- 0:amax
  obs <- array(0, c(length(ages), nlen, length(alk)))
  yi <- integer(length(alk))
  for (j in seq_along(alk)) {
    d <- alk[[j]]$data
    li <- findInterval(d$len, LLB)
    li[d$len >= ub[nlen]] <- 0L
    ok <- li >= 1
    if (any(!ok)) warning(sum(d$n[!ok]), " aged fish outside the length classes ignored (key ", j, ").", call. = FALSE)
    for (r in which(ok)) obs[d$age[r] + 1, li[r], j] <- obs[d$age[r] + 1, li[r], j] + d$n[r]
    yi[j] <- match(alk[[j]]$year, years) - 1L
    if (is.na(yi[j])) stop("ALK year ", alk[[j]]$year, " is not a fitted year.")
  }
  gq <- statmod::gauss.quad(if (!is.null(settings$alk_nq)) settings$alk_nq else 5, "legendre")
  ag <- if (!is.null(settings$alk_growth)) settings$alk_growth else c("linf", "k", "t0")
  t0 <- if (!is.null(settings$alk_t0)) settings$alk_t0 else {
    if (!"t0" %in% ag) warning("t0 fixed and settings$alk_t0 not given: t0 = 0 assumed for the ALK.", call. = FALSE)
    0                                                    # start value when t0 is estimated
  }
  fixM <- if (is.null(settings$alk_fixM)) TRUE else isTRUE(settings$alk_fixM)   # default: M fixed
  # growth parameters: "vb" (Linf, k, t0) or "lengths" (mean lengths at two reference ages and k, as SS3);
  # reference ages by default the 10% and 90% quantiles of the age at capture of the aged fish
  apar <- if (is.null(settings$alk_param)) "vb" else match.arg(settings$alk_param, c("vb", "lengths"))
  aref <- if (!is.null(settings$alk_aref)) as.numeric(settings$alk_aref) else {
    aa <- unlist(lapply(alk, function(k) rep(k$data$age + k$timing, k$data$n)))
    as.numeric(stats::quantile(aa, c(0.1, 0.9), names = FALSE))
  }
  # extra spread of length at age in the ALK only (the growth groups of the length compositions are unchanged):
  # "none", "sd" (additive SD, cm), "cv" (SS3 type: CV1 at L(A1), linear in mean length to CVL at Linf) or
  # "const" (total SD = CVL x Linf at every age, no parameter)
  spr <- if (is.null(settings$alk_spread)) "none" else match.arg(settings$alk_spread, c("none", "sd", "cv", "const"))
  if (apar == "lengths") {
    if (length(aref) != 2 || !(aref[2] > aref[1])) stop("settings$alk_aref must be two ages A1 < A2.")
    if (!all(c("linf", "k", "t0") %in% ag)) stop("alk_param = \"lengths\" estimates all three growth parameters ",
                                                  "(alk_growth = c(\"linf\", \"k\", \"t0\")).")
  }
  t0m <- if (!is.null(settings$alk_t0_m)) settings$alk_t0_m else if (two && !is.null(lhpar_m) && "t0" %in% dimnames(lhpar_m)$params &&
              is.finite(as.numeric(lhpar_m["t0"]))) as.numeric(lhpar_m["t0"]) else t0
  list(alk_on = 1L, alk_mkk = as.integer(fixM), alk_logM = log(as.numeric(lhpar["M"])),
       alk_sex = as.integer(two & ksex == "M"), alk_two = as.integer(two),
       alk_logM_m = if (two) log(as.numeric(lhpar_m["M"])) else 0, alk_t0_m = as.numeric(t0m),
       # Linf range of the ALK integral: wider than the GTG range (maxsd), so that every aged fish stays possible
       # under the normal tails; with the GTG range a fish just outside it for all ages gets P = 0 for every age
       # and the likelihood jumps (a cliff the optimizer cannot cross)
       alk_t0 = as.numeric(t0), alk_maxsd = if (!is.null(settings$alk_maxsd)) as.numeric(settings$alk_maxsd) else 0,
       alk_gl_x = as.numeric(gq$nodes), alk_gl_w = as.numeric(gq$weights), alk_age = as.numeric(ages),
       alk_year = as.integer(yi), alk_tau = vapply(alk, function(k) k$timing, 0), alk_obs = obs,
       alk_param = as.integer(apar == "lengths"), alk_aref = aref,
       alk_robust = if (is.null(settings[["alk_robust", exact = TRUE]])) 0 else as.numeric(settings[["alk_robust", exact = TRUE]]),
       alk_spread = match(spr, c("none", "sd", "cv", "const")) - 1L, alk_s_init = if (is.null(settings[["alk_s", exact = TRUE]])) NA_real_ else as.numeric(settings[["alk_s", exact = TRUE]]))
}

# defaults for fits made before the ALK option
alk_defaults_tmb_flicc <- function(td) {
  d <- alk_tmb_data_flicc(NULL)
  for (nm in names(d)) if (is.null(td[[nm]])) td[[nm]] <- d[[nm]]
  td
}

#' Fit of the age-length keys
#'
#' Observed and predicted mean age by length class for each key of a fit with `alk`.
#' @param fit a [fiticc()] fit with `alk`.
#' @return data frame: key, length, observed and predicted mean age, number aged.
#' @export
alk_fit_flicc <- function(fit) {
  td <- fit$tmb_data
  if (is.null(td$alk_on) || td$alk_on != 1L) stop("fit has no ALK.")
  growth <- fit$growth
  Linf <- growth[["linf"]]; k <- growth[["k"]]; CVL <- fit$settings$CVL
  out <- list()
  for (j in seq_len(dim(td$alk_obs)[3])) {
    o <- td$alk_obs[, , j]
    n <- colSums(o)
    obs_mean <- ifelse(n > 0, colSums(o * td$alk_age) / n, NA)
    # predicted mean age at length (no mortality): from the growth curve and the Linf distribution
    g <- 1 - exp(-k * (td$alk_age + td$alk_tau[j] - growth[["t0"]]))
    Lm <- td$LLB + (td$LLB[2] - td$LLB[1]) / 2
    p <- sapply(Lm, function(L) { d <- stats::dnorm(L / pmax(g, 1e-4), Linf, CVL * Linf) / pmax(g, 1e-4); d / sum(d) })
    out[[j]] <- data.frame(key = j, len = td$LLB, n = n, obs = obs_mean,
                           pred_nomort = colSums(p * td$alk_age))
  }
  do.call(rbind, out)
}
