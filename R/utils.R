#' Convert FLicc TMB report output to FLQuant/FLQuants objects
#'
#' Converts selected elements from a fitted FLicc TMB report and its
#' associated `tmb_data` input list into a structured list of FLR objects.
#' The returned list contains `FLQuant` and `FLQuants` objects for
#' abundance, observed and predicted length compositions, selectivity,
#' fishing mortality by gear, and spawning potential ratio.
#'
#' This helper is intended to provide a more FLR-friendly representation of
#' model output than the raw arrays returned by `obj$report()`.
#'
#' @param report A list of reported model outputs, typically returned by
#'   `obj$report()` from a fitted TMB model. Expected elements include
#'   `N_y`, `Sel`, `plen`, `plen_all_y`, `Fk`, and `spr_y`.
#' @param tmb_data A TMB data list used to fit the model. Expected elements
#'   include `year_names`, `gear_names`, `LLB`, and `obs`.
#'
#' @details
#' The returned object is a named list with the following components:
#' \describe{
#'   \item{`N`}{An `FLQuant` containing estimated numbers-at-length by year.}
#'   \item{`sel`}{An `FLQuants` object with one `FLQuant` per gear,
#'   containing selectivity-at-length.}
#'   \item{`obslen`}{An `FLQuants` object with one `FLQuant` per gear,
#'   containing observed length frequencies by year.}
#'   \item{`predlen_gear`}{An `FLQuants` object with one `FLQuant` per gear,
#'   containing predicted length compositions by year and gear.}
#'   \item{`predlen`}{An `FLQuants` object containing predicted length
#'   compositions by year for each gear-specific component returned in
#'   `report$plen_all_y`.}
#'   \item{`Fk`}{An `FLQuants` object with one `FLQuant` per gear,
#'   containing fishing mortality by year.}
#'   \item{`spr`}{An `FLQuant` containing spawning potential ratio by year.}
#' }
#'
#' Length classes are mapped to the `quant`/`len` dimension, years to the
#' `year` dimension, and gears are represented as separate elements in
#' `FLQuants` objects.
#'
#' @return A named list containing `FLQuant` and `FLQuants` objects.
#'
#' @seealso [FLCore::FLQuant()], [FLCore::FLQuants()]
#'
#' @examples
#' \dontrun{
#' rep <- fit$obj$report()
#' flqs <- as_FLQuants(rep, fit$tmb_data)
#'
#' flqs$N
#' flqs$obslen
#' flqs$predlen_gear
#' flqs$predlen
#' flqs$spr
#' names(flqs$obslen)
#' names(flqs$predlen_gear)
#' }
#'
#' @export

as_FLQuants <- function(fit,stklen) {

  pop_model <- if (!is.null(fit$pop_model)) fit$pop_model else
    if (!is.null(fit$settings$pop_model)) fit$settings$pop_model else "gamma"

  obs_model <- if (!is.null(fit$obs_model)) fit$obs_model else
    if (!is.null(fit$settings$obs_model)) fit$settings$obs_model else "nb"


  tmb_data <- fit$tmb_data
  report <- fit$report
  yrs   <- an(tmb_data$year_names)
  gears <- tmb_data$gear_names
  lens  <- an(tmb_data$LLB)
  k <- an(stklen@lhpar["k"])


  out <- list()

  out$N <- FLCore::FLQuant(
    report$N_y,
    dimnames = list(
      len = lens,
      year = yrs,
      unit = "unique",
      season = "all",
      area = "unique",
      iter = "1"
    )
  )
  units(out$N) <- "1000"


  out$w_at_len <- stklen@catch.wt

  # two sexes: numbers by sex per total recruit on the female time scale
  # (unit F, M), male M, weight and maturity at length, fitted male life history
  if (!is.null(tmb_data$nsex) && tmb_data$nsex == 2L && !is.null(report$N_y_m)) {
    sr <- tmb_data$sex_ratio; kr <- tmb_data$k_ratio
    dn2 <- list(len = lens, year = yrs, unit = c("F", "M"), season = "all", area = "unique", iter = "1")
    out$N_sex <- FLCore::FLQuant(c(sr * report$N_y, (1 - sr) * kr * report$N_y_m), dimnames = dn2, units = "1000")
    dn1 <- list(len = lens, year = yrs, unit = "unique", season = "all", area = "unique", iter = "1")
    k_m <- k / kr
    out$M_m <- FLCore::FLQuant(as.numeric(report$Mk_m) * k_m * tmb_data$Mscaler_m, dimnames = dn1, units = "m")
    out$w_at_len_m <- FLCore::FLQuant(tmb_data$wt_m, dimnames = dn1, units = "kg")
    out$mat_m <- FLCore::FLQuant(tmb_data$mat_m, dimnames = dn1)
    out$lhpar_m <- FLCore::FLPar(linf = as.numeric(report$Linf_m), k = k_m, Mk = as.numeric(report$Mk_m),
                                 M = as.numeric(report$Mk_m) * k_m, CVL = as.numeric(report$CVL_m))
    out$sex_ratio <- sr
  }


  # FLQuants
  out$sel_gear<- FLCore::FLQuants(lapply(1:length(gears),function(x){
    dat <- report$Sel[,x]
    FLCore::FLQuant(
      dat,
      dimnames = list(
        len = lens,
        year = "all",
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ))
  }))
  names(out$sel_gear) <- gears

  # FLQuants
  out$sel <-FLCore::FLQuant(
    report$sel_joint,
      dimnames = list(
        len = lens,
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
    ))
  out$sel <-  out$sel%/%apply( out$sel,2,max)



  # FLQuants
  out$catch_by_gear <- FLCore::FLQuants(lapply(1:length(gears),function(x){
    dat <- tmb_data$catch_wt[,x]
    FLCore::FLQuant(
      dat,
      dimnames = list(
        len = "all",
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ))
  }))
  names(out$catch_by_gear) <-  gears

  # predicted catch shares by gear and year, in weight (matched to
  # catch_by_gear) and in numbers (used to combine gear compositions)
  share_flq <- function(m) {
    q <- FLCore::FLQuants(lapply(seq_along(gears), function(x)
      FLCore::FLQuant(m[, x], dimnames = list(len = "all", year = yrs, unit = "unique",
                                              season = "all", area = "unique", iter = "1"))))
    names(q) <- gears
    q
  }
  if (!is.null(report$catch_share))   out$catch_share   <- share_flq(report$catch_share)
  if (!is.null(report$catch_share_n)) out$catch_share_n <- share_flq(report$catch_share_n)


  # FLQuants
  out$predlen_gear <- FLCore::FLQuants(lapply(1:length(gears),function(x){
    dat <- report$plen[,,x]
    FLCore::FLQuant(
      dat,
      dimnames = list(
        len = lens,
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ),unit="cm")
  }))
  names(out$predlen_gear) <- gears

  # sexed compositions (nsex = 2): observed counts and predicted proportions
  # by sex (unit F, M); predicted proportions are shares of the gear's catch
  # (or survey sample) over both sexes
  if (!is.null(tmb_data$nsex) && tmb_data$nsex == 2L && !is.null(report$plen_sex)) {
    sexq <- function(a) FLCore::FLQuants(stats::setNames(lapply(seq_along(gears), function(x)
      FLCore::FLQuant(a[, , x, , drop = TRUE],
                      dimnames = list(len = lens, year = yrs, unit = c("F", "M"), season = "all",
                                      area = "unique", iter = "1"), units = "cm")), gears))
    out$obslen_sex  <- sexq(tmb_data$obs_sex)
    out$predlen_sex <- sexq(report$plen_sex)
  }



    dat <- report$plen_all_y
    out$predlen <- FLCore::FLQuant(
      dat,
      dimnames = list(
        len = lens,
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ),unit="cm")
    #units(flq) <- "proportion"

  names(out$predlen) <- gears

  out$obslen <- FLCore::FLQuants(lapply(1:length(gears),function(x){
    dat <- tmb_data$obs[,,x]
    FLCore::FLQuant(
      dat,
      dimnames = list(
        len = lens,
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ),unit="cm")
  }))
  names(out$obslen) <- gears

  out$Mk <- FLCore::FLQuant(
    an(report$Mk*tmb_data$Mscaler),
    dimnames = list(
      len = lens,
      year = yrs,
      unit = "unique",
      season = "all",
      area = "unique",
      iter = "1"
    ))
  units(out$Mk) <- "Mk"

  out$Fk <- FLQuants(lapply(1:length(gears),function(x){
    dat <- report$Fk[,x]
    flq = FLCore::FLQuant(
      dat,
      dimnames = list(
        len = "all",
        year = yrs,
        unit = "unique",
        season = "all",
        area = "unique",
        iter = "1"
      ))
    units(flq) <- "Fk"
    flq
  }))
  names(out$Fk) <- gears

  out$F <-FLCore::FLQuant(
    report$Fk_l*k,
    dimnames = list(
      len = lens,
      year = yrs,
      unit = "unique",
      season = "all",
      area = "unique",
      iter = "1"
    ))

  out$Fap <- apply(out$F,2:6,max,na.rm=TRUE)

  out$M <- FLCore::FLQuant(
    an(report$Mk*k*tmb_data$Mscaler),
    dimnames = list(
      len = lens,
      year = yrs,
      unit = "unique",
      season = "all",
      area = "unique",
      iter = "1"
    ))

  out$mat <- FLCore::mat(stklen)

  out$spr <- FLCore::FLQuant(
    matrix(report$spr_y, nrow = 1),
    dimnames = list(
      quant = "all",
      year = yrs,
      unit = "unique",
      season = "all",
      area = "unique",
      iter = "1"
    )
  )
  units(out$spr) <- "spr"

  out$lhpar <- stklen@lhpar
  out$lhpar["linf"] <- report$Linf
  out$lhpar["Mk"] <- report$Mk
  out$lhpar["M"] <- out$lhpar["k"]*report$Mk

  out$selpars <- selpars_flicc(fit)
  out$pars <- FLPar(Linf=report$Linf, Galpha= report$Galpha,
                    Gbeta = report$Gbeta,phi=report$phi)

  par_list <- list(Linf = report$Linf)

  if (pop_model == "gamma") {
    par_list$Galpha <- report$Galpha
    par_list$Gbeta  <- report$Gbeta
  }

  if (pop_model == "gtg") {
    if (!is.null(report$CVL))     par_list$CVL   <- report$CVL
    if (!is.null(tmb_data$ngtg))  par_list$ngtg  <- tmb_data$ngtg
    if (!is.null(fit$settings$maxsd)) par_list$maxsd <- fit$settings$maxsd
    if (!is.null(fit$settings$Mpow))  par_list$Mpow  <- fit$settings$Mpow
  }

  if (obs_model == "nb") {
    par_list$phi <- report$phi
  }

  out$pars <- do.call(FLCore::FLPar, par_list)


  out$Lmid = tmb_data$Lmid
  if (pop_model == "gamma") {
    out$node <- tmb_data$node
    out$quad_wt <- tmb_data$quad_wt
  }
  # Fspr for settings$spr_ref and per-recruit numbers-at-length at Fspr,
  # computed in TMB at report time (FLicc >= 1.0.9)
  if (!is.null(report$brp_Fspr) && !is.null(tmb_data$brp_spr)) {
    fs <- as.numeric(report$brp_Fspr); fs[fs < 0] <- NA_real_
    out$spr_ref <- 100 * as.numeric(tmb_data$brp_spr)
    out$Fspr <- stats::setNames(fs, paste0("Fspr", out$spr_ref))
    out$Nspr <- report$brp_Nspr
    if (!is.null(tmb_data$nsex) && tmb_data$nsex == 2L && !is.null(report$brp_Nspr_m)) {
      # both sexes per total recruit (reference composition for LBIspr)
      out$Nspr <- tmb_data$sex_ratio * report$brp_Nspr + (1 - tmb_data$sex_ratio) * report$brp_Nspr_m
    }
  }
  if (pop_model == "gtg") {
    # GTG inputs at the estimates, used by nf_from_flicc() and reference points
    out$gtgLinfs <- report$gtgLinfs
    out$recP     <- report$recP
    out$MKMat    <- report$MKMat
  }
  out$logLik <- -fit$opt$objective
  out$pop_model <- pop_model
  out$obs_model <- obs_model

  # exploitable potential ratio (vulnerable biomass per recruit, fished/unfished)
  if (!is.null(report$epr_y)) {
    out$epr <- FLCore::FLQuant(matrix(report$epr_y, nrow = 1),
      dimnames = list(quant = "all", year = yrs, unit = "unique", season = "all",
                      area = "unique", iter = "1"))
    units(out$epr) <- "epr"
  }
  out$FLReport <- TRUE
  return(out)

}




#' Lorenzen natural mortality at length
#'
#' Computes natural mortality at length using a Lorenzen-style allometric
#' relationship referenced to a chosen length.
#'
#' @param len Numeric vector of lengths, usually bin midpoints.
#' @param Mref Natural mortality at the reference length.
#' @param reflen Reference length corresponding to \code{Mref}.
#' @param a Length-weight coefficient.
#' @param b Length-weight exponent.
#' @param exponent Lorenzen exponent on weight. Default is \code{-0.288}.
#'
#' @return Numeric vector of natural mortality values at length.
#' @export
m_lorenzen <- function(len, Mref, reflen, a, b, exponent = -0.288) {
  stopifnot(all(len > 0), Mref > 0, reflen > 0, a > 0, b > 0)

  w <- a * len^b
  wref <- a * reflen^b

  Mref * (w / wref)^exponent
}

#' Gislason natural mortality at length
#'
#' Computes natural mortality at length using the Gislason et al. length-based
#' empirical formula.
#'
#' @param len Numeric vector of lengths, usually bin midpoints.
#' @param linf Asymptotic length.
#' @param k Von Bertalanffy growth coefficient.
#'
#' @return Numeric vector of natural mortality values at length.
#' @export
m_gislason <- function(len, linf, k) {
  stopifnot(all(len > 0), linf > 0, k > 0)

  exp(0.55 - 1.61 * log(len) + 1.44 * log(linf) + log(k))
}

#' Selectivity parameter names by selectivity function
#'
#' Returns the expected user-facing selectivity parameter names for each
#' supported FLicc selectivity function. These names are intended for
#' reporting, helper constructors, and user input on the natural length scale.
#'
#' For logistic selectivity, the user-facing parameterization is
#' \code{SL50} and \code{SL95}, where \code{SL50} is the length at 50 percent
#' selectivity and \code{SL95} is the length at 95 percent selectivity.
#' Internally, the TMB model uses \code{SL50} and
#' \code{dSL = SL95 - SL50}, but this internal representation is hidden from
#' the user.
#'
#' For double-sided normal selectivity, parameters are
#' \code{mode}, \code{lsd}, and \code{rsd}, corresponding to the modal length,
#' left-side standard deviation, and right-side standard deviation.
#'
#' For symmetric normal selectivity, parameters are
#' \code{mode} and \code{sd}, corresponding to the modal length and standard
#' deviation.
#'
#' @return A named list with one character vector per supported selectivity
#'   function:
#'   \describe{
#'     \item{\code{logistic}}{\code{c("SL50", "SL95")}}
#'     \item{\code{dsnormal}}{\code{c("mode", "lsd", "rsd")}}
#'     \item{\code{normal}}{\code{c("mode", "sd")}}
#'   }
#'
#' @details
#' These parameter names are intended as the standard user-facing convention
#' throughout FLicc. They are especially useful when:
#' \itemize{
#'   \item constructing \code{FLPar} or \code{FLPars} objects for selectivity,
#'   \item extracting fitted selectivity parameters for reporting,
#'   \item validating user input in helper functions,
#'   \item mapping between natural-scale selectivity parameters and the internal
#'     packed TMB parameter vector \code{Sm}.
#' }
#'
#' Internally, the TMB objective function parameterizes selectivity relative to
#' \code{Linf} on the log scale. For example, logistic selectivity is fitted
#' internally as \code{log(SL50 / Linf)} and \code{log((SL95 - SL50) / Linf)}.
#' However, reporting and helper functions should generally use the more
#' interpretable natural-scale names returned here.
#'
#' @examples
#' sel_parnames <- list(
#'   logistic = c("SL50", "SL95"),
#'   dsnormal = c("mode", "lsd", "rsd"),
#'   normal   = c("mode", "sd")
#' )
#'
#' sel_parnames$logistic
#' sel_parnames$dsnormal
#' sel_parnames$normal
#'
#' # Example FLPar objects on the natural length scale
#' trawl_par <- FLCore::FLPar(setNames(c(24, 30), c("SL50", "SL95")))
#' gillnet_par <- FLCore::FLPar(setNames(c(28, 4, 8), c("mode", "lsd", "rsd")))
#'
#' @seealso \code{\link[FLCore]{FLPar}}, \code{\link[FLCore]{FLPars}}
#'
#'@export

selpars_flicc <- function(fit) {

  parlist <- fit$obj$env$parList()
  Sm <- parlist$Sm
  Linf <- if (!is.null(fit$growth)) fit$growth[["linf"]] else exp(parlist$log_Linf)

  sel_type   <- fit$tmb_data$sel_type
  sm_start   <- fit$tmb_data$sm_start
  sm_n       <- fit$tmb_data$sm_n
  gear_names <- fit$tmb_data$gear_names

  out <- vector("list", length(gear_names))
  names(out) <- gear_names

  for (g in seq_along(gear_names)) {

    start <- sm_start[g] + 1L
    idx <- start:(start + sm_n[g] - 1L)
    pars <- Sm[idx]

    if (sel_type[g] == 1L) {
      # internal: SL50, dSL
      SL50 <- exp(pars[1]) * Linf
      dSL  <- exp(pars[2]) * Linf
      SL95 <- SL50 + dSL

      out[[g]] <- FLCore::FLPar(
        setNames(c(SL50 , SL95), c("SL50", "SL95"))
      )

    } else if (sel_type[g] == 2L) {
      mode <- exp(pars[1]) * Linf
      lsd  <- exp(pars[2]) * Linf
      rsd  <- exp(pars[3]) * Linf

      out[[g]] <- FLCore::FLPar(
        setNames(c(mode, lsd, rsd), c("mode", "lsd", "rsd"))
      )

    } else if (sel_type[g] == 3L) {
      mode <- exp(pars[1]) * Linf
      sd   <- exp(pars[2]) * Linf

      out[[g]] <- FLCore::FLPar(
        setNames(c(mode, sd), c("mode", "sd"))
      )

    } else if (sel_type[g] == 4L) {
      m1 <- exp(pars[1]) * Linf; s1 <- exp(pars[2]) * Linf
      m2 <- m1 + exp(pars[3]) * Linf; s2 <- exp(pars[4]) * Linf; h <- exp(pars[5])
      out[[g]] <- FLCore::FLPar(
        setNames(c(m1, s1, m2, s2, h), c("mode1", "sd1", "mode2", "sd2", "h"))
      )

    } else if (sel_type[g] == 5L) {
      m1 <- exp(pars[1]) * Linf; s1 <- exp(pars[2]) * Linf
      m2 <- m1 + exp(pars[3]) * Linf; l2 <- exp(pars[4]) * Linf; r2 <- exp(pars[5]) * Linf
      h <- exp(pars[6])
      out[[g]] <- FLCore::FLPar(
        setNames(c(m1, s1, m2, l2, r2, h), c("mode1", "sd1", "mode2", "lsd2", "rsd2", "h"))
      )

    } else {
      stop("Unknown sel_type for gear ", gear_names[g])
    }
    FLCore::units(out[[g]]) <- "cm"
  }

  FLPars(out)


}

#' Extract log-likelihood from a fitted FLicc model
#'
#' Returns the fitted log-likelihood from a \code{"flicc_tmb_fit"} object as a
#' \code{logLik}-class object. The value is computed as the negative of the
#' TMB objective function at the optimum.
#'
#' The returned object includes \code{df}, taken as the number of estimated
#' parameters in \code{object$opt$par}, and \code{nobs}, taken as the number of
#' rows in \code{as.data.frame(object$report$obslen)}.
#'
#' @param object A fitted \code{"flicc_tmb_fit"} object.
#' @param ... Additional arguments, ignored.
#'
#' @return An object of class \code{logLik}.
#'
#' @details
#' This helper assumes that \code{object$opt$objective} is the negative
#' log-likelihood returned by TMB. If penalties or priors were included in the
#' objective function, the returned value should be interpreted as the
#' corresponding penalized log-likelihood or objective-based criterion rather
#' than a pure data likelihood.
#'
#' @examples
#' \dontrun{
#' LL <- LLflicc(fit)
#' LL
#' AIC(LL)
#' BIC(LL)
#' }
#'
#' @export

LLflicc <- function(object, ...) {
  structure(
    -object$opt$objective,
    df = length(object$opt$par),
    nobs = nrow(as.data.frame(object$report$obslen)),
    class = "logLik"
  )
}



#' Complete missing length bins across gears and years
#'
#' Standardises a wide-format length-frequency table so that all gears share
#' the same length-bin grid. Missing bin combinations are added and filled with
#' zero counts, which is useful before converting length-frequency data to
#' \code{FLQuantLen}-style inputs for \code{fiticc()}.
#'
#' The function assumes the input is in wide format with:
#' \itemize{
#'   \item one column containing length-bin values,
#'   \item one column identifying gear,
#'   \item all remaining columns representing years or other count fields.
#' }
#'
#' Column names beginning with \code{"X"} are cleaned automatically, so year
#' columns such as \code{"X2019"} become \code{"2019"}.
#'
#' If \code{by} is not supplied, the function infers the bin width as the
#' smallest positive difference between unique length values in
#' \code{len_col}. This works well when the intended bin spacing is constant
#' but some bins are missing from one or more gears.
#'
#' @param dat A \code{data.frame} in wide format containing length-frequency
#'   data.
#' @param len_col Character string giving the name of the length column.
#'   Default is \code{"len"}.
#' @param gear_col Character string giving the name of the gear column.
#'   Default is \code{"gear"}.
#' @param by Optional numeric value giving the common bin width. If
#'   \code{NULL}, the width is inferred from the smallest positive spacing in
#'   the observed length values.
#'
#' @return A \code{data.frame} with a completed common length grid across all
#'   gears. Missing year/count values are filled with zero. The output is sorted
#'   by gear and length.
#'
#' @details
#' This helper is intended for cases where different gears appear to have
#' unequal spacing only because empty bins were omitted from the original table.
#' Rather than interpolating data, the function reconstructs the full length
#' sequence and inserts the missing bins explicitly with zero counts.
#'
#' This is generally preferable to interpolation when the original bins already
#' represent the intended sampling design.
#'
#' @examples
#' dat <- data.frame(
#'   len  = c(9.0, 9.5, 10.5, 11.0, 9.0, 10.0, 11.0),
#'   gear = c("Trawl", "Trawl", "Trawl", "Trawl",
#'            "Gillnet", "Gillnet", "Gillnet"),
#'   X2019 = c(0, 4, 0, 2, 1, 3, 0),
#'   X2020 = c(0, 0, 1, 0, 0, 2, 4)
#' )
#'
#' # infer bin width from the data
#' complete_lfd_bins(dat)
#'
#' # or specify the intended bin width directly
#' complete_lfd_bins(dat, by = 0.5)
#'
#' @export

complete_lfd_bins <- function(dat, len_col = "len", gear_col = "gear", by = NULL) {
  dat <- as.data.frame(dat)
  stopifnot(is.data.frame(dat))
  stopifnot(len_col %in% names(dat), gear_col %in% names(dat))
  names(dat) <- sub("^X", "", names(dat))

  year_cols <- setdiff(names(dat), c(len_col, gear_col))

  # infer bin width from smallest positive difference if not given
  if (is.null(by)) {
    ulen <- sort(unique(dat[[len_col]]))
    dd <- diff(ulen)
    dd <- dd[dd > 0]
    by <- min(dd, na.rm = TRUE)
  }

  # common master grid across all gears
  len_grid <- seq(
    from = min(dat[[len_col]], na.rm = TRUE),
    to   = max(dat[[len_col]], na.rm = TRUE),
    by   = by
  )

  template <- expand.grid(
    len  = len_grid,
    gear = unique(dat[[gear_col]]),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  names(template) <- c(len_col, gear_col)

  out <- merge(template, dat, by = c(len_col, gear_col), all.x = TRUE, sort = TRUE)

  # replace missing counts by zero
  for (yy in year_cols) {
    out[[yy]][is.na(out[[yy]])] <- 0
  }

  out <- out[order(out[[gear_col]], out[[len_col]]), ]
  rownames(out) <- NULL
  out
}


complete_lfd_bins <- function(dat, len_col = "len", gear_col = "gear", by = NULL) {
  stopifnot(is.data.frame(dat))
  stopifnot(len_col %in% names(dat), gear_col %in% names(dat))
  names(dat) <- sub("^X", "", names(dat))


  year_cols <- setdiff(names(dat), c(len_col, gear_col))

  # infer bin width from smallest positive difference if not given
  if (is.null(by)) {
    ulen <- sort(unique(dat[[len_col]]))
    dd <- diff(ulen)
    dd <- dd[dd > 0]
    by <- min(dd, na.rm = TRUE)
  }

  # common master grid across all gears
  len_grid <- seq(
    from = min(dat[[len_col]], na.rm = TRUE),
    to   = max(dat[[len_col]], na.rm = TRUE),
    by   = by
  )

  template <- expand.grid(
    len  = len_grid,
    gear = unique(dat[[gear_col]]),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  names(template) <- c(len_col, gear_col)

  out <- merge(template, dat, by = c(len_col, gear_col), all.x = TRUE, sort = TRUE)

  # replace missing counts by zero
  for (yy in year_cols) {
    out[[yy]][is.na(out[[yy]])] <- 0
  }

  out <- out[order(out[[gear_col]], out[[len_col]]), ]
  rownames(out) <- NULL
  out
}

#' Convert wide length-frequency tables to FLQuants
#'
#' Converts a wide \code{data.frame} of length-frequency observations into
#' an \code{FLQuants} object suitable as FLicc length-frequency input.
#'
#' The input table is expected to contain:
#' \itemize{
#'   \item column 1: length class values,
#'   \item column 2: gear names,
#'   \item remaining columns: annual length-frequency data by year.
#' }
#'
#' One \code{FLQuant} is created per gear, and the resulting collection is
#' returned as an \code{FLQuants} object.
#'
#' @param lfd A \code{data.frame} with length in the first column, gear in the
#'   second column, and yearly observations in the remaining columns.
#' @param midL Logical. If \code{TRUE}, the first column is interpreted as
#'   length midpoints and converted to lower bin bounds by subtracting half
#'   the bin width. If \code{FALSE} (default), the first column is assumed
#'   to already contain lower bin bounds.
#' @param unit Character string giving the length unit of the first column.
#'   If \code{"mm"}, lengths are converted to cm by dividing by 10.
#'   Default is \code{"cm"}.
#'
#' @details
#' The returned \code{FLQuants} object contains one \code{FLQuant} per gear.
#' Length classes are stored in the \code{len} dimension and years in the
#' \code{year} dimension. Output units are set to \code{"cm"}.
#'
#' If \code{midL = TRUE}, the bin width is calculated from the first two
#' length values in the input and half a bin width is subtracted to obtain
#' lower bin bounds.
#'
#' @return An \code{FLQuants} object with one element per gear.
#'
#' @examples
#' \dontrun{
#' lfd_df <- data.frame(
#'   Length = c(25, 35, 45, 25, 35, 45),
#'   gear   = c("Trawl", "Trawl", "Trawl", "Gillnet", "Gillnet", "Gillnet"),
#'   `2020` = c(10, 20, 15, 5, 8, 6),
#'   `2021` = c(12, 18, 17, 4, 9, 7)
#' )
#'
#' lfd_flq <- FLQuantLen(lfd_df, midL = TRUE, unit = "cm",step=1)
#' lfd_flq
#' }
#'
#' @export

FLQuantLen <- function(dat,midL=FALSE,unit="cm",by_len=NULL) {
  dat <- as.data.frame(dat)
  if (unit == "cm" && max(as.numeric(dat[, 1]), na.rm = TRUE) > 500)
    warning("length classes up to ", max(as.numeric(dat[, 1]), na.rm = TRUE), " with unit = \"cm\": lengths in mm? Use unit = \"mm\".",
            call. = FALSE)

  lfd=dat
  gear <- unique(lfd[,2])
  half <- 0
  div <- 1
  if(unit=="mm") lfd[,1] <- lfd[,1]/10
  if(midL) half <- (lfd[2,1]-lfd[1,1])/2
  names(lfd)[2] <- "gear"

  # check dsata
  lfd <- complete_lfd_bins(lfd, by = by_len)

  flqs <- FLQuants(lapply(gear,function(x){
  FLQuant(as.matrix(lfd[lfd$gear%in%x,-c(1:2)]),dimnames=list(len=ac((lfd[lfd$gear%in%x,1]-half)/div), year=colnames(lfd)[-c(1:2)]),unit="cm")

  }))
  names(flqs) <- gear
  # sexed data (gear labels "gear@F" etc. from lfd_long_to_wide()): one FLQuant
  # per gear with sex in the unit dimension
  if (any(grepl("@", gear, fixed = TRUE))) {
    base <- sub("@.*$", "", gear); sx <- ifelse(grepl("@", gear, fixed = TRUE), sub("^.*@", "", gear), "U")
    out <- lapply(unique(base), function(g) {
      qs <- flqs[base == g]; us <- sx[base == g]
      lens <- sort(unique(unlist(lapply(qs, function(q) as.numeric(dimnames(q)$len)))))
      yrs <- sort(unique(unlist(lapply(qs, function(q) dimnames(q)$year))))
      us <- c("U", "F", "M")[c("U", "F", "M") %in% us]
      z <- FLQuant(0, dimnames = list(len = ac(lens), year = yrs, unit = us), units = "cm")
      for (i in seq_along(qs)) {
        q <- qs[[i]]; u <- sx[base == g][i]
        z[dimnames(q)$len, dimnames(q)$year, u] <- q
      }
      z
    })
    flqs <- FLQuants(stats::setNames(out, unique(base)))
  }
  return(flqs)
}

# sex codes to F, M, U: accepts F/M/U, female/male/unsexed/combined, SS3
# gender codes 1/2/0 and "unique" (internal)
sex_code_flicc <- function(x, strict = TRUE) {
  v <- tolower(trimws(as.character(x)))
  out <- ifelse(v %in% c("f", "female", "females", "1"), "F",
         ifelse(v %in% c("m", "male", "males", "2"), "M",
         ifelse(v %in% c("u", "unsexed", "combined", "both", "0", "unique", "all", "i", "indeterminate"), "U", NA)))
  if (strict && anyNA(out))
    stop("Unknown sex codes: ", paste(unique(x[is.na(out)]), collapse = ", "),
         " (use F, M or U; female, male, unsexed; or SS3 codes 1, 2, 0).")
  out
}



#' Convert long-format LFD to FLQuantLen input format
#'
#' Converts a long-format length-frequency dataset into the wide format
#' required by \code{FLQuantLen()}, with one row per length class and one
#' column per year for each gear.
#'
#' The input data must contain the columns:
#' \itemize{
#'   \item \code{len}: length class values
#'   \item \code{year}: year
#'   \item \code{data}: observed counts or frequencies
#'   \item \code{qname}: gear identifier
#' }
#'
#' The output is a wide \code{data.frame} with columns:
#' \itemize{
#'   \item \code{len}: length class
#'   \item \code{gear}: gear name
#'   \item one column per year containing observations
#' }
#'
#' @param df A \code{data.frame} in long format. Tables from other tools are accepted: \code{len_mm} is
#'   converted to cm, \code{gear}, \code{fleet} or \code{source} name the gear, \code{n} or \code{count} the
#'   counts; rows with the same length, year and gear (e.g. one per season) are summed. For new code use
#'   [lfd_flicc()], which also checks species, units and surveys.
#'   Standard columns: \code{len}, \code{year}, \code{data}, and \code{qname}, and optionally
#'   \code{sex} (F, M, U; female, male, unsexed; or SS3 codes 1, 2, 0) for
#'   sex-structured fits. With a sex column, \code{FLQuantLen()} returns one
#'   \code{FLQuant} per gear with sex in the unit dimension.
#'
#' @return A wide \code{data.frame} suitable as input to
#'   \code{FLQuantLen()}.
#'
#' @details
#' The function splits the data by gear, reshapes each subset from long to
#' wide format using \code{stats::reshape()}, and then combines the results.
#' Missing combinations of length and year are filled with zeros.
#'
#' The resulting table can be passed directly to \code{FLQuantLen()} to
#' construct an \code{FLQuants} object for FLicc.
#'
#' @examples
#' \dontrun{
#' df_long <- as.data.frame(lfd_alfonsino)
#'
#' df_wide <- lfd_long_to_wide(df_long)
#'
#' lfd_flq <- FLQuantLen(df_wide, midL = FALSE,unit="cm")
#' }
#'
#' @seealso \code{\link{FLQuantLen}}
#'
#' @export

lfd_long_to_wide <- function(df) {
  # tables from other tools: alias columns (len_mm, source/fleet/gear, n/count), one species and iteration,
  # and duplicates (e.g. one row per season) summed so that reshape() keeps every fish
  df <- as.data.frame(df)
  nms <- names(df)
  if (!"len" %in% nms) {
    cm <- .io_find(nms, "len_mm"); cl <- .io_find(nms, "len")
    if (!is.null(cm)) { df$len <- as.numeric(df[[cm]]) / 10; message("lfd_long_to_wide: '", cm, "' converted from mm to cm") }
    else if (!is.null(cl)) df$len <- as.numeric(df[[cl]])
    else stop("no length column (len, len_cm, length or len_mm).")
  }
  if (!"qname" %in% nms) {
    cg <- .io_find(nms, "gear"); if (is.null(cg)) stop("no gear column (qname, gear, fleet or source).")
    df$qname <- df[[cg]]
  }
  if (!"data" %in% nms) {
    cn <- .io_find(nms, "n"); if (is.null(cn)) stop("no count column (data, n, count or freq).")
    df$data <- as.numeric(df[[cn]])
  }
  if (!"year" %in% nms) { cy <- .io_find(nms, "year"); if (is.null(cy)) stop("no year column."); df$year <- df[[cy]] }
  for (k in c("species", "iter")) {
    ck <- .io_find(nms, k)
    if (!is.null(ck) && length(unique(df[[ck]])) > 1)
      stop("the table holds several ", if (k == "iter") "iterations" else "species", " (column '", ck,
           "'): subset it first, or use lfd_flicc(species = , iter = ).")
  }
  keep <- c("len", "year", "data", "qname", intersect(c("sex", "unit"), names(df)))
  gq <- if (is.factor(df$qname)) levels(droplevels(as.factor(df$qname))) else unique(as.character(df$qname))
  key <- setdiff(keep, "data")
  if (anyDuplicated(df[, key, drop = FALSE])) {
    other <- setdiff(nms, c(keep, .io_alias$len_mm, .io_alias$n, "species", "iter", "source", "gear", "fleet", "len_cm", "length"))
    message("lfd_long_to_wide: rows with the same length, year and gear summed",
            if (length(other)) paste0(" (over ", paste(other, collapse = ", "), ")") else "")
    df <- stats::aggregate(stats::as.formula(paste("data ~", paste(key, collapse = " + "))), df[, keep], sum)
  }
  df$qname <- factor(as.character(df$qname), levels = gq)
  # sex (optional): a column 'sex' (or 'unit' with sex codes) is carried into
  # the gear label as "gear@F", "gear@M", "gear@U"; FLQuantLen() turns these
  # into the unit dimension of each gear
  sc <- if ("sex" %in% names(df)) "sex" else if ("unit" %in% names(df) &&
          all(sex_code_flicc(df$unit, strict = FALSE) %in% c("F", "M", "U")) &&
          any(sex_code_flicc(df$unit, strict = FALSE) %in% c("F", "M"))) "unit" else NULL
  if (!is.null(sc)) {
    g0 <- if (is.factor(df$qname)) levels(df$qname) else unique(as.character(df$qname))
    sx <- sex_code_flicc(df[[sc]])
    lab <- paste0(as.character(df$qname), "@", sx)
    lev <- unlist(lapply(g0, function(g) paste0(g, "@", c("U", "F", "M"))))
    df$qname <- factor(lab, levels = lev[lev %in% lab])      # keep the gear order
  }
  df <- df[, c("len", "year", "data", "qname")]

  gears <- split(df, df$qname)

  wl <- lapply(names(gears), function(g) {
      d <- gears[[g]]

      # keep only len, year, data for reshape
      d <- d[, c("len", "year", "data")]

      w <- reshape(
        d,
        idvar = "len",
        timevar = "year",
        direction = "wide"
      )

      names(w) <- sub("^data\\.", "", names(w))
      w <- w[order(w$len), , drop = FALSE]
      w$gear <- g

      w <- w[, c("len", "gear", setdiff(names(w), c("len", "gear"))), drop = FALSE]
      w
    })
  # gears sampled in different years: the same year columns for all (0 = not sampled), missing cells 0
  yrs <- sort(unique(unlist(lapply(wl, function(w) setdiff(names(w), c("len", "gear"))))))
  out <- do.call(rbind, lapply(wl, function(w) {
    for (y in setdiff(yrs, names(w))) w[[y]] <- 0
    w <- w[, c("len", "gear", yrs), drop = FALSE]
    w[yrs][is.na(w[yrs])] <- 0
    w
  }))

  rownames(out) <- NULL
  out
}

#' Rescale length frequencies to effective sample size by gear
#'
#' Rescales an \code{FLQuant} of length frequencies so that, within each
#' year-gear-iter combination, the total over length equals a user-supplied
#' effective sample size (ESS). This is useful for composition-based likelihoods
#' such as multinomial or Dirichlet-multinomial, where raw sample sizes are not
#' intended to determine the weight of the fit.
#'
#' @param lfd An \code{FLQuants} of length frequencies, one element per gear
#'   (len x year x ... x iter).
#' @param ess.g Numeric scalar or vector of effective sample sizes by gear. A
#'   scalar is used for every gear; a vector is matched to the gears by name
#'   if named, otherwise by position, and must have one value per gear.
#'
#' @return An \code{FLQuants} with the same structure as \code{lfd}, scaled
#'   so that each year/iteration total over \code{len} equals the gear's ESS.
#'   With sex in the unit dimension, females and males (`F`, `M`) are scaled
#'   jointly, so the sex ratio is kept, and an unsexed part (`U`) separately;
#'   each part gets the ESS.
#'   Gear-years with no observations stay zero (instead of 0/0 = NaN).
#'
#' @examples
#' \dontrun{
#' lfd_ess <- lfdess(lfd, ess.g = c(Trawl = 150, Gillnet = 100))
#' }
#'
#' @export
lfdess <- function(lfd, ess.g=100) {
  if (!inherits(lfd, "FLQuants")) {
    stop("lfd must be an FLQuants (one element per gear)")
  }

  gears <- names(lfd)
  ng <- length(lfd)

  if (length(ess.g) == 1) {
    ess.g <- rep(as.numeric(ess.g), ng)
  } else if (!is.null(names(ess.g)) && !is.null(gears) && all(gears %in% names(ess.g))) {
    ess.g <- as.numeric(ess.g[gears])
  } else if (length(ess.g) == ng) {
    ess.g <- as.numeric(ess.g)
  } else {
    stop("ess.g must be a scalar or have one value per gear (", ng, ").")
  }

  out <- FLQuants(Map(function(x, y) {
    un <- dimnames(x)$unit
    if (length(un) > 1 && any(c("F", "M") %in% un)) {
      # sexed data: females and males are one joint sample (keeps the sex
      # ratio); an unsexed part (U) is scaled separately; each to the ESS
      a <- x@.Data; a[!is.finite(a)] <- 0
      for (part in list(intersect(un, c("F", "M")), setdiff(un, c("F", "M")))) {
        if (!length(part)) next
        tot <- apply(a[, , part, , , , drop = FALSE], c(2, 4, 5, 6), sum)
        f <- y / tot; f[!is.finite(f)] <- 0      # year x season x area x iter
        for (u in part) {
          a[, , u, , , ] <- a[, , u, , , , drop = FALSE] * rep(as.vector(f), each = dim(a)[1])
        }
      }
      res <- x; res@.Data[] <- a
      return(res)
    }
    res <- x %/% apply(x, 2:6, sum, na.rm = TRUE)
    res[!is.finite(res)] <- 0        # empty gear-years: 0/0 -> 0
    res * y
  }, x = lfd, y = ess.g))
  names(out) <- gears

  out
}


#' Combine length frequencies of several gears into one, raised by catch
#'
#' Pools the length compositions of several gears into one fleet composition,
#' with each gear weighted by its catch. For each gear and year the
#' composition is converted to proportions \eqn{p_g(L)}, raised to catch
#' numbers \eqn{N_g(L) = C_g\,p_g(L)/\bar w_g} with the mean weight of a fish in
#' the sample \eqn{\bar w_g = \sum_L p_g(L)\,W(L)} (\eqn{W(L) = aL^b} at the
#' class mid-point), summed over gears and rescaled to an effective sample
#' size of `ess.n` per year. With `catch_units = "numbers"` the catch is in
#' numbers and \eqn{\bar w_g = 1}.
#'
#' The pooled composition assumes that each gear's sample represents its
#' catch. It is useful for a quick single-fleet view (e.g. to look at two size
#' modes) or for a one-fleet fit when catch shares by gear are uncertain;
#' a multi-gear fit, which keeps the selectivity of each gear, is
#' generally preferable.
#'
#' @param lfd `FLQuants` of length frequencies, one element per gear (same
#'   length classes and years).
#' @param catch_by_gear Catch by gear: a numeric vector (named by gear, or in
#'   the order of `lfd`), constant over years, or `FLQuants` by gear with the
#'   catch by year. Only the relative catches matter.
#' @param lhpar `FLPar` with the length-weight parameters `a` and `b` (not
#'   needed for `catch_units = "numbers"`).
#' @param ess.n Effective sample size per year of the pooled composition;
#'   `NULL` returns the raised catch numbers (relative).
#' @param name Name of the pooled fleet.
#' @param catch_units `"weight"` (default) or `"numbers"`.
#' @return `FLQuants` with one element, `name`.
#' @examples
#' \dontrun{
#' data(alfonsino)
#' lfd_fleet <- combine_lfd(lfd, catch_by_gear = c(Trawl = 0.7, Gillnet = 0.3), lhpar = lhpar)
#' plot_lfd(lfd_fleet)
#' }
#' @export
combine_lfd <- function(lfd, catch_by_gear, lhpar = NULL, ess.n = 500, name = "fleet",
                        catch_units = c("weight", "numbers")) {
  catch_units <- match.arg(catch_units)
  if (!inherits(lfd, "FLQuants")) stop("lfd must be an FLQuants (one element per gear).")
  gears <- names(lfd)
  if (is.null(gears)) gears <- names(lfd) <- paste0("gear", seq_along(lfd))
  # sexed samples (unit F, M, U): each gear's sample stands for its whole catch,
  # so the sexes are summed before raising by catch
  if (any(vapply(lfd, function(q) dim(q)[3] > 1, logical(1)))) {
    lfd <- FLQuants(stats::setNames(lapply(lfd, function(q) {
      if (dim(q)[3] > 1) { z <- FLCore::unitSums(q); dimnames(z)$unit <- "unique"; z } else q }), gears))
  }
  x1 <- lfd[[1]]
  dn <- dimnames(x1)
  yrs <- dn$year
  L <- as.numeric(dn$len)
  step <- if (length(L) > 1) L[2] - L[1] else 1
  if (catch_units == "weight") {
    if (is.null(lhpar)) stop("lhpar with a and b is needed for catch_units = \"weight\".")
    W <- as.numeric(lhpar["a"]) * (L + step / 2)^as.numeric(lhpar["b"])
  } else {
    W <- rep(1, length(L))
  }
  # catch by gear and year
  catch_g <- function(g, i) {
    if (inherits(catch_by_gear, "FLQuants")) {
      if (!g %in% names(catch_by_gear)) stop("No catch for gear ", g, " in catch_by_gear.")
      cq <- catch_by_gear[[g]]
      miss <- setdiff(yrs, dimnames(cq)$year)
      if (length(miss)) stop("No catch for gear ", g, " in year(s) ", paste(miss, collapse = ", "))
      return(as.numeric(apply(cq[, yrs]@.Data, 2, sum, na.rm = TRUE)))
    }
    cb <- as.numeric(catch_by_gear)
    if (!is.null(names(catch_by_gear))) {
      if (!all(gears %in% names(catch_by_gear)))
        stop("catch_by_gear must be named by gear: ", paste(gears, collapse = ", "))
      cb <- as.numeric(catch_by_gear[gears])
    } else if (length(cb) != length(gears)) {
      stop("catch_by_gear needs one value per gear (", length(gears), ").")
    }
    rep(cb[i], length(yrs))
  }
  N <- 0
  for (i in seq_along(gears)) {
    x <- lfd[[gears[i]]]
    if (!identical(dimnames(x)[1:2], dn[1:2])) stop("All gears need the same length classes and years.")
    a <- x@.Data
    a[!is.finite(a)] <- 0
    tot <- apply(a, 2:6, sum)
    p <- sweep(a, 2:6, tot, "/"); p[!is.finite(p)] <- 0           # empty gear-years: 0
    mw <- apply(sweep(p, 1, W, "*"), 2:6, sum)                       # mean weight of a sampled fish
    C <- array(catch_g(gears[i], i), dim = dim(a)[-1])
    raise <- C / mw; raise[!is.finite(raise)] <- 0
    N <- N + sweep(p, 2:6, raise, "*")
  }
  if (!is.null(ess.n)) {
    totN <- apply(N, 2:6, sum)
    N <- sweep(N, 2:6, ess.n / totN, "*"); N[!is.finite(N)] <- 0
  }
  out <- x1
  out@.Data[] <- N
  res <- FLCore::FLQuants(stats::setNames(list(out), name))
  res
}


#' Restrict length-frequency data to a length range
#'
#' Removes length classes below `Lmin` and/or at and above `Lmax` from every
#' gear of an `FLQuants` of length frequencies, so that all gears keep the
#' same length classes. Use it before [stocklen()] and [fiticc()].
#'
#' `Lmin` removes small fish that the equilibrium model should not describe,
#' e.g. a pulse of recruits or a juvenile mode caught only in some seasons.
#' The model then starts at `Lmin`: recruitment enters the first remaining
#' length class, and fishing mortality below `Lmin` is not part of the model,
#' so SPR and other per-recruit quantities refer to fish from `Lmin` onwards.
#' `Lmax` removes implausibly large fish (recording errors); to keep large
#' fish but reduce their influence, use `settings$Lplus` or
#' `settings$tail_cut` in [fiticc()] instead.
#'
#' The same can be done with FLCore's `trim()` on each gear
#' (`lapply(lfd, trim, len = 12:59)`) when the class labels are known.
#'
#' @param lfd An `FLQuants` of length frequencies (one element per gear,
#'   `len` = lower bounds of the length classes).
#' @param Lmin Smallest length class kept (lower bound, same units as `len`);
#'   `NULL` keeps all.
#' @param Lmax Length classes with lower bound `>= Lmax` are removed; `NULL`
#'   keeps all.
#' @param verbose Logical; print the number of fish removed by gear.
#' @return An `FLQuants` with the retained length classes. The numbers removed
#'   by gear (below `Lmin`, above `Lmax`) are in attribute `"removed"`.
#' @examples
#' \dontrun{
#' lfd2 <- lfd_trim(lfd, Lmin = 12)             # drop the juvenile mode
#' lfd2 <- lfd_trim(lfd, Lmin = 12, Lmax = 60)  # and a recording error
#' attr(lfd2, "removed")
#' }
#' @export
lfd_trim <- function(lfd, Lmin = NULL, Lmax = NULL, verbose = TRUE) {
  if (!inherits(lfd, "FLQuants")) stop("lfd must be an FLQuants (one element per gear).")
  lens <- lapply(lfd, function(x) as.numeric(dimnames(x)$len))
  if (any(vapply(lens, anyNA, logical(1)))) stop("lfd must have numeric 'len' dimnames.")
  if (!is.null(Lmin) && !is.null(Lmax) && Lmax <= Lmin) stop("Lmax must be larger than Lmin.")
  removed <- do.call(rbind, lapply(names(lfd), function(g) {
    L <- lens[[g]]; x <- lfd[[g]]
    lo <- if (is.null(Lmin)) rep(FALSE, length(L)) else L < Lmin
    hi <- if (is.null(Lmax)) rep(FALSE, length(L)) else L >= Lmax
    data.frame(gear = g, total = sum(x, na.rm = TRUE),
               below_Lmin = sum(x[lo, ], na.rm = TRUE), above_Lmax = sum(x[hi, ], na.rm = TRUE))
  }))
  out <- FLQuants(lapply(lfd, function(x) {
    L <- as.numeric(dimnames(x)$len)
    keep <- (if (is.null(Lmin)) TRUE else L >= Lmin) & (if (is.null(Lmax)) TRUE else L < Lmax)
    if (sum(keep) < 2) stop("Fewer than two length classes left between Lmin and Lmax.")
    x[keep, ]
  }))
  names(out) <- names(lfd)
  removed$share <- round((removed$below_Lmin + removed$above_Lmax) / pmax(removed$total, 1), 3)
  if (verbose) print(removed, row.names = FALSE)
  attr(out, "removed") <- removed
  out
}

# null default (base R has it from 4.4.0 only; defined here for older R)
`%||%` <- function(x, y) if (is.null(x)) y else x
