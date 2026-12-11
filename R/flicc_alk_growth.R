# Growth from age-length keys: external von Bertalanffy fit, comparison with internal (ALK) estimation in FLicc,
# plots of the observed keys and of stock status from SPR

# keys as one long data frame: age, len, n, age at capture (age + timing), key label, gears, year, timing
alk_long_flicc <- function(alk) {
  keys <- alk_list_flicc(alk)
  do.call(rbind, lapply(seq_along(keys), function(j) {
    k <- keys[[j]]; d <- k$data
    data.frame(key = j, gears = paste(k$gears, collapse = "+"), year = k$year, timing = k$timing,
               age = d$age, len = d$len, n = d$n, acap = d$age + k$timing,
               sex = if ("sex" %in% names(d)) as.character(d$sex) else NA_character_)
  }))
}

# width of the length classes when lengths are class limits (all on a regular grid), else 0 (exact lengths)
alk_binwidth_flicc <- function(len) {
  u <- sort(unique(round(len, 6)))
  if (length(u) < 2) return(0)
  w <- min(diff(u))
  if (w <= 0) return(0)
  on_grid <- all(abs((u - u[1]) / w - round((u - u[1]) / w)) < 1e-4)
  if (on_grid && w >= 0.5) w else 0
}

#' Von Bertalanffy growth fitted to age-length keys (external growth)
#'
#' Fits \eqn{L = L_\infty (1 - e^{-k (a - t_0)})} by weighted least squares to the aged fish of one or several
#' age-length keys, in the same format FLicc uses for internal growth estimation ([alk_flicc()], `fiticc(alk = )`).
#' Age at capture is the age plus the sampling time of each key (`timing`), so keys split by season of capture
#' place the fish where they were in their growth. This is the conventional "external" growth fit: it ignores the
#' selectivity of the gear that supplied the fish and the removal of fast growers by fishing, which the
#' conditional age-at-length likelihood of FLicc accounts for (see [alk_compare_flicc()]).
#'
#' @param alk An [alk_flicc()] key or a list of keys (e.g. by year, gear or quarter of capture).
#' @param t0 Optional fixed \eqn{t_0}; default estimated.
#' @param len_mid Length used for each fish: `NULL` (default) detects keys whose lengths are lower limits of
#'   length classes (all lengths on a regular grid) and uses the class mid-points; `FALSE` uses the lengths as
#'   given; a number is the class width to add half of.
#' @param lhpar Optional life-history `FLPar`; if given, a copy with `linf`, `k` and `t0` replaced by the fit is
#'   returned in `$lhpar` (ready for [stocklen()] and [fiticc()]).
#' @param start Optional start values `c(linf = , k = , t0 = )`.
#' @param bounds Multipliers of the largest length aged giving the bounds of \eqn{L_\infty} (default 0.8 and 2).
#' @return An object of class `flicc_vb`: `par` (linf, k, t0), `se`, `vcov`, `n` (fish), `binwidth`, `data`
#'   (fish by key with age at capture and length used), `lhpar` (if given) and the `nls` fit.
#' @seealso [alk_flicc()], [alk_compare_flicc()], [plot_alk()]
#' @examples
#' \dontrun{
#' keys <- alk_flicc(bio, gears = "gillnet", year = 2025)
#' vb <- vb_alk_flicc(keys, lhpar = lh)
#' vb
#' fit_ext <- fiticc(lfd, stocklen(lfd, vb$lhpar), sel_fun, catch_by_gear)    # growth fixed at the external fit
#' }
#' @export
vb_alk_flicc <- function(alk, t0 = NULL, len_mid = NULL, lhpar = NULL, start = NULL, bounds = c(0.8, 2)) {
  d <- alk_long_flicc(alk)
  bw <- if (is.null(len_mid)) alk_binwidth_flicc(d$len) else if (isFALSE(len_mid)) 0 else
    if (isTRUE(len_mid)) alk_binwidth_flicc(d$len) else as.numeric(len_mid)
  d$L <- d$len + bw / 2
  d <- d[d$n > 0, ]
  if (length(unique(d$acap)) < 3) stop("vb_alk_flicc(): fewer than three distinct ages at capture.")
  mx <- max(d$L)
  st <- list(linf = mx, k = 0.3, t0 = 0)
  if (!is.null(start)) st[names(start)] <- as.list(start)
  lo <- c(linf = bounds[1] * mx, k = 0.01, t0 = -5); hi <- c(linf = bounds[2] * mx, k = 3, t0 = 2)
  ctl <- stats::nls.control(maxiter = 500, warnOnly = TRUE)
  if (is.null(t0)) {
    f <- stats::nls(L ~ linf * (1 - exp(-k * (acap - t0))), d, start = st, weights = n, algorithm = "port",
                    lower = lo, upper = hi, control = ctl)
    par <- stats::coef(f)
  } else {
    t0f <- as.numeric(t0)
    f <- stats::nls(L ~ linf * (1 - exp(-k * (acap - t0f))), d, start = st[c("linf", "k")], weights = n,
                    algorithm = "port", lower = lo[1:2], upper = hi[1:2], control = ctl)
    par <- c(stats::coef(f), t0 = t0f)
  }
  V <- tryCatch(stats::vcov(f), error = function(e) NULL)
  se <- stats::setNames(rep(NA_real_, 3), c("linf", "k", "t0"))
  if (!is.null(V)) se[colnames(V)] <- sqrt(pmax(diag(V), 0))
  par <- par[c("linf", "k", "t0")]
  lh <- NULL
  if (!is.null(lhpar)) { lh <- lhpar; lh["linf"] <- par[["linf"]]; lh["k"] <- par[["k"]]; lh["t0"] <- par[["t0"]] }
  structure(list(par = par, se = se, vcov = V, n = sum(d$n), binwidth = bw,
                 data = d[, c("key", "gears", "year", "timing", "age", "acap", "len", "L", "n")],
                 lhpar = lh, nls = f), class = "flicc_vb")
}

#' @export
print.flicc_vb <- function(x, ...) {
  cat("External von Bertalanffy growth from", x$n, "aged fish (", paste(unique(x$data$gears), collapse = ", "), ")\n")
  if (x$binwidth > 0) cat("lengths: class mid-points (class width", x$binwidth, ")\n")
  print(round(rbind(estimate = x$par, se = x$se), 4))
  invisible(x)
}

#' Compare external and internal growth from age-length keys
#'
#' Fits the same FLicc model three ways and compares growth and SPR:
#'
#' 1. `given`: growth as in `lhpar` (e.g. the true growth in a simulation, or a literature growth curve);
#' 2. `external`: von Bertalanffy fitted outside FLicc to the keys ([vb_alk_flicc()]), then fixed;
#' 3. `internal`: the keys enter FLicc as conditional age at length (`fiticc(alk = )`), so that the selectivity of
#'    the gear that supplied the fish cancels and growth is estimated jointly with the length compositions.
#'
#' The internal fit starts from the external growth and uses vague priors by default: \eqn{t_0 \sim N(0, 1)},
#' \eqn{L_\infty \sim LN(\log L_{max}, 0.5)} with \eqn{L_{max}} the upper limit of the largest length class
#' observed, M fixed (M/k follows k) and growth parameterised by the mean lengths at two reference ages and k
#' (`alk_param = "lengths"`). Any of these can be changed through `settings_internal`.
#'
#' @param lfd Length frequencies (`FLQuants` by gear).
#' @param lhpar Life-history `FLPar`.
#' @param alk Age-length key(s) from [alk_flicc()].
#' @param sel_fun,catch_by_gear,settings Passed to [fiticc()] for all fits.
#' @param settings_internal Settings added to (or replacing) `settings` for the internal fit.
#' @param given Include the fit with the growth of `lhpar`.
#' @param control `nlminb` control of the internal fit.
#' @param vb_args Further arguments of [vb_alk_flicc()], e.g. `list(t0 = 0)`.
#' @param verbose Passed to [fiticc()].
#' @return An object of class `flicc_alk_cmp`: `fits` (named list of FLicc fits), `vb` (the external fit),
#'   `growth` (table of Linf, k, t0 and convergence by fit), `spr` (SPR by year with intervals) and `alk`.
#' @seealso [vb_alk_flicc()], [plot_alk()], [plot_status()], [status_flicc()]
#' @examples
#' \dontrun{
#' cmp <- alk_compare_flicc(lfd, lh, alk = keys, sel_fun = c("dsnormal", "normal", "logistic"),
#'                          catch_by_gear = catch, settings = list(CVL = 0.1, obs_model = "dm"))
#' cmp$growth
#' plot_alk(keys, growth = cmp)        # growth curves on the observed keys
#' plot_status(cmp$fits, s = 0.7)      # SPR/SPR40, SSB/B_SPR40 and SSB/SSBmsy by growth treatment
#' }
#' @export
alk_compare_flicc <- function(lfd, lhpar, alk, sel_fun = "logistic", catch_by_gear = 1, settings = list(),
                              settings_internal = list(), given = TRUE,
                              control = list(iter.max = 2000, eval.max = 4000), vb_args = list(), verbose = FALSE) {
  alk <- alk_list_flicc(alk)
  vb <- do.call(vb_alk_flicc, c(list(alk = alk, lhpar = lhpar), vb_args))
  lens <- as.numeric(dimnames(lfd[[1]])$len)
  lmax <- max(max_len_flicc(lfd), na.rm = TRUE) + 0.5 * stats::median(diff(lens))   # upper limit of the largest class
  fits <- list()
  if (given) fits$given <- fiticc(lfd, stocklen(lfd, lhpar), sel_fun = sel_fun, catch_by_gear = catch_by_gear,
                                  settings = settings, verbose = verbose)
  fits$external <- fiticc(lfd, stocklen(lfd, vb$lhpar), sel_fun = sel_fun, catch_by_gear = catch_by_gear,
                          settings = settings, verbose = verbose)
  s_int <- utils::modifyList(utils::modifyList(settings,
             list(alk_fixM = TRUE, alk_t0 = vb$par[["t0"]], t0.prior = c(0, 1), linf.prior = c(lmax, 0.5),
                  alk_param = "lengths")), settings_internal)
  fits$internal <- fiticc(lfd, stocklen(lfd, vb$lhpar), sel_fun = sel_fun, catch_by_gear = catch_by_gear,
                          settings = s_int, alk = alk, control = control, verbose = verbose)
  conv <- function(f) f$diagnostics$conv_tier %||% NA_character_
  growth <- rbind(
    if (given) data.frame(fit = "given", linf = c(lhpar["linf"]), k = c(lhpar["k"]), t0 = c(lhpar["t0"]),
                          conv = conv(fits$given)),
    data.frame(fit = "external", linf = vb$par[["linf"]], k = vb$par[["k"]], t0 = vb$par[["t0"]],
               conv = conv(fits$external)),
    data.frame(fit = "internal", linf = fits$internal$growth[["linf"]], k = fits$internal$growth[["k"]],
               t0 = fits$internal$growth[["t0"]], conv = conv(fits$internal)))
  spr <- do.call(rbind, lapply(names(fits), function(n) {
    x <- spr_ci_flicc(fits[[n]])
    if (is.null(x)) return(NULL)
    data.frame(fit = n, year = as.numeric(x$year), spr = x$spr, lwr = x$lwr, upr = x$upr)
  }))
  structure(list(fits = fits, vb = vb, growth = growth, spr = spr, alk = alk), class = "flicc_alk_cmp")
}

#' @export
print.flicc_alk_cmp <- function(x, ...) {
  cat("Growth from age-length keys: given, external (von Bertalanffy fixed) and internal (FLicc ALK)\n")
  print(x$growth, digits = 3, row.names = FALSE)
  if (!is.null(x$spr)) {
    ly <- max(x$spr$year)
    cat("\nSPR in", ly, "\n"); print(x$spr[x$spr$year == ly, c("fit", "spr", "lwr", "upr")], digits = 3, row.names = FALSE)
  }
  invisible(x)
}

# growth curves to draw: from a flicc_alk_cmp, a flicc_vb, or a named list of c(linf, k, t0)
alk_growth_list_flicc <- function(growth) {
  if (is.null(growth)) return(list())
  if (inherits(growth, "flicc_alk_cmp")) {
    g <- growth$growth
    return(stats::setNames(lapply(seq_len(nrow(g)), function(i) c(linf = g$linf[i], k = g$k[i], t0 = g$t0[i])), g$fit))
  }
  if (inherits(growth, "flicc_vb")) return(list(external = growth$par))
  if (inherits(growth, "FLPar")) return(list(given = c(linf = c(growth["linf"]), k = c(growth["k"]), t0 = c(growth["t0"]))))
  if (is.numeric(growth)) return(list(growth = growth))
  growth <- lapply(growth, function(g) if (inherits(g, "flicc_vb")) g$par else if (inherits(g, "FLPar"))
    c(linf = c(g["linf"]), k = c(g["k"]), t0 = c(g["t0"])) else g)
  growth
}

#' Plot observed age-length keys
#'
#' The aged fish of each key by age at capture (age plus the key's sampling time) and length, as bubbles sized
#' by the number of fish, one panel per gear (keys of several years or quarters are pooled in the panel). Optional
#' growth curves on top: an [alk_compare_flicc()] result (given, external and internal growth), a [vb_alk_flicc()]
#' fit, a life-history `FLPar`, or a named list of `c(linf = , k = , t0 = )`.
#'
#' @param alk Age-length key(s) from [alk_flicc()].
#' @param growth Optional growth curves (see above).
#' @param by Panels: `"gears"` (default), `"year"`, `"key"` or `"none"`.
#' @param means Add the observed mean length at age (diamonds).
#' @return A `ggplot` object.
#' @seealso [plot_alk_fit()] for the fit of FLicc to the keys
#' @examples
#' \dontrun{
#' plot_alk(keys)
#' plot_alk(keys, growth = cmp)
#' plot_alk(keys, growth = list(true = c(linf = 71.4, k = 0.21, t0 = -0.1), external = vb))
#' }
#' @export
plot_alk <- function(alk, growth = NULL, by = c("gears", "year", "key", "none"), means = TRUE) {
  by <- match.arg(by)
  d <- alk_long_flicc(alk)
  bw <- alk_binwidth_flicc(d$len)
  d$L <- d$len + bw / 2
  d$panel <- switch(by, gears = paste("Aged from", d$gears), year = as.character(d$year),
                    key = paste0(d$year, " ", d$gears, " (", round(d$timing, 2), ")"), none = "all keys")
  b <- stats::aggregate(n ~ panel + acap + L, d, sum)
  p <- ggplot2::ggplot(b, ggplot2::aes(acap, L)) +
    ggplot2::geom_point(ggplot2::aes(size = n), shape = 21, fill = "grey70", colour = "grey35", alpha = 0.7)
  if (means) {
    mn <- do.call(rbind, lapply(split(d, list(d$panel, d$age), drop = TRUE), function(z)
      data.frame(panel = z$panel[1], acap = sum(z$acap * z$n) / sum(z$n), L = sum(z$L * z$n) / sum(z$n))))
    p <- p + ggplot2::geom_point(data = mn, shape = 23, fill = "gold", size = 2, stroke = 0.4)
  }
  gl <- alk_growth_list_flicc(growth)
  if (length(gl)) {
    a <- seq(0, max(d$acap) * 1.1, length.out = 200)
    cur <- do.call(rbind, lapply(names(gl), function(n) {
      g <- gl[[n]]
      data.frame(model = sprintf("%s (Linf %.1f, k %.2f)", n, g[["linf"]], g[["k"]]), acap = a,
                 L = pmax(g[["linf"]] * (1 - exp(-g[["k"]] * (a - g[["t0"]]))), 0))
    }))
    cur <- cur[cur$L <= max(d$L) * 1.15, ]
    cur <- merge(cur, data.frame(panel = unique(d$panel)), by = NULL)
    cur$model <- factor(cur$model, unique(cur$model))
    pal <- c("grey20", "#E69F00", "#08519c", "#009E73", "#CC79A7", "#56B4E9")
    lts <- c(2, 1, 1, 1, 1, 1)
    if (!any(grepl("^given|^true", names(gl)))) { pal <- pal[-1]; lts <- lts[-1] }
    p <- p + ggplot2::geom_line(data = cur, ggplot2::aes(colour = model, linetype = model), linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = pal[seq_along(gl)], name = NULL) +
      ggplot2::scale_linetype_manual(values = lts[seq_along(gl)], name = NULL)
  }
  p + ggplot2::scale_size_area(max_size = 5, name = "Fish aged",
                                breaks = function(l) unique(pmax(1, round(pretty(l, n = 4))))) +
    ggplot2::facet_wrap(~panel) +
    ggplot2::labs(x = "Age at capture (years)", y = "Length (cm)",
                  caption = if (means) "diamonds: observed mean length at age" else NULL) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
}

#' Stock status from SPR
#'
#' SPR by year of an FLicc fit expressed as three status metrics, with intervals carried through from the
#' interval of SPR ([spr_ci_flicc()]); all conversions are monotonic in SPR:
#'
#' * `SPR/SPR40`: SPR relative to the reference SPR (no stock-recruitment assumption);
#' * `SSB/B_SPR40`: equilibrium SSB relative to the equilibrium SSB at the reference SPR under Beverton-Holt
#'   recruitment with steepness `s`, \eqn{SSB/B_0 = (4 s SPR - (1 - s)) / (5 s - 1)} ([spr2brel()]);
#' * `SSB/SSBmsy`: as above, relative to the equilibrium SSB at Fmsy, with Fmsy from the per-recruit curves of
#'   the fit and steepness `s` ([prbrp_flicc()], [fmsy_flicc()]).
#'
#' These are equilibrium quantities: SPR estimated from length compositions summarises the stock structure shaped
#' by past fishing, so status read from it lags behind changes in F. Steepness is not estimable from length data.
#'
#' @param fit A fitted FLicc object.
#' @param s Beverton-Holt steepness (default 0.7, as in LBSPR).
#' @param sprref Reference SPR in percent (default 40).
#' @param msy Include `SSB/SSBmsy`.
#' @param level Confidence level of the intervals.
#' @param nF Number of F values of the grid used to find Fmsy.
#' @return A data frame with `year`, `metric`, `est`, `lwr`, `upr`; attributes `sprmsy` and `fmsy`.
#' @seealso [plot_status()], [spr2brel()], [fmsy_flicc()]
#' @examples
#' \dontrun{
#' status_flicc(fit, s = 0.7)
#' }
#' @export
status_flicc <- function(fit, s = 0.7, sprref = 40, msy = TRUE, level = 0.95, nF = 501) {
  x <- spr_ci_flicc(fit, level = level)
  if (is.null(x)) {
    x <- data.frame(year = fit$tmb_data$year_names, spr = as.numeric(fit$report$spr_y), lwr = NA, upr = NA)
  }
  ref <- sprref / 100
  lab40 <- paste0("SPR/SPR", sprref); labb <- paste0("SSB/B_SPR", sprref)
  conv <- list(function(v) v / ref, function(v) as.numeric(spr2brel(v, s = s, sprref = sprref)))
  nm <- c(lab40, labb)
  fmsy <- sprmsy <- NA_real_
  if (msy) {
    M <- as.numeric(fit$report$lhpar["M"])
    fmsy <- fmsy_flicc(prbrp_flicc(fit, Fseq = seq(0, 5 * M, length.out = nF)), s = s)
    sprmsy <- as.numeric(spr_flicc(fit, F = fmsy))
    conv <- c(conv, function(v) as.numeric(spr2brel(v, s = s, sprref = 100 * sprmsy)))
    nm <- c(nm, "SSB/SSBmsy")
  }
  out <- do.call(rbind, Map(function(f, n) data.frame(year = as.numeric(x$year), metric = n, est = f(x$spr),
                                                      lwr = f(x$lwr), upr = f(x$upr)), conv, nm))
  out$metric <- factor(out$metric, nm)
  attr(out, "sprmsy") <- sprmsy; attr(out, "fmsy") <- fmsy; attr(out, "s") <- s
  out
}

#' Plot stock status from SPR for one or several fits
#'
#' `SPR/SPR40`, `SSB/B_SPR40` and `SSB/SSBmsy` by year ([status_flicc()]), one panel per metric, with intervals,
#' for one fit or a named list of fits (e.g. `alk_compare_flicc()$fits`, or fits with different gear combinations).
#' A known truth (e.g. from a FLOSS operating model) can be overlaid as a dashed line.
#'
#' @param fit A fitted FLicc object or a named list of fits.
#' @param s Beverton-Holt steepness.
#' @param sprref Reference SPR in percent.
#' @param msy Include `SSB/SSBmsy`.
#' @param truth Optional data frame with `year`, `metric` (as in [status_flicc()]) and `value`; or with `year` and
#'   any of the columns `spr`, `bbspr40` and `bbmsy`, which are converted.
#' @param ci Intervals: `"ribbon"`, `"lines"` (dotted bounds), `"none"`, or `"auto"` (default: ribbons for one or
#'   two fits, lines for more, so that overlapping bands stay readable). `TRUE`/`FALSE` are `"auto"`/`"none"`.
#' @param colours Optional colours by fit.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' plot_status(cmp$fits, s = 0.69, truth = data.frame(year = 2016:2025, spr = spr_true, bbspr40 = b40, bbmsy = bmsy))
#' }
#' @export
plot_status <- function(fit, s = 0.7, sprref = 40, msy = TRUE, truth = NULL, ci = c("auto", "ribbon", "lines", "none"),
                        colours = NULL) {
  fits <- if (inherits(fit, "flicc_tmb_fit") || !is.null(fit$report)) list(fit) else fit
  if (is.null(names(fits))) names(fits) <- paste("fit", seq_along(fits))
  st <- do.call(rbind, lapply(names(fits), function(n) cbind(fit = n, status_flicc(fits[[n]], s = s, sprref = sprref,
                                                                                    msy = msy))))
  st$fit <- factor(st$fit, names(fits))
  lev <- levels(st$metric)
  pal <- colours %||% stats::setNames(c("grey45", "#E69F00", "#08519c", "#009E73", "#CC79A7", "#a63603",
                                        "#56B4E9")[seq_along(fits)], names(fits))
  if (isTRUE(ci)) ci <- "auto"
  if (isFALSE(ci)) ci <- "none"
  ci <- match.arg(ci)
  if (ci == "auto") ci <- if (length(fits) <= 2) "ribbon" else "lines"
  p <- ggplot2::ggplot(st, ggplot2::aes(year, est, colour = fit)) +
    ggplot2::geom_hline(yintercept = 1, linetype = 3, colour = "grey40")
  if (ci == "ribbon") p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lwr, ymax = upr, fill = fit), colour = NA,
                                                    alpha = 0.15)
  if (ci == "lines") p <- p + ggplot2::geom_line(ggplot2::aes(y = lwr), linetype = 3, linewidth = 0.4) +
    ggplot2::geom_line(ggplot2::aes(y = upr), linetype = 3, linewidth = 0.4)
  p <- p + ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 1.2)
  if (!is.null(truth)) {
    if (!"metric" %in% names(truth)) {
      cols <- c(spr = lev[1], bbspr40 = lev[2], bbmsy = "SSB/SSBmsy")
      truth <- do.call(rbind, lapply(intersect(names(cols), names(truth)), function(cl)
        data.frame(year = truth$year, metric = cols[[cl]],
                   value = if (cl == "spr") truth[[cl]] / (sprref / 100) else truth[[cl]])))
    }
    truth <- truth[truth$metric %in% lev & truth$year %in% st$year, ]
    truth$metric <- factor(truth$metric, lev)
    p <- p + ggplot2::geom_line(data = truth, ggplot2::aes(year, value), inherit.aes = FALSE, colour = "black",
                                linetype = 2, linewidth = 1) +
      ggplot2::geom_point(data = truth, ggplot2::aes(year, value), inherit.aes = FALSE, colour = "black", shape = 1,
                          size = 1.6)
  }
  p + ggplot2::scale_colour_manual(values = pal, name = NULL) + ggplot2::scale_fill_manual(values = pal, name = NULL) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l, n = 4)))) +
    ggplot2::labs(x = NULL, y = "Relative to reference", subtitle = paste0("Beverton-Holt steepness ", round(s, 2),
                  if (!is.null(truth)) "; truth dashed (open circles)" else "",
                  if (ci != "none") paste0("; 95% intervals", if (ci == "lines") " dotted" else "") else "")) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
}

#' Plot internal against external growth on the age-length keys, with the sampled length distributions
#'
#' One panel per ageing study (for example per gear the fish were aged from). Each panel shows the growth that
#' FLicc estimated internally from the key and the length compositions (solid line) with the distribution of length
#' at age it implies (grey; normal with sd = CVL x mean length at age, as the growth-type groups of FLicc), the part
#' of that distribution the gear samples according to its fitted selectivity (colour; the selectivity is drawn
#' sideways at the left of the panel), the aged fish (points) and their mean length at age (diamonds, pooled over
#' keys and drawn at the mean sampling time), and the
#' von Bertalanffy curve fitted outside the model to the aged fish (external growth, dashed).
#'
#' Where the gear does not sample all lengths at an age, the aged fish are a selected part of the distribution, so
#' their mean length at age, and an external curve fitted to it, differs from the population's growth: at young ages
#' only the fast growers are caught, and a dome-shaped gear misses the largest old fish. The internal estimate
#' accounts for this because the key enters FLicc as age conditional on length. The distributions drawn here leave
#' out the removal of fast growers by fishing (Rosa Lee effect), which FLicc includes in the fit.
#'
#' @param x An [alk_compare_flicc()] result, or a named list of them (one panel each, named for example by gear).
#' @param ages Ages at which to draw the distributions; default all ages from 1 to the oldest fish aged.
#' @param year Year of the fitted selectivity; default the year of the keys.
#' @param width Width of the distributions in years at their mode.
#' @param sel_width Width of the sideways selectivity in years.
#' @param colours Named colours of the panels (fish the gear samples and the aged fish); default a palette.
#' @param points Draw the aged fish (bubbles sized by the number of fish).
#' @return A `ggplot` object.
#' @seealso [alk_compare_flicc()], [plot_alk()], [plot_alk_fit()]
#' @examples
#' \dontrun{
#' data(snapper)
#' cmp <- lapply(keys, function(k) alk_compare_flicc(lfd_snapper, lhpar_snapper, alk = k, sel_fun = sel,
#'                                                   catch_by_gear = catch_snapper, settings = settings))
#' plot_alk_growth(cmp)
#' }
#' @export
plot_alk_growth <- function(x, ages = NULL, year = NULL, width = 0.9, sel_width = 2, colours = NULL,
                            points = TRUE) {
  if (inherits(x, "flicc_alk_cmp")) x <- list(x)
  if (is.null(names(x))) names(x) <- vapply(x, function(z) paste(unique(alk_long_flicc(z$alk)$gears), collapse = "+"), "")
  pal <- c("#2a5ea8", "#c4561d", "#3a8a3a", "#7b4fa0", "#a8862a")
  if (is.null(colours)) colours <- stats::setNames(rep(pal, length.out = length(x)), names(x))
  vbf <- function(a, g) g[["linf"]] * (1 - exp(-g[["k"]] * (a - g[["t0"]])))
  lab_g <- function(g) sprintf("Linf %.1f, k %.3f, t0 %.2f", g[["linf"]], g[["k"]], g[["t0"]])
  dens <- curve <- fish <- means <- selp <- labs_df <- list()
  for (nm in names(x)) {
    z <- x[[nm]]; fit <- z$fits$internal
    gi <- fit$growth[c("linf", "k", "t0")]; ge <- z$vb$par[c("linf", "k", "t0")]
    cvl <- fit$alk_cvl %||% fit$settings$CVL
    d <- alk_long_flicc(z$alk)
    tim <- stats::weighted.mean(d$timing, d$n)
    gears <- unique(unlist(strsplit(unique(d$gears), "+", fixed = TRUE)))
    yr <- if (is.null(year)) max(d$year) else year
    s <- as.data.frame(fit$report$sel_gear)
    s <- s[s$qname %in% gears, ]
    if (!all(is.na(s$year)) && any(s$year == yr, na.rm = TRUE)) s <- s[s$year %in% yr, ]
    s <- stats::aggregate(data ~ len, s, mean)
    bw <- if (nrow(s) > 1) stats::median(diff(s$len)) else 1
    s$L <- s$len + bw / 2; s$data <- s$data / max(s$data)
    selL <- function(L) stats::approx(s$L, s$data, L, rule = 2)$y
    aa <- if (is.null(ages)) seq_len(max(d$age)) else ages
    Lg <- seq(0, gi[["linf"]] * (1 + 3.5 * cvl), length.out = 300)
    for (a in aa) {
      mu <- vbf(a + tim, gi); sd <- cvl * mu
      pdf <- stats::dnorm(Lg, mu, sd); pdf <- pdf / max(pdf)
      keep <- abs(Lg - mu) < 3 * sd
      dens[[length(dens) + 1]] <- data.frame(panel = nm, age = a + tim, L = Lg[keep], all = width * pdf[keep],
                                             sampled = width * pdf[keep] * selL(Lg[keep]))
    }
    ac <- seq(0, max(aa) + 1.5, length.out = 200)
    curve[[nm]] <- rbind(data.frame(panel = nm, age = ac, L = vbf(ac, gi), growth = "Internal (FLicc)"),
                         data.frame(panel = nm, age = ac, L = vbf(ac, ge), growth = "External (VB fit)"))
    fb <- stats::aggregate(n ~ acap + len, d, sum)
    fish[[nm]] <- data.frame(panel = nm, fb)
    mn <- stats::aggregate(cbind(ln = len * n, n) ~ age, d, sum)       # pooled over keys, at the mean sampling time
    means[[nm]] <- data.frame(panel = nm, acap = mn$age + tim, len = mn$ln / mn$n)
    x0 <- -0.6
    selp[[nm]] <- data.frame(panel = nm, x = x0 - sel_width * selL(Lg), L = Lg, x0 = x0)
    labs_df[[nm]] <- data.frame(panel = nm, text = paste0("Internal: ", lab_g(gi), "\nExternal: ", lab_g(ge)))
  }
  dens <- do.call(rbind, dens); curve <- do.call(rbind, curve); fish <- do.call(rbind, fish)
  means <- do.call(rbind, means); selp <- do.call(rbind, selp); labs_df <- do.call(rbind, labs_df)
  for (df in c("dens", "curve", "fish", "means", "selp", "labs_df")) {
    v <- get(df); v$panel <- factor(v$panel, names(x)); assign(df, v)
  }
  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = selp, ggplot2::aes(y = L, xmin = x, xmax = x0, fill = panel), alpha = 0.25,
                         orientation = "y") +
    ggplot2::geom_path(data = selp, ggplot2::aes(x = x, y = L, colour = panel), linewidth = 0.6) +
    ggplot2::geom_ribbon(data = dens, ggplot2::aes(y = L, xmin = age, xmax = age + all, group = age),
                         fill = "grey85", orientation = "y") +
    ggplot2::geom_path(data = dens, ggplot2::aes(x = age + all, y = L, group = age), colour = "grey55",
                       linewidth = 0.3) +
    ggplot2::geom_ribbon(data = dens, ggplot2::aes(y = L, xmin = age, xmax = age + sampled, group = age, fill = panel),
                         alpha = 0.55, orientation = "y")
  if (points) p <- p + ggplot2::geom_point(data = fish, ggplot2::aes(acap, len, size = n), shape = 21, fill = NA,
                                            colour = "grey25", alpha = 0.5, stroke = 0.3)
  p + ggplot2::geom_line(data = curve, ggplot2::aes(age, L, linetype = growth), linewidth = 0.8) +
    ggplot2::geom_point(data = means, ggplot2::aes(acap, len, colour = panel), shape = 18, size = 2.8) +
    ggplot2::geom_text(data = labs_df, ggplot2::aes(label = text), x = Inf, y = -Inf, hjust = 1.02, vjust = -0.3,
                       size = 2.8, lineheight = 0.95) +
    ggplot2::facet_wrap(~panel, ncol = 1) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(`Internal (FLicc)` = "solid", `External (VB fit)` = "22"), name = NULL) +
    ggplot2::scale_size_area(max_size = 3, guide = "none") +
    ggplot2::labs(x = "Age at capture (years)", y = "Length (cm)",
                  caption = paste("Grey: length at age implied by the internal growth (CVL); colour: the part the gear",
                                  "samples (fitted selectivity, left);\npoints: aged fish; diamonds: mean length at age",
                                  "of the aged fish (pooled over keys)")) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8))
}

#' Plot SPR by year for given, external and internal growth
#'
#' SPR by year with 95% intervals of the fits in one or several [alk_compare_flicc()] results: the given growth
#' (for example the true or a published life history), external growth (von Bertalanffy fixed) and internal growth
#' (FLicc ALK option). One panel per comparison, for example per gear the fish were aged from.
#'
#' @param x An [alk_compare_flicc()] result, or a named list of them (one panel each).
#' @param truth Optional data frame with `year` and `spr` (for example the operating model's truth), drawn dashed.
#' @param ref Optional SPR reference level drawn as a dotted line (for example 0.4).
#' @param colours Colours of the given, external and internal fits.
#' @param labels Labels of the given, external and internal fits.
#' @return A `ggplot` object.
#' @seealso [alk_compare_flicc()], [plot_alk_growth()]
#' @examples
#' \dontrun{
#' plot_alk_spr(cmp, truth = truth_snapper)
#' }
#' @export
plot_alk_spr <- function(x, truth = NULL, ref = NULL, colours = c("grey40", "#e08214", "#2166ac"),
                         labels = c("Given growth", "External", "Internal")) {
  if (inherits(x, "flicc_alk_cmp")) x <- list(x)
  if (is.null(names(x))) names(x) <- vapply(x, function(z) paste(unique(alk_long_flicc(z$alk)$gears), collapse = "+"), "")
  d <- do.call(rbind, lapply(names(x), function(n) if (!is.null(x[[n]]$spr)) data.frame(panel = n, x[[n]]$spr)))
  d$panel <- factor(d$panel, names(x))
  d$fit <- factor(d$fit, c("given", "external", "internal"), labels)
  cols <- stats::setNames(colours, labels)
  p <- ggplot2::ggplot(d, ggplot2::aes(year, spr, colour = fit, fill = fit)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lwr, ymax = upr), alpha = 0.12, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8)
  sub <- "FLicc fits with 95% intervals"
  if (!is.null(truth)) {
    tr <- truth[truth$year >= min(d$year) & truth$year <= max(d$year), c("year", "spr")]
    p <- p + ggplot2::geom_line(data = tr, ggplot2::aes(year, spr), inherit.aes = FALSE, linetype = 2)
    sub <- paste0(sub, "; truth dashed")
  }
  if (!is.null(ref)) {
    p <- p + ggplot2::geom_hline(yintercept = ref, linetype = 3, colour = "darkgreen")
    sub <- paste0(sub, "; SPR ", ref, " dotted")
  }
  p + ggplot2::facet_wrap(~panel) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(x = NULL, y = "SPR", subtitle = sub) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank())
}
