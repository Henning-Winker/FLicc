#' Plot length frequencies as ridges along the time axis
#'
#' Draws each year's length distribution as a ridge on a continuous time axis,
#' one panel per gear, so that modes (strong year classes) can be followed from
#' year to year. Optional von Bertalanffy cohort lines show where a year class
#' is expected to be; optional reference lines mark L50 and Linf.
#'
#' Adapted from FLRef's `plot_lfd_ridgeline()` and the `type = "ridge"` option
#' of FLOSS's `plot_lfd()`, for FLicc length data (an `FLQuant` or `FLQuants`
#' by gear, with length classes given by their lower bounds).
#'
#' @param lfd An `FLQuant` or named `FLQuants` (one per gear) of length
#'   frequencies, as used by [fiticc()]. Units (sexes) and seasons are summed.
#' @param lhpar Optional `FLPar` with `linf` and `k` (and optionally `t0`,
#'   default 0, and `L50`) for cohort and reference lines.
#' @param cohorts Logical. Draw von Bertalanffy cohort lines (needs `lhpar`).
#'   Default `TRUE` when `lhpar` is given.
#' @param ref Logical. Draw L50 (dotted) and Linf (dashed) when they are in
#'   `lhpar`. Default `TRUE`.
#' @param scale Ridge height as a fraction of the space to the next year
#'   (default 0.9; values above 1 make ridges overlap).
#' @param iter Iteration to plot (default 1).
#' @param colours Optional fill colours, one per gear (recycled).
#' @param ncol Number of panel columns (default 1, gears stacked).
#'
#' @return A `ggplot` object.
#'
#' @details Each year's distribution is scaled to its own maximum, so ridges
#'   show the shape of the composition, not the sample size (see
#'   [plot_lfdn()] for that). Lengths are plotted at the midpoints of the
#'   classes. Cohort lines start at age 0 in each calendar year; with an
#'   annual time step a ridge drawn at year `y` covers `y` to `y + scale`.
#'
#' @seealso [plot_lfd()], [plot_lfdn()], [plot_growth_lfd()]
#'
#' @examples
#' \dontrun{
#' data(alfonsino)
#' flicc_ridgeplot(lfd_alfonsino)
#' flicc_ridgeplot(lfd_alfonsino, lhpar = attr(stklen_alfonsino, "lhpar"))
#' }
#' @export
flicc_ridgeplot <- function(lfd, lhpar = NULL, cohorts = !is.null(lhpar), ref = TRUE,
                           scale = 0.9, iter = 1, colours = NULL, ncol = 1) {

  if (inherits(lfd, "FLQuant")) lfd <- FLQuants(lfd = lfd)
  if (!inherits(lfd, c("FLQuants", "list")) || !length(lfd))
    stop("lfd must be an FLQuant or FLQuants of length frequencies.")
  if (is.null(names(lfd)) || any(names(lfd) == "")) names(lfd) <- paste0("gear", seq_along(lfd))
  if (!is.numeric(scale) || length(scale) != 1 || scale <= 0) stop("scale must be a positive number.")
  gears <- names(lfd)

  df <- do.call(rbind, lapply(gears, function(g) {
    x <- FLCore::iter(lfd[[g]], iter)
    x <- FLCore::seasonSums(FLCore::unitSums(x))
    L <- as.numeric(dimnames(x)$len)
    bw <- c(diff(L), utils::tail(diff(L), 1))
    yrs <- as.numeric(dimnames(x)$year)
    n <- matrix(x@.Data[, , 1, 1, 1, 1], nrow = length(L), ncol = length(yrs))
    n[!is.finite(n)] <- 0
    data.frame(gear = g, len = rep(L + bw / 2, length(yrs)), year = rep(yrs, each = length(L)),
               n = as.vector(n))
  }))
  df$gear <- factor(df$gear, levels = gears)

  yrs <- sort(unique(df$year))
  step <- if (length(yrs) > 1) min(diff(yrs)) else 1
  mx <- stats::ave(df$n, df$gear, df$year, FUN = max)
  df$dens <- ifelse(mx > 0, df$n / mx, 0) * scale * step
  df <- df[order(df$gear, df$year, df$len), ]
  df$grp <- interaction(df$gear, df$year, drop = TRUE)

  fills <- if (is.null(colours)) {
    grDevices::hcl.colors(max(3, length(gears)), "Dark 3")[seq_along(gears)]
  } else rep(colours, length.out = length(gears))
  names(fills) <- gears

  p <- ggplot2::ggplot(df) +
    ggplot2::geom_ribbon(ggplot2::aes(x = .data$len, ymin = .data$year, ymax = .data$year + .data$dens,
                                      group = .data$grp, fill = .data$gear),
                         alpha = 0.75, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(x = .data$len, y = .data$year + .data$dens, group = .data$grp),
                       colour = "grey30", linewidth = 0.2) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_y_continuous(breaks = yrs) +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(~gear, ncol = ncol) +
    ggplot2::labs(x = "Length (cm)", y = "Year") +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  lhv <- if (!is.null(lhpar)) {
    v <- as.numeric(lhpar[, 1])
    names(v) <- dimnames(lhpar)$params
    v
  }
  len_rng <- range(df$len[df$n > 0])

  if (isTRUE(cohorts)) {
    if (is.null(lhv) || !all(c("linf", "k") %in% names(lhv)))
      stop("cohort lines need lhpar with linf and k.")
    linf <- lhv[["linf"]]; k <- lhv[["k"]]
    t0 <- if ("t0" %in% names(lhv) && is.finite(lhv[["t0"]])) lhv[["t0"]] else 0
    tr <- range(yrs) + c(0, step)
    amax <- t0 - log(1 - 0.95) / k                 # up to 95% of Linf, where lines still separate
    ages <- seq(0, amax, by = 0.05)
    co <- do.call(rbind, lapply(seq(floor(tr[1] - amax), ceiling(tr[2])), function(cy)
      data.frame(t = cy + ages, L = linf * (1 - exp(-k * (ages - t0))), cohort = cy)))
    co <- co[co$t >= tr[1] & co$t <= tr[2] & co$L >= len_rng[1] & co$L <= len_rng[2], ]
    p <- p + ggplot2::geom_line(data = co, ggplot2::aes(x = .data$L, y = .data$t, group = .data$cohort),
                                colour = "grey40", linetype = 2, linewidth = 0.3, inherit.aes = FALSE)
  }

  if (isTRUE(ref) && !is.null(lhv)) {
    rl <- data.frame(L = c(lhv["L50"], lhv["linf"]), what = c("L50", "Linf"))
    rl <- rl[is.finite(rl$L), ]
    if (nrow(rl))
      p <- p + ggplot2::geom_vline(data = rl, ggplot2::aes(xintercept = .data$L, linetype = .data$what),
                                   colour = "grey20", linewidth = 0.4) +
        ggplot2::scale_linetype_manual(values = c(L50 = 3, Linf = 2), name = NULL) +
        ggplot2::theme(legend.position = "bottom")
  }
  p
}
