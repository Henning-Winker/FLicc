## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.width = 8, fig.height = 5, dpi = 110,
                      comment = "#>")


## ----data---------------------------------------------------------------------
library(FLicc)
library(ggplot2)
data(snapper)
lhpar_snapper                     # true life history (M fixed at its true value in all fits below)
head(ages_snapper)                # one row per aged fish
table(ages_snapper$gear)


## ----lfd, fig.height = 6------------------------------------------------------
plot_lfd(lfd_snapper)


## ----settings-----------------------------------------------------------------
sel      <- c(traps = "dsnormal", gillnet = "normal", linefish = "logistic")
settings <- list(CVL = 0.1, obs_model = "dm", pop_model = "gtg")


## ----keys---------------------------------------------------------------------
keys_by_quarter <- function(a, gear) {
  q <- ceiling(a$month / 3)
  lapply(split(a, q), function(z)
    alk_flicc(z[, c("age", "len")], gears = gear, year = 2025, timing = (ceiling(z$month[1] / 3) - 0.5) / 4))
}
keys <- list(
  `Hook and line (main gear)` = keys_by_quarter(ages_snapper[ages_snapper$gear == "linefish", ], "linefish"),
  `Gillnet (dome-shaped)`     = keys_by_quarter(ages_snapper[ages_snapper$gear == "gillnet", ], "gillnet"))


## ----plot-keys, fig.height = 4.5----------------------------------------------
plot_alk(c(keys[[1]], keys[[2]]))


## ----vb-----------------------------------------------------------------------
vb_line <- vb_alk_flicc(keys[[1]], lhpar = lhpar_snapper)
vb_gill <- vb_alk_flicc(keys[[2]], lhpar = lhpar_snapper)
rbind(true = c(lhpar_snapper[c("linf", "k", "t0")]), `hook and line` = vb_line$par, gillnet = vb_gill$par)


## ----fit-external-------------------------------------------------------------
fit_ext <- fiticc(lfd_snapper, stocklen(lfd_snapper, vb_gill$lhpar), sel_fun = unname(sel),
                  catch_by_gear = catch_snapper, settings = settings)


## ----fit-internal-------------------------------------------------------------
lmax <- max(as.numeric(dimnames(lfd_snapper[[1]])$len)[rowSums(sapply(lfd_snapper, function(q) rowSums(q[, , drop = TRUE]))) > 0]) + 1
s_int <- c(settings, list(alk_fixM = TRUE, alk_t0 = vb_gill$par[["t0"]], t0.prior = c(0, 1),
                          linf.prior = c(lmax, 0.5), alk_param = "lengths"))
fit_int <- fiticc(lfd_snapper, stocklen(lfd_snapper, vb_gill$lhpar), sel_fun = unname(sel),
                  catch_by_gear = catch_snapper, settings = s_int, alk = keys[[2]],
                  control = list(iter.max = 2000, eval.max = 4000))
fit_int$growth[c("linf", "k", "t0")]
fit_int$diagnostics$conv_tier


## ----compare------------------------------------------------------------------
cmp <- lapply(keys, function(k) alk_compare_flicc(lfd_snapper, lhpar_snapper, alk = k, sel_fun = unname(sel),
                                                  catch_by_gear = catch_snapper, settings = settings))
cmp


## ----table, echo = FALSE------------------------------------------------------
tab <- do.call(rbind, lapply(names(cmp), function(n) {
  g <- cmp[[n]]$growth; s <- cmp[[n]]$spr; s <- s[s$year == 2025, ]
  data.frame(`Ageing study` = n, Growth = g$fit, Linf = g$linf, k = g$k, t0 = g$t0,
             `SPR 2025` = s$spr[match(g$fit, s$fit)], check.names = FALSE)
}))
tab <- tab[!(duplicated(tab$Growth) & tab$Growth == "given"), ]
tab$`Ageing study`[tab$Growth == "given"] <- "(true growth)"
knitr::kable(tab, digits = c(0, 0, 1, 3, 2, 2), row.names = FALSE,
             caption = sprintf("Growth and SPR in 2025 by ageing study and growth option; true SPR in 2025 %.2f.",
                               truth_snapper$spr[truth_snapper$year == 2025]))


## ----growth-plot, fig.height = 8----------------------------------------------
plot_alk_growth(cmp)


## ----spr-plot, fig.height = 4-------------------------------------------------
spr <- do.call(rbind, lapply(names(cmp), function(n) data.frame(study = n, cmp[[n]]$spr)))
spr$study <- factor(spr$study, names(cmp))
spr$fit <- factor(spr$fit, c("given", "external", "internal"), c("True growth", "External", "Internal"))
ggplot(spr, aes(year, spr, colour = fit, fill = fit)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_line(data = truth_snapper[truth_snapper$year >= 2020, ], aes(year, spr), inherit.aes = FALSE,
            linetype = 2) +
  facet_wrap(~study) + ylim(0, 1) +
  scale_colour_manual(values = c("grey40", "#e08214", "#2166ac"), name = NULL) +
  scale_fill_manual(values = c("grey40", "#e08214", "#2166ac"), name = NULL) +
  labs(x = NULL, y = "SPR", subtitle = "FLicc fits (95% intervals) and true equilibrium SPR (dashed)") +
  theme_bw() + theme(legend.position = "top")


## ----diag, fig.height = 6-----------------------------------------------------
plot_alk_fit(cmp[["Gillnet (dome-shaped)"]]$fits$internal)
plot_alk_resid(cmp[["Gillnet (dome-shaped)"]]$fits$internal)


## ----session, echo = FALSE----------------------------------------------------
cat("FLicc", as.character(packageVersion("FLicc")), "\n")

