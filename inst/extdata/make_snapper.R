# Simulated two-spot red snapper (Lutjanus bohar) with an ageing study, for the ALK guide (data(snapper)).
# Taken from the FLicc paper simulation (FLiccPaper, reference scenario, FLOSS reef fishery: traps, gillnet, hook and
# line; 15 growth morphs, so fishing is length-selective within cohorts), operating-model iteration 25:
#   - length compositions of each gear 2020-2025 (monthly samples pooled by year; zeros where a gear has no samples)
#   - catch by gear 2020-2025 (catch shares)
#   - one ageing study in 2025: 250 fish aged at random from the hook-and-line (main gear, logistic selectivity) and
#     250 from the gillnet (dome-shaped selectivity) catch at landing, no ageing error
#   - true life history (FLPar) and the truth of the operating model (SPR, SSB/SSBmsy by year)
# Iteration 25 was chosen as one where FLicc behaves typically for the paper's results: internal growth close to the
# truth from either key, external growth biased for the gillnet key.
# Run from the FLiccPaper repository root after its simulation (sims/ref); FLOSS 283bdfc.
suppressPackageStartupMessages({ library(FLCore); library(FLOSS) })
it <- 25; sp <- "Lutjanus bohar"; yrs <- 2020:2025
gears <- c("traps", "gillnet", "linefish")
data <- readRDS("sims/ref/data_lutjanus_bohar.rds")
alks <- readRDS("sims/ref/alk_lutjanus_bohar.rds")
truth <- readRDS("sims/ref/truth_lutjanus_bohar.rds")

f <- as_flr(data, sp, iter = it)
lfd_snapper <- FLQuants(lapply(f$lfd[gears], function(x) {
  z <- FLQuant(0, dimnames = list(len = dimnames(x)$len, year = yrs), units = units(x))
  yy <- intersect(dimnames(x)$year, as.character(yrs)); z[, yy] <- x[, yy]; z }))
catch_snapper <- FLQuants(lapply(f$catch[gears], function(x) window(x, start = min(yrs), end = max(yrs))))

# life history of the OM; maturity at length = VB lengths at the OM's age at maturity (tm) and tm + 1
lh <- Filter(function(s) s$species == sp, data$settings$species)[[1]]$lh
vb <- function(a) lh$linf * (1 - exp(-lh$k * (a - lh$t0)))
lhpar_snapper <- FLPar(linf = lh$linf, k = lh$k, t0 = lh$t0, M = lh$M, L50 = vb(lh$tm), L95 = vb(lh$tm + 1),
                       a = lh$a / 1000, b = lh$b, tmax = lh$tmax)

a <- rbind(alks$main250, alks$gillnet250)
a <- a[a$iter == it & a$year == 2025 & !is.na(a$age), ]
ages_snapper <- data.frame(year = as.integer(a$year), month = as.integer(a$season), gear = a$source,
                           age = as.integer(a$age), len = a$len_mm / 10)
ages_snapper <- ages_snapper[order(ages_snapper$gear, ages_snapper$month, ages_snapper$age), ]
rownames(ages_snapper) <- NULL

truth_snapper <- truth[truth$iter == it & truth$year >= 2000, c("year", "spr", "bbmsy")]
rownames(truth_snapper) <- NULL

save(lfd_snapper, catch_snapper, lhpar_snapper, ages_snapper, truth_snapper,
     file = "data/snapper.rda", compress = "xz")
