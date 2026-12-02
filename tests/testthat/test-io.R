test_that("lfd_flicc reads long tables with mm, seasons and source", {
  d <- expand.grid(len_mm = seq(100, 300, 20), year = 2020:2021, season = 1:2, source = c("traps", "survey"),
                   stringsAsFactors = FALSE)
  d$n <- 1
  q <- lfd_flicc(d, verbose = FALSE)
  expect_s4_class(q, "FLQuants")
  expect_equal(names(q), c("traps", "survey"))
  expect_equal(as.numeric(dimnames(q$traps)$len)[1:2], c(10, 12))
  expect_equal(sum(q$traps), 2 * 2 * 11)                         # seasons summed
  expect_equal(attr(q, "surveys"), "survey")
  expect_error(lfd_flicc(transform(d, species = rep(c("a", "b"), length.out = nrow(d))), verbose = FALSE),
               "species")
  expect_error(lfd_flicc(data.frame(len = 1:3, year = 2020, n = 1, unit = "traps"), verbose = FALSE), "sex")
  d2 <- d; d2$len <- d2$len_mm; d2$len_mm <- NULL
  expect_error(lfd_flicc(d2, lhpar = FLPar(linf = 30), verbose = FALSE), "mm")
})

test_that("CSV with sex and FLQuants with unit give the same FLQuants", {
  q <- FLQuant(1:12, dimnames = list(len = c(10, 12, 14), year = 2020:2021, unit = c("F", "M")), units = "cm")
  a <- lfd_flicc(FLQuants(srv = q), verbose = FALSE)
  z <- as.data.frame(q)
  b <- lfd_flicc(data.frame(gear = "srv", year = z$year, len = as.numeric(as.character(z$len)), sex = z$unit,
                            n = z$data), verbose = FALSE)
  expect_equal(c(a$srv), c(b$srv))
  expect_equal(dimnames(b$srv)$unit, c("F", "M"))
})

test_that("lhpar_flicc converts FLOSS tables (g to kg, l50_cm)", {
  x <- data.frame(species = "s", linf_cm = 70, k = 0.2, t0 = -0.1, M = 0.3, lm_cm = 30, l50_cm = 34, l95_cm = 41,
                  a = 0.01, b = 3)
  p <- suppressMessages(lhpar_flicc(x))
  expect_equal(c(p["a"]), 1e-5)
  expect_equal(c(p["L50"]), 34)
})

test_that("raise_lfd scales by gear and keeps the shape", {
  q <- FLQuant(c(1, 2, 3, 4), dimnames = list(len = c(10, 12), year = 2020:2021), units = "cm")
  r <- raise_lfd(FLQuants(g = q), c(g = 10), FLPar(a = 1e-5, b = 3))
  expect_equal(c(r$g[, 1]) / sum(r$g[, 1]), c(q[, 1]) / sum(q[, 1]))
})

test_that("alk_flicc reads FLPar keys by sex and per-fish tables in mm", {
  k <- FLPar(array(c(1, 0, 2, 1), c(2, 2, 1), dimnames = list(age = 1:2, len = c(10, 12), iter = 1)))
  x <- alk_flicc(list(F = FLPars(`2020` = k), M = FLPars(`2020` = k)), gears = "g")
  expect_equal(sort(unique(x$data$sex)), c("F", "M"))
  b <- data.frame(year = c(2020, 2020, 2021), source = "g", len_mm = c(105, 123, 140), age = c(1, NA, 2))
  y <- alk_flicc(b, gears = "g")
  expect_length(y, 2)
  expect_equal(y[[1]]$data$len, 10.5)
})

test_that("lbspr_flicc shifts mid-points to lower bounds", {
  x <- lbspr_flicc(list(Linf = 100, MK = 1.5, L50 = 66, L95 = 70, L_units = "mm", Walpha = 1e-5, Wbeta = 3),
                   list(LMids = seq(2.5, 22.5, 5), LData = matrix(1:5), Years = 2020), M = 0.3)
  expect_equal(dimnames(x$lfd[[1]])$len[1:2], c("0", "0.5"))
  expect_equal(c(x$lhpar["linf"]), 10)
  expect_equal(c(x$lhpar["k"]), 0.2)
})

test_that("lfd_long_to_wide accepts FLOSS columns, sums seasons and fills years", {
  d <- rbind(expand.grid(len_mm = c(100, 120), year = 2020:2021, season = 1:2, source = "traps",
                         stringsAsFactors = FALSE),
             expand.grid(len_mm = c(100, 120), year = 2019:2021, season = 1, source = "survey",
                         stringsAsFactors = FALSE))
  d$n <- 1
  w <- suppressMessages(lfd_long_to_wide(d))
  expect_equal(names(w), c("len", "gear", "2019", "2020", "2021"))
  expect_equal(sum(w[w$gear == "traps", -(1:2)]), 8)
  expect_error(lfd_long_to_wide(transform(d, species = rep(c("a", "b"), length.out = nrow(d)))), "species")
})
