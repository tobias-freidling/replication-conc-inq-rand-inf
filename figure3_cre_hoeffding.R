###############################################################################
##  Figure 3
##  Completely randomized experiment: length of Hoeffding-type confidence
##  intervals as a function of pi = n1 / n.
##
##  Curves
##    Hoeffding-Serfling          Proposition 4.1, based on
##                                Serfling's inequality (Bardenet & Maillard,
##                                2015, Cor. 2.5)
##    Sandoval et al.             Proposition 4.2 (Sandoval et al., 2026, Thm 3.1);
##                                valid for pi = 1/K only, drawn for all pi
##    Li & Ding (binary outcomes) exact interval of Li & Ding (2016) obtained by
##                                inverting randomization tests
##
##
##  The exact interval of Li & Ding (2016) for binary outcomes is
##  computed with the R code that the authors provide as Supporting Information,
##      sim6764-sup-0002-Supplementary.R
##      https://doi.org/10.1002/sim.6764  (section "Supporting Information").
##
##  How Li & Ding's code is used
##    Their function tau_twoside(n11, n10, n01, n00, alpha, nperm) computes the
##    interval of their Section 3 (inversion of randomization tests with statistic
##    |tau_hat - tau|, at most O(n^2) tests).  The search over the potential-outcome
##    tables is run exactly as they wrote it.  Two things are adapted:
##    1. Their code calls nchoosem() and comb() of the package RI2by2.  RI2by2 no
##       longer exports these two functions, so the code as published stops with
##       "could not find function".  The script takes them from the namespace of
##       RI2by2.
##    2. Their p-value function pval_two() evaluates the test statistic for all
##       choose(n, n1) assignments if there are at most nperm of them and for nperm
##       random assignments otherwise.  With n = 500 this is a Monte Carlo
##       p-value, so the interval is random and its level only approximate.  By
##       default (ld_p_value <- "exact") the script replaces pval_two() by a
##       function with the same arguments that returns the exact p-value, computed
##       from the multivariate hypergeometric distribution of the treated units
##       over the four types of units.  ld_p_value <- "monte_carlo" keeps their
##       function.  (Their function decides ties |tau_hat - tau| = |tau_hat_obs -
##       tau| by rounding to 15 decimals, which in R 4.3.3 occasionally misses a
##       tie; the exact function compares integers.)
##
##  Running time
##    188,752 tests per value of n1 in the setting below.  With exact p-values the
##    25 default values of n1 took 2.2 hours of computing time on a 2-core machine
##    (66 minutes with two processes): 50 seconds for n1 = 10, rising to about 8
##    minutes for n1 >= 200.  In "monte_carlo" mode with nperm = 2000 one value of
##    n1 took 15 minutes, and the limits were -142, 142 for n1 = 10 and -43, 43
##    for n1 = 250 (exact: -137, 137 and -42, 42).
##    Finished intervals are stored in cache_dir and reused, so the script can be
##    interrupted and restarted, and later runs take a second.
##
##  The script builds the data frame `df` (prob, method, length) and the plot `p`.
##  Requires the R packages ggplot2 (>= 3.4.0) and RI2by2.
###############################################################################
library(ggplot2)

## ---- settings ---------------------------------------------------------------
alpha   <- 0.05                        # 1 - confidence level
a       <- 0                           # potential outcomes lie in [a, b]
b       <- 1
n       <- 500                         # sample size
n1_grid <- 10:250                      # numbers of treated units (pi = n1 / n from 0.02 to 0.5)

## ---- settings for Li & Ding's code ------------------------------------------
ld_file    <- "sim6764-sup-0002-Supplementary.R"   # Li & Ding's file (see above)
ld_n1      <- seq(10, 250, by = 10)    # numbers of treated units at which their interval is computed (even)
ld_p_value <- "exact"                  # "exact" or "monte_carlo" (their pval_two, see above)
ld_nperm   <- 2000                     # "monte_carlo" only: number of random assignments per test
ld_seed    <- 1                        # "monte_carlo" only: the seed for n1 is ld_seed + n1
cache_dir  <- "liding-cache"           # finished intervals are stored here; delete it to recompute
n_cores    <- max(1L, parallel::detectCores() - 1L, na.rm = TRUE)   # parallel R processes

## ---- half-widths ------------------------------------------------------------
## Hoeffding-Serfling (new Proposition 4.1).
hw_serfling <- function(n1) {
  n0 <- n - n1
  (b - a) * sqrt((1 + 1 / max(n0, n1)) * log(2 / alpha) / (2 * n * (n1 / n) * (n0 / n)))
}

## Sandoval et al. (Proposition 4.2):  (b-a) / sqrt(pi) * sqrt(2 log(2/alpha) / n)
hw_sandoval <- function(n1) {
  (b - a) / sqrt(n1 / n) * sqrt(2 * log(2 / alpha) / n)
}

## ---- exact interval of Li & Ding (2016) for binary outcomes, computed with their code ----
## Setting: outcomes in {0, 1}, completely randomized experiment with n1 of n units treated.
## Observed data: Y = 1 for half of the treated and half of the control units, i.e. in the notation of
## Li & Ding (n11, n10, n01, n00) = (n1/2, n1/2, n0/2, n0/2)  [first index: treatment, second: outcome],
## so tau_hat = 0.  The confidence set consists of all tau(N) = (N10 - N01)/n such that some
## potential-outcome table N = (N11, N10, N01, N00) compatible with the data is not rejected by the
## randomization test with statistic |tau_hat - tau(N)| at level alpha; the interval is [min, max] of
## this set, here [lower/n, upper/n].
stopifnot(a == 0, b == 1, ld_p_value %in% c("exact", "monte_carlo"),   # the interval is for binary outcomes
          ld_n1 > 0, ld_n1 < n, ld_n1 %% 2 == 0, (n - ld_n1) %% 2 == 0, !duplicated(ld_n1))

## Exact randomization p-value with the arguments of Li & Ding's pval_two():
##   P_N( |tau_hat - tau(N)| >= |tau_obs - tau(N)| )
## for the potential-outcome table N = (N11, N10, N01, N00) when m of n units are treated (Z_all is not
## used).  Let T11, T10, T01, T00 be the numbers of treated units with (Y(1), Y(0)) = (1,1), (1,0), (0,1),
## (0,0).  They follow a multivariate hypergeometric distribution, and with n0 = n - m
##   m n0 tau_hat = n T11 + n0 T10 + m T01 - m (N11 + N01).
## The function sums P(T10 = s, T01 = t) P(T11 in the rejection region | s, t) over (s, t); the event is
## evaluated in integers (after multiplication by n m n0), so ties are decided exactly.  Values of T10
## or T01 with probability below 1e-18 and pairs (s, t) with probability below 1e-20 are left out
## (together less than 2e-15 for n = 500), and the result is rounded to 12 decimals so that a p-value
## equal to alpha is not turned into a rejection by rounding error in the sum.
pval_two_exact <- function(n, m, N, Z_all, tau_obs) {
  n0 <- n - m
  d  <- N[2] - N[3]                                    # n tau(N)
  C  <- abs(n * round(m * n0 * tau_obs) - m * n0 * d)  # n m n0 |tau_obs - tau(N)|
  if (C == 0) return(1)
  s  <- 0:min(N[2], m); ps <- dhyper(s, N[2], n - N[2], m)     # T10 and its distribution
  t  <- 0:min(N[3], m); pt <- dhyper(t, N[3], n - N[3], m)     # T01 and its distribution
  s  <- s[ps > 1e-18]; ps <- ps[ps > 1e-18]; t <- t[pt > 1e-18]
  S  <- rep(s, times = length(t)); T <- rep(t, each = length(s))
  w  <- rep(ps, times = length(t)) * dhyper(T, N[3], N[1] + N[4], m - S)    # P(T10 = s, T01 = t)
  keep <- w > 1e-20
  S  <- S[keep]; T <- T[keep]; w <- w[keep]
  g  <- n * (n0 * S + m * T - m * (N[1] + N[3])) - m * n0 * d   # n m n0 (tau_hat - tau(N)) = n^2 T11 + g
  k  <- m - S - T                                      # given (s, t): T11 ~ Hypergeometric(N11, N00, k)
  p  <- sum(w * (phyper(ceiling((C - g) / n^2) - 1, N[1], N[4], k, lower.tail = FALSE) +   # n^2 T11 + g >=  C
                 phyper(floor((-C - g) / n^2), N[1], N[4], k)))                           # n^2 T11 + g <= -C
  round(p, 12)
}

## One task per value of n1; each task stores its result in a file in cache_dir.
ld_tag <- if (ld_p_value == "exact") "exact" else sprintf("mc%s_seed%s", format(ld_nperm), format(ld_seed))
tasks  <- lapply(ld_n1, function(n1) list(n1 = n1, file = file.path(cache_dir, sprintf(
  "n%d_alpha%s_n1-%d_%s.csv", n, format(alpha), n1, ld_tag))))

## Computes one interval with Li & Ding's code; runs in the main R process or in a parallel worker.
ld_interval <- function(task, ld_file, n, alpha, p_value, nperm, seed, pval_two_exact, lib_paths) {
  .libPaths(lib_paths)
  start_time <- Sys.time()
  ld <- new.env()
  sys.source(ld_file, envir = ld)                      # Li & Ding's functions; the file attaches RI2by2
  ld$nchoosem <- RI2by2:::nchoosem                     # adaptation 1: no longer exported by RI2by2
  ld$comb     <- RI2by2:::comb
  if (p_value == "exact") {
    ld$pval_two <- pval_two_exact                      # adaptation 2: exact instead of Monte Carlo p-values
    nperm <- 1                                         # their code still draws nperm assignments; they are not used
  } else {
    set.seed(seed + task$n1)
  }
  n1 <- task$n1
  n0 <- n - n1
  ci <- ld$tau_twoside(n1 / 2, n1 / 2, n0 / 2, n0 / 2, alpha, nperm)
  out <- data.frame(n1 = n1, lower = round(n * ci$tau_lower), upper = round(n * ci$tau_upper),
                    tests = ci$rand_test_total,
                    seconds = round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1))
  write.csv(out, paste0(task$file, ".tmp"), row.names = FALSE)
  file.rename(paste0(task$file, ".tmp"), task$file)
  invisible(out)
}

todo <- tasks[!file.exists(vapply(tasks, function(task) task$file, ""))]
if (length(todo) > 0) {
  if (!file.exists(ld_file))
    stop("Li & Ding's code '", ld_file, "' not found. Download sim6764-sup-0002-Supplementary.R from ",
         "the Supporting Information of https://doi.org/10.1002/sim.6764 and set ld_file to its path.")
  if (!requireNamespace("RI2by2", quietly = TRUE))
    stop("Li & Ding's code needs the R package 'RI2by2': install.packages(\"RI2by2\")")
  ld_file <- normalizePath(ld_file)
  todo <- todo[order(-vapply(todo, function(task) task$n1, 0))]   # longest tasks (large n1) first
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  cores <- min(n_cores, length(todo))
  message("Li & Ding's interval: computing ", length(todo), " of ", length(tasks), " intervals with ",
          cores, " R process(es); finished intervals appear in '", cache_dir, "'.")
  args <- list(ld_file = ld_file, n = n, alpha = alpha, p_value = ld_p_value, nperm = ld_nperm,
               seed = ld_seed, pval_two_exact = pval_two_exact, lib_paths = .libPaths())
  if (cores > 1) {
    cl <- parallel::makeCluster(cores)
    tryCatch(invisible(do.call(parallel::clusterApplyLB, c(list(cl, todo, ld_interval), args))),
             finally = parallel::stopCluster(cl))
  } else {
    for (task in todo) do.call(ld_interval, c(list(task), args))
  }
}

li_ding <- do.call(rbind, lapply(tasks, function(task) read.csv(task$file)))
print(li_ding[c("n1", "lower", "upper", "tests")])   # the interval is [lower/n, upper/n]


## ---- data frame -------------------------------------------------------------
df <- rbind(
  data.frame(prob = n1_grid / n, method = "Hoeffding-Serfling",
             length = 2 * sapply(n1_grid, hw_serfling)),
  data.frame(prob = n1_grid / n, method = "Sandoval et al.",
             length = 2 * sapply(n1_grid, hw_sandoval)),
  data.frame(prob = li_ding$n1 / n, method = "Li & Ding (binary outcomes)",
             length = (li_ding$upper - li_ding$lower) / n))
df$method <- factor(df$method, levels = c("Hoeffding-Serfling", "Sandoval et al.",
                                          "Li & Ding (binary outcomes)"))

## ---- plot -------------------------------------------------------------------
cols <- c("Hoeffding-Serfling" = "#D55E00", "Sandoval et al." = "#009E73",
          "Li & Ding (binary outcomes)" = "#999999")
ltys <- c("Hoeffding-Serfling" = "solid", "Sandoval et al." = "dashed",
          "Li & Ding (binary outcomes)" = "dotted")

p <- ggplot(df, aes(x = prob, y = length, colour = method, linetype = method)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = cols) +
  scale_linetype_manual(values = ltys) +
  scale_x_continuous(breaks = seq(0, 0.5, by = 0.1)) +
  coord_cartesian(xlim = c(0, 0.5), ylim = c(0, 1.5)) +
  labs(x = expression(pi), y = "Length", colour = NULL, linetype = NULL) +
  theme_bw(base_size = 14) +
  theme(legend.key.width = unit(1.3, "cm"))

print(p)
ggsave("figures/fig3-cre-hoeffding.pdf", p, width = 9.5, height = 4.5)
