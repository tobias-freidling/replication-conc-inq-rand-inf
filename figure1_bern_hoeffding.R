###############################################################################
##  Figure 1
##  Bernoulli trial with equal treatment probabilities: length of Hoeffding-type
##  confidence intervals as a function of pi.
##
##  Curves
##    Hoeffding, m = (a+b)/2     Proposition 3.5
##    Sandoval et al., m = 0, (a+b)/2 and pi
##                               Proposition 3.6 in its corrected form,
##                               u := max{(b-m)/pi, (m-a)/(1-pi)}
##    Zhang (binary outcomes)    exact interval of Zhang (2026) for the
##                               Horvitz-Thompson estimator with known pi
##
##  The exact interval of Zhang (2026) for binary outcomes is computed
##  with the Python code that accompanies his paper,
##      https://github.com/pengzhang91/randomization-ci ,
##  whose functions are called directly from R with the package reticulate (no
##  further Python file is needed).
##
##  How Zhang's code is used
##    pi  = 1/2: randomization_based_confidence_interval()  [randomization_test.py],
##               his fast algorithm for the balanced Bernoulli design.
##    pi != 1/2: compute_p_max_general_bernoulli()  [general_bernoulli.py] is his
##               test of a single candidate tau_0 = k/n: it returns the largest
##               p-value over the potential-outcome tables with average effect
##               tau_0 that are compatible with the data (p-values by FFT).  The
##               candidates k are those of his candidate_tau_ints_eq14().  The
##               script starts at the candidate closest to n T_obs, moves outwards
##               in both directions and stops at the first rejected candidate.
##               His general_bernoulli_confidence_set() (Algorithm 2) applies the
##               same test to ALL candidates; both give the same interval unless
##               the confidence set has gaps.  (It has none for pi = 0.02, 0.04,
##               ..., 0.5 in the setting below: checked with exact_ci.c, which
##               tests every candidate.)  zhang_all_candidates <- TRUE tests all
##               candidates, at a much higher cost.
##
##  Running time
##    Accepted candidates are cheap, but a rejected candidate needs a p-value for
##    every compatible table, and the length of Zhang's FFT grows with the square
##    of the denominator of pi (in lowest terms).  With n = 500 the default values
##    zhang_prob took 2.2 hours of computing time on a 2-core machine (66 minutes
##    with two processes): less than a second for pi = 1/2, 2 to 10 minutes each
##    for pi = 0.02, 0.04, 0.1, 0.2, 0.3, 0.4 and 18, 33, 47 minutes for pi = 0.08,
##    0.12, 0.16.  The other multiples of 0.02 cost more: by the number and size
##    of the FFTs, an estimated 1 to 2 hours each if the denominator is 25 and up
##    to 8 hours each if it is 50 (about 60 hours for all 25 values).
##    Finished limits are stored in cache_dir and reused, so the script can be
##    interrupted and restarted, and later runs take a second.
##
##  The script builds the data frame `df` (prob, method, length) and the plot `p`.
##  Requires the R packages ggplot2 (>= 3.4.0) and reticulate, Python (>= 3.10)
##  with numpy, and git (only to download Zhang's code).  If python_bin is NULL
##  and no Python environment is set up for reticulate, reticulate (>= 1.41)
##  downloads Python and numpy by itself.  Tested with reticulate 1.35 and 1.48.
###############################################################################
library(ggplot2)

## ---- settings ---------------------------------------------------------------
alpha     <- 0.05                      # 1 - confidence level
a         <- 0                         # potential outcomes lie in [a, b]
b         <- 1
n         <- 500                       # sample size
prob_grid <- seq(0.02, 0.5, by = 0.001)   # treatment probabilities pi on the x-axis

## ---- settings for Zhang's code ----------------------------------------------
## Treatment probabilities at which Zhang's interval is computed (pi * n must be an even integer).
zhang_prob   <- c(0.02, 0.04, 0.08, 0.1, 0.12, 0.16, 0.2, 0.3, 0.4, 0.5)
zhang_dir    <- "randomization-ci"     # folder with Zhang's code; it is downloaded if it does not exist
zhang_url    <- "https://github.com/pengzhang91/randomization-ci"
zhang_commit <- "053a40c1cf7bcef612c5e5b72aa7b067f9b47260"   # version of 30 June 2026
python_bin   <- NULL                   # path of the Python to use; NULL = reticulate's default
cache_dir    <- "zhang-cache"          # finished limits are stored here; delete it to recompute
n_cores      <- max(1L, parallel::detectCores() - 1L, na.rm = TRUE)   # parallel R processes
zhang_all_candidates <- FALSE          # TRUE: test all candidates (Zhang's Algorithm 2), see above
## Tolerance for rounding errors in Zhang's FFT routine (his argument eps_round, default 1e-10).  For
## long FFTs the computed probabilities sum to 1 only up to an error that comes close to his default
## (between 3e-11 and 1e-10 for pi = 0.16) or exceeds it (5e-10 for pi = 0.46), and his routine then
## stops with "q_raw total probability not 1".  Errors of this size cannot change a decision: the
## p-values that decide the limits differ from alpha by more than 1e-5.
zhang_eps_round <- 1e-8

## ---- lengths ----------------------------------------------------------------
## Hoeffding (Proposition 3.5) for the m-centred estimator:
##   [tau_hat^m +- B / (pi (1-pi)) * sqrt(log(2/alpha) / (2n))],   B = max{|a - m|, |b - m|}
length_hoeffding <- function(prob, m) {
  B <- max(abs(a - m), abs(b - m))
  2 * B / (prob * (1 - prob)) * sqrt(log(2 / alpha) / (2 * n))
}

## Sandoval et al. (Proposition 3.6, corrected) for the m-centred estimator:
##   [tau_hat^m - L, tau_hat^m + U],
##   L = (log(2/alpha) + n gamma( lambda)) / (n lambda),
##   U = (log(2/alpha) + n gamma(-lambda)) / (n lambda),
##   gamma(t) = log( u/(u-l) e^{t l} - l/(u-l) e^{t u} ),   lambda = sqrt(2 log(2/alpha) / (n (-l) u)),
##   l = min{(a-m)/pi, (m-b)/(1-pi)},   u = max{(b-m)/pi, (m-a)/(1-pi)}.
## The length is L + U.
length_sandoval <- function(prob, m) {
  l <- min((a - m) / prob, (m - b) / (1 - prob))
  u <- max((b - m) / prob, (m - a) / (1 - prob))
  lambda <- sqrt(2 * log(2 / alpha) / (n * (-l) * u))
  gam <- function(t) {                          # gamma(t), evaluated on the log scale
    x <- c(log(u / (u - l)) + t * l, log(-l / (u - l)) + t * u)
    max(x) + log1p(exp(-abs(x[1] - x[2])))
  }
  L <- (log(2 / alpha) + n * gam(lambda)) / (n * lambda)
  U <- (log(2 / alpha) + n * gam(-lambda)) / (n * lambda)
  L + U
}

## ---- exact interval of Zhang (2026) for binary outcomes, computed with his code ----
## Setting: outcomes in {0, 1}, Bernoulli design with probability pi = n1/n.
## Observed data: n1 = pi n treated units; Y = 1 for half of the treated and half of the control
## units.  The Horvitz-Thompson estimator T = (1/n) (sum_{Z_i=1} Y_i/pi - sum_{Z_i=0} Y_i/(1-pi)) is 0.
## The confidence set consists of all tau_0 = k/n such that some potential-outcome table with average
## effect tau_0 that is compatible with the data is not rejected by the randomization test with
## statistic |T - tau_0| at level alpha; the interval is [min, max] of this set, here
## [lower/n, upper/n].  It is not symmetric around T = 0, because the Horvitz-Thompson estimator is
## not invariant under the recoding Y -> 1 - Y.
stopifnot(a == 0, b == 1)                            # Zhang's interval is for binary outcomes
zhang <- data.frame(prob = zhang_prob, n1 = as.integer(round(zhang_prob * n)))
stopifnot(abs(zhang$n1 - zhang_prob * n) < 1e-8, zhang$n1 > 0, zhang$n1 < n,
          zhang$n1 %% 2 == 0, (n - zhang$n1) %% 2 == 0, !duplicated(zhang$n1))

## One task per limit (a single task for pi = 1/2); each task stores its result in a file in cache_dir.
tasks <- list()
for (n1 in zhang$n1) for (side in if (2 * n1 == n) "both" else c("lower", "upper")) {
  tasks[[length(tasks) + 1]] <- list(n1 = n1, side = side, file = file.path(cache_dir, sprintf(
    "n%d_alpha%s_n1-%d_%s%s.csv", n, format(alpha), n1, side, if (zhang_all_candidates) "_all" else "")))
}

## Computes one limit with Zhang's code; runs in the main R process or in a parallel worker.
zhang_limit <- function(task, zhang_dir, python_bin, n, alpha, eps_round, all_candidates, lib_paths) {
  .libPaths(lib_paths)
  if (!is.null(python_bin)) {
    reticulate::use_python(python_bin, required = TRUE)
  } else if ("py_require" %in% getNamespaceExports("reticulate")) {
    reticulate::py_require("numpy")
  }
  start_time <- Sys.time()
  n     <- as.integer(n)
  n1    <- as.integer(task$n1)
  ## observed table in the order of Zhang's code:
  ## (treated & Y = 1, treated & Y = 0, control & Y = 1, control & Y = 0)
  n_obs <- as.integer(c(n1 / 2, n1 / 2, (n - n1) / 2, (n - n1) / 2))
  if (task$side == "both") {                         # pi = 1/2: Zhang's fast algorithm
    rt  <- reticulate::import_from_path("randomization_test", path = zhang_dir, convert = FALSE)
    set <- unlist(reticulate::py_to_r(rt$randomization_based_confidence_interval(n_obs, alpha)))
    k   <- round(n * set)                            # the confidence set in units of 1/n
    out <- data.frame(n1 = n1, side = c("lower", "upper"),
                      limit = if (length(k) > 0) range(k) else c(NA, NA))
  } else {                                           # pi != 1/2: Zhang's test, candidate by candidate
    gb    <- reticulate::import_from_path("general_bernoulli", path = zhang_dir, convert = FALSE)
    prob  <- sprintf("%d/%d", n1, n)                 # pi as an exact fraction (reduced by Zhang's code)
    cand  <- reticulate::py_to_r(gb$candidate_tau_ints_eq14(n_obs, prob, alpha)$tolist())
    cand  <- as.integer(unlist(cand))                # candidates k (tau_0 = k/n), in increasing order
    t_obs <- reticulate::py_to_r(gb$observed_ht_statistic_general_bernoulli(n_obs, prob))
    start <- which.min(abs(cand - n * t_obs))
    limit <- NA_integer_
    for (k in cand[if (task$side == "upper") start:length(cand) else start:1]) {
      p_max <- reticulate::py_to_r(gb$compute_p_max_general_bernoulli(
        n, n_obs, prob, k, eps_round = eps_round, alpha_stop = alpha))
      if (p_max >= alpha) limit <- k else if (!all_candidates) break
    }
    out <- data.frame(n1 = n1, side = task$side, limit = limit)
  }
  out$seconds <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 1)
  write.csv(out, paste0(task$file, ".tmp"), row.names = FALSE)
  file.rename(paste0(task$file, ".tmp"), task$file)
  invisible(out)
}

todo <- tasks[!file.exists(vapply(tasks, function(task) task$file, ""))]
if (length(todo) > 0) {
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("Please install the R package 'reticulate': install.packages(\"reticulate\")")
  ## Zhang's code: download the version given by zhang_commit unless zhang_dir exists already
  if (!file.exists(file.path(zhang_dir, "general_bernoulli.py"))) {
    if (dir.exists(zhang_dir)) stop("'", zhang_dir, "' exists but does not contain Zhang's code.")
    status <- system2("git", c("clone", "--quiet", zhang_url, shQuote(zhang_dir)))
    if (status == 0)
      status <- system2("git", c("-C", shQuote(zhang_dir), "checkout", "--quiet", zhang_commit))
    if (status != 0) stop("Could not download Zhang's code; please clone ", zhang_url,
                          " by hand and set zhang_dir to the folder.")
  }
  zhang_dir <- normalizePath(zhang_dir)
  head <- suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(zhang_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
    error = function(e) NA_character_))
  if (length(head) == 1 && !is.na(head) && head != zhang_commit)
    message("Note: '", zhang_dir, "' is at commit ", head, ", not at zhang_commit.")
  ## Python: check that it starts and has numpy before the long computation begins
  if (!is.null(python_bin)) {
    reticulate::use_python(python_bin, required = TRUE)
  } else if ("py_require" %in% getNamespaceExports("reticulate")) {
    reticulate::py_require("numpy")
  }
  if (!reticulate::py_module_available("numpy"))
    stop("The Python used by reticulate (", reticulate::py_config()$python, ") has no numpy; ",
         "install numpy or set python_bin to a Python that has it.")
  ## Longest tasks first: the work grows with n1 and with the squared denominator of pi
  gcd  <- function(x, y) if (y == 0) x else gcd(y, x %% y)
  cost <- vapply(todo, function(task) task$n1 * (n / gcd(n, task$n1))^2, 0)
  todo <- todo[order(-cost)]
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  cores <- min(n_cores, length(todo))
  message("Zhang's interval: computing ", length(todo), " of ", length(tasks), " limits with ",
          cores, " R process(es); finished limits appear in '", cache_dir, "'.")
  args <- list(zhang_dir = zhang_dir, python_bin = python_bin, n = n, alpha = alpha,
               eps_round = zhang_eps_round, all_candidates = zhang_all_candidates,
               lib_paths = .libPaths())
  if (cores > 1) {
    cl <- parallel::makeCluster(cores)
    tryCatch(invisible(do.call(parallel::clusterApplyLB, c(list(cl, todo, zhang_limit), args))),
             finally = parallel::stopCluster(cl))
  } else {
    for (task in todo) do.call(zhang_limit, c(list(task), args))
  }
}

res <- do.call(rbind, lapply(tasks, function(task) read.csv(task$file)))
zhang$lower <- res$limit[res$side == "lower"][match(zhang$n1, res$n1[res$side == "lower"])]
zhang$upper <- res$limit[res$side == "upper"][match(zhang$n1, res$n1[res$side == "upper"])]
if (anyNA(zhang[c("lower", "upper")]))
  stop("No limit found for some pi: the candidate closest to n T_obs was rejected. ",
       "Set zhang_all_candidates <- TRUE.")
print(zhang)                                         # the interval is [lower/n, upper/n]

## Optional cross-check for n = 500, alpha = 0.05: the limits agree with those stored in
## figure1_bern_hoeffding.R, which were computed independently with exact_ci.c.
if (n == 500 && alpha == 0.05) {
  stored <- data.frame(
    n1    = seq(10, 250, by = 10),
    lower = c(-150, -117, -104,  -95,  -88,  -84,  -80,  -78,  -75,  -74,  -72,  -71,  -70,
               -69,  -69,  -68,  -67,  -67,  -66,  -67,  -66,  -66,  -66,  -67,  -68),
    upper = c(250, 216, 170, 143, 126, 114, 106, 100,  94,  90,  86,  84,  81,
               79,  78,  76,  75,  73,  72,  71,  70,  69,  68,  67,  68))
  i <- match(zhang$n1, stored$n1)
  stopifnot(zhang$lower[!is.na(i)] == stored$lower[i[!is.na(i)]],
            zhang$upper[!is.na(i)] == stored$upper[i[!is.na(i)]])
}

## ---- data frame -------------------------------------------------------------
df <- rbind(
  data.frame(prob = prob_grid, method = "hoeffding",
             length = sapply(prob_grid, length_hoeffding, m = (a + b) / 2)),
  data.frame(prob = prob_grid, method = "sandoval_0",
             length = sapply(prob_grid, length_sandoval, m = 0)),
  data.frame(prob = prob_grid, method = "sandoval_mid",
             length = sapply(prob_grid, length_sandoval, m = (a + b) / 2)),
  data.frame(prob = prob_grid, method = "sandoval_pi",
             length = sapply(prob_grid, function(q) length_sandoval(q, m = q))),
  data.frame(prob = zhang$prob, method = "zhang",
             length = (zhang$upper - zhang$lower) / n))
df$method <- factor(df$method, levels = c("hoeffding", "sandoval_0", "sandoval_mid",
                                          "sandoval_pi", "zhang"))

## ---- plot -------------------------------------------------------------------
legend_labels <- expression(                 # in the order of levels(df$method)
  paste("Hoeffding  ", italic(m) == (italic(a) + italic(b)) / 2),
  paste("Sandoval et al.  ", italic(m) == 0),
  paste("Sandoval et al.  ", italic(m) == (italic(a) + italic(b)) / 2),
  paste("Sandoval et al.  ", italic(m) == pi),
  "Zhang (binary outcomes)")
cols <- c(hoeffding = "#D55E00", sandoval_0 = "#009E73", sandoval_mid = "#56B4E9",
          sandoval_pi = "#0072B2", zhang = "#999999")
ltys <- c(hoeffding = "solid", sandoval_0 = "longdash", sandoval_mid = "dashed",
          sandoval_pi = "dotdash", zhang = "dotted")

p <- ggplot(df, aes(x = prob, y = length, colour = method, linetype = method)) +
  geom_line(linewidth = 0.8) +
  ## dots mark the values of pi at which Zhang's interval was computed (delete this line to omit them)
  geom_point(data = df[df$method == "zhang", ], size = 1.5, show.legend = FALSE) +
  scale_colour_manual(values = cols, breaks = levels(df$method), labels = legend_labels) +
  scale_linetype_manual(values = ltys, breaks = levels(df$method), labels = legend_labels) +
  scale_x_continuous(breaks = seq(0, 0.5, by = 0.1)) +
  coord_cartesian(xlim = c(0, 0.5), ylim = c(0, 1.5)) +
  labs(x = expression(pi), y = "Length", colour = NULL, linetype = NULL) +
  theme_bw(base_size = 14) +
  theme(legend.key.width = unit(1.3, "cm"), legend.text = element_text(hjust = 0))
## ggplot2 < 3.5.0 right-aligns legend labels that are expressions unless told otherwise
if (packageVersion("ggplot2") < "3.5.0") p <- p + theme(legend.text.align = 0)

print(p)
ggsave("fig1-bern-hoeffding.pdf", p, width = 9.5, height = 4.5)
