###############################################################################
##  Figure 6
##  Completely randomized experiment: empirical Bernstein and Bennett intervals
##  based on Barber (2024) versus Bardenet & Maillard (2015), as a function of n.
##
##  Curves
##    Empirical Bernstein b.o. B & M    Proposition C.3, explicit interval
##    Empirical Bennett b.o. B & M      Proposition C.3, Bennett interval in its
##                                      CORRECTED form (v of Theorem A.3 without
##                                      the factor k^2/(n-k)^2):
##        n0 Vt / (2 (n-1) (b-a)) * h2^{-1}( 4 (n-1)^2 (b-a)^2 log(4/alpha) / (n0^2 n1 Vt) )
##                                      (identical to the printed formula if n0 = n1)
##    Empirical Bernstein b.o. Barber   Proposition 4.4, explicit interval
##    Empirical Bennett b.o. Barber     Proposition 4.4, implicit interval
##    Wald                              asymptotic benchmark
##
##  The script builds the data frame `df` (n, method, length) and the plot `p`.
##  Requires ggplot2 (>= 3.4.0).
###############################################################################
library(ggplot2)

## ---- settings ---------------------------------------------------------------
alpha  <- 0.05                         # 1 - confidence level
a      <- 0                            # potential outcomes lie in [a, b]
b      <- 1
prob   <- 1 / 2                        # pi = n1 / n  (Proposition C.3 needs n1 <= n0)
V_hat  <- (5 * 5 / ((5 + 5)^2 * (5 + 5 + 1))) / (prob * (1 - prob))
                                       # Neyman's variance estimator: sigma^2_{5,5} / (pi (1 - pi)) = 1/11
n_grid <- seq(10, 1000, by = 2)        # sample sizes (n1 = pi n must be an integer, n0 >= n1 >= 2)

## ---- constants and helpers --------------------------------------------------
eps_n <- function(n) sum(1 / seq_len(n)) / n              # epsilon_n = (1/n) sum_{j<=n} 1/j
eps_1 <- function(n) (eps_n(n) - 1 / n) / (1 - eps_n(n))  # epsilon'_n
eps_2 <- function(n0, n1) {                               # epsilon''_n
  n <- n0 + n1
  eps_1(n) * (n - 1) / n * max(n1 / n0, n0 / n1) - 1 / n
}
eps_3 <- function(n0, n1) {                               # epsilon'''_n
  n <- n0 + n1
  1 / n0 - 1 / n - 1 / (n * n0)
}

## c(n0, n1) and c'(n0, n1) of Theorem 4.3
c_const <- function(n0, n1) {
  n <- n0 + n1
  max(n * (n0^2 + n1^2)^2 / (n0 * n1^3 * (n0 - 1) + n1 * n0^3 * (n1 - 1)),
      n * n0 / (n1 * (n1 - 1)),
      n * n1 / (n0 * (n0 - 1)))
}
c_prime <- function(n0, n1) {
  n <- n0 + n1
  (n^2 * n1^2 + n^2 * n0^2) / (n0^2 * n1^2)
}

## h2(u) = (1 + u) log(1 + u) - u and its inverse on [0, Inf)
h2 <- function(u) (1 + u) * log1p(u) - u
h2_inv <- function(y) {
  ## u^2 / (2 (1 + u/3)) <= h2(u) <= u^2 / 2 gives a bracket for the root
  lower <- sqrt(2 * y) * (1 - 1e-9)
  upper <- (y / 3 + sqrt(y^2 / 9 + 2 * y)) * (1 + 1e-9)
  uniroot(function(u) h2(u) - y, lower = lower, upper = upper, tol = 1e-14)$root
}

## V^{up}_delta of Theorem 4.3 (upper confidence bound for E[V_ney], V > 0):
##   V^{up}_delta = (V + log(1/delta) / lambda*) *
##              exp( int_0^{lambda*} (e^{sM} - 1) / (s (e^{sM} + c'/c - 1)) ds ),   M = (b-a)^2 c' / n,
##   lambda* > 0 the unique solution of  lambda V (e^{lambda M} - 1) = (c'/c) log(1/delta).
V_up <- function(V, n0, n1, delta) {
  n   <- n0 + n1
  M   <- (b - a)^2 * c_prime(n0, n1) / n
  rho <- c_prime(n0, n1) / c_const(n0, n1)
  ld  <- log(1 / delta)
  ## the left-hand side is increasing in lambda and at least lambda^2 V M
  upper <- sqrt(rho * ld / (V * M))
  lambda_star <- uniroot(function(l) l * V * expm1(l * M) - rho * ld,
                         lower = 0, upper = upper, tol = 1e-12)$root
  integrand <- function(s) expm1(s * M) / (s * (expm1(s * M) + rho))
  (V + ld / lambda_star) * exp(integrate(integrand, 0, lambda_star, rel.tol = 1e-10)$value)
}

## ---- half-widths based on Barber (2024): Proposition 4.4 --------------------
## Explicit Bernstein:
##   sqrt(2 (1+eps'')(1+eps') V log(3/alpha) / n) + C (b-a) log(3/alpha) / n,
##   C = (1+eps')/3 * n(n-1)/(n0 n1) + sqrt(8 (1+eps'')(1+eps') c(n0,n1))
hw_bernstein_barber <- function(n0, n1) {
  n  <- n0 + n1
  e1 <- eps_1(n)
  e2 <- eps_2(n0, n1)
  l3 <- log(3 / alpha)
  C  <- (1 + e1) / 3 * n * (n - 1) / (n0 * n1) + sqrt(8 * (1 + e2) * (1 + e1) * c_const(n0, n1))
  sqrt(2 * (1 + e2) * (1 + e1) * V_hat * l3 / n) + C * (b - a) * l3 / n
}

## Implicit Bennett, V^{up} = V^{up}_{alpha/3}:
##   (1+eps'') n0 n1 V^{up} / (n (n-1) (b-a)) *
##     h2^{-1}( (1+eps') n (n-1)^2 (b-a)^2 log(3/alpha) / ((1+eps'') n0^2 n1^2 V^{up}) )
hw_bennett_barber <- function(n0, n1) {
  n  <- n0 + n1
  e1 <- eps_1(n)
  e2 <- eps_2(n0, n1)
  l3 <- log(3 / alpha)
  Vp <- V_up(V_hat, n0, n1, alpha / 3)
  (1 + e2) * n0 * n1 * Vp / (n * (n - 1) * (b - a)) *
    h2_inv((1 + e1) * n * (n - 1)^2 * (b - a)^2 * l3 / ((1 + e2) * n0^2 * n1^2 * Vp))
}

## ---- half-widths based on Bardenet & Maillard (2015): Proposition C.3 -------
## Explicit Bernstein:
##   sqrt(2 (1+eps''') V log(4/alpha) / n) + C (b-a) log(4/alpha) / n,
##   C = sqrt(8 (1+eps''') c(n0,n1)) + n(n-1)/(n0 n1) * (4/3 + sqrt(n1 (n1-1) / (n (n0+1))))
hw_bernstein_bm <- function(n0, n1) {
  n  <- n0 + n1
  e3 <- eps_3(n0, n1)
  l4 <- log(4 / alpha)
  C  <- sqrt(8 * (1 + e3) * c_const(n0, n1)) +
    n * (n - 1) / (n0 * n1) * (4 / 3 + sqrt(n1 * (n1 - 1) / (n * (n0 + 1))))
  sqrt(2 * (1 + e3) * V_hat * l4 / n) + C * (b - a) * l4 / n
}

## Bennett (corrected), V^{up} = V^{up}_{alpha/4}:
##   n0 Vt / (2 (n-1) (b-a)) * h2^{-1}( 4 (n-1)^2 (b-a)^2 log(4/alpha) / (n0^2 n1 Vt) ),
##   Vt = (1+eps''') (n1/n) V^{up} + sqrt(V^{up}) sqrt((n-1)^3 (n1-1) n1 / (n0^3 n^3)) (b-a) sqrt(2 log(4/alpha))
hw_bennett_bm <- function(n0, n1) {
  n  <- n0 + n1
  e3 <- eps_3(n0, n1)
  l4 <- log(4 / alpha)
  Vp <- V_up(V_hat, n0, n1, alpha / 4)
  Vt <- (1 + e3) * n1 / n * Vp +
    sqrt(Vp) * sqrt((n - 1)^3 * (n1 - 1) * n1 / (n0^3 * n^3)) * (b - a) * sqrt(2 * l4)
  n0 * Vt / (2 * (n - 1) * (b - a)) *
    h2_inv(4 * (n - 1)^2 * (b - a)^2 * l4 / (n0^2 * n1 * Vt))
}

## Wald:  qnorm(1 - alpha/2) sqrt(V / n)
hw_wald <- function(n0, n1) qnorm(1 - alpha / 2) * sqrt(V_hat / (n0 + n1))

## ---- data frame -------------------------------------------------------------
n1_grid <- round(prob * n_grid)
stopifnot(abs(n1_grid - prob * n_grid) < 1e-8, n1_grid >= 2, n_grid - n1_grid >= n1_grid)

half_width <- list("Empirical Bernstein b.o. B & M"  = hw_bernstein_bm,
                   "Empirical Bennett b.o. B & M"    = hw_bennett_bm,
                   "Empirical Bernstein b.o. Barber" = hw_bernstein_barber,
                   "Empirical Bennett b.o. Barber"   = hw_bennett_barber,
                   "Wald"                            = hw_wald)

df <- do.call(rbind, lapply(names(half_width), function(m) {
  data.frame(n = n_grid, method = m,
             length = 2 * mapply(half_width[[m]], n_grid - n1_grid, n1_grid))
}))
df$method <- factor(df$method, levels = names(half_width))

## ---- plot -------------------------------------------------------------------
cols <- c("Empirical Bernstein b.o. B & M" = "#009E73", "Empirical Bennett b.o. B & M" = "#0072B2",
          "Empirical Bernstein b.o. Barber" = "#D55E00", "Empirical Bennett b.o. Barber" = "#CC79A7",
          "Wald" = "#999999")
ltys <- c("Empirical Bernstein b.o. B & M" = "dotdash", "Empirical Bennett b.o. B & M" = "dashed",
          "Empirical Bernstein b.o. Barber" = "longdash", "Empirical Bennett b.o. Barber" = "solid",
          "Wald" = "dotted")

p <- ggplot(df, aes(x = n, y = length, colour = method, linetype = method)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = cols) +
  scale_linetype_manual(values = ltys) +
  coord_cartesian(ylim = c(0, 0.6)) +
  labs(x = expression(italic(n)), y = "Length", colour = NULL, linetype = NULL) +
  theme_bw(base_size = 14) +
  theme(legend.key.width = unit(1.3, "cm"))

print(p)
ggsave("figures/fig6-cre-bernstein-comp.pdf", p, width = 9.5, height = 4.5)
