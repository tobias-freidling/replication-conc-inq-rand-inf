###############################################################################
##  Figure 2
##  Bernoulli trial: length of confidence intervals as a function of n.
##
##  Curves (all centred at the midpoint-differenced estimator, pi_1 = ... = pi_n = pi)
##    Hoeffding                    Proposition 3.5
##    Empirical Bernstein          Proposition 3.7, first interval (Maurer & Pontil)
##    Self-normalized (explicit)   Proposition 3.7, third interval
##    Self-normalized (implicit)   Proposition 3.7, second interval, cdf F of eq. (2)
##    Wald                         asymptotic benchmark
##
##  The script builds the data frame `df` (n, method, length) and the plot `p`.
##  Requires ggplot2 (>= 3.4.0).
###############################################################################
library(ggplot2)

## ---- settings ---------------------------------------------------------------
alpha  <- 0.05                         # 1 - confidence level
a      <- 0                            # potential outcomes lie in [a, b]
b      <- 1
prob   <- 1 / 2                        # treatment probability pi
V_hat  <- (5 * 5 / ((5 + 5)^2 * (5 + 5 + 1))) / (prob * (1 - prob))
                                       # sigma^2_{5,5} / (pi (1 - pi)) = 1/11
eta    <- 4                            # ratio of the geometric grid (Section 3.1)
n_grid <- 10:1000                      # sample sizes on the x-axis

## ---- constants and helpers --------------------------------------------------
pi_min  <- min(prob, 1 - prob)
L       <- (b - a) / pi_min                               # length of the support of the summands
eps_n   <- function(n) sum(1 / seq_len(n)) / n            # epsilon_n = (1/n) sum_{j<=n} 1/j
psi     <- function(lambda) -log1p(-lambda) - lambda      # psi(lambda) = -log(1 - lambda) - lambda
c_eta   <- (eta^(1 / 4) + eta^(-1 / 4)) / 2

## Geometric grid of Section 3.1 with delta = alpha:
##   v_j      = eta^(1-j) n L^2 / (4 (n-1)),   j = 1, ..., J,
##   J        = max{1, 1 + ceiling(log_eta(n / (2 log(2/alpha))))},
##   lambda_j = (1 + sqrt((1 + eps_{n-1}) (n-1) v_j / (2 L^2 log(2J/alpha))))^(-1),
##   weights  = 1/J.
mixture_grid <- function(n) {
  J <- max(1, 1 + ceiling(log(n / (2 * log(2 / alpha)), base = eta)))
  v <- eta^(1 - seq_len(J)) * n * L^2 / (4 * (n - 1))
  lambda <- 1 / (1 + sqrt((1 + eps_n(n - 1)) * (n - 1) * v / (2 * L^2 * log(2 * J / alpha))))
  list(J = J, v = v, lambda = lambda)
}

## ---- half-widths ------------------------------------------------------------
## Hoeffding:  (b-a)/2 * 1/(pi (1-pi)) * sqrt(log(2/alpha) / (2n))
hw_hoeffding <- function(n) {
  (b - a) / 2 / (prob * (1 - prob)) * sqrt(log(2 / alpha) / (2 * n))
}

## Empirical Bernstein:  sqrt(2 V log(3/alpha) / n) + (b-a)/pi_min * 7 log(3/alpha) / (3 (n-1))
hw_bernstein <- function(n) {
  sqrt(2 * V_hat * log(3 / alpha) / n) + L * 7 * log(3 / alpha) / (3 * (n - 1))
}

## Self-normalized, explicit:
##   c_eta sqrt(2 (1 + eps_{n-1}) max{V, v_J} log(2J/alpha) / (n-1)) + (b-a)/pi_min * log(2J/alpha) / (n-1)
hw_sn_explicit <- function(n) {
  g  <- mixture_grid(n)
  lJ <- log(2 * g$J / alpha)
  c_eta * sqrt(2 * (1 + eps_n(n - 1)) * max(V_hat, g$v[g$J]) * lJ / (n - 1)) + L * lJ / (n - 1)
}

## Self-normalized, implicit:
##   (b-a) / (pi_min (n-1)) * m_F^{-1}(2/alpha; q),   q = (1 + eps_{n-1}) (n-1) pi_min^2 V / (b-a)^2,
##   m_F(s, q) = (1/J) sum_j exp(lambda_j s - psi(lambda_j) q).
hw_sn_implicit <- function(n) {
  g <- mixture_grid(n)
  q <- (1 + eps_n(n - 1)) * (n - 1) * V_hat / L^2
  log_mF <- function(s) {                       # log m_F(s, q), computed without overflow
    e <- g$lambda * s - psi(g$lambda) * q - log(g$J)
    max(e) + log(sum(exp(e - max(e))))
  }
  ## m_F(0, q) <= 1 < 2/alpha, and m_F(s, q) >= 2/alpha at
  ## s = min_j (psi(lambda_j) q + log(2J/alpha)) / lambda_j
  upper <- min((psi(g$lambda) * q + log(2 * g$J / alpha)) / g$lambda) * (1 + 1e-8)
  s <- uniroot(function(s) log_mF(s) - log(2 / alpha), lower = 0, upper = upper, tol = 1e-12)$root
  L / (n - 1) * s
}

## Wald:  qnorm(1 - alpha/2) sqrt(V / n)
hw_wald <- function(n) qnorm(1 - alpha / 2) * sqrt(V_hat / n)

## ---- data frame -------------------------------------------------------------
half_width <- list("Hoeffding"                  = hw_hoeffding,
                   "Empirical Bernstein"        = hw_bernstein,
                   "Self-normalized (explicit)" = hw_sn_explicit,
                   "Self-normalized (implicit)" = hw_sn_implicit,
                   "Wald"                       = hw_wald)

df <- do.call(rbind, lapply(names(half_width), function(m) {
  data.frame(n = n_grid, method = m, length = 2 * sapply(n_grid, half_width[[m]]))
}))
df$method <- factor(df$method, levels = names(half_width))

## ---- plot -------------------------------------------------------------------
cols <- c("Hoeffding" = "#009E73", "Empirical Bernstein" = "#0072B2",
          "Self-normalized (explicit)" = "#D55E00", "Self-normalized (implicit)" = "#CC79A7",
          "Wald" = "#999999")
ltys <- c("Hoeffding" = "dotdash", "Empirical Bernstein" = "dashed",
          "Self-normalized (explicit)" = "longdash", "Self-normalized (implicit)" = "solid",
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
ggsave("figures/fig2-bern-bernstein.pdf", p, width = 9.5, height = 4.5)
