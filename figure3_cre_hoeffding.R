###############################################################################
##  Figure 3  (fig:cre-hoeffding)
##  Completely randomized experiment: length of Hoeffding-type confidence
##  intervals as a function of pi = n1 / n.
##
##  Curves
##    Hoeffding-Serfling          Proposition 4.1 in its new form, based on
##                                Serfling's inequality (Bardenet & Maillard,
##                                2015, Cor. 2.5)
##    Sandoval et al.             Proposition 4.2 (Sandoval et al., 2026, Thm 3.1);
##                                valid for pi = 1/K only, drawn for all pi
##    Li & Ding (binary outcomes) exact interval of Li & Ding (2016) obtained by
##                                inverting randomization tests
##
##  The script builds the data frame `df` (prob, method, length) and the plot `p`.
##  Requires ggplot2 (>= 3.4.0).
###############################################################################
library(ggplot2)

## ---- settings ---------------------------------------------------------------
alpha   <- 0.05                        # 1 - confidence level
a       <- 0                           # potential outcomes lie in [a, b]
b       <- 1
n       <- 500                         # sample size
n1_grid <- 10:250                      # numbers of treated units (pi = n1 / n from 0.02 to 0.5)

## ---- half-widths ------------------------------------------------------------
## Hoeffding-Serfling (new Proposition 4.1).  With x_i = Y_i(1) + (n1/n0) Y_i(0),
##   tau_hat - tau = (mean of x over the n1 treated units) - (mean of x over all n units),
## a sample mean without replacement from a population of range (b-a) n/n0.  Serfling's inequality gives
##   (b-a) (n/n0) sqrt( rho log(2/alpha) / (2 n1) ),
##   rho = 1 - (n1 - 1)/n  if n1 <= n/2,   rho = (1 - n1/n) (1 + 1/n1)  if n1 > n/2,
## which equals
##   (b-a) sqrt( (1 + 1/max{n0, n1}) log(2/alpha) / (2 n pi (1-pi)) ).
hw_serfling <- function(n1) {
  n0 <- n - n1
  (b - a) * sqrt((1 + 1 / max(n0, n1)) * log(2 / alpha) / (2 * n * (n1 / n) * (n0 / n)))
}

## Sandoval et al. (Proposition 4.2):  (b-a) / sqrt(pi) * sqrt(2 log(2/alpha) / n)
hw_sandoval <- function(n1) {
  (b - a) / sqrt(n1 / n) * sqrt(2 * log(2 / alpha) / n)
}

## ---- exact interval of Li & Ding (2016) for binary outcomes ------------------
## Setting: n = 500, alpha = 0.05, outcomes in {0, 1}.  Observed data: Y = 1 for half of the treated
## and half of the control units, i.e. (n11, n10, n01, n00) = (n1/2, n1/2, n0/2, n0/2), so tau_hat = 0.
## The confidence set consists of all tau(N) = (N10 - N01)/n such that some potential-outcome table
## N = (N11, N10, N01, N00) compatible with the data is not rejected by the randomization test with
## statistic |tau_hat - tau(N)| at level alpha; the interval is [min, max] of this set.  By symmetry
## it equals [-U/n, U/n].  The values of U below are exact: every compatible table was tested, and all
## p-values were computed from the exact randomization distribution (no Monte Carlo).  They can be
## reproduced with the program exact_ci.c:
##   ./exact_ci cre 500 n1 n1/2 n1/2 n0/2 n0/2 0.05 1   (n0 = 500 - n1).
li_ding <- data.frame(
  n1 = seq(10, 250, by = 10),
  U  = c(137, 103,  87,  78,  71,  65,  61,  58,  55,  53,  51,  49,  48,
           47,  46,  45,  44,  44,  43,  42,  42,  42,  42,  42,  42))
stopifnot(n == 500, alpha == 0.05, a == 0, b == 1)   # the stored values are for this setting only

## ---- data frame -------------------------------------------------------------
df <- rbind(
  data.frame(prob = n1_grid / n, method = "Hoeffding-Serfling",
             length = 2 * sapply(n1_grid, hw_serfling)),
  data.frame(prob = n1_grid / n, method = "Sandoval et al.",
             length = 2 * sapply(n1_grid, hw_sandoval)),
  data.frame(prob = li_ding$n1 / n, method = "Li & Ding (binary outcomes)",
             length = 2 * li_ding$U / n))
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
