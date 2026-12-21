###############################################################################
##  Figure 5
##  Completely randomized experiment: the two Hoeffding-type intervals of
##  Proposition 4.1 as a function of pi = n1 / n.
##
##  Curves
##    Hoeffding-Serfling   Proposition 4.1 in its new form, based on Serfling's
##                         inequality (Bardenet & Maillard, 2015, Cor. 2.5)
##    Barber-Hoeffding     the earlier construction, based on Barber's (2024)
##                         Hoeffding inequality for exchangeable random variables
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
## Hoeffding-Serfling:
##   (b-a) sqrt( (1 + 1/max{n0, n1}) log(2/alpha) / (2 n pi (1-pi)) )
hw_serfling <- function(n1) {
  n0 <- n - n1
  (b - a) * sqrt((1 + 1 / max(n0, n1)) * log(2 / alpha) / (2 * n * (n1 / n) * (n0 / n)))
}

## Barber-Hoeffding:
##   (b-a)/2 * 1/(pi (1-pi)) * sqrt( (1 + eps'_n) log(2/alpha) / (2n) ),
##   eps'_n = (eps_n - 1/n) / (1 - eps_n),   eps_n = (1/n) sum_{j<=n} 1/j
hw_barber <- function(n1) {
  eps_n <- sum(1 / seq_len(n)) / n
  eps_1 <- (eps_n - 1 / n) / (1 - eps_n)
  (b - a) / 2 / ((n1 / n) * (1 - n1 / n)) * sqrt((1 + eps_1) * log(2 / alpha) / (2 * n))
}

## ---- data frame -------------------------------------------------------------
df <- rbind(
  data.frame(prob = n1_grid / n, method = "Hoeffding-Serfling",
             length = 2 * sapply(n1_grid, hw_serfling)),
  data.frame(prob = n1_grid / n, method = "Barber-Hoeffding",
             length = 2 * sapply(n1_grid, hw_barber)))
df$method <- factor(df$method, levels = c("Hoeffding-Serfling", "Barber-Hoeffding"))

## ---- plot -------------------------------------------------------------------
cols <- c("Hoeffding-Serfling" = "#D55E00", "Barber-Hoeffding" = "#0072B2")
ltys <- c("Hoeffding-Serfling" = "solid", "Barber-Hoeffding" = "dashed")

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
ggsave("figures/fig5-cre-hoeffding-comp.pdf", p, width = 9.5, height = 4.5)
