###############################################################################
# Supplementary figure: illustrative VE(t) shapes of the candidate functions
#
# Purpose (Reviewer 2, Minor Comment 2): show a reader unfamiliar with the
# parameterisation what each functional form looks like as a VE(t) trajectory.
#
# Model.  The time-varying log-hazard ratio for vaccine vs. control is taken to
# be linear in a time transform f(t):
#
#         logHR(t) = b0 + b1 * f(t)        ->   VE(t) = 1 - exp(logHR(t))
#
# with f(t) in { t, sqrt(t), log(t), 1/t } (the four "linear-in-parameter"
# forms).  The four-parameter monotonic function is
#
#         g(t) = a * exp(-b * t^c) + d     ->   VE(t) = 1 - exp(g(t)).
#
# To make the comparison about SHAPE only, the four linear-in-parameter curves
# are anchored to pass through a common start VE (at t_min) and a common end VE
# (at t_max); the 4-par curve is given matching VE at t = 0 and t -> Inf.
###############################################################################

library(ggplot2)
library(dplyr)

# ---- illustrative settings (tune these freely) ------------------------------
t_min    <- 0.5     # first month shown (log(t) and 1/t are undefined at t = 0)
t_max    <- 18      # end of the pre-booster window
VE_start <- 0.85    # common VE at t_min for the linear forms
VE_end   <- 0.25    # common VE at t_max for the linear forms

# 4-par illustrative shape: plateau -> decline -> plateau
b4 <- 0.0022        # controls WHEN the decline happens (smaller = later)
c4 <- 3             # > 1 gives a genuine initial plateau (inverse-sigmoid)

# -----------------------------------------------------------------------------
L_start <- log(1 - VE_start)        # logHR at t_min
L_end   <- log(1 - VE_end)          # logHR at t_max
t_grid  <- seq(t_min, t_max, length.out = 500)

# transform functions for the four linear-in-parameter forms
trans <- list(t    = function(t) t,
              sqrt = function(t) sqrt(t),
              log  = function(t) log(t),
              inv  = function(t) 1 / t)

# solve (b0, b1) so each linear form hits (t_min, VE_start) and (t_max, VE_end)
linear_curve <- function(f) {
  b1 <- (L_end - L_start) / (f(t_max) - f(t_min))
  b0 <- L_start - b1 * f(t_min)
  1 - exp(b0 + b1 * f(t_grid))
}

df_lin <- bind_rows(lapply(names(trans), function(nm)
  data.frame(t = t_grid, VE = linear_curve(trans[[nm]]), form = nm)))

# 4-par: a + d sets VE(0); d sets the long-run VE
a4 <- L_start - L_end               # -> VE(0) = VE_start
d4 <- L_end                         # -> VE(Inf) = VE_end
df_4par <- data.frame(t   = t_grid,
                      VE  = 1 - exp(a4 * exp(-b4 * t_grid^c4) + d4),
                      form = "4par")

# ---- assemble + style -------------------------------------------------------
df <- bind_rows(df_lin, df_4par)
df$form <- factor(df$form, levels = c("t", "sqrt", "log", "inv", "4par"))

labs <- c(t = "t", sqrt = expression(sqrt(t)), log = "log(t)", inv = "1/t",
          "4par" = "4-parameter")
cols <- c(t = "#1B9E77", sqrt = "#D95F02", log = "#7570B3",
          inv = "#E7298A", "4par" = "black")
ltys <- c(t = "solid", sqrt = "longdash", log = "twodash",
          inv = "dashed", "4par" = "solid")
lwds <- c(t = 0.8, sqrt = 0.8, log = 0.8, inv = 0.8, "4par" = 1.3)

p <- ggplot(df, aes(t, VE, color = form, linetype = form, linewidth = form)) +
  geom_line() +
  scale_color_manual(values = cols, labels = labs, name = NULL) +
  scale_linetype_manual(values = ltys, labels = labs, name = NULL) +
  scale_linewidth_manual(values = lwds, guide = "none") +
  scale_x_continuous("Month since dose 3", breaks = seq(0, 18, 3),
                     limits = c(0, t_max), expand = c(0.01, 0)) +
  scale_y_continuous("Vaccine efficacy VE(t)", breaks = seq(0, 1, 0.2),
                     limits = c(0, 1), expand = c(0.01, 0)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.line        = element_line(color = "black", linewidth = 0.4),
        legend.position  = "bottom") +
  guides(color    = guide_legend(nrow = 1),
         linetype = guide_legend(nrow = 1))

ggsave("FigS_FunctionalShapes.pdf", p, width = 7, height = 5)
ggsave("FigS_FunctionalShapes.png", p, width = 7, height = 5, dpi = 300)
print(p)
