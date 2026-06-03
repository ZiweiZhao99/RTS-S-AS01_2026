###############################################################################
# Supplementary figure: episode count and incidence across analytical datasets
#
# Reviewer 2, Minor Comment 4 (companion figure).  Bars show the number of
# clinical malaria episodes (E) for every analytical dataset, ordered left to
# right by descending E.  Each dataset's incidence is overlaid as a point on a
# secondary axis, so the transmission-intensity ranking can be followed against
# the count ordering (the two are not the same).
###############################################################################

library(ggplot2)
library(dplyr)

t1 <- read.csv("Table1_DatasetCharacteristics.csv")

# map analysis labels to the manuscript "pooled" naming
disp <- c(Kenya = "Kenya pooled", Ghana = "Ghana pooled",
          Tanzania = "Tanzania pooled", "Low incidence" = "Low incidence pooled")
t1$name <- ifelse(t1$Center %in% names(disp), disp[t1$Center], t1$Center)

pooled <- c("Overall","Kenya pooled","Ghana pooled","Tanzania pooled","Low incidence pooled")
lowinc <- c("Ghana center 1","Malawi","Tanzania center 2","Gabon",
            "Tanzania center 1","Kenya center 1")

t1 <- t1 %>%
  arrange(desc(N_events)) %>%
  mutate(group = ifelse(name %in% pooled, "Pooled dataset", "Individual center"),
         lab   = ifelse(name %in% lowinc, paste0(name, " *"), name))
t1$lab <- factor(t1$lab, levels = t1$lab)              # lock the descending-E order

# scale factor to place incidence (right axis) onto the E (left axis) coordinate
SF <- max(t1$N_events) / max(t1$Incidence_1000py)

p <- ggplot(t1, aes(x = lab)) +
  geom_col(aes(y = N_events, fill = group), width = 0.72, color = "white") +
  geom_text(aes(y = N_events, label = format(N_events, big.mark = ",")),
            vjust = -0.6, size = 2.6, color = "grey25") +
  geom_line(aes(y = Incidence_1000py * SF, group = 1),
            color = "#E63946", linewidth = 0.5, alpha = 0.55) +
  geom_point(aes(y = Incidence_1000py * SF),
             color = "#E63946", fill = "#E63946", shape = 23,
             size = 1.5, stroke = 0.4) +
  geom_text(aes(y = Incidence_1000py * SF,
                label = format(round(Incidence_1000py), big.mark = ",")),
            vjust = -1.0, size = 2.1, color = "#C1121F") +
  scale_fill_manual(values = c("Individual center" = "#2A9D8F",
                               "Pooled dataset"    = "#9AA0A6"), name = NULL) +
  scale_y_continuous(
    name   = "Number of clinical malaria episodes (E)",
    expand = expansion(mult = c(0, 0.12)),
    sec.axis = sec_axis(~ . / SF, name = "Incidence (per 1,000 child-years)")) +
  labs(x = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor    = element_blank(),
        axis.text.x         = element_text(angle = 45, hjust = 1, size = 8.5),
        axis.title.y.right  = element_text(color = "#E63946"),
        axis.text.y.right   = element_text(color = "#E63946"),
        legend.position= c(0.86, 0.92))

ggsave("FigS_EpisodeIncidence.pdf", p, width = 11, height = 6)
print(p)
