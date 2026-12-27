# Three-year survival in the simulated lung cancer cohorts
# Requires intFRT with the adaptive argument in ec_borrow(), MatchIt,
# ggplot2 and cowplot. Only the figure needs cowplot.
# install.packages(c("MatchIt", "cowplot"))

library(intFRT)
data("lungcancer", package = "intFRT")
data("lungcancer_truth", package = "intFRT")

# Keep the whole trial and only untreated external participants.
d <- subset(lungcancer, cohort == "C9633" | (cohort == "EHR" & treat == 0),
            select = c(patid, cohort, treat, sex, age, race, hist, tsize))
d$trial <- as.integer(d$cohort == "C9633")
rct <- subset(d, trial == 1)
d <- subset(d, age >= min(rct$age) & age <= max(rct$age) &
               tsize >= min(rct$tsize) & tsize <= max(rct$tsize))

# Match each trial participant to one EC of the same histology.
m <- MatchIt::matchit(
  trial ~ sex + age + race + hist + tsize, data = d,
  method = "nearest", distance = "glm", exact = ~ hist, replace = FALSE
)
matched <- d[m$weights > 0, ]

# Use the simulated survival time under the treatment actually received.
i <- match(matched$patid, lungcancer_truth$patid)
stopifnot(!anyNA(i), !anyDuplicated(lungcancer_truth$patid))
years <- with(lungcancer_truth, ifelse(matched$treat == 1, T1[i], T0[i]))
matched$alive3 <- as.integer(years > 3)
rct <- subset(matched, trial == 1)
ec <- subset(matched, trial == 0)

models <- list(
  outcome = alive3 ~ (sex + age + race + hist + tsize) * treat,
  ps = treat ~ 1,
  ss = ~ sex + age + race + hist + tsize,
  cf = ~ sex + age + race + hist + tsize
)
binary <- dataInput(rct, ec, models = models)
fit_bin <- ec_borrow(
  binary[[1]], binary[[2]], outcome.type = "bin",
  method = "CfAIPW", adaptive = TRUE, gamma.grid = (0:10) / 10,
  n.fisher = 10L, seed = 1234, fisher.seed = 2026
)
print(fit_bin)
fit_bin$gamma.select
length(fit_bin$id.sel)
fit_bin$frt

# Extra diagnostic for the README. Both panels use the same sampling score.
library(ggplot2)
sampling <- glm(trial ~ sex + age + race + hist + tsize,
                family = binomial(), data = matched)
stopifnot(identical(matched$patid, c(rct$patid, ec$patid)))
selected <- seq_len(nrow(ec)) %in% fit_bin$id.sel
cutoff <- fit_bin$gamma.select
stopifnot(all(selected == (fit_bin$p.ec > cutoff)))

cols <- c("Trial control" = "#36465A", "Selected EC" = "#007F96",
          "Unselected EC" = "#D7663D")
groups <- c(rep("Trial control", nrow(rct)),
            ifelse(selected, "Selected EC", "Unselected EC"))
points <- data.frame(score = unname(fitted(sampling)), alive = matched$alive3,
                     group = factor(groups, levels = names(cols)),
                     p = c(rep(NA_real_, nrow(rct)), fit_bin$p.ec))
points <- points[matched$treat == 0, ]
points <- points[order(points$group == "Selected EC"), ]

# Separate the groups vertically for display only.
offset <- c("Trial control" = .15, "Selected EC" = 0, "Unselected EC" = -.15)
points$display <- points$alive + offset[as.character(points$group)]
xlim <- range(points$score)
xlim <- xlim + c(-1, 1) * diff(xlim) * .045
base <- ggplot(points, aes(x = score)) +
  scale_x_continuous(limits = xlim, expand = c(0, 0), breaks = seq(0, 1, .05)) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = c("Trial control" = 16, "Selected EC" = 17,
                                 "Unselected EC" = 1)) +
  labs(colour = NULL, shape = NULL, x = "Sampling score") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E4E9ED", linewidth = .35),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 4, 0),
        plot.title = element_text(face = "bold", size = 16, colour = "#203550"),
        plot.title.position = "plot", axis.text = element_text(colour = "#36465A"),
        plot.margin = margin(8, 15, 4, 10))

upper <- base +
  geom_point(aes(y = display, colour = group, shape = group), alpha = .76,
             size = 1.9, stroke = .65,
             position = position_jitter(width = 0, height = .033, seed = 731)) +
  scale_y_continuous(breaks = c(0, 1), labels = c("Died by\n3 years", "Alive at\n3 years"),
                     limits = c(-.24, 1.24)) +
  labs(title = "Three-year survival", y = NULL) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())

lower <- base +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = cutoff, ymax = 1.04,
           fill = "#E7F5F5") +
  geom_hline(yintercept = cutoff, colour = "#34445A", linetype = "dashed", linewidth = .6) +
  geom_point(data = subset(points, !is.na(p)), aes(y = p, colour = group, shape = group),
             alpha = .85, size = 2.2, stroke = .65) +
  annotate("label", x = xlim[1] + .003, y = cutoff, hjust = 0,
           label = sprintf("Threshold %.1f", cutoff), size = 3.6,
           colour = "#203550", fill = "white", linewidth = 0) +
  scale_y_continuous(limits = c(-.04, 1.04), breaks = seq(0, 1, .25), expand = c(0, 0)) +
  labs(y = "Conformal p-value", title = sprintf("%d of %d external controls selected",
                                              sum(selected), length(selected))) +
  theme(legend.position = "none", plot.title = element_text(size = 13))

figure <- cowplot::plot_grid(upper, lower, ncol = 1, align = "v", axis = "lr",
                             rel_heights = c(.82, 1))
print(figure)
# To save a copy, uncomment the following line.
# ggsave("lungcancer-csb.png", figure, width = 9, height = 6.3, dpi = 180, bg = "white")
