# Figure in README.md. Run from the package root with cppo and ggplot2 installed.
library(cppo)
library(ggplot2)

set.seed(1)
d <- diabetes_trial
d$jit <- as.numeric(d$arm) + runif(nrow(d), -0.28, 0.28)
views <- c("What was measured", "What logistic regression sees")
both <- rbind(
  data.frame(d[c("arm", "jit")], x = d$hba1c, view = views[1]),
  data.frame(d[c("arm", "jit")],
    x = ifelse(d$hba1c <= 7, 6.4, 8.6) + runif(nrow(d), -0.12, 0.12), view = views[2])
)
both$view <- factor(both$view, views)
labels <- data.frame(
  view = factor(views, views)[c(1, 2, 2)], x = c(7.08, 6.4, 8.6), jit = 2.62,
  label = c("target: 7.0 or lower", "responder", "non-responder"), hjust = c(0, 0.5, 0.5)
)

p <- ggplot(both, aes(x, jit)) +
  geom_vline(xintercept = 7, linetype = 2, color = "#555555") +
  geom_point(aes(color = arm), alpha = 0.55, size = 1.5) +
  geom_text(data = labels, aes(label = label, hjust = hjust), size = 3.4, color = "#444444") +
  facet_wrap(~view, ncol = 1) +
  scale_color_manual(values = c(control = "#f47230", drug = "#257de0"), guide = "none") +
  scale_y_continuous(breaks = 1:2, labels = c("control", "drug"), limits = c(0.6, 2.8)) +
  labs(x = "HbA1c at 24 weeks (%)", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#ececec", linewidth = 0.4),
    strip.text = element_text(hjust = 0, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  )

dir.create("man/figures", showWarnings = FALSE)
ggsave("man/figures/README-measured.png", p, width = 7, height = 3.9, dpi = 150)
