# Shared setup, sourced by the hidden first chunk of every vignette.
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 3.8,
  fig.retina = 2,
  out.width = "100%",
  dpi = 96
)
options(digits = 4, width = 84)

# Skip code gracefully when a suggested package is missing
has_pkgs <- requireNamespace("marginaleffects", quietly = TRUE) &&
  requireNamespace("ggplot2", quietly = TRUE)
has_bayes <- has_pkgs && requireNamespace("stanli", quietly = TRUE) && isTRUE(stanli::stanli_available())
knitr::opts_chunk$set(eval = has_pkgs)

arm_colors <- c(control = "#f47230", drug = "#257de0")

if (has_pkgs) {
  ggplot2::theme_set(
    ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(color = "#ececec", linewidth = 0.4),
        plot.title = ggplot2::element_text(size = 12, face = "bold"),
        plot.title.position = "plot",
        plot.subtitle = ggplot2::element_text(color = "#555555", size = 10.5),
        axis.title = ggplot2::element_text(color = "#444444", size = 10.5),
        strip.text = ggplot2::element_text(hjust = 0, face = "bold"),
        legend.position = "top",
        legend.justification = "left",
        legend.title = ggplot2::element_blank()
      )
  )
}

# One-line summary of a risk difference, in percentage points
pp <- function(x) sprintf("%.1f", 100 * x)

# Insert interactive illustrations from vignettes/widgets/ (use with results = "asis")
widget <- function(...) {
  for (name in c(...)) {
    html <- readLines(file.path("widgets", paste0(name, ".html")), encoding = "UTF-8")
    cat("\n```{=html}\n", paste(html, collapse = "\n"), "\n```\n\n", sep = "")
  }
}
