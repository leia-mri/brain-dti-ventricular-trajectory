# Plotting helpers

suppressPackageStartupMessages(library("ggplot2"))

# Individual trajectories against a continuous time variable, one panel per ROI
plot_spaghetti <- function(df, yvar, timevar) {
  ggplot(df, aes(x = .data[[timevar]], y = .data[[yvar]])) +
    facet_wrap(. ~ flabel, scales = "free_y", ncol = 2, as.table = FALSE) +
    geom_line(aes(group = subject, colour = group), linewidth = 0.25, alpha = 0.6) +
    geom_point(aes(colour = group), size = 0.4, alpha = 0.6) +
    theme_bw() +
    labs(x = "Age at scan (years)",
         y = ifelse(yvar == "volume.normTIV", "Volume/TIV (%)", "Volume (mL)")) +
    theme(strip.background = element_rect(fill = "transparent", color = NA),
          strip.text = element_text(size = 10))
}

# Individual values per mission time point, one line per subject and mission
plot_lines <- function(df, yvar, tpvar) {
  df$cycle <- interaction(df$subject, df$prior_missions, drop = TRUE)
  ggplot(df, aes(x = .data[[tpvar]], y = .data[[yvar]])) +
    facet_wrap(. ~ flabel, scales = "free_y", ncol = 2, as.table = FALSE) +
    geom_line(aes(group = cycle, colour = subject), linewidth = 0.25) +
    geom_point(aes(colour = subject), size = 0.4, alpha = 0.6) +
    theme_bw() +
    labs(x = "Time point",
         y = ifelse(yvar == "volume", "Volume (mL)", "Volume/TIV (%)")) +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "transparent", color = NA),
          strip.text = element_text(size = 10))
}
