#!/usr/bin/env Rscript

# Model 1 - Effect of spaceflight beyond normal ageing
# Does the rate of change of normalised ventricular volume with age differ
# between cosmonauts and controls?
#   volume.normTIV ~ age_at_scan * group + (1 | subject)
# Uses pre-flight and follow-up scans of cosmonauts and all scans of controls.
# Outputs: Table with F-tests, Table with estimates, Figure 1.
#
# Usage, from the repository root:
#   Rscript R_scripts/01_ageing_lmm.R 
#
# Diana Giraldo, May 2025. 
# Last update: December 2026

suppressPackageStartupMessages({
  library("dplyr")
  library("ggplot2")
  library("lme4")
  library("lmerTest")
  library("performance")
  library("effectsize")
  library("ggeffects")
})

################################################################################
# Settings
if (!file.exists(file.path("R_scripts", "functions", "data_functions.R"))) {
  stop("Run this script from the repository root directory.")
}
DATA_DIR <- file.path("data")

source(file.path("R_scripts", "functions", "data_functions.R"))
source(file.path("R_scripts", "functions", "estimate_functions.R"))
source(file.path("R_scripts", "functions", "plot_functions.R"))

# Remove scans acquired shortly after landing
RM_POST <- TRUE

# Response variable: TIV-normalised volume (%TIV)
yvar <- "volume.normTIV"
# Main variable of interest: age at scan (minus minimum age in the sample)
timevar <- "age_at_scan_dm"

RES_DIR <- file.path("results")
FIG_DIR <- file.path("figures")

################################################################################
# Get data
vol_df <- get_vol_df(include_bp = TRUE)
DP <- read_volumes(DATA_DIR)

if (RM_POST) {
  post_ses <- read_timepoints(DATA_DIR) %>%
    filter(timecode == "post") %>%
    distinct(subject, session)
  DP <- anti_join(DP, post_ses, by = c("subject", "session"))
}

DP <- DP %>%
  prepare_volumes(vol_df) %>%
  mutate(group = factor(group, levels = c("Cosmonauts", "Controls")))

min_age <- min(DP$age_at_scan)
DP$age_at_scan_dm <- DP$age_at_scan - min_age

################################################################################
# LMM
fmla_str <- sprintf("%s ~ %s*group %s+ (1|subject)",
                    yvar, timevar,
                    ifelse(yvar == "volume", "+ tiv ", ""))

df_fit <- data.frame()
fit_stats <- data.frame()
RES_F <- data.frame()
ESTCI <- data.frame()
PRED <- data.frame()

for (sel_feat in vol_df$fname) {

  tmp_df_fit <- filter(DP, fname == sel_feat)

  # Fit model
  mod <- lmer(as.formula(fmla_str), data = tmp_df_fit)

  # Fit stats
  fit_stats <- rbind(fit_stats,
                     bind_cols(data.frame(fname = sel_feat, model = fmla_str),
                               model_performance(mod)))
  # Fitted data
  tmp_df_fit$fitted <- fitted(mod)
  df_fit <- rbind(df_fit, tmp_df_fit)

  # Predictions with CI
  tmp_pred <- ggpredict(mod, terms = c(sprintf("%s [all]", timevar), "group")) %>%
    as.data.frame() %>%
    mutate(term = timevar,
           fname = sel_feat) %>%
    select(fname, term, group, everything())
  PRED <- rbind(PRED, tmp_pred)

  # F-tests (Satterthwaite df) and partial eta squared
  test1 <- anova(mod)
  Ftest <- as.data.frame(test1) %>%
    mutate(partial_eta2 = eta_squared(test1)$Eta2_partial,
           term = rownames(.),
           fname = sel_feat) %>%
    select(fname, term, everything()) %>%
    rename(p_val = `Pr(>F)`)
  rownames(Ftest) <- NULL
  RES_F <- rbind(RES_F, Ftest)

  # Age slope per group, with 95% CI
  ESTIM <- get_group_estimates(mod, timevar) %>%
    mutate(fname = sel_feat) %>%
    select(fname, everything())
  ESTCI <- rbind(ESTCI, ESTIM)
}

add_labels <- function(df) {
  mutate(df, flabel = factor(fname, levels = vol_df$fname, labels = vol_df$flabel))
}
RES_F <- add_labels(RES_F)
ESTCI <- add_labels(ESTCI)
PRED  <- add_labels(PRED)

write.csv(RES_F, file.path(RES_DIR, "model1_ageing_Ftests.csv"), row.names = FALSE)
write.csv(ESTCI, file.path(RES_DIR, "model1_ageing_slopes.csv"), row.names = FALSE)
#write.csv(fit_stats, file.path(RES_DIR, "model1_ageing_fit_stats.csv"), row.names = FALSE)

# Summary for all ventricles
RES_F %>%
  filter(fname == "All.Vent") %>%
  mutate(df = paste(NumDF, round(DenDF, 1), sep = ", "),
         F_value = round(`F value`, 2),
         p_value = signif(p_val, 3),
         eta2 = round(partial_eta2, 2)) %>%
  select(term, df, F_value, p_value, eta2) %>%
  print()

ESTCI %>%
  filter(fname == "All.Vent") %>%
  mutate(across(c(trend, trend_lower, trend_upper), ~ round(.x, 4))) %>%
  select(group, trend, trend_lower, trend_upper) %>%
  print()

################################################################################
# Figure 1: data with model predictions
# x-axis tick labels show approximate ages (nearest 5 years, +/- 5)
age_rng <- range(df_fit$age_at_scan)
xbr <- round(seq(age_rng[1], age_rng[2], 5) / 5) * 5
xlb <- paste(xbr, "5", sep = " \u00B1 ")
x_breaks <- seq(0, diff(age_rng), 5)

ps <- plot_spaghetti(df_fit, yvar, timevar) +
  geom_ribbon(data = PRED,
              aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.25, inherit.aes = FALSE) +
  geom_line(data = PRED,
            aes(x = x, y = predicted, color = group),
            linewidth = 0.6) +
  labs(colour = "Group:", fill = "Group:") +
  scale_x_continuous(breaks = x_breaks, labels = xlb) +
  scale_color_manual(values = c("#A855B5", "#159098")) +
  scale_fill_manual(values = c("#A855B5", "#159098")) +
  theme(legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_01_ageing.png"), ps,
       width = 18, height = 20, units = "cm")

cat(sprintf("Results in %s/model1_ageing_, figure in %s/Figure_01_ageing.png\n", RES_DIR, FIG_DIR))
