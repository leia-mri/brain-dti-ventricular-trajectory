#!/usr/bin/env Rscript

# Model 3 - Long-term persistence of spaceflight effects
# Within cosmonauts, does normalised ventricular volume differ between
# pre-flight, short-term follow-up (~6 months after landing) and long-term
# follow-up (>1 year after landing, before any subsequent mission)?
#   volume.normTIV ~ timecode + prior_missions + (1 | subject)
# Post-hoc pairwise comparisons between time points use Tukey's correction.
#
# Outputs: Table with F-tests, Table with post-hoc tests, Figure 4
#
# Usage, from the repository root:
#   Rscript R/03_longFU_lmm.R 
#
# Diana Giraldo, May 2025. 
# Last update: December 2026

suppressPackageStartupMessages({
  library("dplyr")
  library("ggplot2")
  library("lme4")
  library("lmerTest")
  library("emmeans")
  library("performance")
  library("effectsize")
})

################################################################################
# Settings
if (!file.exists(file.path("R_scripts", "functions", "data_functions.R"))) {
  stop("Run this script from the repository root directory.")
}
DATA_DIR <- file.path("data")

source(file.path("R_scripts", "functions", "data_functions.R"))
source(file.path("R_scripts", "functions", "plot_functions.R"))

# Response variable: TIV-normalised volume (%TIV)
yvar <- "volume.normTIV"

TIMECODES <- c("pre", "short-term FU", "long-term FU")

RES_DIR <- file.path("results")
FIG_DIR <- file.path("figures")

################################################################################
# Get cosmonaut data: one row per scan x mission time point x ROI
vol_df <- get_vol_df(include_bp = TRUE)
TP <- read_timepoints(DATA_DIR) %>%
  filter(timecode != "post") %>%
  mutate(timecode = factor(timecode, levels = TIMECODES))

COS <- read_volumes(DATA_DIR) %>%
  filter(group == "Cosmonauts") %>%
  select(-n_prev_missions, -prev_days_iss) %>%
  inner_join(TP, by = c("subject", "session"), relationship = "many-to-many") %>%
  prepare_volumes(vol_df)

################################################################################
# LMM
fmla_str <- sprintf("%s ~ timecode + prior_missions %s+ (1|subject)",
                    yvar,
                    ifelse(yvar == "volume", "+ tiv ", ""))

df_fit <- data.frame()
fit_stats <- data.frame()
RES_F <- data.frame()
ESTCI <- data.frame()
RES_PH <- data.frame()

for (sel_feat in vol_df$fname) {

  tmp_df_fit <- filter(COS, fname == sel_feat)

  # Fit model
  mod <- lmer(as.formula(fmla_str), data = tmp_df_fit)

  # Fit stats
  fit_stats <- rbind(fit_stats,
                     bind_cols(data.frame(fname = sel_feat, model = fmla_str),
                               model_performance(mod)))

  # Fitted data; volume adjusted for prior missions, for plotting
  tmp_df_fit$fitted <- fitted(mod)
  tmp_df_fit$residual <- residuals(mod)
  tmp_df_fit$vol_resid <- tmp_df_fit[[yvar]] -
    fixef(mod)["prior_missions"] * (tmp_df_fit$prior_missions - mean(tmp_df_fit$prior_missions))
  df_fit <- rbind(df_fit, tmp_df_fit)

  # F-tests (Satterthwaite df) and partial eta squared
  test3 <- anova(mod)
  Ftest <- as.data.frame(test3) %>%
    mutate(partial_eta2 = eta_squared(test3)$Eta2_partial,
           term = rownames(.),
           fname = sel_feat) %>%
    select(fname, term, everything()) %>%
    rename(p_val = `Pr(>F)`)
  rownames(Ftest) <- NULL
  RES_F <- rbind(RES_F, Ftest)

  # Estimated marginal means per time point (at the mean of prior_missions)
  tmp_mm <- emmeans(mod, ~ timecode)
  ESTCI <- rbind(ESTCI,
                 as.data.frame(tmp_mm) %>%
                   mutate(fname = sel_feat) %>%
                   select(fname, everything()))

  # Post-hoc pairwise comparisons (Tukey), only if the time point effect is significant
  if (Ftest$p_val[Ftest$term == "timecode"] < 0.05) {
    ph_test <- contrast(tmp_mm, method = "revpairwise", infer = TRUE, adjust = "tukey") %>%
      as.data.frame() %>%
      mutate(fname = sel_feat) %>%
      select(fname, everything())
    RES_PH <- rbind(RES_PH, ph_test)
  }
}

add_labels <- function(df) {
  mutate(df, flabel = factor(fname, levels = vol_df$fname, labels = vol_df$flabel))
}
RES_F <- add_labels(RES_F)
ESTCI <- add_labels(ESTCI)
if (nrow(RES_PH) > 0) RES_PH <- add_labels(RES_PH)

write.csv(RES_F, file.path(RES_DIR, "model3_longFU_Ftests.csv"), row.names = FALSE)
write.csv(ESTCI, file.path(RES_DIR, "model3_longFU_emmeans.csv"), row.names = FALSE)
write.csv(RES_PH, file.path(RES_DIR, "model3_longFU_posthoc.csv"), row.names = FALSE)
#write.csv(fit_stats, file.path(RES_DIR, "model3_longFU_fit_stats.csv"), row.names = FALSE)

# Summary for all ventricles
RES_F %>%
  filter(fname == "All.Vent") %>%
  mutate(df = paste(NumDF, round(DenDF, 1), sep = ", "),
         F_value = round(`F value`, 2),
         p_value = signif(p_val, 3),
         eta2 = round(partial_eta2, 2)) %>%
  select(term, df, F_value, p_value, eta2) %>%
  print()

if (nrow(RES_PH) > 0) {
  RES_PH %>%
    filter(fname == "All.Vent") %>%
    mutate(across(c(estimate, lower.CL, upper.CL, t.ratio), ~ round(.x, 4)),
           p.value = signif(p.value, 3)) %>%
    select(contrast, estimate, lower.CL, upper.CL, t.ratio, p.value) %>%
    print()
}

################################################################################
# Figure 4: volume adjusted for prior missions, with estimated means and 95% CI
ps <- plot_lines(df_fit, "vol_resid", "timecode") +
  geom_errorbar(aes(x = timecode, y = emmean, ymin = lower.CL, ymax = upper.CL),
                width = 0.2, linewidth = 0.5, colour = "gray30",
                data = ESTCI) +
  geom_point(aes(x = timecode, y = emmean),
             size = 1, colour = "gray30",
             data = ESTCI) +
  geom_line(aes(x = timecode, y = emmean, group = 1),
            colour = "gray30", linewidth = 0.5,
            data = ESTCI) +
  labs(y = "Volume/TIV (%), adjusted for prior missions") +
  theme(plot.margin = margin(t = 5.5, r = 15, b = 5.5, l = 5.5, unit = "pt"))

ggsave(file.path(FIG_DIR, "Figure_04_longFU.png"), ps,
       width = 18, height = 20, units = "cm")

cat(sprintf("Results in %s/model3_longFU_, figure in %s/Figure_04_longFU.png\n", RES_DIR, FIG_DIR))
