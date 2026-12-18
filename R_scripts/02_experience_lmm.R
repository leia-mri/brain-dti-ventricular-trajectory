#!/usr/bin/env Rscript

# Model 2 - Cumulative effect of long-duration spaceflight experience
# Within cosmonauts, is accumulated spaceflight experience associated with
# normalised ventricular volume, controlling for age?
#   volume.normTIV ~ age_at_scan + experience + (1 | subject)
# Experience is tested in two separate models:
#   n_prev_missions: number of long-duration ISS missions completed before the scan
#   prev_years_iss:  cumulative years aboard the ISS before the scan
# Outputs: Tables with F-tests and estimates, Figures 2 and 3.
#
# Usage, from the repository root:
#   Rscript R/02_experience_lmm.R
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
source(file.path("R_scripts", "functions", "estimate_functions.R"))

# Response variable: TIV-normalised volume (%TIV)
yvar <- "volume.normTIV"
# Age at scan (minus minimum age in the sample)
timevar <- "age_at_scan_dm"
# Experience variables, each tested in a separate model
xpvars <- c("n_prev_missions", "prev_years_iss")

RES_DIR <- file.path("results")
FIG_DIR <- file.path("figures")

################################################################################
# Get cosmonaut data
vol_df <- get_vol_df(include_bp = TRUE)
COS <- read_volumes(DATA_DIR) %>%
  filter(group == "Cosmonauts") %>%
  prepare_volumes(vol_df) %>%
  mutate(prev_years_iss = prev_days_iss / 365.25)

min_age <- min(COS$age_at_scan)
COS$age_at_scan_dm <- COS$age_at_scan - min_age

add_labels <- function(df) {
  mutate(df, flabel = factor(fname, levels = vol_df$fname, labels = vol_df$flabel))
}

################################################################################
# LMM, one per experience variable and ROI
for (xpvar in xpvars) {

  fmla_str <- sprintf("%s ~ %s + %s %s+ (1|subject)",
                      yvar, timevar, xpvar,
                      ifelse(yvar == "volume", "+ tiv ", ""))

  df_fit <- data.frame()
  fit_stats <- data.frame()
  RES_F <- data.frame()
  ESTCI <- data.frame()

  for (sel_feat in vol_df$fname) {

    tmp_df_fit <- filter(COS, fname == sel_feat)

    # Fit model
    mod <- lmer(as.formula(fmla_str), data = tmp_df_fit)

    # Fit stats
    fit_stats <- rbind(fit_stats,
                       bind_cols(data.frame(fname = sel_feat, model = fmla_str),
                                 model_performance(mod)))

    # Fitted data; age-corrected volume for plotting
    tmp_df_fit$fitted <- fitted(mod)
    tmp_df_fit$residual <- residuals(mod)
    tmp_df_fit$vol_resid <- tmp_df_fit[[yvar]] -
      fixef(mod)[timevar] * (tmp_df_fit[[timevar]] - mean(tmp_df_fit[[timevar]]))
    df_fit <- rbind(df_fit, tmp_df_fit)

    # F-tests (Satterthwaite df) and partial eta squared
    test2 <- anova(mod)
    Ftest <- as.data.frame(test2) %>%
      mutate(partial_eta2 = eta_squared(test2)$Eta2_partial,
             term = rownames(.),
             fname = sel_feat) %>%
      select(fname, term, everything()) %>%
      rename(p_val = `Pr(>F)`)
    rownames(Ftest) <- NULL
    RES_F <- rbind(RES_F, Ftest)

    # Effect of experience (with 95% CI) and predictions at the mean age
    ESTIM <- get_xp_estimates(mod, xpvar, timevar,
                              list(sort(unique(tmp_df_fit[[xpvar]])), 
                                   mean(tmp_df_fit[[timevar]]))) %>%
      mutate(fname = sel_feat) %>%
      select(fname, everything())
    ESTCI <- rbind(ESTCI, ESTIM)
  }

  RES_F <- add_labels(RES_F)
  ESTCI <- add_labels(ESTCI)

  write.csv(RES_F, file.path(RES_DIR, sprintf("model2_%s_Ftests.csv", xpvar)), row.names = FALSE)
  write.csv(ESTCI, file.path(RES_DIR, sprintf("model2_%s_estimates.csv", xpvar)), row.names = FALSE)
  #write.csv(fit_stats, file.path(RES_DIR, sprintf("model2_%s_fit_stats.csv", xpvar)), row.names = FALSE)

  # Summary for all ventricles
  cat(sprintf("\nExperience variable: %s\n", xpvar))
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
    distinct(trend, trend_lower, trend_upper) %>%
    mutate(across(everything(), ~ round(.x, 4))) %>%
    print()

  ##############################################################################
  # Figure: age-corrected volume vs experience, with model estimates
  tmp_txt <- ESTCI %>%
    distinct(flabel, trend, trend_lower, trend_upper) %>%
    mutate(str_txt = sprintf("Coeff = %.4f (%.4f,%.4f)", trend, trend_lower, trend_upper))

  ps <- ggplot(df_fit, aes(x = .data[[xpvar]])) +
    facet_wrap(. ~ flabel, scales = "free_y", ncol = 2, as.table = FALSE) +
    geom_line(aes(y = vol_resid, colour = subject, group = subject),
              linewidth = 0.25) +
    geom_point(aes(y = vol_resid, colour = subject),
               size = 0.15, alpha = 0.5) +
    theme_bw() +
    labs(x = case_when(xpvar == "n_prev_missions" ~ "Number of ISS missions before scan",
                       xpvar == "prev_years_iss"  ~ "Cumulated years on ISS before scan"),
         y = case_when(yvar == "volume" ~ "Age-corrected volume (mL)",
                       yvar == "volume.normTIV" ~ "Age-corrected volume/TIV (%)")) +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "transparent", color = NA),
          strip.text = element_text(size = 10)) +
    geom_line(data = ESTCI,
              aes(y = emmean, group = 1),
              linewidth = 0.5, color = "gray30") +
    geom_ribbon(data = ESTCI,
                aes(ymin = emmean_lower, ymax = emmean_upper),
                alpha = 0.25, fill = "gray80") +
    geom_label(data = tmp_txt,
               aes(x = Inf, y = Inf, label = str_txt),
               vjust = 1.5, hjust = 1.05, label.r = unit(0, "lines"), size = 2.5)

  figname <- ifelse(xpvar == "n_prev_missions", "Figure_02_missions", "Figure_03_years_iss")
  ggsave(file.path(FIG_DIR, paste0(figname, ".png")), ps,
         width = 18, height = 20, units = "cm")
  
  cat(sprintf("Results in %s/model2_%s_, figures in %s/%s.png\n", RES_DIR, xpvar, FIG_DIR, figname))
}
