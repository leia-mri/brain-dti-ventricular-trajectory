# Marginal slopes and means with 95% CI (emmeans)

suppressPackageStartupMessages({
  library("dplyr")
  library("emmeans")
})

# Model 1: slope of the outcome with age, per group
get_group_estimates <- function(model, timevar, at_list = list(0), level = 0.95) {
  names(at_list) <- timevar
  fmla_int <- as.formula(sprintf("~ %s*group", timevar))
  tmp_int_ci <- as.data.frame(confint(emmeans(model, fmla_int, at = at_list), level = level)) %>%
    rename(emmean_lower = lower.CL, emmean_upper = upper.CL) %>%
    mutate(term = timevar,
           value = get(timevar)) %>%
    select(term, value, group, starts_with("emmean"))
  tmp_slope_ci <- as.data.frame(confint(emtrends(model, c("group"), var = timevar), level = level)) %>%
    rename(trend = contains("trend"),
           trend_lower = lower.CL, trend_upper = upper.CL) %>%
    mutate(term = timevar) %>%
    select(term, group, starts_with("trend"))
  estimates <- left_join(tmp_int_ci, tmp_slope_ci) %>%
    select(term, value, group, everything())
  return(estimates)
}

# Model 2: effect (slope) of experience, 
get_xp_estimates <- function(model, xvar, timevar, at_list = list(0,0), level = 0.95){
  names(at_list) <- c(xvar,timevar)
  tmp_int_ci <- as.data.frame(confint(emmeans(mod, xvar, at = at_list), level = level)) %>%
    rename(emmean_lower = lower.CL, emmean_upper = upper.CL) %>%
    select(!!(xvar), starts_with("emmean"))
  tmp_slope_ci <- as.data.frame(confint(emtrends(mod, ~ 1, var = xvar), level = level)) %>%
    rename(trend = contains("trend"),
           trend_lower = lower.CL, trend_upper = upper.CL) %>%
    select(starts_with("trend"))
  estimates <- bind_cols(tmp_int_ci, tmp_slope_ci)
  return(estimates)
}
