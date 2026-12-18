#!/usr/bin/env Rscript

# Generate synthetic (toy) data with the same structure as the study data,
# so the analysis scripts can be run without access to participant data.
# Values are random draws; they are NOT derived from participant data and
# are not meant to reproduce the published results.
#
# Output in data/:
#   volumes_generic.csv  one row per session x brain region, all participants
#   timepoints.csv       one row per cosmonaut session x mission time point

set.seed(1987)

OUT_DIR <- file.path("data")
N_COSMONAUTS <- 10
N_CONTROLS   <- 10

# Total ventricular volume, as % of TIV, is simulated as:
#   subject baseline + AGE_SLOPE * (age - REF_AGE) + MISSION_STEP * + noise
REF_AGE      <- 40
AGE_SLOPE    <- 0.011   # %TIV per year
MISSION_STEP <- 0.07    # persistent %TIV increment per completed mission
NOISE_SD     <- 0.05    # %TIV

# Region names of the generic segmentation
ROIS <- c("3rd.Ventricle", "4th.Ventricle", "Left.Lat.Vent", "Right.Lat.Vent", "All.Vent", "Brain.Parenchyma")

################################################################################
# Subject-level parameters: head size, baseline volumes and how total
# ventricular volume is split across the four ventricles
simulate_subject_params <- function() {
  fractions <- c(0.08, 0.09, 0.43, 0.40) * runif(4, 0.85, 1.15)
  list(tiv       = rnorm(1, 1620, 70),       # mL
       vent_base = rnorm(1, 1.0, 0.25),      # %TIV at REF_AGE, no missions
       bp_base   = rnorm(1, 71, 2),          # %TIV at REF_AGE
       fractions = fractions / sum(fractions))
}

# Volumes of all regions for one session, in long format
simulate_session <- function(subject, group, session, age, n_prev_missions,
                             prev_days_iss, params) {
  vent_pct <- params$vent_base + AGE_SLOPE * (age - REF_AGE) +
    MISSION_STEP * n_prev_missions + rnorm(1, 0, NOISE_SD)
  vent <- max(vent_pct, 0.2) / 100 * params$tiv * params$fractions *
    exp(rnorm(4, 0, 0.02))                   # region-level measurement noise
  bp_pct <- params$bp_base - 0.2 * (age - REF_AGE) + rnorm(1, 0, 0.3)

  data.frame(subject = subject, group = group, session = session,
             age_at_scan = round(age, 2),
             n_prev_missions = n_prev_missions,
             prev_days_iss = prev_days_iss,
             tiv = round(params$tiv, 1),
             roiname = ROIS,
             volume = round(c(vent, sum(vent), bp_pct / 100 * params$tiv), 3))
}

################################################################################
# Simulate one cosmonaut: 1-3 long-duration missions during the study.
# Per mission: pre-flight scan, optional scan shortly after landing (post),
# short-term follow-up (~6 months after landing) and long-term follow-up
# (>1 year after landing). The long-term follow-up of one mission is also the
# pre-flight scan of the next mission.
simulate_cosmonaut <- function(subject) {
  params     <- simulate_subject_params()
  age0       <- runif(1, 37, 56)
  n_done     <- sample(0:3, 1, prob = c(0.36, 0.36, 0.18, 0.10))  # missions before study
  days_iss   <- if (n_done > 0) sum(round(runif(n_done, 150, 200))) else 0
  n_missions <- sample(1:3, 1, prob = c(0.6, 0.3, 0.1))           # missions during study

  sessions   <- list()
  timepoints <- list()

  # Add a scan at time t (years since first scan); returns the session ID
  add_scan <- function(t) {
    ses <- sprintf("ses-%02d", length(sessions) + 1)
    sessions[[length(sessions) + 1]] <<- simulate_session(
      subject, "Cosmonauts", ses, age0 + t, n_done, days_iss, params)
    ses
  }
  add_timepoint <- function(ses, prior, timecode, months_to_launch = NA,
                            months_from_return = NA) {
    timepoints[[length(timepoints) + 1]] <<- data.frame(
      subject = subject, session = ses, prior_missions = prior,
      timecode = timecode,
      months_to_launch = round(months_to_launch, 1),
      months_from_return = round(months_from_return, 1))
  }

  t_pre   <- 0
  pre_ses <- add_scan(t_pre)

  for (k in seq_len(n_missions)) {
    prior    <- n_done
    m_launch <- runif(1, 1, 6)
    add_timepoint(pre_ses, prior, "pre", months_to_launch = m_launch)

    # Mission
    duration <- round(runif(1, 160, 200))
    t_return <- t_pre + m_launch / 12 + duration / 365.25
    n_done   <- n_done + 1
    days_iss <- days_iss + duration

    # Scan shortly after landing (not every mission)
    if (runif(1) < 0.3) {
      m <- runif(1, 0.1, 0.4)
      add_timepoint(add_scan(t_return + m / 12), prior, "post", months_from_return = m)
    }

    # Short-term follow-up
    m <- runif(1, 5, 8)
    add_timepoint(add_scan(t_return + m / 12), prior, "short-term FU", months_from_return = m)

    # Long-term follow-up: always before a next mission, otherwise in 75%
    last_mission <- (k == n_missions)
    if (!last_mission || runif(1) < 0.75) {
      m <- if (last_mission) runif(1, 13, 72) else runif(1, 13, 24)
      pre_ses <- add_scan(t_return + m / 12)
      add_timepoint(pre_ses, prior, "long-term FU", months_from_return = m)
      t_pre <- t_return + m / 12
    }
  }

  list(volumes = do.call(rbind, sessions),
       timepoints = do.call(rbind, timepoints))
}

################################################################################
# Simulate one control: 2-6 scans over several years, no spaceflight
simulate_control <- function(subject) {
  params <- simulate_subject_params()
  age0   <- runif(1, 36, 56)
  n_scans <- sample(2:6, 1, prob = c(0.35, 0.35, 0.15, 0.10, 0.05))
  t <- c(0, cumsum(runif(n_scans - 1, 0.3, 2)))   # years since first scan

  sessions <- lapply(seq_len(n_scans), function(j) {
    simulate_session(subject, "Controls", sprintf("ses-%02d", j),
                     age0 + t[j], 0, 0, params)
  })
  list(volumes = do.call(rbind, sessions))
}

################################################################################
# Simulate all participants and write the CSV files
cosmonauts <- lapply(sprintf("COS%02d", seq_len(N_COSMONAUTS)), simulate_cosmonaut)
controls   <- lapply(sprintf("CTL%02d", seq_len(N_CONTROLS)), simulate_control)

volumes <- do.call(rbind, lapply(c(cosmonauts, controls), `[[`, "volumes"))
timepoints <- do.call(rbind, lapply(cosmonauts, `[[`, "timepoints"))

write.csv(volumes, file.path(OUT_DIR, "volumes.csv"), row.names = FALSE)
write.csv(timepoints, file.path(OUT_DIR, "timepoints.csv"), row.names = FALSE)

cat(sprintf("Toy data written to %s: %d sessions (%d cosmonauts, %d controls), %d cosmonaut time points\n",
            OUT_DIR, nrow(volumes) / length(ROIS), N_COSMONAUTS, N_CONTROLS,
            nrow(timepoints)))
