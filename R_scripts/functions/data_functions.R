# Data loading helpers for the public version of the analyses.

suppressPackageStartupMessages(library("dplyr"))

# ROI names and their labels in figures/tables
get_vol_df <- function(include_bp = TRUE) {
  
  feats <- c("3rd.Ventricle", "4th.Ventricle", 
             "Left.Lat.Vent", "Right.Lat.Vent", 
             "All.Vent")
  labs <- c("Third ventricle", "Fourth ventricle",
            "Left lateral ventricle", "Right lateral ventricle",
            "All ventricles")
  if (include_bp) {
    feats <- c(feats, "Brain.Parenchyma")
    labs  <- c(labs, "Brain parenchyma")
  }
  data.frame(fname = feats, flabel = labs)
}

# One row per session x ROI, all participants (cosmonauts and controls)
read_volumes <- function(data_dir) {
  f <- file.path(data_dir, "volumes.csv")
  if (!file.exists(f)) {
    stop(sprintf("File not found: %s\nRun R/00_simulate_toy_data.R first to create toy data.", f))
  }
  read.csv(f, stringsAsFactors = FALSE)
}

# One row per cosmonaut session x mission time point.
# A session can appear twice (long-term FU of one mission and pre-flight of the next).
read_timepoints <- function(data_dir) {
  f <- file.path(data_dir, "timepoints.csv")
  if (!file.exists(f)) {
    stop(sprintf("File not found: %s\nRun R/00_simulate_toy_data.R first to create toy data.", f))
  }
  read.csv(f, stringsAsFactors = FALSE)
}

# Keep selected ROIs, add labels and the TIV-normalised volume (%TIV)
prepare_volumes <- function(df, vol_df) {
  df %>%
    filter(roiname %in% vol_df$fname) %>%
    mutate(fname  = factor(roiname, levels = vol_df$fname),
           flabel = factor(roiname, levels = vol_df$fname, labels = vol_df$flabel),
           volume.normTIV = volume / tiv * 100)
}
