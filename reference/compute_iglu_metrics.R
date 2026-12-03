# Cohort-level batch CGM metrics. This is not the Response 4-14 app.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L || any(args %in% c("-h", "--help"))) {
  cat("Usage: Rscript reference/compute_iglu_metrics.R INPUT.csv OUTPUT.csv [TIMEZONE]\n")
  quit(save = "no", status = if (any(args %in% c("-h", "--help"))) 0L else 2L)
}
library(iglu)
library(dplyr)
library(readr)

file_path <- args[[1L]]
output_path <- args[[2L]]
input_tz <- if (length(args) == 3L) args[[3L]] else ""
if (nzchar(input_tz) && !input_tz %in% c("UTC", "GMT", OlsonNames())) {
  stop("TIMEZONE must be a recognized Olson/IANA timezone.")
}
if (normalizePath(file_path, mustWork = TRUE) ==
    normalizePath(output_path, mustWork = FALSE)) {
  stop("Input and output paths must differ.")
}
df_cgm <- read_csv(file_path)
missing_columns <- setdiff(c("id", "time", "gl"), names(df_cgm))
if (length(missing_columns)) {
  stop("Missing input columns: ", paste(missing_columns, collapse = ", "))
}

# Parse time format and filter invalid glucose values
df_cgm <- df_cgm %>%
  mutate(
    time = as.POSIXct(time, format = "%m/%d/%Y %H:%M", tz = input_tz),
    gl = as.numeric(gl)
  ) %>%
  filter(!is.na(gl))

# Define safe extraction wrapper
safe_extract <- function(expr) {
  tryCatch(expr, error = function(e) {
    message("⚠️ ", conditionMessage(e), " during: ", deparse(substitute(expr)))
    NA_real_
  })
}

# Define CGM metric extraction function
compute_metrics <- function(df) {
  df_patient <- df %>% arrange(time) %>% select(id, time, gl)
  patient_id <- unique(df_patient$id)

  # Retain the original minimum-observation rule.
  if (nrow(df_patient) < 20) {
    message("Skipping a series with fewer than 20 observations.")
    return(data.frame(id = patient_id, skipped = TRUE))
  }

  result <- list(id = patient_id)


  # Custom thresholds
  result$above_180   <- safe_extract(above_percent(df_patient, targets_above = c("above_180" = 180))$above_180)
  result$below_70    <- safe_extract(below_percent(df_patient, targets_below = c("below_70" = 70))$below_70)
  result$TITR        <- safe_extract(sum(df_patient$gl >= 70 & df_patient$gl <= 140) / nrow(df_patient) * 100)
  result$a70_to_180  <- safe_extract(sum(df_patient$gl >= 70 & df_patient$gl <= 180) / nrow(df_patient) * 100)

  # CGM metrics from iglu

  result$cv_glu          <- safe_extract(cv_glu(df_patient)[1, 2])

  result$hbgi            <- safe_extract(hbgi(df_patient)[1, 2])
  result$lbgi            <- safe_extract(lbgi(df_patient)[1, 2])
  result$active_percent  <- safe_extract(active_percent(df_patient)[1, 2])
  result$mage            <- safe_extract(mage(df_patient)[1, 2])
  result$GMI            <- safe_extract(gmi(df_patient)[1, 2])


  return(as.data.frame(result))
}

# Apply function across patients
summary_stats <- df_cgm %>%
  group_split(id) %>%
  lapply(compute_metrics) %>%
  bind_rows()

# Save output
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_csv(summary_stats, output_path)
message("Wrote ", nrow(summary_stats), " participant summaries.")
