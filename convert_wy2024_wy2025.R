#!/usr/bin/env Rscript
# ==============================================================================
# Convert WY2024 and WY2025 Excel "Working" sheets into standardized CFS CSVs
# matching the schema ingested by app.R (data/WYxxxx/CFS_data_WYxxxx.csv).
#
# Usage:
#   Rscript convert_wy2024_wy2025.R
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(readr)
})

# Trim whitespace and convert placeholder strings ("", "NA", "n/a") to NA_character_
clean_na_chr <- function(x) {
  x_chr <- trimws(as.character(x))
  ifelse(is.na(x_chr) | x_chr == "" | tolower(x_chr) %in% c("na", "n/a"), NA_character_, x_chr)
}

# Format Excel POSIXct timestamps as "YYYY-MM-DD HH:MM" without timezone shift
format_sample_datetime <- function(x) {
  out <- rep(NA_character_, length(x))
  non_na <- !is.na(x)
  if (any(non_na)) {
    out[non_na] <- format(x[non_na], "%Y-%m-%d %H:%M", tz = "UTC")
  }
  out
}

# Standardize minor label casing variants for Genetic_Assignment
standardize_genetic_assignment <- function(x) {
  x <- clean_na_chr(x)
  case_when(
    x == "Late fall" ~ "Late Fall",
    x == "sacfall"   ~ "Fall",
    TRUE             ~ x
  )
}

# Standardize minor label casing variants for LAD_Race
standardize_lad_race <- function(x) {
  x <- clean_na_chr(x)
  case_when(
    x == "Latefall" ~ "Late Fall",
    x == "0"        ~ NA_character_,
    TRUE            ~ x
  )
}

# Standardize lowercase OTS28 / RoSA labels to match app.R expectations
standardize_rosa <- function(x) {
  x <- clean_na_chr(x)
  case_when(
    tolower(x) == "early"        ~ "Early",
    tolower(x) == "late"         ~ "Late",
    tolower(x) == "intermediate" ~ "Intermediate",
    TRUE                         ~ x
  )
}

# ------------------------------------------------------------------------------
# WY2024 Conversion
# ------------------------------------------------------------------------------
convert_wy2024 <- function(
  input_xlsx  = file.path("data", "WY2024", "ONCOR_assignment_summary-WY2024-20240117.1_SaMT_SHERLOCK_Results.xlsx"),
  output_csv  = file.path("data", "WY2024", "CFS_data_WY2024.csv"),
  sheet_name  = "Working"
) {
  if (!file.exists(input_xlsx)) {
    stop("WY2024 input workbook not found: ", input_xlsx, call. = FALSE)
  }

  raw <- suppressMessages(read_excel(input_xlsx, sheet = sheet_name))

  # Drop flagged duplicate rows (e.g., C240125CVP: "---- Duplicate of C240124CVP ----")
  is_dup <- !is.na(raw$`GTSeq OTS28`) & str_detect(raw$`GTSeq OTS28`, regex("Duplicate", ignore_case = TRUE))
  if (any(is_dup)) {
    message(sprintf("WY2024: dropping %d flagged duplicate row(s): %s", sum(is_dup), paste(raw$ID[is_dup], collapse = ", ")))
    raw <- raw[!is_dup, , drop = FALSE]
  }

  anderson_call <- standardize_genetic_assignment(raw$`Anderson (CFS) final call`)
  clemento_call <- standardize_genetic_assignment(raw$`Clement (CFS) final call`)
  has_anderson  <- !is.na(anderson_call)

  # When any Anderson final call is present, ignore Clemento call and tributary data
  genetic_assignment <- if_else(has_anderson, anderson_call, clemento_call)
  spring_pop <- if_else(
    has_anderson,
    clean_na_chr(raw$`Anderson trib (CFS)`),
    clean_na_chr(raw$`Tributary (Spring only)`)
  )

  # Use raw_SH for WY2024 SHERLOCK results and strip trailing footnote asterisks
  sherlock <- clean_na_chr(raw$raw_SH)
  sherlock <- ifelse(is.na(sherlock), NA_character_, trimws(sub("\\*+$", "", sherlock)))

  out <- tibble(
    CVTA_ID               = clean_na_chr(raw$ID),
    SampleDateTime        = format_sample_datetime(raw$SampleDate),
    ForkLength            = suppressWarnings(as.numeric(raw$ForkLength)),
    JulianDay             = suppressWarnings(as.numeric(raw$Julian)),
    repunit               = NA_character_,
    rosa_classification   = standardize_rosa(raw$`GTSeq OTS28`),
    Genetic_Assignment    = genetic_assignment,
    Spring_Pop_Assignment = spring_pop,
    Facility              = clean_na_chr(raw$Facility),
    LAD_Race              = standardize_lad_race(raw$Model),
    Sherlock_Assignment   = sherlock
  )

  write_csv(out, output_csv, na = "")
  message(sprintf("Wrote %d rows x %d cols to %s", nrow(out), ncol(out), output_csv))
  invisible(out)
}

# ------------------------------------------------------------------------------
# WY2025 Conversion
# ------------------------------------------------------------------------------
convert_wy2025 <- function(
  input_xlsx  = file.path("data", "WY2025", "WY25_salvage_assignment_summary-with-SHERLOCK.xlsx"),
  output_csv  = file.path("data", "WY2025", "CFS_data_WY2025.csv"),
  sheet_name  = "Working"
) {
  if (!file.exists(input_xlsx)) {
    stop("WY2025 input workbook not found: ", input_xlsx, call. = FALSE)
  }

  raw <- suppressMessages(read_excel(input_xlsx, sheet = sheet_name))

  out <- tibble(
    CVTA_ID               = clean_na_chr(raw$ID),
    SampleDateTime        = format_sample_datetime(raw$SampleDate),
    ForkLength            = suppressWarnings(as.numeric(raw$ForkLength)),
    JulianDay             = suppressWarnings(as.numeric(raw$Julian)),
    repunit               = NA_character_,
    rosa_classification   = standardize_rosa(raw$`GTSeq RoSA`),
    Genetic_Assignment    = standardize_genetic_assignment(raw$`GTSeq Group`),
    Spring_Pop_Assignment = clean_na_chr(raw$`Tributary (Spring only)`),
    Facility              = clean_na_chr(raw$Facility),
    LAD_Race              = standardize_lad_race(raw$Model),
    Sherlock_Assignment   = clean_na_chr(raw$`SHERLOCK Group`)
  )

  write_csv(out, output_csv, na = "")
  message(sprintf("Wrote %d rows x %d cols to %s", nrow(out), ncol(out), output_csv))
  invisible(out)
}

# ------------------------------------------------------------------------------
# Main entry point when run directly via Rscript
# ------------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  convert_wy2024()
  convert_wy2025()
}
