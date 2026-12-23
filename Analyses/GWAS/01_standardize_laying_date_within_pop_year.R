# Standardize female first egg-laying date (Stardep_z) within each region-year group

library(dplyr)
library(readxl)
library(writexl)

rm(list = ls())

# ── 1. LOAD DATA ──────────────────────────────────────────────────────────────
df <- read_excel("stardep_per_ultima_prova_ita_spain_noHiFI.xlsx", sheet = 1)

# ── 2. Z-NORMALIZE PER POPULATION (pooling all years) ─────────────────────────
# Mean and SD computed from the dataset itself, within each population
df_standardized <- df %>%
  group_by(pop) %>%
  mutate(
    Stardep_z = (Startdep - mean(Startdep, na.rm = TRUE)) / sd(Startdep, na.rm = TRUE)
  ) %>%
  ungroup()

# ── 3. CHECK: mean should be ~0, SD should be ~1 per population ───────────────
cat("Z-score check per population (mean ~0, SD ~1):\n")
print(
  df_standardized %>%
    group_by(pop) %>%
    summarise(
      n      = n(),
      mean_z = round(mean(Stardep_z, na.rm = TRUE), 6),
      sd_z   = round(sd(Stardep_z,   na.rm = TRUE), 6),
      .groups = "drop"
    )
)

# ── 4. ALSO CHECK PER POPULATION x YEAR ───────────────────────────────────────
# Useful to see the year effect that remains in the z-scores
cat("\nMean z-score per population x year (year effect still present):\n")
print(
  df_standardized %>%
    group_by(pop, Startdep_year) %>%
    summarise(
      n      = n(),
      mean_z = round(mean(Stardep_z, na.rm = TRUE), 4),
      sd_z   = round(sd(Stardep_z,   na.rm = TRUE), 4),
      .groups = "drop"
    )
)

# ── 5. SAVE ───────────────────────────────────────────────────────────────────
write_xlsx(df_standardized, "stardep_zscored_per_pop_only.xlsx")
cat("\nSaved: stardep_zscored_per_pop_only.xlsx\n")
