library(tidyverse)

# ── 1. Load datasets ──────────────────────────────────────────────────────────
main_df <- read_csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\SOM\\2025_GH_SOM_SW - Sheet1.csv")
frac_df  <- read_csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\SOM\\SOM_Allruns_SOLITOC.csv")

# ── 2. Clean column names ─────────────────────────────────────────────────────
main_df <- main_df %>% janitor::clean_names()
frac_df  <- frac_df  %>% janitor::clean_names()

# ── 3. Pull just uid, som_rep, pom_g, maom_g from main_df ────────────────────
pom_maom_slim <- main_df %>%
  select(uid, som_rep = rep_som, pom_g, maom_g)  # rename rep_som to match frac_df

# ── 4. Join into frac_df ──────────────────────────────────────────────────────
pom_maom_slim <- pom_maom_slim %>% mutate(som_rep = as.character(som_rep))

frac_df <- frac_df %>%
  left_join(pom_maom_slim, by = c("uid", "som_rep"))

# ── 5. Quick check ────────────────────────────────────────────────────────────
cat("Total rows:           ", nrow(frac_df), "\n")
cat("Rows with POM data:   ", sum(!is.na(frac_df$pom_g)), "\n")
cat("Rows missing POM:     ", sum( is.na(frac_df$pom_g)), "\n")

glimpse(frac_df)

sample_df <- read_csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\SOM\\GH2025Samples - Sheet1.csv")
sample_df <- sample_df %>% janitor::clean_names()
glimpse(sample_df)

group_slim <- sample_df %>%
  select(uid, group_of_cores) %>%
  distinct(uid, .keep_all = TRUE)

frac_df <- frac_df %>%
  left_join(group_slim, by = "uid")

# Check
cat("Rows with group data: ", sum(!is.na(frac_df$group_of_cores)), "\n")

frac_df <- frac_df %>%
  select(-starts_with("x"))

frac_df <- frac_df %>%
  slice(1:563)
# ── 3. Summary stats (avg, SD, CV) per UID ───────────────────────────────────
summary_df <- frac_df %>%
  group_by(uid) %>%
  summarise(
    # TOC
    toc_avg  = mean(toc_percent,    na.rm = TRUE),
    toc_sd   = sd(toc_percent,      na.rm = TRUE),
    toc_cv   = (toc_sd / toc_avg)  * 100,
    # TIC
    tic_avg  = mean(tic900_percent, na.rm = TRUE),
    tic_sd   = sd(tic900_percent,   na.rm = TRUE),
    tic_cv   = (tic_sd / tic_avg)  * 100,
    # TC
    tc_avg   = mean(tc_percent,     na.rm = TRUE),
    tc_sd    = sd(tc_percent,       na.rm = TRUE),
    tc_cv    = (tc_sd / tc_avg)    * 100,
    # POM-C%
    pom_c_avg = mean(pom_c_percent, na.rm = TRUE),
    pom_c_sd  = sd(pom_c_percent,   na.rm = TRUE),
    pom_c_cv  = (pom_c_sd / pom_c_avg) * 100,
    # MAOM-C%
    maom_c_avg = mean(maom_c_percent, na.rm = TRUE),
    maom_c_sd  = sd(maom_c_percent,   na.rm = TRUE),
    maom_c_cv  = (maom_c_sd / maom_c_avg) * 100,
    .groups = "drop"
  )

# ── 4. Join summary stats back onto frac_df ───────────────────────────────────
frac_df <- frac_df %>%
  left_join(summary_df, by = "uid")

# ── 5. Quick check ────────────────────────────────────────────────────────────
glimpse(summary_df)
head(summary_df)
#----------Export------------
write_csv(frac_df, "C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\SOM\\SOM_Allruns_SOLITOC_with_POM_MAOM.csv")