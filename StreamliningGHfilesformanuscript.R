# 00_build_final_analysis_data.R
# Greenhouse Defoliation 2025 - build the analysis dataset
# Replaces: poxcpmcrootmerge.R
# Output: final_analysis_data.csv (soil cores, one row per UID)
#         ingrowth_data.csv (ingrowth cores, one row per UID)
# No filtering of negatives or depths here; each metric script decides that.

library(dplyr)

# ---- SETTINGS ----
base_dir <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/Git hub for GH/Greenhouse2025"
out_dir  <- base_dir

f_samples <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/Git hub for GH/Greenhouse2025/GH2025Samples.csv"
f_poxc    <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/POXC2025/Allruns2025POXC.csv"
f_pmc     <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/PMC2025/PMC_DR2025_all_calcsBadjustedmeans.csv"
f_roots   <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/Git hub for GH/Greenhouse2025/StreamliningGHformanuscript/2025_GH_ROOT_SW - Weights.csv"

pmc_col <- "mean_ugC.g.day"

# reads comma- or tab-separated files
read_any <- function(f) {
  read.delim(f, sep = ifelse(grepl("\\.csv$", f, ignore.case = TRUE), ",", "\t"),
             stringsAsFactors = FALSE)
}

# stop early if a path is wrong
for (f in c(f_samples, f_poxc, f_pmc, f_roots)) {
  if (!file.exists(f)) stop("File not found: ", f)
}

# ---- Timepoint map and design constants ----
tp_map <- c(
  "Pre-Collection"      = "Initial",
  "1daypost-firstcut"   = "Cut 1 Post",
  "1daypre-secondcut"   = "Cut 2 Pre",
  "1daypost-secondcut"  = "Cut 2 Post",
  "1daypre-thirdcut"    = "Cut 3 Pre",
  "1daypost-thirdcut"   = "Cut 3 Post",
  "1daypre-termination" = "Cut 4 Pre",
  "termination"         = "Cut 4 Post"
)
tp_levels <- unname(tp_map)

# paired timepoints: group g = Cut g Post + Cut g+1 Pre (same physical cores)
paired_tps <- c("Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
                "Cut 3 Pre",  "Cut 3 Post", "Cut 4 Pre")

# dates from the project timeline (used only as a check)
expected_dates <- c(
  "Cut 1 Post" = "2025-05-31", "Cut 2 Pre" = "2025-06-26",
  "Cut 2 Post" = "2025-06-28", "Cut 3 Pre" = "2025-07-24",
  "Cut 3 Post" = "2025-07-26", "Cut 4 Pre" = "2025-08-21",
  "Cut 4 Post" = "2025-08-22")

# ---- 1. Master sample sheet ----
samples <- read_any(f_samples)
stopifnot(all(c("UID", "Depth", "Type_of_Sample", "Date_Collected",
                "Rep_in_Field", "Group_of_Cores") %in% names(samples)))
stopifnot(!anyDuplicated(samples$UID))

# a typo year (e.g. 6/26/2026) is corrected to 2025 and reported
date_chr <- trimws(samples$Date_Collected)
bad_year <- !is.na(date_chr) & grepl("/(?!2025$)\\d{4}$", date_chr, perl = TRUE)
if (any(bad_year)) {
  message("Non-2025 year corrected to 2025 for: ",
          paste(samples$UID[bad_year], collapse = ", "))
  date_chr[bad_year] <- sub("/\\d{4}$", "/2025", date_chr[bad_year])
}
samples$Date_Collected <- as.Date(date_chr, format = "%m/%d/%Y")
stopifnot(!anyNA(samples$Date_Collected))

# ---- 2. Soil vs ingrowth ----
is_ingrowth <- samples$Type_of_Sample == "Ingrowth"
stopifnot(all(samples$Type_of_Sample[!is_ingrowth] %in% names(tp_map)))

soil <- samples[!is_ingrowth, ] %>%
  mutate(
    Timepoint  = factor(unname(tp_map[Type_of_Sample]), levels = tp_levels),
    Cut_Number = as.integer(sub("^Cut (\\d).*", "\\1", Timepoint)),
    Pre_Post   = ifelse(Timepoint == "Initial", NA_character_,
                        sub("^Cut \\d (Pre|Post)$", "\\1", Timepoint)),
    Pre_Post   = factor(Pre_Post, levels = c("Pre", "Post")),
    Depth      = factor(Depth, levels = c("0-15", "15-30", "30-60")),
    Rep_in_Field = as.integer(Rep_in_Field),
    # physical core: group + rep (0-15 and 15-30 of the same core share an ID)
    Core_ID = ifelse(Timepoint == "Initial",
                     paste0("InField_Rep", Rep_in_Field),
                     paste0("G", Group_of_Cores, "_Rep", Rep_in_Field)),
    Paired_TP = Timepoint %in% paired_tps
  )

# checks against the design and the timeline
stopifnot(
  nrow(soil) == 88,
  n_distinct(soil$Core_ID[soil$Timepoint != "Initial"]) == 12,
  sum(soil$Timepoint == "Cut 4 Post") == 24,   # 12 cores x 2 depths
  all(soil$Timepoint[soil$Depth == "30-60"] %in% c("Initial", "Cut 4 Pre"))
)
chk <- soil %>% filter(Timepoint != "Initial") %>%
  mutate(expected = as.Date(expected_dates[as.character(Timepoint)])) %>%
  filter(Date_Collected != expected)
if (nrow(chk) > 0) {
  warning("Dates differ from timeline for: ", paste(chk$UID, collapse = ", "))
}
init_dates <- unique(soil$Date_Collected[soil$Timepoint == "Initial"])
if (!all(init_dates %in% as.Date(c("2025-05-15", "2025-05-16")))) {
  warning("Initial dates outside 5/15-5/16: ", paste(init_dates, collapse = ", "))
}

# ---- 3. POXC: average technical reps to one value per UID ----
poxc <- read_any(f_poxc)
stopifnot(all(c("UID", "Avg_runs") %in% names(poxc)))
poxc$Avg_runs <- suppressWarnings(as.numeric(poxc$Avg_runs))
if (anyNA(poxc$Avg_runs)) {
  stop("Non-numeric Avg_runs for: ",
       paste(unique(poxc$UID[is.na(poxc$Avg_runs)]), collapse = ", "),
       " (check for a comma decimal such as 2,49 in the source workbook)")
}
poxc_uid <- poxc %>%
  group_by(UID) %>%
  summarise(mean_POXC = mean(Avg_runs), n_POXC_reps = n(), .groups = "drop")

# ---- 4. PMC: already one row per UID ----
pmc <- read_any(f_pmc)
stopifnot("UID" %in% names(pmc), pmc_col %in% names(pmc))
pmc_uid <- pmc %>%
  filter(UID != "blank") %>%
  transmute(UID, mean_PMC = .data[[pmc_col]])
stopifnot(!anyDuplicated(pmc_uid$UID))   # negatives are handled in the PMC script

# ---- 5. Roots / ingrowth weights ----
roots <- read_any(f_roots)
stopifnot("UID" %in% names(roots), !anyDuplicated(roots$UID))
roots <- roots %>%
  select(UID, any_of(c("Fine_mg", "Coarse_mg", "total_mg", "Date_Installed")))

# ---- 6. Join and write soil data ----
final_analysis_data <- soil %>%
  left_join(poxc_uid, by = "UID") %>%
  left_join(pmc_uid,  by = "UID") %>%
  left_join(select(roots, -any_of("Date_Installed")), by = "UID")

stopifnot(nrow(final_analysis_data) == 88, !anyNA(final_analysis_data$mean_POXC))
cat("\nMissing values per measurement:\n")
print(colSums(is.na(final_analysis_data[, c("mean_POXC", "mean_PMC",
                                            intersect(c("Fine_mg", "Coarse_mg", "total_mg"), names(final_analysis_data)))])))

write.csv(final_analysis_data,
          file.path(out_dir, "final_analysis_data.csv"), row.names = FALSE)

# ---- 7. Ingrowth cores ----
ingrowth_data <- samples[is_ingrowth, ] %>%
  select(UID, Group_of_Cores, Rep_in_Field, Date_Removed = Date_Collected) %>%
  left_join(roots, by = "UID")
stopifnot(nrow(ingrowth_data) == 20, "Date_Installed" %in% names(ingrowth_data))
ingrowth_data <- ingrowth_data %>%
  mutate(Date_Installed = as.Date(trimws(Date_Installed), format = "%m/%d/%Y"),
         Days_in_Ground = as.numeric(Date_Removed - Date_Installed))
stopifnot(!anyNA(ingrowth_data$Days_in_Ground), all(ingrowth_data$Days_in_Ground > 0))
print(ingrowth_data %>% count(Date_Installed, Date_Removed, Days_in_Ground))

write.csv(ingrowth_data,
          file.path(out_dir, "ingrowth_data.csv"), row.names = FALSE)

