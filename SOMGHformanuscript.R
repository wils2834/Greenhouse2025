# SOM_02_stats.R
# Greenhouse Defoliation 2025 - SOM fractions (POM-C, MAOM-C) and the sand correction
# Inputs: 2025_GH_SOM_SW.xlsx (Sheet1) and final_analysis_data.csv

library(readxl)
library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)

# ---- SETTINGS ----
base_dir <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/Git hub for GH/Greenhouse2025"
som_xlsx <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/SOM/2025_GH_SOM_SW.xlsx"

# response names and axis labels
resp_vars <- c(POMC        = "POM-C",
               MAOMC       = "MAOM-C",
               POMmass_unc = "POM mass, uncorrected",
               POMmass_cor = "POM mass, sand-corrected",
               TOC_POM     = "POM carbon concentration, measured",
               TOC_POM_cor = "POM carbon concentration, sand-free")
resp_units <- c(POMC = "g C / kg soil", MAOMC = "g C / kg soil",
                POMmass_unc = "g POM / kg soil", POMmass_cor = "g POM / kg soil",
                TOC_POM = "% C", TOC_POM_cor = "% C")

# transform per response ("raw" or "log"); set after checking section 3
som_transform <- setNames(rep("log", length(resp_vars)), names(resp_vars))

tp_levels <- c("Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
               "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post")
type_cols <- c(Initial = "darkred", Pre = "#F0C929", Post = "#009E73")

# ---- 1. Import the SOM sheet and calculate per-rep values ----
raw <- read_excel(som_xlsx, sheet = "Sheet1")
need <- c("UID", "Rep_SOM", "centrifuge tube mass (g)", "centrifuge tube and dry sample (g)",
          "dry sample (g)", "pom (g)", "pom_corrected", "maom (g)",
          "TOCPOM  [%]", "TOCMAOM  [%]")
stopifnot(all(need %in% names(raw)))

num <- function(x) suppressWarnings(as.numeric(x))
som_rep <- raw %>%
  filter(!is.na(UID)) %>%
  transmute(UID, Rep_SOM,
            tube_g     = num(`centrifuge tube mass (g)`),
            tube_dry_g = num(`centrifuge tube and dry sample (g)`),
            dry_g      = num(`dry sample (g)`),
            pom_g      = num(`pom (g)`),
            pom_cor_g  = num(pom_corrected),
            maom_g     = num(`maom (g)`),
            toc_pom    = num(`TOCPOM  [%]`),
            toc_maom   = num(`TOCMAOM  [%]`))

# dry sample weight must equal (tube + dry sample) - tube; stops on the off-by-one rows
bad_dry <- som_rep %>% filter(abs(dry_g - (tube_dry_g - tube_g)) > 1e-6)
if (nrow(bad_dry) > 0) {
  print(bad_dry)
  stop("dry sample (g) does not equal N - J for the rows above; fix column O in the workbook and re-save")
}

# g C per kg soil = fraction mass / dry soil mass x %C / 100 x 1000 (POM mass includes its sand)
som_rep <- som_rep %>%
  mutate(POMC        = pom_g  / dry_g * toc_pom  / 100 * 1000,
         MAOMC       = maom_g / dry_g * toc_maom / 100 * 1000,
         POMmass_unc = pom_g     / dry_g * 1000,
         POMmass_cor = pom_cor_g / dry_g * 1000,
         TOC_POM     = toc_pom,
         TOC_POM_cor = toc_pom / (pom_cor_g / pom_g))   # measured %C / (1 - sand fraction)

# check: corrected mass x corrected %C must equal the POM-C pool
chk <- som_rep$POMmass_cor * som_rep$TOC_POM_cor / 100
stopifnot(isTRUE(all.equal(chk, som_rep$POMC, na.rm = TRUE, tolerance = 1e-8)))

cat("Reps where sand-free %C is above 60 (check the burn data):\n")
print(som_rep %>% filter(TOC_POM_cor > 60) %>% dplyr::select(UID, Rep_SOM, TOC_POM, TOC_POM_cor))

# average technical reps (Rep_SOM 1-3) to one value per UID
mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
som_uid <- som_rep %>%
  group_by(UID) %>%
  summarise(across(all_of(names(resp_vars)), mean_or_na), n_reps = n(), .groups = "drop")

# ---- 2. Join the design (timepoint, core, paired flag) ----
design <- read.csv(file.path(base_dir, "final_analysis_data.csv"), stringsAsFactors = FALSE) %>%
  mutate(Timepoint = factor(Timepoint, levels = tp_levels),
         Depth     = factor(Depth, levels = c("0-15", "15-30", "30-60")),
         Pre_Post  = factor(Pre_Post, levels = c("Pre", "Post"))) %>%
  dplyr::select(UID, Depth, Timepoint, Pre_Post, Core_ID, Paired_TP)
design <- design %>% filter(!is.na(UID), UID != "")
stopifnot(nrow(design) == 88, !anyDuplicated(design$UID))
som_dat <- inner_join(design, som_uid, by = "UID")
nrow(design); nrow(som_uid); nrow(som_dat)
setdiff(design$UID, som_uid$UID)   # in the design, missing from the SOM sheet
setdiff(som_uid$UID, design$UID)   # in the SOM sheet, missing from the design
anyDuplicated(design$UID)
stopifnot(nrow(som_dat) == nrow(design), !anyDuplicated(som_dat$UID))

cat("\nUIDs missing a response (no usable reps):\n")
print(som_dat %>% filter(is.na(POMC) | is.na(MAOMC)) %>%
        dplyr::select(UID, Depth, Timepoint, POMC, MAOMC))

long <- som_dat %>%
  pivot_longer(all_of(names(resp_vars)), names_to = "Response", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(Response = factor(Response, levels = names(resp_vars)),
         y = ifelse(unname(som_transform[as.character(Response)]) == "log", log(value), value))
if (any(long$value <= 0)) stop("zero or negative values; log is not possible")

# ---- 3. Diagnostics: raw vs log, residual normality by response and depth ----
fit_seasonal <- function(d, resp) {
  d$resp <- resp
  d <- droplevels(d)
  # 30-60 cm cores each appear once, so a Core_ID effect cannot be estimated
  if (n_distinct(d$Core_ID) < nrow(d)) {
    lmer(resp ~ Timepoint + (1 | Core_ID), data = d)
  } else {
    lm(resp ~ Timepoint, data = d)
  }
}

for (rs in names(resp_vars)) {
  par(mfrow = c(2, 3))
  for (tr in c("raw", "log")) {
    for (dp in levels(long$Depth)) {
      d <- filter(long, Response == rs, Depth == dp)
      resp <- if (tr == "log") log(d$value) else d$value
      r <- resid(fit_seasonal(d, resp))
      cat(sprintf("%-12s %-5s %-6s Shapiro p = %.4f\n", rs, tr, dp, shapiro.test(r)$p.value))
      qqnorm(r, main = paste(rs, tr, dp)); qqline(r)
    }
  }
}
par(mfrow = c(1, 1))

# ---- 4. Seasonal model, letters, vs Initial, and paired rest-period contrasts ----
# sorts and de-duplicates letters so glitches like "abb" cannot reach a figure
clean_letters <- function(x) {
  x <- gsub("\\s", "", x)
  vapply(strsplit(x, ""), function(s) paste(sort(unique(s)), collapse = ""), character(1))
}

# weights for Pre(k+1) - Post(k): change over the rest period, same cores
pair_w <- function(pre, post) {
  w <- setNames(rep(0, length(tp_levels)), tp_levels)
  w[pre] <- 1
  w[post] <- -1
  w
}
rest_contrasts <- list(
  "Cut 2 Pre - Cut 1 Post" = pair_w("Cut 2 Pre", "Cut 1 Post"),
  "Cut 3 Pre - Cut 2 Post" = pair_w("Cut 3 Pre", "Cut 2 Post"),
  "Cut 4 Pre - Cut 3 Post" = pair_w("Cut 4 Pre", "Cut 3 Post")
)

run_model <- function(rs, dp) {
  d <- droplevels(filter(long, Response == rs, Depth == dp))
  m <- fit_seasonal(d, d$y)
  emm <- emmeans(m, ~ Timepoint)
  sc <- unname(som_transform[rs])
  
  cl <- as.data.frame(suppressWarnings(cld(emm, Letters = letters, adjust = "sidak"))) %>%
    mutate(Response = rs, Depth = dp, Scale = sc, .group = clean_letters(.group))
  
  dunn <- as.data.frame(summary(contrast(emm, "trt.vs.ctrl", ref = 1),
                                infer = c(TRUE, TRUE))) %>%
    mutate(Response = rs, Depth = dp, Scale = sc)
  
  out <- list(emm = cl, dunnett = dunn, rest = NULL, prepost = NULL)
  
  # paired contrasts need all 8 timepoints (not available for 30-60)
  if (nlevels(d$Timepoint) == length(tp_levels)) {
    out$rest <- as.data.frame(summary(contrast(emm, rest_contrasts, adjust = "sidak"),
                                      infer = c(TRUE, TRUE))) %>%
      mutate(Response = rs, Depth = dp, Scale = sc)
    # overall Pre vs Post: each paired core has one Pre and one Post
    m2 <- lmer(y ~ Pre_Post + (1 | Core_ID), data = filter(d, Paired_TP))
    out$prepost <- as.data.frame(summary(pairs(emmeans(m2, ~ Pre_Post)),
                                         infer = c(TRUE, TRUE))) %>%
      mutate(Response = rs, Depth = dp, Scale = sc)
  }
  out
}

combos <- expand.grid(rs = names(resp_vars), dp = levels(long$Depth), stringsAsFactors = FALSE)
res <- Map(run_model, combos$rs, combos$dp)

emm_all     <- bind_rows(lapply(res, `[[`, "emm"))
dunnett_all <- bind_rows(lapply(res, `[[`, "dunnett"))
rest_all    <- bind_rows(lapply(res, `[[`, "rest"))
prepost_all <- bind_rows(lapply(res, `[[`, "prepost"))

print(emm_all); print(dunnett_all); print(rest_all); print(prepost_all)

# ---- 5. Sand-correction showcase: uncorrected vs corrected side by side ----
raw_means <- long %>%
  group_by(Response, Depth, Timepoint) %>%
  summarise(n = n(), mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop")

side_by_side <- function(unc, cor) {
  list(
    letters = emm_all %>%
      filter(Response %in% c(unc, cor)) %>%
      dplyr::select(Depth, Timepoint, Response, emmean, .group) %>%
      pivot_wider(names_from = Response, values_from = c(emmean, .group)),
    dunnett = dunnett_all %>%
      filter(Response %in% c(unc, cor)) %>%
      dplyr::select(Depth, contrast, Response, estimate, p.value) %>%
      pivot_wider(names_from = Response, values_from = c(estimate, p.value))
  )
}
side_mass <- side_by_side("POMmass_unc", "POMmass_cor")
side_toc  <- side_by_side("TOC_POM", "TOC_POM_cor")
print(side_mass); print(side_toc)

write.csv(emm_all,     file.path(base_dir, "SOM_seasonal_emmeans.csv"),   row.names = FALSE)
write.csv(dunnett_all, file.path(base_dir, "SOM_vs_Initial.csv"),          row.names = FALSE)
write.csv(rest_all,    file.path(base_dir, "SOM_rest_period_changes.csv"), row.names = FALSE)
write.csv(prepost_all, file.path(base_dir, "SOM_pre_vs_post.csv"),         row.names = FALSE)
write.csv(raw_means,   file.path(base_dir, "SOM_raw_means.csv"),           row.names = FALSE)
write.csv(side_mass$letters, file.path(base_dir, "SOM_sand_POMmass_letters.csv"),  row.names = FALSE)
write.csv(side_mass$dunnett, file.path(base_dir, "SOM_sand_POMmass_vs_Initial.csv"), row.names = FALSE)
write.csv(side_toc$letters,  file.path(base_dir, "SOM_sand_POMC_conc_letters.csv"),  row.names = FALSE)
write.csv(side_toc$dunnett,  file.path(base_dir, "SOM_sand_POMC_conc_vs_Initial.csv"), row.names = FALSE)

# ---- 6. Figures: observed values by timepoint with model letters ----
plot_dat <- long %>%
  mutate(Phase = factor(ifelse(is.na(Pre_Post), "Initial", as.character(Pre_Post)),
                        levels = c("Initial", "Pre", "Post")))

letter_pos <- plot_dat %>%
  group_by(Response, Depth, Timepoint) %>%
  summarise(y_pos = max(value) * 1.08, .groups = "drop") %>%
  mutate(Response = as.character(Response), Depth = as.character(Depth)) %>%
  left_join(dplyr::select(emm_all, Response, Depth, Timepoint, Label = .group),
            by = c("Response", "Depth", "Timepoint"))

for (rs in names(resp_vars)) {
  d  <- filter(plot_dat, Response == rs)
  lp <- filter(letter_pos, Response == rs)
  
  p <- ggplot(d, aes(Timepoint, value, fill = Phase)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
    geom_text(data = lp, aes(Timepoint, y_pos, label = Label),
              inherit.aes = FALSE, size = 4.5, fontface = "bold") +
    facet_wrap(~ Depth, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = type_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_bw(base_size = 14) +
    theme(plot.title  = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
          axis.title  = element_text(size = 13, face = "bold")) +
    labs(title = paste0(resp_vars[[rs]], ": Initial Baseline vs Pre/Post Cuts"),
         x = "Timepoint", y = resp_units[[rs]], fill = "Timing",
         caption = paste0("Letters: Sidak-adjusted comparisons, ", som_transform[[rs]],
                          " scale, within a depth."))
  
  print(p)
  ggsave(file.path(base_dir, paste0("SOM_", rs, "_timepoints_with_letters.png")),
         p, width = 9, height = 12, dpi = 300)
}
