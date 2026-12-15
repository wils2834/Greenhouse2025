# POXC_02_stats.R
# Greenhouse Defoliation 2025 - POXC seasonal model
# Input: final_analysis_data.csv from 00_build_final_analysis_data.R

library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)

# ---- SETTINGS ----
base_dir <- "C:/Users/swils/Downloads/01 Projects/Root Greenhouse 2025/Git hub for GH/Greenhouse2025"
pox_transform <- "log"   # natural log at every depth

tp_levels <- c("Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
               "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post")
type_cols <- c(Initial = "darkred", Pre = "#F0C929", Post = "#009E73")

# ---- 1. Import and clean ----
dat <- read.csv(file.path(base_dir, "final_analysis_data.csv"), stringsAsFactors = FALSE) %>%
  mutate(Timepoint = factor(Timepoint, levels = tp_levels),
         Depth     = factor(Depth, levels = c("0-15", "15-30", "30-60")),
         Pre_Post  = factor(Pre_Post, levels = c("Pre", "Post")))

pox_dat <- dat %>%
  filter(!is.na(mean_POXC)) %>%
  mutate(POXC = mean_POXC,
         y    = if (pox_transform == "log") log(POXC) else POXC)

if (any(pox_dat$POXC <= 0)) stop("POXC has zero or negative values; log is not possible")

cat("UIDs per depth and timepoint:\n")
print(pox_dat %>% count(Depth, Timepoint) %>% tidyr::pivot_wider(names_from = Timepoint, values_from = n))

# ---- 2. Diagnostics: raw vs log, residual normality by depth ----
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

par(mfrow = c(2, 3))
for (tr in c("raw", "log")) {
  for (dp in levels(pox_dat$Depth)) {
    d <- filter(pox_dat, Depth == dp)
    resp <- if (tr == "log") log(d$POXC) else d$POXC
    m <- fit_seasonal(d, resp)
    r <- resid(m)
    cat(sprintf("%-5s %-6s Shapiro p = %.4f\n", tr, dp, shapiro.test(r)$p.value))
    qqnorm(r, main = paste(tr, dp)); qqline(r)
  }
}
par(mfrow = c(1, 1))

# ---- 3. Seasonal model, letters, vs Initial, and paired rest-period contrasts ----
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

run_depth <- function(dp) {
  d <- droplevels(filter(pox_dat, Depth == dp))
  m <- fit_seasonal(d, d$y)
  emm <- emmeans(m, ~ Timepoint)
  
  cl <- as.data.frame(suppressWarnings(cld(emm, Letters = letters, adjust = "sidak"))) %>%
    mutate(Depth = dp, Scale = pox_transform, .group = clean_letters(.group))
  
  # every timepoint vs Initial (Initial is the first level)
  dunn <- as.data.frame(summary(contrast(emm, "trt.vs.ctrl", ref = 1),
                                infer = c(TRUE, TRUE))) %>%
    mutate(Depth = dp, Scale = pox_transform)
  
  out <- list(emm = cl, dunnett = dunn, rest = NULL, prepost = NULL)
  
  # paired contrasts need all 8 timepoints (not available for 30-60)
  if (nlevels(d$Timepoint) == length(tp_levels)) {
    out$rest <- as.data.frame(summary(contrast(emm, rest_contrasts, adjust = "sidak"),
                                      infer = c(TRUE, TRUE))) %>%
      mutate(Depth = dp, Scale = pox_transform)
    # overall Pre vs Post: each paired core has one Pre and one Post
    m2 <- lmer(y ~ Pre_Post + (1 | Core_ID), data = filter(d, Paired_TP))
    out$prepost <- as.data.frame(summary(pairs(emmeans(m2, ~ Pre_Post)),
                                         infer = c(TRUE, TRUE))) %>%
      mutate(Depth = dp, Scale = pox_transform)
  }
  out
}

res <- lapply(levels(pox_dat$Depth), run_depth)
names(res) <- levels(pox_dat$Depth)

emm_all     <- bind_rows(lapply(res, `[[`, "emm"))
dunnett_all <- bind_rows(lapply(res, `[[`, "dunnett"))
rest_all    <- bind_rows(lapply(res, `[[`, "rest"))
prepost_all <- bind_rows(lapply(res, `[[`, "prepost"))

print(emm_all); print(dunnett_all); print(rest_all); print(prepost_all)

write.csv(emm_all,     file.path(base_dir, "POXC_seasonal_emmeans.csv"),   row.names = FALSE)
write.csv(dunnett_all, file.path(base_dir, "POXC_vs_Initial.csv"),          row.names = FALSE)
write.csv(rest_all,    file.path(base_dir, "POXC_rest_period_changes.csv"), row.names = FALSE)
write.csv(prepost_all, file.path(base_dir, "POXC_pre_vs_post.csv"),         row.names = FALSE)

# ---- 4. Figure: observed POXC by timepoint with model letters, one per depth ----
plot_dat <- pox_dat %>%
  mutate(Phase = factor(ifelse(is.na(Pre_Post), "Initial", as.character(Pre_Post)),
                        levels = c("Initial", "Pre", "Post")))

letter_pos <- plot_dat %>%
  mutate(Depth = as.character(Depth)) %>%
  group_by(Depth, Timepoint) %>%
  summarise(y_pos = max(POXC) * 1.08, .groups = "drop") %>%
  left_join(dplyr::select(emm_all, Depth, Timepoint, Label = .group),
            by = c("Depth", "Timepoint"))

for (dp in levels(pox_dat$Depth)) {
  d  <- droplevels(filter(plot_dat, Depth == dp))
  lp <- droplevels(filter(letter_pos, Depth == dp))
  
  p <- ggplot(d, aes(Timepoint, POXC, fill = Phase)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
    geom_text(data = lp, aes(Timepoint, y_pos, label = Label),
              inherit.aes = FALSE, size = 4.5, fontface = "bold") +
    scale_fill_manual(values = type_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_bw(base_size = 14) +
    theme(plot.title  = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
          axis.title  = element_text(size = 13, face = "bold")) +
    labs(title = paste0("POXC: Initial Baseline vs Pre/Post Cuts (", dp, " cm)"),
         x = "Timepoint", y = "POXC (mg C/kg soil)", fill = "Timing",
         caption = "Letters: Sidak-adjusted comparisons from the log model, within a depth.")
  
  print(p)
  ggsave(file.path(base_dir, paste0("POXC_", gsub("-", "to", dp), "cm_timepoints_with_letters.png")),
         p, width = 14, height = 7, dpi = 300)
}
