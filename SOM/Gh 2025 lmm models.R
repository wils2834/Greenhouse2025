head(final_analysis_data)
head(long_data)
library(lme4)
library(lmerTest)

# Store all models in a named list
models <- list(
  "POXC 0-15 Pre/Post"        = lmer(mean_POXC ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "0-15", group %in% c("group 1","group 2","group 3"), !is.na(mean_POXC))),
  "POXC 15-30 Pre/Post"       = lmer(mean_POXC ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "15-30", group %in% c("group 1","group 2","group 3"), !is.na(mean_POXC))),
  "PMC 0-15 Pre/Post"         = lmer(mean_ugC.g.day ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "0-15", group %in% c("group 1","group 2","group 3"), !is.na(mean_ugC.g.day))),
  "PMC 15-30 Pre/Post"        = lmer(mean_ugC.g.day ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "15-30", group %in% c("group 1","group 2","group 3"), !is.na(mean_ugC.g.day))),
  "Fine roots 0-15 Pre/Post"  = lmer(Fine_mg ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "0-15", group %in% c("group 1","group 2","group 3"), !is.na(Fine_mg))),
  "Fine roots 15-30 Pre/Post" = lmer(Fine_mg ~ Pre_Post + (1 | group/Core_ID), 
                                     data = final_analysis_data %>% 
                                       filter(Depth == "15-30", group %in% c("group 1","group 2","group 3"), !is.na(Fine_mg))),
  "POXC 0-15 Seasonal"        = lm(mean_POXC ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "0-15", !is.na(mean_POXC)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post")))),
  "POXC 15-30 Seasonal"       = lm(mean_POXC ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "15-30", !is.na(mean_POXC)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post")))),
  "PMC 0-15 Seasonal"         = lm(mean_ugC.g.day ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "0-15", !is.na(mean_ugC.g.day)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post")))),
  "PMC 15-30 Seasonal"        = lm(mean_ugC.g.day ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "15-30", !is.na(mean_ugC.g.day)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post")))),
  "Fine roots 0-15 Seasonal"  = lm(Fine_mg ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "0-15", !is.na(Fine_mg)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post")))),
  "Fine roots 15-30 Seasonal" = lm(Fine_mg ~ Timepoint, 
                                   data = final_analysis_data %>% 
                                     filter(Depth == "15-30", !is.na(Fine_mg)) %>%
                                     mutate(Timepoint = factor(Timepoint, levels = c("Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post","Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post"))))
)

# Loop through all models and produce diagnostics
for (model_name in names(models)) {
  m <- models[[model_name]]
  res <- residuals(m)
  
  cat("\n============================================\n")
  cat(model_name, "\n")
  cat("============================================\n")
  
  # Shapiro-Wilk
  sw <- shapiro.test(res)
  cat("Shapiro-Wilk: W =", round(sw$statistic, 3), ", p =", round(sw$p.value, 4), "\n")
  if (sw$p.value < 0.05) {
    cat("  >> FLAGGED: residuals may not be normal\n")
  } else {
    cat("  >> OK\n")
  }
  
  # Residual range vs mean
  cat("Residual range:", round(min(res), 1), "to", round(max(res), 1), "\n")
  
  # QQ + residual plots
  par(mfrow = c(1, 2))
  qqnorm(res, main = paste("QQ:", model_name))
  qqline(res, col = "red")
  hist(res, main = paste("Residuals:", model_name), xlab = "Residuals", col = "lightblue")
}

par(mfrow = c(1, 1))


#need to incorportate ingrowth core weights with this as well. Maybe have that as a line across a density scheme?
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(patchwork)
library(dplyr)
# ============================================================
# KEY STRUCTURAL CORRECTIONS
# 1. Core group identity properly coded
# 2. 30-60 cm depth only retained for Cut 4 Post
# 3. Mixed model accounts for group structure
# ============================================================

# ============================================================
# 2b. RECODE group AND FILTER DEPTH
# ============================================================

final_analysis_data <- final_analysis_data %>%
  mutate(
    group = case_when(
      Timepoint %in% c("Cut 1 Post", "Cut 2 Pre")  ~ "group 1",
      Timepoint %in% c("Cut 2 Post", "Cut 3 Pre")  ~ "group 2",
      Timepoint %in% c("Cut 3 Post", "Cut 4 Pre")  ~ "group 3",
      Timepoint == "Cut 4 Post"                     ~ "All Cores",
      Timepoint == "Initial"                        ~ "In-Field",
      TRUE ~ NA_character_
    ),
    group = factor(group, levels = c("In-Field", "group 1", "group 2", "group 3", "All Cores")),
    Core_ID = case_when(
      group == "All Cores" ~ paste("AllCores_Rep", Rep_in_Field, sep = "_"),
      group != "In-Field"  ~ paste(group, "Rep", Rep_in_Field, sep = "_"),
      TRUE ~ paste("InField_Rep", Rep_in_Field, sep = "_")
    )
  )
df_model_0to15 <- df_model_0to15 %>%
  mutate(
    cut_number = case_when(
      str_detect(Type_of_Sample, "firstcut")    ~ "cut1",
      str_detect(Type_of_Sample, "secondcut")   ~ "cut2",
      str_detect(Type_of_Sample, "thirdcut")    ~ "cut3",
      str_detect(Type_of_Sample, "termination") ~ "termination",
      TRUE ~ NA_character_
    ),
    Pre_Post = case_when(
      str_detect(Type_of_Sample, "pre")  ~ "Pre",
      str_detect(Type_of_Sample, "post") ~ "Post",
      str_detect(Type_of_Sample, "termination") ~ "Post",  # or drop it, depending on your design
      TRUE ~ NA_character_
    ),
 
    # Core ID = unique physical core (Rep nested in group)
    # This is the unit of repeated measurement
    Core_ID = case_when(
      group == "All Cores" ~ paste("AllCores_Rep", Rep_in_Field, sep = "_"),
      group != "In-Field"  ~ paste(group, "Rep", Rep_in_Field, sep = "_"),
      TRUE ~ paste("InField_Rep", Rep_in_Field, sep = "_")
    )
  ) %>%
  # Remove 30-60 cm EXCEPT at Cut 4 Post
  filter(!(Depth == "30-60" & Timepoint != "Cut 4 Post"))

# Sanity check — each core should appear at most 2 timepoints within group
final_analysis_data %>%
  filter(group %in% c("group 1","group 2","group 3")) %>%
  count(Core_ID, Depth, Timepoint) %>%
  filter(n > 1)  # Should return 0 rows

# ============================================================
# 13. CORRECTED MIXED MODELS
# 
# Old (wrong): (1 | Group_of_Cores) treated block as crossed RE
# New (correct): Core_ID as repeated-measures unit within group
#
# Fixed effects:  Pre_Post (within group, 2 timepoints per core)
# Random effects: (1 | group/Core_ID) — cores nested in groups
#
# NOTE: Cut_Number is fully confounded with group, so you
# cannot include both. Use Pre_Post as the primary treatment
# contrast and group as the grouping structure.
# For a Cut_Number effect you need to compare ACROSS groups
# (different physical cores) — that's a between-group contrast,
# handled separately below.
# ============================================================

df_model_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         group %in% c("group 1", "group 2", "group 3"),
         !is.na(mean_POXC))

# --- Within-group Pre vs Post (paired, repeated measures) ---
m_poxc_within <- lmer(
  mean_POXC ~ Pre_Post + (1 | group/Core_ID),
  data = df_model_0to15
)
summary(m_poxc_within)
anova(m_poxc_within)

# EMMs: Pre vs Post collapsed across groups
emmeans(m_poxc_within, ~ Pre_Post) %>% pairs()

VarCorr(m_poxc_full)

#how does poxc evolve over the whole experiment
df_season_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         !is.na(mean_POXC)) %>%
  mutate(Timepoint = factor(Timepoint, levels = c(
    "Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
    "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post"
  )))

m_poxc_season <- lm(mean_POXC ~ Timepoint, data = df_season_0to15)
summary(m_poxc_season)
emmeans(m_poxc_season, ~ Timepoint) %>% pairs(adjust = "tukey")

# EMMs: pairwise comparisons across timepoints
emmeans(m_poxc_season, ~ Timepoint) %>% pairs()

# Repeat for PMC----
df_pmc_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         group %in% c("group 1","group 2","group 3"),
         !is.na(mean_ugC.g.day))

m_pmc_full <- lmer(
  mean_ugC.g.day ~ Pre_Post + (1 | group/Core_ID),
  data = df_pmc_0to15
)
anova(m_pmc_full)
VarCorr(m_pmc_full)
emmeans(m_pmc_full, ~ Pre_Post) %>% pairs()

#how does pmc evolve over the whole experiment
df_season_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         !is.na(mean_ugC.g.day)) %>%
  mutate(Timepoint = factor(Timepoint, levels = c(
    "Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
    "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post"
  )))

m_pmc_season <- lm(mean_ugC.g.day ~ Timepoint, data = df_season_0to15)
summary(m_pmc_season)
emmeans(m_pmc_season, ~ Timepoint) %>% pairs(adjust = "tukey")

# Repeat for fine roots
df_root_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         group %in% c("group 1","group 2","group 3"),
         !is.na(Fine_mg))

m_fine_full <- lmer(
  Fine_mg ~ Pre_Post + (1 | group/Core_ID),
  data = df_root_0to15
)
anova(m_fine_full)
VarCorr(m_fine_full)
emmeans(m_fine_full, ~ Pre_Post) %>% pairs()

#how do fine roots evolve over the whole experiment
df_season_0to15 <- final_analysis_data %>%
  filter(Depth == "0-15",
         !is.na(Fine_mg)) %>%
  mutate(Timepoint = factor(Timepoint, levels = c(
    "Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
    "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post"
  )))

m_fineoroot_season <- lm(Fine_mg ~ Timepoint, data = df_season_0to15)
summary(m_fineoroot_season)
emmeans(m_fineoroot_season, ~ Timepoint) %>% pairs(adjust = "tukey")

# ============================================================
# CUT 4 POST SPECIAL — all three depths available
# Compare depth profiles at termination across all groups
# ============================================================

# Cut 4 Post depth profile — 0-15 and 15-30 only (30-60 excluded, 
# only available for Group 3 cores so confounded with group)

df_cut4 <- final_analysis_data %>%
  filter(Timepoint == "Cut 4 Post",
         Depth != "30-60",
         !is.na(mean_POXC))

# POXC depth profile at termination
m_poxc_depth <- lmer(
  mean_POXC ~ Depth + (1 | Group_of_Cores/Rep_in_Field),
  data = df_cut4
)
summary(m_poxc_depth)
emmeans(m_poxc_depth, ~ Depth) %>% pairs()

m_poxc_end <- lmer(
  mean_POXC ~ Group_of_Cores + (1 | Depth/Rep_in_Field),
  data = df_cut4
)
summary(m_poxc_end)
emmeans(m_poxc_end, ~ Group_of_Cores) %>% pairs()

# PMC depth profile at termination
df_cut4_pmc <- final_analysis_data %>%
  filter(Timepoint == "Cut 4 Post",
         Depth != "30-60",
         !is.na(mean_ugC.g.day))

m_pmc_depth <- lmer(
  mean_ugC.g.day ~ Depth + (1 | Group_of_Cores/Rep_in_Field),
  data = df_cut4_pmc
)
summary(m_pmc_depth)
emmeans(m_pmc_depth, ~ Depth) %>% pairs()

m_pmc_end <- lmer(
  mean_ugC.g.day ~ Group_of_Cores + (1 | Depth/Rep_in_Field),
  data = df_cut4_pmc
)
summary(m_pmc_end)
emmeans(m_pmc_end, ~ Group_of_Cores) %>% pairs()

# ============================================================
# UPDATED FIGURES — Reflect group structure in x-axis
# ============================================================
library(dplyr)

plot_data <- final_analysis_data %>%
  filter(Depth == "0-15") %>%
  group_by(Timepoint) %>%
  summarise(
    POXC  = mean(mean_POXC, na.rm = TRUE),
    PMC   = mean(mean_ugC.g.day, na.rm = TRUE),
    Roots = mean(Fine_mg, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = c(
      "Initial",
      "Cut 1 Post", "Cut 2 Pre",
      "Cut 2 Post", "Cut 3 Pre",
      "Cut 3 Post", "Cut 4 Pre",
      "Cut 4 Post"
    )),
    Time_num = as.numeric(Timepoint)
  )
p_poxc <- ggplot(plot_data, aes(x = Time_num, y = POXC)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = plot_data$Time_num,
    labels = plot_data$Timepoint
  ) +
  labs(y = "POXC", x = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_pmc <- ggplot(plot_data, aes(x = Time_num, y = PMC)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = plot_data$Time_num,
    labels = plot_data$Timepoint
  ) +
  labs(y = "PMC", x = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_roots <- ggplot(plot_data, aes(x = Time_num, y = Roots)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = plot_data$Time_num,
    labels = plot_data$Timepoint
  ) +
  labs(y = "Fine roots (mg)", x = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# Relabel x-axis to show group bands clearly
# Add vertical separators between groups on time series plots

group_bands <- tibble(
  xmin = c(0.5, 2.5, 4.5),
  xmax = c(2.5, 4.5, 6.5),
  group = c("group 1", "group 2", "group 3"),
  fill = c("hotpink", "olivedrab1", "lightslateblue")
)

# Updated time series with group shading (add to p_poxc, p_pmc, p_roots)
add_group_bands <- function(p) {
  p +
    # Group shading bands
    annotate("rect", xmin=1.5, xmax=3.5, ymin=-Inf, ymax=Inf,
             fill="hotpink", alpha=0.25) +
    annotate("rect", xmin=3.5, xmax=5.5, ymin=-Inf, ymax=Inf,
             fill="olivedrab1", alpha=0.25) +
    annotate("rect", xmin=5.5, xmax=7.5, ymin=-Inf, ymax=Inf,
             fill="lightslateblue", alpha=0.25) +
    # Highlight Initial and Cut 4 Post
    annotate("rect", xmin=0.5, xmax=1.5, ymin=-Inf, ymax=Inf,
             fill="gold", alpha=0.3) +
    annotate("rect", xmin=7.5, xmax=8.5, ymin=-Inf, ymax=Inf,
             fill="darkred", alpha=0.3) +
    # Group labels
    annotate("text", x=2.5, y=Inf, label="Group 1", vjust=1.5,
             size=3, color="black") +
    annotate("text", x=4.5, y=Inf, label="Group 2", vjust=1.5,
             size=3, color="black") +
    annotate("text", x=6.5, y=Inf, label="Group 3", vjust=1.5,
             size=3, color="black") +
    # Labels for highlighted timepoints
    annotate("text", x=1, y=Inf, label="Initial", vjust=1.5,
             size=3, color="black") +
    annotate("text", x=8, y=Inf, label="Termination", vjust=1.5,
             size=3, color="black")
}
library(patchwork)

p_poxc_banded  <- add_group_bands(p_poxc)
p_pmc_banded   <- add_group_bands(p_pmc)
p_roots_banded <- add_group_bands(p_roots)

fig_timeseries_corrected <- 
  p_poxc_banded / p_pmc_banded / p_roots_banded +
  plot_annotation(
    title    = "Soil Carbon Pools & Root Biomass: Defoliation Pulse Response at 0-15cm",
    subtitle = "Shaded bands = same physical core group",
    theme    = theme(
      plot.title    = element_text(face="bold", size=14),
      plot.subtitle = element_text(size=10, color="black")
    )
  )

fig_timeseries_corrected


# ============================================================
# HELPER FUNCTIONS
# ============================================================

get_cld <- function(model, depth_label) {
  emm <- emmeans(model, ~ Timepoint)
  cld_out <- cld(emm, adjust = "tukey", Letters = letters) %>%
    as.data.frame() %>%
    mutate(Depth = depth_label,
           .group = trimws(.group))
  return(cld_out)
}

timepoint_levels <- c(
  "Initial", "Cut 1 Post", "Cut 2 Pre", "Cut 2 Post",
  "Cut 3 Pre", "Cut 3 Post", "Cut 4 Pre", "Cut 4 Post"
)

# ============================================================
# PAIRED PRE/POST MODELS — both depths
# ============================================================

for (depth in c("0-15", "15-30")) {
  cat("\n\n====", depth, "cm ====\n")
  
  # POXC
  df_poxc <- final_analysis_data %>%
    filter(Depth == depth,
           group %in% c("group 1", "group 2", "group 3"),
           !is.na(mean_POXC))
  m <- lmer(mean_POXC ~ Pre_Post + (1 | group/Core_ID), data = df_poxc)
  cat("\nPOXC Pre/Post —", depth, "\n")
  print(anova(m))
  print(emmeans(m, ~ Pre_Post) %>% pairs())
  
  # PMC
  df_pmc <- final_analysis_data %>%
    filter(Depth == depth,
           group %in% c("group 1", "group 2", "group 3"),
           !is.na(mean_ugC.g.day))
  m <- lmer(mean_ugC.g.day ~ Pre_Post + (1 | group/Core_ID), data = df_pmc)
  cat("\nPMC Pre/Post —", depth, "\n")
  print(anova(m))
  print(emmeans(m, ~ Pre_Post) %>% pairs())
  
  # Fine roots
  df_root <- final_analysis_data %>%
    filter(Depth == depth,
           group %in% c("group 1", "group 2", "group 3"),
           !is.na(Fine_mg))
  m <- lmer(Fine_mg ~ Pre_Post + (1 | group/Core_ID), data = df_root)
  cat("\nFine roots Pre/Post —", depth, "\n")
  print(anova(m))
  print(emmeans(m, ~ Pre_Post) %>% pairs())
}

# ============================================================
# SEASONAL TRAJECTORY MODELS + CLD — both depths mirrored
# ============================================================

cld_list <- list()

for (depth in c("0-15", "15-30")) {
  cat("\n\n====", depth, "cm — Seasonal ====\n")
  
  df_season <- final_analysis_data %>%
    filter(Depth == depth) %>%
    mutate(Timepoint = factor(Timepoint, levels = timepoint_levels))
  
  # POXC
  df_s_poxc <- df_season %>% filter(!is.na(mean_POXC))
  m_poxc <- lm(mean_POXC ~ Timepoint, data = df_s_poxc)
  cat("\nPOXC seasonal —", depth, "\n")
  print(summary(m_poxc))
  cld_list[[paste0("POXC_", depth)]] <- get_cld(m_poxc, depth)
  
  # PMC
  df_s_pmc <- df_season %>% filter(!is.na(mean_ugC.g.day))
  m_pmc <- lm(mean_ugC.g.day ~ Timepoint, data = df_s_pmc)
  cat("\nPMC seasonal —", depth, "\n")
  print(summary(m_pmc))
  cld_list[[paste0("PMC_", depth)]] <- get_cld(m_pmc, depth)
  
  # Fine roots
  df_s_root <- df_season %>% filter(!is.na(Fine_mg))
  m_root <- lm(Fine_mg ~ Timepoint, data = df_s_root)
  cat("\nFine roots seasonal —", depth, "\n")
  print(summary(m_root))
  cld_list[[paste0("Roots_", depth)]] <- get_cld(m_root, depth)
}

# ============================================================
# BOXPLOTS WITH CLD — faceted side by side by depth
# ============================================================

make_boxplot <- function(var, var_name, y_lab, cld_list, raw_data) {
  
  cld_combined <- bind_rows(
    cld_list[[paste0(var_name, "_0-15")]],
    cld_list[[paste0(var_name, "_15-30")]]
  ) %>%
    mutate(Timepoint = factor(Timepoint, levels = timepoint_levels),
           Depth = factor(Depth, levels = c("0-15", "15-30")))
  
  df_plot <- raw_data %>%
    filter(Depth %in% c("0-15", "15-30"),
           !is.na(.data[[var]])) %>%
    mutate(
      Timepoint = factor(Timepoint, levels = timepoint_levels),
      Depth = factor(Depth, levels = c("0-15", "15-30")),
      Type = case_when(
        Timepoint == "Initial"               ~ "Initial",
        grepl("Pre",  as.character(Timepoint)) ~ "Pre",
        grepl("Post", as.character(Timepoint)) ~ "Post",
        TRUE ~ "Other"
      )
    )
  
  cld_pos <- df_plot %>%
    group_by(Timepoint, Depth) %>%
    summarise(y_pos = max(.data[[var]], na.rm = TRUE) * 1.08,
              .groups = "drop") %>%
    left_join(cld_combined %>% dplyr::select(Timepoint, Depth, .group),
              by = c("Timepoint", "Depth"))
  
  ggplot(df_plot, aes(x = Timepoint, y = .data[[var]])) +
    geom_boxplot(aes(fill = Type), alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
    geom_text(data = cld_pos,
              aes(x = Timepoint, y = y_pos, label = .group),
              inherit.aes = FALSE, size = 3, fontface = "bold") +
    facet_wrap(~ Depth, ncol = 2, labeller = label_both) +
    scale_fill_manual(values = c("Initial" = "indianred", "Pre" = "#E1BE6A", "Post" = "#40B0A6", "Other" = "grey80")) +
    labs(y = y_lab, x = NULL, title = y_lab, fill = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom",
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold"))
}
fig_poxc  <- make_boxplot("mean_POXC",      "POXC",  "POXC (mg/kg)",       cld_list, final_analysis_data)
fig_pmc   <- make_boxplot("mean_ugC.g.day", "PMC",   "PMC (µgC/g/day)",    cld_list, final_analysis_data)
fig_roots <- make_boxplot("Fine_mg",        "Roots", "Fine root mass (mg)", cld_list, final_analysis_data)

fig_poxc
fig_pmc
fig_roots

ggsave("fig_poxc_boxplot.png",  fig_poxc,  width = 12, height = 6, dpi = 300)
ggsave("fig_pmc_boxplot.png",   fig_pmc,   width = 12, height = 6, dpi = 300)
ggsave("fig_roots_boxplot.png", fig_roots, width = 12, height = 6, dpi = 300)

# ============================================================
# TIME SERIES — 0-15 only with group bands + highlighted endpoints
# ============================================================

add_group_bands <- function(p) {
  p +
    annotate("rect", xmin=0.5, xmax=1.5, ymin=-Inf, ymax=Inf,
             fill="gold", alpha=0.2) +
    annotate("rect", xmin=1.5, xmax=3.5, ymin=-Inf, ymax=Inf,
             fill="hotpink", alpha=0.2) +
    annotate("rect", xmin=3.5, xmax=5.5, ymin=-Inf, ymax=Inf,
             fill="olivedrab1", alpha=0.2) +
    annotate("rect", xmin=5.5, xmax=7.5, ymin=-Inf, ymax=Inf,
             fill="lightslateblue", alpha=0.2) +
    annotate("rect", xmin=7.5, xmax=8.5, ymin=-Inf, ymax=Inf,
             fill="darkred", alpha=0.2) +
    annotate("text", x=1,   y=Inf, label="Initial",     vjust=1.5, size=2.8, color="grey40") +
    annotate("text", x=2.5, y=Inf, label="Group 1",     vjust=1.5, size=2.8, color="grey40") +
    annotate("text", x=4.5, y=Inf, label="Group 2",     vjust=1.5, size=2.8, color="grey40") +
    annotate("text", x=6.5, y=Inf, label="Group 3",     vjust=1.5, size=2.8, color="grey40") +
    annotate("text", x=8,   y=Inf, label="Termination", vjust=1.5, size=2.8, color="grey40")
}

plot_data <- final_analysis_data %>%
  filter(Depth == "0-15") %>%
  group_by(Timepoint) %>%
  summarise(
    POXC  = mean(mean_POXC,      na.rm = TRUE),
    PMC   = mean(mean_ugC.g.day, na.rm = TRUE),
    Roots = mean(Fine_mg,        na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = timepoint_levels),
    Time_num  = as.numeric(Timepoint)
  )

make_line <- function(y_var, y_lab) {
  ggplot(plot_data, aes(x = Time_num, y = .data[[y_var]])) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_x_continuous(breaks = plot_data$Time_num,
                       labels = plot_data$Timepoint) +
    labs(y = y_lab, x = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

fig_timeseries <-
  add_group_bands(make_line("POXC",  "POXC (mg/kg)")) /
  add_group_bands(make_line("PMC",   "PMC (µgC/g/day)")) /
  add_group_bands(make_line("Roots", "Fine root mass (mg)")) +
  plot_annotation(
    title    = "Soil Carbon Pools & Root Biomass: Defoliation Pulse Response",
    subtitle = "Gold = Initial & Termination | Shaded bands = same physical core group",
    theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                     plot.subtitle = element_text(size = 10, color = "grey40"))
  )

fig_timeseries
ggsave("fig_timeseries.png", fig_timeseries, width = 10, height = 12, dpi = 300)

plot_data2 <- final_analysis_data %>%
  filter(Depth == "15-30") %>%
  group_by(Timepoint) %>%
  summarise(
    POXC  = mean(mean_POXC,      na.rm = TRUE),
    PMC   = mean(mean_ugC.g.day, na.rm = TRUE),
    Roots = mean(Fine_mg,        na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = timepoint_levels),
    Time_num  = as.numeric(Timepoint)
  )

make_line <- function(y_var, y_lab) {
  ggplot(plot_data2, aes(x = Time_num, y = .data[[y_var]])) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_x_continuous(breaks = plot_data2$Time_num,
                       labels = plot_data2$Timepoint) +
    labs(y = y_lab, x = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

fig_timeseries2 <-
  add_group_bands(make_line("POXC",  "POXC (mg/kg)")) /
  add_group_bands(make_line("PMC",   "PMC (µgC/g/day)")) /
  add_group_bands(make_line("Roots", "Fine root mass (mg)")) +
  plot_annotation(
    title    = "Soil Carbon Pools & Root Biomass: Defoliation Pulse Response",
    subtitle = "Gold = Initial & Termination | Shaded bands = same physical core group",
    theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                     plot.subtitle = element_text(size = 10, color = "black"))
  )

fig_timeseries2

#ingrowth trying----
library(ggplot2)
library(dplyr)

rootsgh$total_mg <- as.numeric(as.character(rootsgh$total_mg))
rootsgh$Date_Collected <- as.Date(rootsgh$Date_Collected, format = "%m/%d/%Y")

# All individual core values (depths summed, but one point per rep per group per timepoint)
soil_points <- rootsgh %>%
  filter(Depth %in% c("0-15", "15-30"), !is.na(total_mg)) %>%
  group_by(Type_of_Sample, Date_Collected, Group_of_Cores, Rep_in_Field) %>%
  summarise(total_mg_combined = sum(total_mg), .groups = "drop") %>%
  mutate(Type_of_Sample = factor(Type_of_Sample, levels = c(
    "1daypost-firstcut", "1daypre-secondcut", "1daypost-secondcut",
    "1daypre-thirdcut",  "1daypost-thirdcut", "1daypre-termination", "termination"
  ))) %>%
  arrange(Date_Collected)

ingrowth_points <- rootsgh %>%
  filter(Depth == "Ingrowth", !is.na(total_mg)) %>%
  arrange(Date_Collected)

library(lubridate)

# 1. Filter and Clean Data
plot_data <- rootsgh %>%
  filter(Depth == "Ingrowth") %>%
  # Ensure dates are in Date format (adjust format string if necessary)
  mutate(
    Date_Installed = mdy(Date_Installed),
    Date_Collected = as.Date(Date_Collected),
    # Create a label for the interval to make the X-axis readable
    Date_Label = paste(Date_Installed, "to", Date_Collected)
  )

# 2. Plot: Total mg by Collection Date
ggplot(plot_data, aes(x = Date_Collected, y = total_mg, color = Type_of_Sample)) +
  geom_boxplot(aes(group = Date_Collected), outlier.alpha = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.7) +
  labs(
    title = "Ingrowth Core Biomass by Collection Date",
    x = "Date Collected",
    y = "Total Biomass (mg)",
    color = "Sample Type"
  ) +
  theme_minimal()

roots_duration <- rootsgh %>%
  filter(Depth == "Ingrowth") %>%
  mutate(
    # Convert characters to Date objects
    Date_Installed = mdy(Date_Installed), 
    Date_Collected = as.Date(Date_Collected),
    
    # Calculate difference in days
    Days_in_Ground = as.numeric(Date_Collected - Date_Installed),
    
    # Optional: Calculate growth rate (mg per day)
    mg_per_day = total_mg / Days_in_Ground
  )

head(roots_duration %>% dplyr::select(UID, Date_Installed, Date_Collected, Days_in_Ground, total_mg))

ggplot(roots_duration, aes(x = Days_in_Ground, y = total_mg, color = Type_of_Sample)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) + # Adds a trend line
  labs(
    title = "Root Biomass Accumulation Over Time",
    x = "Days in Ground",
    y = "Total Biomass (mg)"
  ) +
  theme_minimal()
# 1. Prepare Ingrowth with Durations
ingrowth_points <- rootsgh %>%
  filter(Depth == "Ingrowth", !is.na(total_mg)) %>%
  mutate(
    Date_Installed = mdy(Date_Installed),
    Date_Collected = as.Date(Date_Collected),
    Days_in_Ground = as.numeric(Date_Collected - Date_Installed),
    mg_per_day = total_mg / Days_in_Ground
  ) %>%
  arrange(Date_Collected)

# 2. Update Ingrowth Means to include average duration
ingrowth_means <- ingrowth_points %>%
  group_by(Type_of_Sample, Date_Collected) %>%
  summarise(
    mean_mg = mean(total_mg), 
    avg_days = mean(Days_in_Ground),
    .groups = "drop"
  )
ggplot() +
  # --- SOIL DATA (Standing Stock) ---
  geom_jitter(data = soil_points,
              aes(x = Date_Collected, y = total_mg_combined),
              color = "#3266ad", alpha = 0.4, width = 0.8, size = 2) +
  geom_line(data = soil_means,
            aes(x = Date_Collected, y = mean_mg, color = "Standing stock (0–30 cm)"),
            linewidth = 1) +
  geom_point(data = soil_means,
             aes(x = Date_Collected, y = mean_mg, color = "Standing stock (0–30 cm)"),
             size = 3) +
  
  # --- INGROWTH DATA ---
  geom_jitter(data = ingrowth_points,
              aes(x = Date_Collected, y = total_mg),
              color = "#2d7a3c", alpha = 0.4, width = 0.8, size = 2, shape = 17) +
  geom_line(data = ingrowth_means,
            aes(x = Date_Collected, y = mean_mg, color = "Ingrowth cores"),
            linewidth = 1, linetype = "dashed") +
  geom_point(data = ingrowth_means,
             aes(x = Date_Collected, y = mean_mg, color = "Ingrowth cores"),
             size = 3, shape = 17) +
  
  # --- DURATION LABELS ---
  # This adds the "X days" text above the green ingrowth points
  geom_text(data = ingrowth_means,
            aes(x = Date_Collected, y = mean_mg, 
                label = paste0(round(avg_days), " days")),
            vjust = -1.5, size = 3.5, color = "#2d7a3c", fontface = "bold") +
  
  # --- FORMATTING ---
  geom_vline(xintercept = as.Date(c("2025-05-31", "2025-06-28", "2025-07-26", "2025-08-22")),
             linetype = "dotted", color = "gray50", linewidth = 0.7) +
  scale_color_manual(values = c(
    "Standing stock (0–30 cm)" = "#3266ad",
    "Ingrowth cores"           = "#2d7a3c"
  )) +
  scale_x_date(date_labels = "%b %d", date_breaks = "2 weeks") +
  labs(x = NULL, y = "Root biomass (mg)", color = NULL,
       title = "Root Biomass & Ingrowth Duration",
       subtitle = "Labels indicate the number of days ingrowth cores were in the ground") +
  theme_classic() +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 45, hjust = 1))

library(ggplot2)
library(dplyr)

# Prep data — one row per core per pre/post, 0-15 only
slope_data <- final_analysis_data %>%
  filter(Depth == "0-15",
         group %in% c("group 1", "group 2", "group 3"),
         !is.na(mean_POXC), !is.na(mean_ugC.g.day)) %>%
  mutate(
    Pre_Post = factor(Pre_Post, levels = c("Pre", "Post")),
    group = factor(group, levels = c("group 1", "group 2", "group 3"))
  )

# POXC slope graph
p_poxc_slope <- ggplot(slope_data, 
                       aes(x = Pre_Post, y = mean_POXC, 
                           group = Core_ID, color = group)) +
  geom_line(alpha = 0.5, linewidth = 0.8) +
  geom_point(size = 2.5, alpha = 0.8) +
  # Group mean overlay
  stat_summary(aes(group = group, color = group),
               fun = mean, geom = "line",
               linewidth = 1.5, linetype = "solid") +
  stat_summary(aes(group = group, color = group),
               fun = mean, geom = "point",
               size = 4, shape = 18) +
  facet_wrap(~ group, ncol = 3) +
  scale_color_manual(values = c(
    "group 1" = "#E1BE6A",
    "group 2" = "#40B0A6",
    "group 3" = "#7B4FA6"
  )) +
  labs(y = "POXC (mg/kg)", x = NULL,
       title = "POXC: Pre vs. Post defoliation by cutting interval",
       subtitle = "Thin lines = individual cores | Diamond = group mean") +
  theme_bw() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold"))

# PMC slope graph
p_pmc_slope <- ggplot(slope_data,
                      aes(x = Pre_Post, y = mean_ugC.g.day,
                          group = Core_ID, color = group)) +
  geom_line(alpha = 0.5, linewidth = 0.8) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_summary(aes(group = group, color = group),
               fun = mean, geom = "line",
               linewidth = 1.5, linetype = "solid") +
  stat_summary(aes(group = group, color = group),
               fun = mean, geom = "point",
               size = 4, shape = 18) +
  facet_wrap(~ group, ncol = 3) +
  scale_color_manual(values = c(
    "group 1" = "#E1BE6A",
    "group 2" = "#40B0A6",
    "group 3" = "#7B4FA6"
  )) +
  labs(y = "PMC (µgC/g/day)", x = NULL,
       title = "PMC: Pre vs. Post defoliation by cutting interval",
       subtitle = "Thin lines = individual cores | Diamond = group mean") +
  theme_bw() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold"))

library(patchwork)
p_poxc_slope / p_pmc_slope

ggsave("fig_slopegraph.png", p_poxc_slope / p_pmc_slope,
       width = 10, height = 8, dpi = 300)


