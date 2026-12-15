library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(patchwork)
library(dplyr)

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
  
  df_poxc <- final_analysis_data %>%
    filter(Depth == depth,
           group %in% c("group 1", "group 2", "group 3"),
           !is.na(mean_POXC))
  m <- lmer(mean_POXC ~ Pre_Post + (1 | group/Core_ID), data = df_poxc)
  cat("\nPOXC Pre/Post —", depth, "\n")
  print(anova(m))
  print(emmeans(m, ~ Pre_Post) %>% pairs())
  
  df_pmc <- final_analysis_data %>%
    filter(Depth == depth,
           group %in% c("group 1", "group 2", "group 3"),
           !is.na(mean_ugC.g.day))
  m <- lmer(mean_ugC.g.day ~ Pre_Post + (1 | group/Core_ID), data = df_pmc)
  cat("\nPMC Pre/Post —", depth, "\n")
  print(anova(m))
  print(emmeans(m, ~ Pre_Post) %>% pairs())
  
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
# TERMINATION GROUP COMPARISON — do groups diverge by end?
# ============================================================

cat("\n\n============================================================\n")
cat("TERMINATION (Cut 4 Post) — group comparison, all cores\n")
cat("============================================================\n")

for (depth in c("0-15", "15-30")) {
  cat("\n\n====", depth, "cm — Termination ====\n")
  
  df_term <- final_analysis_data %>%
    filter(Timepoint == "Cut 4 Post", Depth == depth)
  
  # POXC
  df_t_poxc <- df_term %>% filter(!is.na(mean_POXC))
  
  if (nrow(df_t_poxc) > 0 && length(unique(df_t_poxc$group)) > 1) {
    m_term <- lm(mean_POXC ~ group, data = df_t_poxc)
    cat("\nPOXC at termination —", depth, "\n")
    print(summary(m_term))
    print(emmeans(m_term, ~ group) %>% pairs(adjust = "tukey"))
  } else {
    cat("\nPOXC at termination —", depth, ": skipped (only one group)\n")
  }
  
  # PMC
  df_t_pmc <- df_term %>% filter(!is.na(mean_ugC.g.day))
  
  if (nrow(df_t_pmc) > 0 && length(unique(df_t_pmc$group)) > 1) {
    m_term <- lm(mean_ugC.g.day ~ group, data = df_t_pmc)
    cat("\nPMC at termination —", depth, "\n")
    print(summary(m_term))
    print(emmeans(m_term, ~ group) %>% pairs(adjust = "tukey"))
  } else {
    cat("\nPMC at termination —", depth, ": skipped (only one group)\n")
  }
  
  # Fine roots
  df_t_root <- df_term %>% filter(!is.na(Fine_mg))
  
  if (nrow(df_t_root) > 0 && length(unique(df_t_root$group)) > 1) {
    m_term <- lm(Fine_mg ~ group, data = df_t_root)
    cat("\nFine roots at termination —", depth, "\n")
    print(summary(m_term))
    print(emmeans(m_term, ~ group) %>% pairs(adjust = "tukey"))
  } else {
    cat("\nFine roots at termination —", depth, ": skipped (only one group)\n")
  }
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
  
  df_s_poxc <- df_season %>% filter(!is.na(mean_POXC))
  m_poxc <- lm(mean_POXC ~ Timepoint, data = df_s_poxc)
  cat("\nPOXC seasonal —", depth, "\n")
  print(summary(m_poxc))
  cld_list[[paste0("POXC_", depth)]] <- get_cld(m_poxc, depth)
  
  df_s_pmc <- df_season %>% filter(!is.na(mean_ugC.g.day))
  m_pmc <- lm(mean_ugC.g.day ~ Timepoint, data = df_s_pmc)
  cat("\nPMC seasonal —", depth, "\n")
  print(summary(m_pmc))
  cld_list[[paste0("PMC_", depth)]] <- get_cld(m_pmc, depth)
  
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
        Timepoint == "Initial"                 ~ "Initial",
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
    scale_fill_manual(values = c(
      "Initial" = "indianred",
      "Pre"     = "#E1BE6A",
      "Post"    = "#40B0A6",
      "Other"   = "grey80"
    )) +
    labs(y = y_lab, x = NULL, title = y_lab, fill = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom",
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold"))
}

fig_poxc  <- make_boxplot("mean_POXC",      "POXC",  "POXC (mg/kg)",        cld_list, final_analysis_data)
fig_pmc   <- make_boxplot("mean_ugC.g.day", "PMC",   "PMC (µgC/g/day)",     cld_list, final_analysis_data)
fig_roots <- make_boxplot("Fine_mg",        "Roots", "Fine root mass (mg)",  cld_list, final_analysis_data)

fig_poxc
fig_pmc
fig_roots

ggsave("fig_poxc_boxplot.png",  fig_poxc,  width = 12, height = 6, dpi = 300)
ggsave("fig_pmc_boxplot.png",   fig_pmc,   width = 12, height = 6, dpi = 300)
ggsave("fig_roots_boxplot.png", fig_roots, width = 12, height = 6, dpi = 300)

# ============================================================
# TIME SERIES — group bands, both depths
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

make_timeseries_plot <- function(plot_data, depth_label) {
  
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
  
  add_group_bands(make_line("POXC",  "POXC (mg/kg)")) /
    add_group_bands(make_line("PMC",   "PMC (µgC/g/day)")) /
    add_group_bands(make_line("Roots", "Fine root mass (mg)")) +
    plot_annotation(
      title    = paste("Soil Carbon Pools & Root Biomass:", depth_label),
      subtitle = "Shaded bands = same physical core group",
      theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                       plot.subtitle = element_text(size = 10, color = "grey40"))
    )
}

summarise_depth <- function(depth) {
  final_analysis_data %>%
    filter(Depth == depth) %>%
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
}

fig_timeseries  <- make_timeseries_plot(summarise_depth("0-15"),  "0–15 cm")
fig_timeseries2 <- make_timeseries_plot(summarise_depth("15-30"), "15–30 cm")

fig_timeseries
fig_timeseries2

ggsave("fig_timeseries_0-15.png",  fig_timeseries,  width = 10, height = 12, dpi = 300)
ggsave("fig_timeseries_15-30.png", fig_timeseries2, width = 10, height = 12, dpi = 300)

#this is poxc vs pmc
ggplot(final_analysis_data, aes(x = mean_POXC, y = mean_ugC.g.day, color = Cut_Number)) +
  geom_point(aes(shape = Pre_Post), size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", color = "black") +
  theme_minimal() +
  labs(title = "Labile vs Recalcitrant Compounds",
       x = "moles permanagate reduced per kg of soil", 
       y = "mean ugC.g.day")
