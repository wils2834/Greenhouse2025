rootsgh <- read.csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\2025_GH_ROOT_SW - Weights.csv")
poxcgh <- read.csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\POXC2025\\Allruns2025POXC.csv")
pmcgh <- read.csv("C:\\Users\\swils\\Downloads\\01 Projects\\Root Greenhouse 2025\\PMC2025\\PMC_DR2025_all_calcsBadjustedmeans.csv")
#colnames(rootsgh)
#colnames(poxcgh)
#colnames(pmcgh)

#head(rootsgh)
#head(poxcgh)
#head(pmcgh)

library(dplyr)
library(lubridate)
library(tidyr)

# 1. Helper function to standardize types and trim strings
clean_metadata <- function(df) {
  df %>%
    mutate(across(where(is.character), trimws)) %>%
    mutate(
      UID = as.character(UID),
      Group_of_Cores = as.character(Group_of_Cores),
      Rep_in_Field = as.character(Rep_in_Field)
    )
}

# 2. Apply cleaning and fix the Roots Timing column
# Roots uses 'Type_of_Sample' for timing, so we create a 'Timing' column to match others
rootsgh_prep <- clean_metadata(rootsgh) %>%
  mutate(Timing = Type_of_Sample) %>%
  dplyr::select(-Date_Installed, -X, -X.1)

poxcgh_prep <- clean_metadata(poxcgh)
pmcgh_prep  <- clean_metadata(pmcgh)

# 3. Aggregate POXC Replicates
poxc_avg <- poxcgh_prep %>%
  group_by(UID, Depth, Timing, Type_of_Sample, Date_Collected, Rep_in_Field, Group_of_Cores) %>%
  summarize(mean_POXC = mean(Avg_runs, na.rm = TRUE), .groups = "drop")

# 4. Final Merge (Joining by UID only to prevent data loss)
merged_all <- poxc_avg %>%
  left_join(rootsgh_prep %>% dplyr::select(UID, Dry_Weight_Total, Fine_Weight, Coarse_Weight, total_mg, Fine_mg, Coarse_mg, Ground_Fine), by = "UID") %>%
  left_join(pmcgh_prep %>% dplyr::select(UID, mean_ugC.g.day), by = "UID")

# 5. Apply the Time Scale Logic to the Final Merged Set
final_analysis_data <- merged_all %>%
  mutate(
    # Basic factor leveling
    Depth          = factor(Depth, levels = c("0-15", "15-30", "30-60")),
    Date_Collected = mdy(Date_Collected),
    Rep_in_Field   = factor(Rep_in_Field),
    Group_of_Cores = factor(Group_of_Cores),
    
    # Logic for Cut Number (Handling both 'Timing' and root-specific strings)
    Cut_Number = case_when(
      grepl("in field|pre-collection", Timing, ignore.case = TRUE) ~ "Initial",
      grepl("post 1|firstcut", Timing, ignore.case = TRUE) ~ "Cut 1",
      grepl("pre 2|post 2", Timing, ignore.case = TRUE) ~ "Cut 2",
      grepl("pre 3|post 3", Timing, ignore.case = TRUE) ~ "Cut 3",
      grepl("pre 4|post 4", Timing, ignore.case = TRUE) ~ "Cut 4",
      TRUE ~ "Other"
    ),
    
    # Logic for Pre vs Post
    Pre_Post = case_when(
      grepl("in field|pre-collection", Timing, ignore.case = TRUE) ~ "Initial",
      grepl("^pre", Timing, ignore.case = TRUE) ~ "Pre",
      grepl("post", Timing, ignore.case = TRUE) ~ "Post",
      TRUE ~ "Unknown"
    ),
    
    # Create the combined Timepoint label
    Timepoint = if_else(Pre_Post == "Initial", "Initial", paste(Cut_Number, Pre_Post)),
    
    # Chronological Ordering
    Timepoint = factor(Timepoint, levels = c(
      "Initial",
      "Cut 1 Post",
      "Cut 2 Pre", "Cut 2 Post",
      "Cut 3 Pre", "Cut 3 Post",
      "Cut 4 Pre", "Cut 4 Post"
    ))
  )

# 6. Verify result
head(final_analysis_data)

final_analysis_data <- final_analysis_data %>%
  filter(is.na(mean_ugC.g.day) | mean_ugC.g.day >= 0)

#graphing----
library(ggplot2)

# 1. Prepare the long data with proper type conversion
long_data <- final_analysis_data %>%
  # Select metadata + the 3 main metrics
  select(UID, Depth, Timing, Type_of_Sample, Date_Collected, 
         Rep_in_Field, Group_of_Cores, Cut_Number, Pre_Post, Timepoint,
         mean_POXC, mean_ugC.g.day, total_mg) %>%
  # FORCE metrics to be numeric before pivoting
  mutate(
    mean_POXC      = as.numeric(mean_POXC),
    mean_ugC.g.day = as.numeric(mean_ugC.g.day),
    total_mg       = as.numeric(total_mg)
  ) %>%
  # Now pivot will work because they are all <double>
  pivot_longer(cols = c(mean_POXC, mean_ugC.g.day, total_mg), 
               names_to = "Metric", 
               values_to = "Value") %>%
  # Filter for your Pre/Post comparison
  filter(Pre_Post %in% c("Pre", "Post"), !is.na(Value))

# 2. Cumulative Density Plot
ggplot(long_data, aes(x = Value, fill = Pre_Post)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Metric, scales = "free") +
  theme_bw() +
  scale_fill_manual(values = c("Pre" = "#E69F00", "Post" = "#56B4E9")) +
  labs(title = "Cumulative Density: Pre vs Post Management",
       subtitle = "Shift in distributions across all soil metrics",
       x = "Measurement Value", y = "Density")
# Filter for First Cut vs Last Cut
long_data_all <- final_analysis_data %>%
  select(UID, Depth, Timing, Group_of_Cores, Cut_Number, Pre_Post, Timepoint,
         mean_POXC, mean_ugC.g.day, total_mg) %>%
  mutate(across(c(mean_POXC, mean_ugC.g.day, total_mg), as.numeric)) %>%
  pivot_longer(cols = c(mean_POXC, mean_ugC.g.day, total_mg), 
               names_to = "Metric", values_to = "Value") %>%
  filter(!is.na(Value))

comp_cuts <- long_data_all %>%
  filter(Timepoint %in% c("Cut 1 Post", "Cut 4 Post"))

ggplot(comp_cuts, aes(x = Value, fill = Timepoint)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Metric, scales = "free") +
  theme_bw() +
  scale_fill_manual(values = c("Cut 1 Post" = "#56B4E9", "Cut 4 Post" = "#D55E00")) +
  labs(title = "Cumulative Density: Post First Cut vs. Termination",
       subtitle = "Evolution of soil metrics under repeated cutting management",
       x = "Value", y = "Density")
# Filter for just the start and the end
comp_start_end <- long_data_all %>%
  filter(Timepoint %in% c("Initial", "Cut 4 Post"))

ggplot(comp_start_end, aes(x = Value, fill = Timepoint)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Metric, scales = "free") +
  theme_bw() +
  scale_fill_manual(values = c("Initial" = "darkgreen", "Cut 4 Post" = "#D55E00")) +
  labs(title = "Cumulative Density: In-Field vs. Termination Day",
       subtitle = "Total system shift from field baseline to final greenhouse cut",
       x = "Value", y = "Density")
# We use the original 'final_analysis_data' for easier multi-metric stacking
library(patchwork)

# Custom function for your style
plot_cluster <- function(data, y_col, title, y_lab) {
  ggplot(data, aes(x = Cut_Number, y = !!sym(y_col), fill = Pre_Post)) +
    geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7) +
    geom_point(position = position_dodge(width = 0.8), alpha = 0.3) +
    facet_wrap(~Depth, ncol = 3) + # Faceting by Depth keeps it organized
    theme_bw() +
    scale_fill_manual(values = c("Initial" = "grey", "Pre" = "#E69F00", "Post" = "#56B4E9")) +
    labs(title = title, y = y_lab, x = "Cutting Cycle")
}

p2 <- plot_cluster(final_analysis_data, "mean_POXC", "Active Carbon (POXC)", "mg/kg")
p3 <- plot_cluster(final_analysis_data, "mean_ugC.g.day", "Microbial Activity (PMC)", "ug/g/d")

# Combine plots and set the theme inside plot_annotation
final_plot <- (p2 / p3) + 
  plot_layout(guides = "collect") + 
  plot_annotation(theme = theme(legend.position = "bottom"))

# Display the plot
final_plot

#is block making a difference?
library(lme4)
library(performance)

# 1. Update the model with an offset to handle zeros/negatives
model_pmc <- lmer(log(mean_ugC.g.day + 1) ~ Timepoint + (1|Group_of_Cores), 
                  data = final_analysis_data %>% 
                    filter(Group_of_Cores != "N/A") %>%
                    # Ensure we don't have true negatives which still break log
                    filter(mean_ugC.g.day >= 0))

# 2. Use the correct ICC function
# This tells you: Is the "Group of Cores" (Block) causing the variation?
icc(model_pmc)

# 3. Check the Treatment effect (Timepoint)
anova(model_pmc)

model_poxc <- lmer(log(mean_POXC + 1) ~ Timepoint + (1|Group_of_Cores), 
                  data = final_analysis_data %>% 
                    filter(Group_of_Cores != "N/A") %>%
                    # Ensure we don't have true negatives which still break log
                    filter(mean_POXC >= 0))

# 2. Use the correct ICC function
# This tells you: Is the "Group of Cores" (Block) causing the variation?
icc(model_poxc)

# 3. Check the Treatment effect (Timepoint)
anova(model_poxc)

library(emmeans)
library(multcomp)

# Get the Estimated Marginal Means
emm_poxc <- emmeans(model_poxc, "Timepoint")

# Back-transform from log to see the actual mg/kg values
emm_poxc_back <- summary(emm_poxc, type = "response")

# Generate CLD (the letters: a, b, c) to see differences
cld_poxc <- cld(emm_poxc, Letters = letters, adjust = "bonferroni")

print(emm_poxc_back)
print(cld_poxc)

# Convert to numeric before modeling to avoid the 'binary operator' error
model_roots <- lmer(log(as.numeric(total_mg) + 1) ~ Timepoint + (1|Group_of_Cores), 
                    data = final_analysis_data %>% 
                      filter(Group_of_Cores != "N/A") %>%
                      mutate(total_mg = as.numeric(total_mg)) %>% 
                      filter(total_mg >= 0))

# Check the results
icc(model_roots)
anova(model_roots)

#this is poxc vs pmc
ggplot(final_analysis_data, aes(x = mean_POXC, y = mean_ugC.g.day, color = Cut_Number)) +
  geom_point(aes(shape = Pre_Post), size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", color = "black") +
  theme_minimal() +
  labs(title = "Labile vs Recalcitrant Compounds",
       x = "moles permanagate reduced per kg of soil", 
       y = "mean ugC.g.day")

ggplot(final_analysis_data, aes(x = mean_POXC, y = mean_ugC.g.day, color = Cut_Number)) +
  geom_point(aes(shape = Pre_Post), size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", aes(group = Cut_Number)) +
  theme_classic(base_size = 14) +
  theme(
    text         = element_text(face = "bold", size = 14),
    plot.title   = element_text(face = "bold", size = 18, hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) +
  labs(title = "Labile vs Recalcitrant Compounds",
       x = "Moles permanganate reduced per kg of soil", 
       y = "Mean ugC.g.day")
# Fit one model per Cut_Number
cut_models <- final_analysis_data %>%
  filter(!is.na(mean_POXC), !is.na(mean_ugC.g.day), !is.na(Cut_Number)) %>%
  group_by(Cut_Number) %>%
  group_modify(~ {
    m <- lm(mean_ugC.g.day ~ mean_POXC, data = .x)
    tibble(
      slope     = coef(m)[2],
      intercept = coef(m)[1],
      r2        = summary(m)$r.squared,
      p         = summary(m)$coefficients[2, 4]
    )
  }) %>%
  mutate(
    sign  = ifelse(intercept >= 0, "+", "-"),
    p_txt = ifelse(p < 0.0001, "P < 0.0001", sprintf("P = %.4f", p)),
    label = sprintf("y = %.3fx %s %.2f\nr² = %.2f; %s",
                    slope, sign, abs(intercept), r2, p_txt),
    # Manual positions — adjust these to suit your data range
    x_pos = case_when(
      Cut_Number == "Cut 1"   ~ 1600,
      Cut_Number == "Cut 2"   ~ 1600,
      Cut_Number == "Cut 3"   ~ 1600,
      Cut_Number == "Cut 4"   ~ 1600,
      Cut_Number == "Initial" ~ 1600,
      TRUE ~ 1600
    ),
    y_pos = case_when(
      Cut_Number == "Cut 1"   ~ 300,
      Cut_Number == "Cut 2"   ~ 370,
      Cut_Number == "Cut 3"   ~ 440,
      Cut_Number == "Cut 4"   ~ 510,
      Cut_Number == "Initial" ~ 240,
      TRUE ~ 100
    )
  )
# Plot
ggplot(final_analysis_data, aes(x = mean_POXC, y = mean_ugC.g.day, color = Cut_Number)) +
  geom_point(aes(shape = Pre_Post), size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", aes(group = Cut_Number)) +
  geom_label(data = cut_models,
             aes(x = x_pos, y = y_pos, label = label, color = Cut_Number),
             hjust = 1, vjust = 1, size = 4, fontface = "bold",
             fill = "white", label.size = 0.3, show.legend = FALSE) +
  theme_classic(base_size = 14) +
  theme(
    text         = element_text(face = "bold", size = 14),
    plot.title   = element_text(face = "bold", size = 18, hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) +
  labs(title = "Labile (PMC) vs Recalcitrant (POXC) Compounds",
       x     = "Moles permanganate reduced per kg of soil",
       y     = "Mean µgC/g/day")
library(lmerTest)
# Ensure total_mg is numeric and clean data
roots_data <- final_analysis_data %>%
  mutate(total_mg = as.numeric(total_mg)) %>%
  filter(!is.na(total_mg), !is.na(Cut_Number), Pre_Post %in% c("Pre", "Post")) %>%
  mutate(Cut_Number = factor(Cut_Number),
         Pre_Post = factor(Pre_Post, levels = c("Pre", "Post")))

# --- ANALYSIS: Mixed Model for Roots ---
# Including interaction to see if the Pre/Post diff changes by Cut
model_roots <- lmer(log(total_mg + 1) ~ Cut_Number * Pre_Post + (1|Group_of_Cores), 
                    data = roots_data)

anova(model_roots)

# Get CLD for the interaction (the clustered bars)
emm_roots <- emmeans(model_roots, ~ Pre_Post | Cut_Number)
cld_roots <- cld(emm_roots, Letters = letters, adjust = "bonferroni")

# --- PLOT: Clustered Roots by Cut ---
# Using the helper function logic from your POXC script
# Density Plot for Roots
# 1. Filter the data first so everything else updates automatically
roots_data_filtered <- roots_data %>% 
  filter(Depth != "30-60")

# 2. Update labels (using the filtered data)
labels_roots <- cld_roots %>%
  as.data.frame() %>%
  rename(Label = .group) %>%
  mutate(Label = trimws(Label)) %>%
  left_join(
    roots_data_filtered %>%  # Use filtered data here
      group_by(Cut_Number, Pre_Post) %>%
      summarise(y_pos = max(total_mg, na.rm = TRUE) * 1.1, .groups = "drop"),
    by = c("Cut_Number", "Pre_Post")
  )

# 3. Clustered Plot
p_roots_clustered <- ggplot(roots_data_filtered, aes(x = Cut_Number, y = total_mg, fill = Pre_Post)) +
  geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7) +
  geom_point(position = position_dodge(width = 0.8), alpha = 0.3) +
  geom_text(data = labels_roots, aes(x = Cut_Number, y = y_pos, label = Label, group = Pre_Post),
            position = position_dodge(width = 0.8), fontface = "bold") +
  facet_wrap(~Depth, scales = "free_y") + # 30-60cm will now be gone from facets
  scale_fill_manual(values = c("Pre" = "#E69F00", "Post" = "#56B4E9")) +
  theme_bw(base_size = 14) +
  labs(title = "Root Biomass: Clustered by Cutting Cycle",
       x = "Cutting Number", y = "Total Root Biomass (mg)",
       fill = "Timing")

print(p_roots_clustered)

# 4. Density Plot
p_roots_density <- ggplot(roots_data_filtered, aes(x = total_mg, fill = Pre_Post)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Depth, scales = "free") +
  theme_bw() +
  scale_fill_manual(values = c("Pre" = "#E69F00", "Post" = "#56B4E9")) +
  labs(title = "Root Density Distribution: Pre vs. Post Management",
       subtitle = "Excluding 30-60 cm profile",
       x = "Total Root Biomass (mg)", y = "Density")

print(p_roots_density)

# ============================================================================
# ANALYSIS: PMC (Microbial Activity)
# ============================================================================
# 1. Clean, Filter (including Depth), and Mutate all in one go
pmc_data <- final_analysis_data %>%
  # Convert to numeric first
  mutate(mean_ugC.g.day = as.numeric(mean_ugC.g.day)) %>%
  # Filter out the NAs, the "Other" timepoints, AND the deep soil
  filter(!is.na(mean_ugC.g.day), 
         Pre_Post %in% c("Pre", "Post"),
         Depth != "30-60") %>% 
  mutate(
    Cut_Number = factor(Cut_Number, levels = c("Cut 1", "Cut 2", "Cut 3", "Cut 4")),
    Pre_Post = factor(Pre_Post, levels = c("Pre", "Post")),
    Depth = droplevels(factor(Depth)) # This removes "30-60" from the legend/facets
  )

# 2. Mixed Model (Block is still nested as a random effect)
model_pmc <- lmer(log(mean_ugC.g.day + 1) ~ Cut_Number + (1|Group_of_Cores), 
                  data = pmc_data)

anova(model_pmc)

# 3. Post-hoc CLD Letters
emm_pmc <- emmeans(model_pmc, ~ Cut_Number)
cld_pmc <- cld(emm_pmc, Letters = letters, adjust = "bonferroni")

# 4. Clustered Plot (Now only showing 0-15 and 15-30)
p_pmc_clustered <- ggplot(pmc_data, aes(x = Cut_Number, y = mean_ugC.g.day, fill = Pre_Post)) +
  geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7) +
  facet_wrap(~Depth, scales = "free_y") +
  scale_fill_manual(values = c("Pre" = "#E69F00", "Post" = "#56B4E9")) +
  theme_bw() +
  labs(title = "Microbial Activity (PMC): Top & Mid Depths", 
       y = "ug C/g/day", 
       subtitle = "30-60 cm removed from analysis")

print(p_pmc_clustered)
# --- 3. POXC ---
poxc_data_final <- final_analysis_data %>%
  mutate(mean_POXC = as.numeric(mean_POXC)) %>%
  filter(!is.na(mean_POXC), Cut_Number != "Other") %>%
  mutate(Cut_Number = factor(Cut_Number, levels = c("Initial", "Cut 1", "Cut 2", "Cut 3", "Cut 4")),
         Pre_Post = factor(Pre_Post, levels = c("Initial", "Pre", "Post")))

model_poxc <- lmer(log(mean_POXC + 1) ~ Cut_Number + (1|Group_of_Cores), data = poxc_data_final)

ggplot(poxc_data_final, aes(x = Cut_Number, y = mean_POXC, fill = Pre_Post)) +
  geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7) +
  facet_wrap(~Depth, scales = "free_y") +
  scale_fill_manual(values = c("Initial" = "grey", "Pre" = "#E69F00", "Post" = "#56B4E9")) +
  theme_bw() +
  labs(title = "POXC: Clustered by Cycle", y = "mg/kg", fill = "Timing")

#  MODEL SET 1: Pre/Post × Depth interaction

df_pp <- final_analysis_data %>%
  filter(group %in% c("group 1","group 2","group 3"),
         Depth %in% c("0-15","15-30")) %>%
  mutate(Depth = factor(Depth, levels = c("0-15","15-30")))

# ---- POXC
m_poxc_pp_depth <- lmer(
  mean_POXC ~ Pre_Post * Depth + (1 | Core_ID),
  data = df_pp %>% filter(!is.na(mean_POXC))
)

cat("\nPOXC: Pre/Post × Depth\n")
print(anova(m_poxc_pp_depth))
print(emmeans(m_poxc_pp_depth, ~ Pre_Post | Depth) %>% pairs())


# ---- PMC
m_pmc_pp_depth <- lmer(
  mean_ugC.g.day ~ Pre_Post * Depth + (1 | Core_ID),
  data = df_pp %>% filter(!is.na(mean_ugC.g.day))
)

cat("\nPMC: Pre/Post × Depth\n")
print(anova(m_pmc_pp_depth))
print(emmeans(m_pmc_pp_depth, ~ Pre_Post | Depth) %>% pairs())


# ---- ROOTS
df_pp_root <- df_pp %>%
  mutate(total_mg = as.numeric(as.character(total_mg))) %>%
  filter(!is.na(total_mg))

m_root_pp_depth <- lmer(
  total_mg ~ Pre_Post * Depth + (1 | Core_ID),
  data = df_pp_root
)

cat("\nTotal roots: Pre/Post × Depth\n")
print(anova(m_root_pp_depth))
print(emmeans(m_root_pp_depth, ~ Pre_Post | Depth) %>% pairs())

# MODEL SET 2: Pre/Post × Cut number × Depth

df_cut <- final_analysis_data %>%
  filter(group %in% c("group 1","group 2","group 3"),
         Depth %in% c("0-15","15-30")) %>%
  mutate(
    Depth = factor(Depth, levels = c("0-15","15-30")),
    cut_number = factor(case_when(
      group == "group 1" ~ "Cut 1",
      group == "group 2" ~ "Cut 2",
      group == "group 3" ~ "Cut 3"
    ), levels = c("Cut 1","Cut 2","Cut 3"))
  )

# ---- POXC
m_poxc_cut <- lmer(
  mean_POXC ~ Pre_Post * cut_number * Depth + (1 | Core_ID),
  data = df_cut %>% filter(!is.na(mean_POXC))
)

cat("\nPOXC: Pre/Post × Cut × Depth\n")
print(anova(m_poxc_cut))


# ---- PMC
m_pmc_cut <- lmer(
  mean_ugC.g.day ~ Pre_Post * cut_number * Depth + (1 | Core_ID),
  data = df_cut %>% filter(!is.na(mean_ugC.g.day))
)

cat("\nPMC: Pre/Post × Cut × Depth\n")
print(anova(m_pmc_cut))


# ---- ROOTS
df_cut_root <- df_cut %>%
  mutate(total_mg = as.numeric(as.character(total_mg))) %>%
  filter(!is.na(total_mg))

m_root_cut <- lmer(
  total_mg ~ Pre_Post * cut_number * Depth + (1 | Core_ID),
  data = df_cut_root
)

cat("\nTotal roots: Pre/Post × Cut × Depth\n")
print(anova(m_root_cut))
# MODEL SET 3: Timepoint × Depth interaction (seasonal)

df_season <- final_analysis_data %>%
  filter(Depth %in% c("0-15","15-30")) %>%
  mutate(
    Depth = factor(Depth, levels = c("0-15","15-30")),
    Timepoint = factor(Timepoint, levels = c(
      "Initial","Cut 1 Post","Cut 2 Pre","Cut 2 Post",
      "Cut 3 Pre","Cut 3 Post","Cut 4 Pre","Cut 4 Post"
    ))
  )

# ---- POXC
m_poxc_tp_depth <- lm(
  mean_POXC ~ Timepoint * Depth,
  data = df_season %>% filter(!is.na(mean_POXC))
)

cat("\nPOXC: Timepoint × Depth (seasonal)\n")
print(anova(m_poxc_tp_depth))


# ---- PMC
m_pmc_tp_depth <- lm(
  mean_ugC.g.day ~ Timepoint * Depth,
  data = df_season %>% filter(!is.na(mean_ugC.g.day))
)

cat("\nPMC: Timepoint × Depth (seasonal)\n")
print(anova(m_pmc_tp_depth))


# ---- ROOTS
df_season_root <- df_season %>%
  mutate(total_mg = as.numeric(as.character(total_mg))) %>%
  filter(!is.na(total_mg))

m_root_tp_depth <- lm(
  total_mg ~ Timepoint * Depth,
  data = df_season_root
)

cat("\nTotal roots: Timepoint × Depth (seasonal)\n")
print(anova(m_root_tp_depth))
