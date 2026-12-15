# Field Study Timeline Visualization in R
# Load required libraries
library(ggplot2)
library(dplyr)
library(lubridate)
library(scales)

# Generate watering dates (every 3 days from 5/16/2025 to 8/21/2025)
generate_watering_dates <- function() {
  start_date <- as.Date("2025-05-16")
  end_date <- as.Date("2025-08-21")
  dates <- seq(from = start_date, to = end_date, by = 3)
  return(dates[dates <= end_date])
}

watering_dates <- generate_watering_dates()

# Create the complete dataset
events_data <- data.frame(
  date = c(
    # Field Sampling
    as.Date("2025-05-15"), as.Date("2025-05-16"),
    
    # Watering events
    watering_dates,
    
    # Ingrowth Core Pre Cut
    as.Date("2025-06-26"), as.Date("2025-07-24"), as.Date("2025-08-22"),
    
    # Ingrowth Core Post Cut
    as.Date("2025-05-31"), as.Date("2025-06-26"), as.Date("2025-06-28"),
    as.Date("2025-07-24"), as.Date("2025-07-26"), as.Date("2025-08-21"),
    
    # Standing Stock Sample
    as.Date("2025-05-31"), as.Date("2025-06-26"), as.Date("2025-06-28"),
    as.Date("2025-07-24"), as.Date("2025-07-26"), as.Date("2025-08-21"),
    as.Date("2025-08-23"),
    
    # Defoliation
    as.Date("2025-05-30"), as.Date("2025-06-27"), as.Date("2025-07-25"), as.Date("2025-08-22")
  ),
  
  event_type = c(
    # Field Sampling
    "Field Sampling", "Field Sampling",
    
    # Watering events
    rep("Watering", length(watering_dates)),
    
    # Ingrowth Core Pre Cut
    "Ingrowth Core Pre Cut", "Ingrowth Core Pre Cut", "Ingrowth Core Pre Cut",
    
    # Ingrowth Core Post Cut
    rep("Ingrowth Core Post Cut", 6),
    
    # Standing Stock Sample
    rep("Standing Stock Sample", 7),
    
    # Defoliation
    rep("Defoliation", 4)
  ),
  
  detail = c(
    # Field Sampling
    "", "",
    
    # Watering events
    rep("", length(watering_dates)),
    
    # Ingrowth Core Pre Cut
    "Install Group 1", "Install Group 1", "Remove Group 1",
    
    # Ingrowth Core Post Cut
    "Install Group 1", "Remove Group 1", "Install Group 2",
    "Remove Group 2", "Install Group 3", "Remove Group 3",
    
    # Standing Stock Sample
    "Group 1", "Group 1", "Group 2",
    "Group 2", "Group 3", "Group 3",
    "All groups",
    
    # Defoliation
    "", "", "", ""
  ),
  
  group = c(
    # Field Sampling
    NA, NA,
    
    # Watering events
    rep(NA, length(watering_dates)),
    
    # Ingrowth Core Pre Cut
    1, 1, 1,
    
    # Ingrowth Core Post Cut
    1, 1, 2, 2, 3, 3,
    
    # Standing Stock Sample
    1, 1, 2, 2, 3, 3, NA,
    
    # Defoliation
    rep(NA, 4)
  )
)

# Define colors for each event type
event_colors <- c(
  "Field Sampling" = "#3B82F6",
  "Watering" = "#06B6D4",
  "Ingrowth Core Pre Cut" = "#10B981",
  "Ingrowth Core Post Cut" = "#F59E0B",
  "Standing Stock Sample" = "#EF4444",
  "Defoliation" = "#8B5CF6"
)

# Create y-axis positions for each event type (to avoid overlap)
events_data$y_pos <- as.numeric(factor(events_data$event_type, 
                                       levels = names(event_colors)))

# Create the main timeline plot
timeline_plot <- ggplot(events_data, aes(x = date, y = y_pos, color = event_type)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(aes(label = detail), 
            hjust = 0, vjust = 0, size = 2.85, 
            check_overlap = FALSE, color = "black", angle = 45,
            position = position_nudge(x = 0.5, y = 0.2)) +
  scale_color_manual(values = event_colors) +
  scale_x_date(date_breaks = "2 weeks", 
               date_labels = "%b %d",
               limits = c(as.Date("2025-05-10"), as.Date("2025-08-30"))) +
  scale_y_continuous(breaks = 1:6, 
                     labels = names(event_colors),
                     limits = c(0.5, 6.5)) +
  labs(
    title = "Field Study Timeline",
    subtitle = "May 16, 2025 - August 23, 2025",
    x = "Date",
    y = "",
    caption = paste("Total events:", nrow(events_data), 
                    "| Watering:", length(watering_dates),
                    "| Study duration: 99 days")
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(linetype = "dashed", color = "black")
  )

# Print the plot
print(timeline_plot)

# Save the plot
ggsave("field_study_timeline.png", timeline_plot, 
       width = 14, height = 8, dpi = 300, bg = "white")

# Create a summary table
summary_table <- events_data %>%
  group_by(event_type) %>%
  summarise(
    count = n(),
    first_date = min(date),
    last_date = max(date),
    .groups = 'drop'
  ) %>%
  arrange(first_date)

print("Event Summary:")
print(summary_table)

# Create a detailed schedule table
detailed_schedule <- events_data %>%
  arrange(date) %>%
  select(date, event_type, detail, group) %>%
  mutate(date = format(date, "%Y-%m-%d"))

print("Detailed Schedule:")
print(detailed_schedule)

cat("Timeline visualization created successfully!\n")
cat("File saved: field_study_timeline.png\n")