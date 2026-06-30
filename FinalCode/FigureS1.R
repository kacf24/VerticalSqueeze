# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)
library(lubridate)
library(ggtext)
library(scales)

setwd("C:/Users/Rocky/Desktop/VerticalSqueeze")

# 2. Configuration & Constants --------------------------------------------

# File Paths
DATA_DIR <- "Data"
SAV_FILE <- file.path(DATA_DIR, "mapped_SAV.csv")
WQ_FILE <- file.path(DATA_DIR, "WQ_data.csv")

# Visualization Constants
SCALE_FACTOR <- 20
Y_BREAKS     <- seq(0, 1.25, by = 0.25)

# Color Palette
COLORS <- c(
  TN = "#2A9D8F",  # Teal
  KD = "#E76F51",  # Burnt Sienna
  TP = "#264653"   # Dark Blue
)

# 3. Data Loading & Processing --------------------------------------------

# Identify stations of interest based on Zostera presence
stations_of_interest <- read_csv(SAV_FILE, show_col_types = FALSE) %>%
  pull(Station) %>% 
  unique()



WQ <- read_csv(WQ_FILE, show_col_types = FALSE) %>% 
  filter(is.na(Problem)==TRUE, is.na(Qualifier)==TRUE, Layer == "S") %>%
  filter(Station %in% stations_of_interest,Station!="CB8.1E") %>%
  mutate(Year = year(mdy(SampleDate)),
         Month = month(mdy(SampleDate))) %>%
  filter(Month != 1, Month != 2, Month != 12) %>%
  select(c(MonitoringStation, Year, Parameter, MeasureValue))



WQthresholds <- WQ %>%
  group_by(Parameter) %>%
  summarise(
    Lower = quantile(MeasureValue, 0.005, na.rm = TRUE),
    Upper = quantile(MeasureValue, 0.995, na.rm = TRUE)
  )

WQ <- WQ %>%
  inner_join(WQthresholds, by = "Parameter") %>%
  filter(MeasureValue >= Lower & MeasureValue <= Upper) %>%
  select(-Lower, -Upper) # Clean up the helper columns


yearly_summary_station <- WQ %>% 
  group_by(Year,Parameter,MonitoringStation) %>%
  summarise(
    YearlyAvg = mean(MeasureValue, na.rm = TRUE),
    n_samples = n(), # Good to keep track of how many samples remain
    .groups = "drop"
  )




yearly_summary <- yearly_summary_station %>% 
  group_by(Year,Parameter) %>%
  summarise(
    YearlyAvg = mean(YearlyAvg, na.rm = TRUE),
    n_samples = n(), # Good to keep track of how many samples remain
    .groups = "drop"
  )


# 4. Visualization Setup --------------------------------------------------

# HTML Axis Labels (for ggtext)
left_axis_lab <- paste0(
  "<b style='color:", COLORS["TN"], "'>TN</b> <span style='font-size:10pt; color:black'>(mg L<sup>-1</sup>)</span>",
  " & ",
  "<b style='color:", COLORS["KD"], "'>K<sub>d</sub></b> <span style='font-size:10pt; color:black'>(m<sup>-1</sup>)</span>"
)

right_axis_lab <- paste0(
  "<b style='color:", COLORS["TP"], "'>TP</b> <span style='font-size:10pt; color:", COLORS["TP"], "'>(mg L<sup>-1</sup>)</span>"
)

# Management Events Data
management_events <- tibble(
  Year = c(1983, 2000, 2010, 2012, 2017, 2025),
  Label = c("Chesepeake Bay \nAgreement\n(1983)", "Chesapeake 2000\n(2000)", 
            "WIP I\n(2010)", "WIP II\n(2012)", 
            "WIP III\n(2017)", "Target Assessment\n(2025)"),
  Vpos = c(1.2, 1.2, 1.2, 2.8, 1.2, 1.2) # Stagger 2012 lower to prevent overlap
)

# 5. Generate Plot --------------------------------------------------------

# Separate TP data for scaling
data_tn_kd <- yearly_summary %>% filter(Parameter != "TP")
data_tp    <- yearly_summary %>% filter(Parameter == "TP")

p <- ggplot(yearly_summary, aes(x = Year)) +
  
  # --- CONTEXT LAYER (Events) ---
  geom_vline(
    data = management_events, 
    aes(xintercept = Year), 
    linetype = "longdash", 
    color = "gray80", 
    linewidth = 0.4
  ) +
  geom_text(
    data = management_events, 
    aes(x = Year, y = Inf, label = Label, vjust = Vpos),
    family = "sans", 
    size = 3, 
    color = "black", 
    lineheight = 0.9, 
    fontface = "italic"
  ) +
  
  # --- DATA LAYERS (Left Axis: TN & KD) ---
  geom_line(
    data = data_tn_kd, 
    aes(y = YearlyAvg, color = Parameter), 
    linewidth = 0.8, 
    alpha = 0.8
  ) +
  geom_point(
    data = data_tn_kd, 
    aes(y = YearlyAvg, color = Parameter), 
    fill = "white", 
    shape = 21, 
    size = 2.5, 
    stroke = 1.2
  ) +
  
  # --- DATA LAYERS (Right Axis: TP) ---
  # Note: TP is scaled up by SCALE_FACTOR to match the left axis range
  geom_line(
    data = data_tp, 
    aes(y = YearlyAvg * SCALE_FACTOR, color = Parameter), 
    linewidth = 0.8, 
    alpha = 0.8
  ) +
  geom_point(
    data = data_tp, 
    aes(y = YearlyAvg * SCALE_FACTOR, color = Parameter), 
    fill = "white", 
    shape = 21, 
    size = 2.5, 
    stroke = 1.2
  ) +
  
  # --- SCALES ---
  scale_y_continuous(
    name = left_axis_lab,
    breaks = Y_BREAKS,
    limits = c(0, max(Y_BREAKS)),
    sec.axis = sec_axis(
      transform = ~ . / SCALE_FACTOR, 
      name = right_axis_lab, 
      breaks = Y_BREAKS / SCALE_FACTOR,
      labels = label_number(accuracy = 0.01)
    )
  ) +
  scale_x_continuous(
    breaks = seq(1985, 2030, by = 10), 
    limits = c(1980, 2030),
    expand = expansion(mult = c(0.02, 0.02))
  ) + 
  scale_color_manual(values = COLORS) +
  
  # --- THEME ---
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "sans", color = "black"),
    
    # Axis Text & Titles
    axis.text = element_text(color = "black"),
    axis.title.x = element_blank(), 
    axis.title.y.left = element_markdown(margin = margin(r = 10)),
    axis.title.y.right = element_markdown(margin = margin(l = 10)),
    
    # Ticks
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    
    # Right Axis Specifics (Coloring to match TP)
    axis.text.y.right = element_text(color = COLORS["TP"], face = "bold"),
    axis.ticks.y.right = element_line(color = COLORS["TP"]),
    axis.line.y.right = element_line(color = COLORS["TP"]),
    
    legend.position = "none"
  )

# 6. Outputs --------------------------------------------------------------

# Save Figures (Relative paths are safer)
 ggsave("Figures/FigureS1.png", plot = p, height = 3, width = 9)

# Print plot to viewer
print(p)

# Calculate Pre/Post 2010 Statistics
summary_stats <- yearly_summary %>%
  mutate(time_period = if_else(Year < 2010, "pre", "post")) %>%
  group_by(time_period, Parameter) %>%
  summarise(
    Mean_Concentration = mean(YearlyAvg, na.rm = TRUE),
    .groups = "drop"
  )

X1<-(summary_stats$Mean_Concentration[1] - summary_stats$Mean_Concentration[4])/summary_stats$Mean_Concentration[4]
X2<-(summary_stats$Mean_Concentration[2] - summary_stats$Mean_Concentration[5])/summary_stats$Mean_Concentration[5]
X3<-(summary_stats$Mean_Concentration[3] - summary_stats$Mean_Concentration[6])/summary_stats$Mean_Concentration[6]

mean(X1,X2,X3)


yearly_summary %>% filter(Year >=2020) %>%
group_by(Parameter) %>%
  summarize(
    Mean_Concentration = mean(YearlyAvg, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(yearly_summary,"Products/processedWQ.csv",row.names = FALSE)
write.csv(yearly_summary_station,"Products/processedWQstation.csv",row.names = FALSE)
