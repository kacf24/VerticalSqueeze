# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)
library(lubridate)
library(readxl)
library(fuzzyjoin)
library(mgcv)
library(ggpubr)
library(patchwork)

setwd("C:/Users/Rocky/Desktop/PublicationsArchive/VerticalSqueeze")

# Shared theme for consistent plotting
shared_theme <- theme_classic(base_size = 12)

# 2. Bulk Load & Process Historical/Recent HOBO Data ----------------------

# Define file paths
old_files <- paste0("Data/OldHobos/Poq_", c(2009:2014, 2017, "2017p1", 2019:2023), ".csv")
new_files <- c("Data/POQ_hobos/Poq4_2025_4m_SN.csv", "Data/POQ_hobos/Poq4_2025_41m_SN.csv")

# Helper function to read, format dates, and trim ends
read_and_trim_hobo <- function(filepath) {
  df <- read_csv(filepath, show_col_types = FALSE) %>%
    mutate(
      DateTime = mdy_hm(DateTime, tz = "America/New_York"),
      date = date(DateTime)
    )
  
  # Specific fix for 2020 logger which exported F values under the TempC column
  if (grepl("2020", filepath)) {
    df <- df %>% mutate(TempC = (TempC - 32) * (5/9))
  }
  
  # Trim first 3 and last 3 days
  df %>% filter(date >= first(date) + 3 & date <= last(date) - 3)
}

# Apply function to all files and bind together
temp <- map_dfr(c(old_files, new_files), read_and_trim_hobo) %>%
  mutate(
    yday = yday(DateTime),
    year = year(DateTime)
  )

# --- Process for Baseline vs Recent ---
temp_processed <- temp %>%
  filter(yday >= 121, yday <= 244) %>%
  mutate(
    dummy_date = as.Date(yday, origin = "2024-01-01"),
    is_recent = year %in% c(2024, 2025)
  )

temp_historical <- temp_processed %>%
  filter(!is_recent) %>%
  group_by(dummy_date) %>%
  summarize(TempC = mean(TempC, na.rm = TRUE), .groups = "drop") %>%
  mutate(year = "Historical Average")

temp_recent <- temp_processed %>% filter(is_recent)

# Reference Statistics (Commented out for clean sourcing)
# mean(temp_historical$TempC); sd(temp_historical$TempC)
# mean(temp_recent$TempC); sd(temp_recent$TempC)
# temp_2024 <- temp_processed %>% filter(year == 2024) %>% group_by(dummy_date) %>% summarize(TempC_2024 = mean(TempC, na.rm = TRUE))
# temp_2025 <- temp_processed %>% filter(year == 2025) %>% group_by(dummy_date) %>% summarize(TempC_2025 = mean(TempC, na.rm = TRUE))
# combined <- temp_historical %>% left_join(temp_2024, by = "dummy_date") %>% left_join(temp_2025, by = "dummy_date")
# ks.test(combined$TempC_2024, combined$TempC)
# ks.test(combined$TempC_2025, combined$TempC)
# mean(temp_recent$TempC); sd(temp_recent$TempC)

# 3. Plot Panel A (Heat Stress Backgrounds) -------------------------------
zones <- data.frame(
  ymin = c(-Inf, 23, 28, 32),
  ymax = c(23, 28, 32, Inf),
  fill = factor(c("None", "Mild", "Moderate", "Severe"), 
                levels = c("None", "Mild", "Moderate", "Severe"))
)

p1 <- ggplot() +
  geom_rect(data = zones, 
            aes(xmin = as.Date(-Inf), xmax = as.Date(Inf), 
                ymin = ymin, ymax = ymax, fill = fill)) +
  geom_smooth(data = temp_historical, 
              aes(x = dummy_date, y = TempC, linetype = year),
              method = "loess", span = 0.05, se = FALSE, color = "blue") +
  geom_smooth(data = temp_recent, 
              aes(x = dummy_date, y = TempC, linetype = as.character(year)),
              method = "loess", span = 0.05, se = FALSE, color = "black") +
  scale_fill_manual(values = c("None" = "#2A9D8F", "Mild" = "#EBCC2AFF", "Moderate" = "#E76F51", "Severe" = "darkred")) +
  scale_linetype_manual(values = c("Historical Average" = "solid", "2024" = "dotted", "2025" = "solid")) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(x = "Month", y = "Temperature (°C)", fill = "Heat Stress", linetype = "Year", tag = "A") +
  shared_theme +
  theme(
    legend.position    = "bottom",
    legend.box         = "vertical",
    legend.margin      = margin(t = -10),
    legend.title       = element_text(size = 9), 
    legend.text        = element_text(size = 8),
    legend.key.size    = unit(0.4, "cm"),
    legend.key.width   = unit(0.8, "cm"), 
    legend.spacing.y   = unit(0.5, "cm"),
    legend.box.spacing = unit(0.5, "cm")
  ) +
  guides(
    fill     = guide_legend(nrow = 1),
    linetype = guide_legend(nrow = 1)
  )

# 4. Modeling 2025 Sensor Grid & Imputation (GAM) -------------------------

time_grid <- tibble(
  datetime = seq(from = as.POSIXct("2025-06-01 00:00:00"), 
                 to   = as.POSIXct("2025-10-31 00:00:00"), 
                 by   = "15 min")
)

process_poq_hobo <- function(filepath) {
  dist <- str_extract(basename(filepath), "\\d+(?=m)")
  col_name <- paste0("tempc_", dist)
  
  read_csv(filepath, show_col_types = FALSE) %>%
    mutate(
      datetime = floor_date(mdy_hm(DateTime), "15 minutes"),
      temp_val = if("TempF" %in% names(.)) (TempF - 32) * 5/9 else TempC
    ) %>%
    group_by(datetime) %>%
    summarise(!!col_name := mean(temp_val, na.rm = TRUE), .groups = "drop")
}

wide_temp <- list.files("Data/POQ_hobos", pattern = "\\.csv$", full.names = TRUE) %>%
  map(process_poq_hobo) %>%
  reduce(full_join, by = "datetime") %>%
  right_join(time_grid, by = "datetime") %>%
  arrange(datetime) %>%
  mutate(tempc_4 = coalesce(tempc_4, tempc_41)) %>% 
  select(-tempc_41)

# Impute missing interior logger data using the 4m reference logger
target_cols <- setdiff(names(wide_temp)[startsWith(names(wide_temp), "tempc_")], "tempc_4")

for (col in target_cols) {
  try({
    form <- as.formula(paste(col, "~ s(tempc_4, k = 100)"))
    mod  <- gam(form, data = wide_temp, na.action = na.exclude)
    wide_temp[[col]] <- predict(mod, newdata = wide_temp)
    # print(paste("Modeled & Replaced:", col)) # Uncomment to debug
  }, silent = TRUE)
}

# 5. Cumulative Exposure & Depth Mapping ----------------------------------

cumulative_stats <- wide_temp %>%
  pivot_longer(cols = starts_with("tempc_"), names_to = "dist_str", values_to = "tempc") %>%
  mutate(
    distance = as.numeric(str_remove(dist_str, "tempc_")),
    temp_group = cut(tempc, breaks = c(-Inf, 23, 28, 32, Inf), labels = c("<23°C", "23-28°C", "28-32°C", ">32°C"))
  ) %>%
  filter(!is.na(tempc)) %>%
  mutate(date = as.Date(datetime), month = month(datetime)) %>%
  group_by(distance, month, temp_group) %>%
  summarise(
    cum_hours = n() * 0.25,
    sampled_days = n_distinct(date),
    hours_per_day = cum_hours / sampled_days,
    .groups = "drop"
  )

# Water Levels & Fuzzy Join
all_water <- list.files("Data/WaterLevel", pattern = "\\.csv$", full.names = TRUE) %>%
  map_df(~read_csv(.x, na = "-", show_col_types = FALSE)) %>%
  rename(Date = 1, Time = 2) %>%
  mutate(
    DateTime = mdy_hms(paste(Date, Time), tz = "America/New_York"),
    Water_Level = coalesce(`Verified (m)`, `Preliminary (m)`, `Predicted (m)`)
  ) %>%
  select(DateTime, Water_Level) %>%
  drop_na(Water_Level)

logger_meta <- read_excel("Data/POQ_hobos/POQ_datalogger.xlsx") %>%
  mutate(Time = force_tz(Time, "America/New_York"), Depth = -1 * Depth)

depth_map <- fuzzy_left_join(
  logger_meta, all_water,
  by = c("Time" = "DateTime"),
  match_fun = list(~ abs(difftime(.x, .y, units = "secs")) <= 200)
) %>%
  group_by(Distance) %>%
  slice_min(abs(difftime(Time, DateTime, units = "secs")), n = 1) %>%
  mutate(adjusted_Depth = Water_Level - Depth) %>%
  summarise(adjusted_Depth = mean(adjusted_Depth, na.rm = TRUE), .groups = "drop") %>%
  rename(distance = Distance)

final_dataset <- cumulative_stats %>%
  left_join(depth_map, by = "distance") %>%
  mutate(month_name = month(month, label = TRUE, abbr = FALSE)) %>%
  complete(month_name, temp_group, adjusted_Depth, fill = list(cum_hours = 0, hours_per_day = 0)) %>% 
  filter(month_name %in% c("June", "July", "August", "September", "October"))


# 6. Plot Panels B & C ----------------------------------------------------

final_sub <- final_dataset %>% filter(month_name %in% c("June", "July", "August"))

p2 <- ggplot(final_sub, aes(x = -adjusted_Depth, y = cum_hours, color = temp_group)) +
  geom_point() + 
  geom_line() +
  facet_wrap(~month_name) +
  scale_color_manual(values = c("#2A9D8F", "#EBCC2AFF", "#E76F51", "darkred"), name = "Stress Category") +
  labs(x = "Water Depth (m) [MLLW]", y = "Cumulative Hours", tag = "B") +
  shared_theme + 
  theme(legend.position = "none")


july_stats <- final_dataset %>% 
  filter(temp_group == "28-32°C", month_name == "July") %>%
  mutate(depth_pos = -adjusted_Depth) 

# Reference Model Output (Commented out)
# summary(lm(hours_per_day ~ depth_pos, data = aug_stats))

p3 <- ggplot(july_stats, aes(x = depth_pos, y = hours_per_day)) +
  geom_point(color = "#E76F51") +
  geom_smooth(method = "lm", color = "#E76F51", fill = "#E76F51", formula = y ~ x) +
  stat_cor(label.y = 12, label.x = 1.5, aes(label = paste(after_stat(rr.label), after_stat(p.label), sep = "~`,`~"))) +
  labs(x = "Water Depth (m) [MLLW]", y = "Avg. Daily Exposure (hr)", tag = "C", lty = "Month") +
  shared_theme +
  theme(legend.position = c(0.1, 0.175))

# 7. Patchwork Assembly & Export ------------------------------------------

p4 <- p1 / p2 / p3

ggsave("Figures/Figure5.png", plot = p4, height = 8.5, width = 7)
