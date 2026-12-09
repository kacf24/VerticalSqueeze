library(tidyverse)
library(patchwork)
library(readxl)

setwd("C:/Users/Rocky/Desktop/PublicationsArchive/VerticalSqueeze")

# Constants ---------------------------------------------------------------
START_YEAR  <- 1993
PROJ_YEAR   <- 2025   # last observed year
STABLE_YEAR <- 2030   # Kd stabilizes (WIP III target)
END_YEAR    <- 2100
Z_START     <- 1.5    # starting depth limit (m)
MOD_RATE    <- 0.0053 # baseline ("Moderate") SLR, m/yr

scenarios <- c("None" = 0, "Low (4 mm/yr)" = 0.004,
               "Moderate (5.3 mm/yr)" = MOD_RATE, "High (10 mm/yr)" = 0.01)

COLORS <- c("None" = "#9ECAE1", "Low (4 mm/yr)" = "#6BAED6",
            "Moderate (5.3 mm/yr)" = "#2171B5", "High (10 mm/yr)" = "#08306B")

shared_theme <- theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text = element_text(color = "black"))

# Kd projection -----------------------------------------------------------
obs <- read_csv("Products/processedWQstation.csv", show_col_types = FALSE) %>%
  filter(Parameter == "KD")

obs <- obs %>%
  group_by(Year, Parameter) %>%
  summarise(
    n_stations = n(),
    mean_val   = mean(YearlyAvg, na.rm = TRUE),
    sd_val     = sd(YearlyAvg, na.rm = TRUE),
    se         = sd_val / sqrt(n_stations),
    ci_lower   = mean_val - qt(0.975, df = n_stations - 1) * se,
    ci_upper   = mean_val + qt(0.975, df = n_stations - 1) * se,
    .groups    = "drop"
  )

anchor <- obs$mean_val[obs$Year == PROJ_YEAR]


kd_lm <- lm(mean_val ~ Year, data = obs)
slope    <- coef(kd_lm)["Year"]
slope_ci <- confint(kd_lm, parm = "Year", level = 0.95)
slope_lo <- slope_ci[1]
slope_hi <- slope_ci[2]




# Observed to 2025, then linear trend to 2030, then held constant
kd <- tibble(Year = START_YEAR:END_YEAR) %>%
  left_join(obs, by = "Year") %>%
  mutate(
    yrs_proj = pmax(pmin(Year, STABLE_YEAR) - PROJ_YEAR, 0),  # 0 through 2025, 1-5 for 2026-2030, 5 after
    Kd       = if_else(Year <= PROJ_YEAR, mean_val, anchor + slope * yrs_proj),
    ci_lower = if_else(Year <= PROJ_YEAR, ci_lower, anchor + slope_lo * yrs_proj),
    ci_upper = if_else(Year <= PROJ_YEAR, ci_upper, anchor + slope_hi * yrs_proj)
  ) %>%
  select(-yrs_proj)



# Net change in depth limit -----------------------------------------------
# Clarity gain minus SLR, re-zeroed so every scenario starts from the
# Moderate scenario's 2026 value (SLR before 2026 is already known).

expansion <- kd %>%
  mutate(Kd_start = Kd[Year == START_YEAR]) %>%
  crossing(Label = factor(names(scenarios), levels = names(scenarios))) %>%
  mutate(
    Rate    = scenarios[as.character(Label)],
    slr     = Rate * (Year - 2026) + MOD_RATE * (2026 - START_YEAR),
    Gain    = Z_START * (Kd_start / Kd)       - Z_START,
    Net     = Gain - slr,
    Net_hi  = Z_START * (Kd_start / ci_lower) - Z_START - slr,
    Net_low = Z_START * (Kd_start / ci_upper) - Z_START - slr
  ) %>%
  select(-slr, -Kd_start)



# Plots -------------------------------------------------------------------

make_panel <- function(data, xbreaks, xlim) {
  ggplot(data, aes(Year, Net, color = Label)) +
    geom_line(linewidth = 1) +
    scale_x_continuous(limits = xlim, breaks = xbreaks) +
    scale_color_manual(values = COLORS) +
    shared_theme + labs(x = "")
}

# A: observed period (only the Moderate/observed SLR line is shown)
pA <- make_panel(filter(expansion, Year <= PROJ_YEAR, Label == "Moderate (5.3 mm/yr)"),
                 c(1993, 2000, 2010, 2020), c(1990, 2025)) +
  geom_ribbon(aes(ymin = Net_low, ymax = Net_hi),
              fill = COLORS["Moderate (5.3 mm/yr)"], alpha = 0.25, color = NA) +
  scale_y_reverse(name = expression(Delta~Depth[Net]~"(m)"),
                  breaks = seq(0, 1.25, 0.25), limits = c(1.25, -0.25)) +
  labs(tag = "A")

# B: projections
pB <- make_panel(filter(expansion, Year > PROJ_YEAR),
                 c(2026, 2050, 2075, 2100), c(2025, 2100)) +
  geom_ribbon(aes(ymin = Net_low, ymax = Net_hi, fill = Label),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +   # redraw lines on top of the ribbons
  scale_fill_manual(values = COLORS) +
  scale_y_reverse(name = "", breaks = seq(0, 1.25, 0.25), limits = c(1.25, -0.25)) +
  theme(axis.text.y = element_blank()) +
  labs(tag = "B") +
  annotate("text", x = 2030, y = c(-0.1, 0.05, 0.2, 0.35), hjust = 0, size = 3,
           fontface = "bold", color = COLORS, parse = TRUE,
           label = c("'0 mm ' * y^-1", "'4 mm ' * y^-1",
                     "'5.3 mm ' * y^-1", "'10 mm ' * y^-1"))



# C: transect depth categories
t1 <- -1.5

row_2025 <- expansion %>%
  filter(Year == PROJ_YEAR, Label == "Moderate (5.3 mm/yr)")

t2         <- t1 - row_2025$Net      # modelled 2025 depth limit
t2_deep    <- t1 - row_2025$Net_hi   # CI bound: deepest limit
t2_shallow <- t1 - row_2025$Net_low  # CI bound: shallowest limit

DEM <- read_excel("Data/Corrected_Bathy.xlsx") %>%
  filter(transt == "Poquoson 3") %>%
  mutate(depth_cat = cut(MEAN, c(-Inf, t2, t1, Inf), right = FALSE,
                         labels = c("Deep", "Mid", "Shallow")))

pC <- ggplot(DEM, aes(Distance, MEAN, color = depth_cat)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = t2_deep, ymax = t2_shallow,
           fill = "gray70", alpha = 0.4) +
  geom_point() +
  geom_hline(yintercept = c(t1, t2)) +
  annotate("text", x = 0, y = c(t1, t2), hjust = 0, vjust = -0.5, size = 3,
           label = c("1993 Depth Limit (1.5 m)",
                     sprintf("Modelled 2025 Depth Limit (%.3f m)", abs(t2)))) +
  scale_color_manual(values = c("#006D2C", "#74C476", "#BAE4B3")) +
  labs(tag = "C", y = "Water Depth (m) [MLLW]", x = "Distance Along Transect") +
  shared_theme

# Export ------------------------------------------------------------------
ggsave("Figures/Figure2.png", (pA | pB) / pC, height = 6, width = 6)
