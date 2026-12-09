# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)
library(lubridate)
library(Hmisc)
library(mgcv)
library(nlme)
library(mgcViz)

setwd("C:/Users/Rocky/Desktop/PublicationsArchive/VerticalSqueeze")

DATA_DIR <- "Data"
PROD_DIR <- "Products"
FIG_DIR  <- "Figures"

dir.create(PROD_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,  showWarnings = FALSE, recursive = TRUE)

SAV_FILE     <- file.path(DATA_DIR, "mapped_SAV.csv")
KD_FILE      <- file.path(PROD_DIR, "processedWQstation.csv")
SST_FILE     <- file.path(DATA_DIR, "SST.csv")
TRAN_FILE    <- file.path(DATA_DIR, "transects.csv")
WD_TRAN_FILE <- file.path(DATA_DIR, "waterdepth_transects.csv")

# 2. Data Loading & Panel Construction ------------------------------------

# A. Water Quality (Light Attenuation, Kd)
kd_data <- read_csv(KD_FILE, show_col_types = FALSE) %>%
  filter(Parameter == "KD") %>%
  rename(Station = MonitoringStation) %>%
  select(-c(n_samples))

# B. Mapped SAV Polygons Joined with Station Kd (All Stations & Years)
sav_all <- read_csv(SAV_FILE, show_col_types = FALSE) %>%
  group_by(Station, Year) %>%
  summarise(
    Deep_Edge_Weighted = wtd.quantile(x = Depth, weights = DWA_Ha, probs = 0.05),
    Total_DWA          = sum(DWA_Ha, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(kd_data, by = c("Station", "Year")) %>%
  distinct(Station, Year, .keep_all = TRUE) %>%
  arrange(Station, Year) %>%
  mutate(
    Station    = factor(Station),
    # Global Z-scores preserve baseline spatial differences for LME random intercepts
    # Sign-invert Deep_Edge_Weighted so positive Z-scores = deeper colonization
    ZDeep_glob = as.numeric(scale(-Deep_Edge_Weighted)),
    ZKD_glob   = as.numeric(scale(YearlyAvg)),
    ZTDWA_glob = as.numeric(scale(Total_DWA))
  ) %>%
  group_by(Station) %>%
  mutate(
    # Station-standardized Z-scores place meadows of varying bathymetric size
    # on a common relative-change scale for the 2D GAMM interaction surface
    ZDeep_sta = as.numeric(scale(-Deep_Edge_Weighted)),
    ZKD_sta   = as.numeric(scale(YearlyAvg)),
    ZTDWA_sta = as.numeric(scale(Total_DWA))
  ) %>%
  ungroup()

# C. Regional Summer Sea Surface Temperature (NOAA DOISST v2.1, 0.25 deg)
SST <- read_csv(SST_FILE, show_col_types = FALSE) %>%
  mutate(
    Date       = mdy(Date),
    Year       = year(Date),
    Month      = month(Date),
    SeasonYear = if_else(Month == 12, Year + 1, Year),
    Season     = case_when(
      Month %in% c(12, 1, 2) ~ "Winter",
      Month %in% 3:5         ~ "Spring",
      Month %in% 6:8         ~ "Summer",
      TRUE                   ~ "Fall"
    )
  ) %>%
  filter(SeasonYear != 1981, SeasonYear != 2026, Season == "Summer") %>%
  group_by(SeasonYear) %>%
  summarise(
    meanTemp = mean(SST, na.rm = TRUE),
    sdTemp   = sd(SST, na.rm = TRUE),
    n        = sum(!is.na(SST)),
    .groups  = "drop"
  ) %>%
  mutate(
    ZTemp   = as.numeric(scale(meanTemp)),
    SEZTemp = (sdTemp / sqrt(n)) / sd(meanTemp)
  ) %>%
  rename(Year = SeasonYear) %>%
  select(Year, meanTemp, ZTemp, SEZTemp)

# Join SST to Station-Year Panel and Save
station_panel <- sav_all %>%
  left_join(SST %>% select(Year, ZTemp), by = "Year")

# D. Ground-Truthed Transect Water Depth & Survey Panel
Depth <- read_csv(WD_TRAN_FILE, show_col_types = FALSE) %>%
  filter(!is.na(transt)) %>%
  mutate(
    Transect = gsub(" ", "", transt),
    UID      = paste(Transect, Distance, sep = "_")
  ) %>%
  select(UID, Depth = `Depth(MLLW)`)

transect_panel <- read_csv(TRAN_FILE, show_col_types = FALSE) %>%
  mutate(UID = paste(Transect, Dist, sep = "_")) %>%
  left_join(Depth, by = "UID") %>%
  filter(!is.na(Depth), !is.na(Zm_calc)) %>%
  group_by(Transect, Year) %>%
  mutate(tot = sum(Zm_calc)) %>%
  ungroup() %>%
  filter(tot != 0) %>%
  group_by(Transect, Year) %>%
  summarise(
    Deep_Edge_Weighted = wtd.quantile(x = Depth, weights = Zm_calc, probs = 0.05),
    max_tran           = max(Dist, na.rm = TRUE),
    mean_pc            = mean(Zm_calc, na.rm = TRUE),
    .groups            = "drop"
  ) %>%
  mutate(
    Transect   = factor(Transect),
    ZDeep_glob = as.numeric(scale(-Deep_Edge_Weighted)),
    ZDist_glob = as.numeric(scale(max_tran)),
    ZPC_glob   = as.numeric(scale(mean_pc))
  ) %>%
  group_by(Transect) %>%
  mutate(
    ZDeep_sta = as.numeric(scale(-Deep_Edge_Weighted)),
    ZDist_sta = as.numeric(scale(max_tran)),
    ZPC_sta   = as.numeric(scale(mean_pc))
  ) %>%
  ungroup()


# E. Unclustered Bay-Wide Annual Summary (for Figure 3 Time-Series Plotting)
baywide_sav <- station_panel %>%
  group_by(Year) %>%
  summarise(
    MeanZKD   = mean(ZKD_sta, na.rm = TRUE),
    MeanZDeep = mean(ZDeep_sta, na.rm = TRUE),
    MeanZTDWA = mean(ZTDWA_sta, na.rm = TRUE),
    SEZKD     = sd(ZKD_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZKD_sta))),
    SEZDeep   = sd(ZDeep_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZDeep_sta))),
    SEZTDWA   = sd(ZTDWA_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZTDWA_sta))),
    .groups   = "drop"
  )

baywide_tran <- transect_panel %>%
  group_by(Year) %>%
  summarise(
    Mean_ZDeep = mean(ZDeep_sta, na.rm = TRUE),
    Mean_ZDist = mean(ZDist_sta, na.rm = TRUE),
    Mean_ZCalc = mean(ZPC_sta, na.rm = TRUE),
    SE_ZDeep   = sd(ZDeep_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZDeep_sta))),
    SE_ZDist   = sd(ZDist_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZDist_sta))),
    SE_ZCalc   = sd(ZPC_sta, na.rm = TRUE) / sqrt(sum(!is.na(ZPC_sta))),
    .groups    = "drop"
  )

final_zscore <- baywide_sav %>%
  left_join(SST %>% select(Year, ZTemp, SEZTemp), by = "Year") %>%
  left_join(baywide_tran, by = "Year")


# 3. Hierarchical Mixed-Effects Models (Trends & Deep-Edge Coupling) --------

# A. Regional Summer SST Trend (1984-2024, GLS with AR1)
gls_sst <- gls(
  ZTemp ~ Year,
  data        = SST %>% filter(Year >= 1984, Year <= 2024),
  correlation = corAR1(form = ~ Year),
  method      = "REML"
)

# B. Station-Level Kd Trend (Random Station Intercept + Within-Station AR1)
lme_kd <- lme(
  ZKD_glob ~ Year,
  random      = ~ 1 | Station,
  correlation = corAR1(form = ~ Year | Station),
  data        = station_panel %>% drop_na(ZKD_glob, Year),
  method      = "REML"
)

# C. Station-Level Coupling: Coverage ~ Deep-Edge Depth (Random Station + AR1)
lme_coup_sav <- lme(
  ZTDWA_glob ~ ZDeep_glob,
  random      = ~ 1 | Station,
  correlation = corAR1(form = ~ Year | Station),
  data        = station_panel %>% drop_na(ZTDWA_glob, ZDeep_glob),
  method      = "REML"
)

# D. Transect-Level Coupling: Coverage ~ Deep-Edge Depth (Random Transect + AR1)
lme_coup_tran <- lme(
  ZPC_glob ~ ZDeep_glob,
  random      = ~ 1 | Transect,
  correlation = corAR1(form = ~ Year | Transect),
  data        = transect_panel %>% drop_na(ZPC_glob, ZDeep_glob),
  method      = "REML"
)


# 5. Summary Tables & Diagnostics -----------------------------------------

extract_nlme <- function(mod, name) {
  s   <- summary(mod)$tTable[2, ]
  int <- if (inherits(mod, "gls")) {
    intervals(mod, which = "coef")$coef
  } else {
    intervals(mod, which = "fixed")$fixed
  }
  ci  <- int[2, c("lower", "upper")]
  phi <- coef(mod$modelStruct$corStruct, unconstrained = FALSE)
  tibble(
    Model   = name,
    Slope   = round(s["Value"], 4),
    SE      = round(s["Std.Error"], 4),
    CI_95   = sprintf("[%.3f, %.3f]", ci[1], ci[2]),
    AR1_phi = round(phi, 3),
    t_val   = round(s["t-value"], 2),
    p_val   = signif(s["p-value"], 3)
  )
}

hier_summary <- bind_rows(
  extract_nlme(gls_sst,       "Regional SST ~ Year (GLS-AR1)"),
  extract_nlme(lme_kd,        "Station Kd ~ Year (LME + AR1)"),
  extract_nlme(lme_coup_sav,  "Station Coupling: Coverage ~ DeepEdge (LME + AR1)"),
  extract_nlme(lme_coup_tran, "Transect Coupling: Coverage ~ DeepEdge (LME + AR1)")
)

 a<-station_panel %>%
  ggplot(aes(x = Year)) +
  geom_point(aes(y = ZTemp), col = "#E76F51",alpha = 0.15) +
  geom_smooth(aes(y = ZTemp), col = "#E76F51", fill = "#E76F51", method = "lm") +
  geom_point(aes(y = ZKD_glob), col = "#EBCC2AFF",alpha = 0.15) +
  geom_smooth(aes(y = ZKD_glob), col = "#EBCC2AFF", fill = "#EBCC2AFF", method = "lm") +
  theme_classic(base_size = 12) +
  ylab("Environmental Variation (Z-score)") +
  xlab("Year") + labs(tag = "A") +
  annotate("text", x = -Inf, y = Inf, label = "SST", color = "#E76F51", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Kd", color = "#EBCC2AFF", hjust = -0.2, vjust = 3.5, fontface = "bold")


  b<-ggplot() +
  geom_point(aes(y = ZTDWA_sta,x = Year), col = "#2A9D8F", data = station_panel, alpha = 0.15) +
  geom_smooth(aes(y = ZTDWA_sta, x= Year), col = "#2A9D8F", method = "gam", fill = "#2A9D8F", data = station_panel) +
  geom_point(aes(y = ZPC_sta,x = Year), col = "#264653", data = transect_panel, alpha = 0.15) +
  geom_smooth(aes(y = ZPC_sta, x = Year), col = "#264653", method = "gam", fill = "#264653", data = transect_panel) +
  theme_classic(base_size = 12) +
  ylab("Seagrass Coverage (Z-score)") +
  xlab("Year") + labs(tag = "B") +
  annotate("text", x = -Inf, y = Inf, label = "Mapped SAV", color = "#2A9D8F", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Transects", color = "#264653", hjust = -0.2, vjust = 3.5, fontface = "bold")

 
  
  c<-ggplot() +
  geom_point(aes(y = ZDeep_sta,x = Year), col = "#2A9D8F", data = station_panel, alpha = 0.15) +
  geom_smooth(aes(y = ZDeep_sta,x = Year), col = "#2A9D8F", method = "gam", fill = "#2A9D8F", data = station_panel) +
  geom_point(aes(y = ZDeep_sta,x = Year), col = "#264653", data = transect_panel, alpha = 0.15) +
  geom_smooth(aes(y = ZDeep_sta,x = Year), col = "#264653", method = "gam", fill = "#264653", data = transect_panel) +
  theme_classic(base_size = 12) +
  ylab("Deep Edge Depth (Z-score; + = deeper)") +
  xlab("Year") + labs(tag = "C") +
  annotate("text", x = -Inf, y = Inf, label = "Mapped SAV", color = "#2A9D8F", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Transects", color = "#264653", hjust = -0.2, vjust = 3.5, fontface = "bold")

e <- a / b / c
e

ggsave("Figures/Figure3.png", plot = e, height = 12, width = 9)
