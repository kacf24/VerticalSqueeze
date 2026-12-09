# =========================================================================
# Effects of previous-year light attenuation and previous-summer heat
# extremes on seagrass coverage (station-level mixed-effects framework)
#
# Response : log(Total density-weighted SAV area, ha) per station-year
# Light    : Kd (m^-1), raw annual station average; current and previous year
# Heat     : MeanSummerTemp = days Jun-Aug with regional SST > 28 deg C;
#            current and previous summer
# Structure: random station intercept           -> repeated measures
#            smooth of Longitude x Latitude     -> spatial dependence
#            continuous-time AR1 within station -> temporal autocorrelation
#
# No years are excluded as outliers. Every model uses the same station-years
# (those with all four predictors available) so results are comparable.
# =========================================================================

# 1. Setup ----------------------------------------------------------------
library(tidyverse)
library(lubridate)
library(mgcv)
library(nlme)

make_fullsize <- function() structure("", class = "fullsizebar")

ggplot_add.fullsizebar <- function(obj, g, name = "fullsizebar") {
  h <- ggplotGrob(g)$heights
  panel <- which(grid::unitType(h) == "null")
  panel_height <- unit(1, "npc") - sum(h[-panel])
  
  g + 
    guides(fill = guide_colorbar(barheight = panel_height,
                                 title.position = "right")) +
    theme(legend.title = element_text(angle = -90, hjust = 0.5))
}

setwd("C:/Users/Rocky/Desktop/PublicationsArchive/VerticalSqueeze")

DATA_DIR <- "Data"
PROD_DIR <- "Products"
FIG_DIR  <- "Figures"
dir.create(PROD_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,  showWarnings = FALSE, recursive = TRUE)

SAV_FILE <- file.path(DATA_DIR, "mapped_SAV.csv")
SST_FILE <- file.path(DATA_DIR, "SST.csv")
TP_FILE  <- file.path(DATA_DIR, "archive/TP_datafile.csv")    # used only for station Lat/Lon
KD_FILE  <- file.path(PROD_DIR, "processedWQstation.csv")     # Kd (YearlyAvg) by station-year

HEAT_THRESHOLD <- 28   # deg C

# 2. Build station-year panel ---------------------------------------------

# Station coordinates (one row per station, taken from the water-quality file)
coords <- read_csv(TP_FILE, show_col_types = FALSE) %>%
  group_by(Station = grp) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude), .groups = "drop")

# Light attenuation, plus the same value attached to the following year
kd <- read_csv(KD_FILE, show_col_types = FALSE) %>%
  filter(Parameter == "KD") %>%
  transmute(Station = MonitoringStation, Year, Kd = YearlyAvg)

kd_lag <- kd %>% transmute(Station, Year = Year + 1, Kd_lag1 = Kd)

# Seagrass coverage: total density-weighted area per station-year
sav <- read_csv(SAV_FILE, show_col_types = FALSE) %>%
  group_by(Station, Year) %>%
  summarise(Total_DWA = sum(DWA_Ha, na.rm = TRUE), .groups = "drop")

# Regional heat extremes: days in Jun-Aug with daily SST above the threshold
sst <- read_csv(SST_FILE, show_col_types = FALSE) %>%
  mutate(Date = mdy(Date), Year = year(Date), Month = month(Date)) %>%
  filter(Month %in% 6:8) %>%
  group_by(Year) %>%
  summarise(MeanSummerTemp = mean(SST, na.rm = TRUE),
            n_days = sum(!is.na(SST)), .groups = "drop") %>%
  filter(n_days >= 90) %>%          # complete summers only
  select(Year, MeanSummerTemp)

heat_lag <- sst %>% transmute(Year = Year + 1, MeanSummerTemp_lag1 = MeanSummerTemp)

# Lags are matched by calendar year, so a gap in a record gives NA (and the
# row is dropped) instead of silently pairing years that are 2+ years apart.
dat <- sav %>%
  left_join(kd,        by = c("Station", "Year")) %>%
  left_join(kd_lag,    by = c("Station", "Year")) %>%
  left_join(coords,    by = "Station") %>%
  left_join(sst,       by = "Year") %>%
  left_join(heat_lag,  by = "Year") %>%
  filter(Total_DWA > 0) %>%
  drop_na(Kd, Kd_lag1, MeanSummerTemp, MeanSummerTemp_lag1, Latitude, Longitude) %>%
  mutate(logDWA = log(Total_DWA), Station = factor(Station)) %>%
  arrange(Station, Year) %>%
  as.data.frame()

write_csv(dat, file.path(PROD_DIR, "station_panel.csv"))

cat("Stations:", n_distinct(dat$Station),
    "| Station-years:", nrow(dat),
    "| Years:", min(dat$Year), "-", max(dat$Year), "\n")
cat("\nHot days (> ", HEAT_THRESHOLD, " C) by year in the panel:\n", sep = "")
print(dat %>% distinct(Year, MeanSummerTemp, MeanSummerTemp_lag1) %>% filter(MeanSummerTemp > 0 | MeanSummerTemp_lag1 > 0) %>%
        as_tibble(), n = Inf)
cat("Share of station-years with zero hot days this summer / previous summer:",
    round(mean(dat$MeanSummerTemp == 0), 2), "/", round(mean(dat$MeanSummerTemp_lag1 == 0), 2), "\n")

# 3. Models ---------------------------------------------------------------
# All models share the same dependence structure:
#   random = list(Station = ~ 1)               station random intercept
#   s(Longitude, Latitude)                     spatial surface (low k: few stations)
#   corCAR1(form = ~ Year | Station)           AR1 within station; handles gaps in years

ctrl <- list(niterEM = 0, msMaxIter = 500, returnObject = TRUE)

fit_gamm <- function(f, data) {
  gamm(f, random = list(Station = ~ 1),
       correlation = corCAR1(form = ~ Year | Station),
       data = data, method = "REML", control = ctrl)
}

# A. Additive models: every combination of current / lagged light and heat.
#    m_ll is the lagged-lagged model; the others are shown for comparison.
m_cc <- fit_gamm(logDWA ~ Kd      + MeanSummerTemp      + s(Longitude, Latitude, k = 5), dat)
m_lc <- fit_gamm(logDWA ~ Kd_lag1 + MeanSummerTemp      + s(Longitude, Latitude, k = 5), dat)
m_cl <- fit_gamm(logDWA ~ Kd      + MeanSummerTemp_lag1 + s(Longitude, Latitude, k = 5), dat)
m_ll <- fit_gamm(logDWA ~ Kd_lag1 + MeanSummerTemp_lag1 + s(Longitude, Latitude, k = 5), dat)

# B. Flexible lagged model with light x heat interaction
#    (MeanSummerTemp_lag1 has few distinct values, so its smooth uses k = 3)
m_int <- fit_gamm(
  logDWA ~ s(Kd_lag1) + s(MeanSummerTemp_lag1) + ti(Kd_lag1,MeanSummerTemp_lag1)  + s(Longitude, Latitude, k = 15), dat)

gam.check(m_int$gam)
summary(m_int$gam)
# 4. Results --------------------------------------------------------------
phi <- function(m) round(coef(m$lme$modelStruct$corStruct, unconstrained = FALSE), 3)

# Reporting steps: 0.1 1/m for Kd terms, 5 hot days for heat terms
units <- c(Kd = 0.1, Kd_lag1 = 0.1, MeanSummerTemp = 5, MeanSummerTemp_lag1 = 5)

effect_table <- function(m, model_name) {
  p <- summary(m$gam)$p.table
  tibble(Model = model_name, Term = rownames(p), Estimate = p[, "Estimate"],
         SE = p[, "Std. Error"], p = p[, "Pr(>|t|)"]) %>%
    filter(Term != "(Intercept)") %>%
    mutate(Per = unname(units[Term]),
           Pct_change = 100 * (exp(Estimate * Per) - 1))
}

effects <- bind_rows(
  effect_table(m_cc, "Current Kd, current heat"),
  effect_table(m_lc, "Lag-1 Kd, current heat"),
  effect_table(m_cl, "Current Kd, lag-1 heat"),
  effect_table(m_ll, "Lag-1 Kd, lag-1 heat")
)

cat("\n=== A. Additive models: % change in coverage per 'Per' units (Kd: 0.1 1/m, heat: 5 days) ===\n")
print(effects, width = Inf, n = Inf)
cat("AR1 phi (1-yr correlation), lag-lag model:", phi(m_int), "\n")

cat("\n=== B. Smooth + interaction model (lag-1 Kd, lag-1 heat) ===\n")
print(summary(m_int$gam))
cat("AR1 phi (1-yr correlation):", phi(m_int), "\n")

write_csv(effects, file.path(PROD_DIR, "lag_effects.csv"))

# 5. Diagnostics: residual spatial autocorrelation ------------------------
# Moran's I on station-mean normalized residuals (needs the 'ape' package)
if (requireNamespace("ape", quietly = TRUE)) {
  res <- dat %>%
    mutate(r = residuals(m_ll$lme, type = "normalized")) %>%
    group_by(Station) %>%
    summarise(r = mean(r), Longitude = first(Longitude), Latitude = first(Latitude),
              .groups = "drop")
  d <- as.matrix(dist(res[, c("Longitude", "Latitude")]))
  w <- 1 / d; diag(w) <- 0
  cat("\nMoran's I of station-mean residuals (lag-lag model):\n")
  print(ape::Moran.I(res$r, w))
}

# 6. Figure: lagged light x lagged heat surface ---------------------------

ref_2025 <- mean(sst$MeanSummerTemp[sst$Year == 2025], na.rm = TRUE)       # observed 2025 summer mean
ref_proj <- mean(sst$MeanSummerTemp[sst$Year %in% 2010:2019], na.rm = TRUE) + 1.7   # 2010s mean + 1.7 C (projection)
cat("2025 mean summer SST:", round(ref_2025, 2),
    "| 2010s mean + 1.7 (projection):", round(ref_proj, 2), "\n")
if (is.nan(ref_2025)) warning("No complete 2025 summer in the SST file: the 2025 line will not be drawn.")

# Prediction grid: observed Kd range, temperature extended up to 27 deg C
T_MAX <- max(27, max(dat$MeanSummerTemp_lag1))
grid <- expand.grid(
  Kd_lag1             = seq(min(dat$Kd_lag1), max(dat$Kd_lag1), length.out = 150),
  MeanSummerTemp_lag1 = seq(min(dat$MeanSummerTemp_lag1), T_MAX, length.out = 150)
)
grid$Longitude <- median(dat$Longitude)   # required by predict(); spatial term is excluded below
grid$Latitude  <- median(dat$Latitude)

# Combined light + heat effect (centered, so 0 = average/neutral; no intercept or spatial term)
trm <- predict(m_int$gam, newdata = grid, type = "terms",
               terms = c("s(Kd_lag1)", "s(MeanSummerTemp_lag1)",
                         "ti(Kd_lag1,MeanSummerTemp_lag1)"))
grid$effect <- rowSums(trm)

# Mask cells far from observations, but keep the extension above the observed
# temperature range (up to T_MAX) wherever Kd is within its observed range
far <- mgcv::exclude.too.far(grid$Kd_lag1, grid$MeanSummerTemp_lag1,
                             dat$Kd_lag1, dat$MeanSummerTemp_lag1, dist = 0.25)
extend <- grid$MeanSummerTemp_lag1 > max(dat$MeanSummerTemp_lag1)
kd_out <- grid$Kd_lag1 < min(dat$Kd_lag1) | grid$Kd_lag1 > max(dat$Kd_lag1)
far[extend] <- kd_out[extend]
grid$effect[far] <- NA

lim <- max(abs(grid$effect), na.rm = TRUE)    # symmetric scale keeps white at zero

x_right <- max(grid$Kd_lag1)

p <- ggplot(grid, aes(Kd_lag1, MeanSummerTemp_lag1)) +
  geom_raster(aes(fill = effect)) +
  geom_point(data = dat, aes(Kd_lag1, MeanSummerTemp_lag1), size = 0.7, alpha = 0.6) +
  # observed-data limit (extrapolation begins above this)
  scale_fill_gradient2(low = "firebrick", mid = "white", high = "royalblue",
                       midpoint = 0, limits = c(-lim, lim), na.value = "grey92",
                       name = "Partial Effect on log(coverage)",
                       guide = guide_colourbar(barheight = 12, ticks.colour = "black")) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = expression("Previous-year K"[d]~"(m"^-1*")"),
       y = "Prev.-summer mean SST(\u00B0C)") +
  theme_classic(base_size = 12) + make_fullsize()

print(p)



ggsave("Figures/Figure4.png",p, height = 3, width = 6)
