# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)

# 2. Configuration & Constants --------------------------------------------

setwd("C:/Users/Rocky/Desktop/PublicationsArchive/VerticalSqueeze")

# File Paths
DATA_DIR <- "Data"
PROD_DIR <- "Products"
SAV_FILE <- file.path(DATA_DIR, "mapped_SAV.csv")
Z_FILE <- file.path(PROD_DIR,"Zmetrics.csv")


a<-SAV_FILE %>% 
  read_csv() %>% 
  group_by(Station) %>%
  ggplot(aes(x = Year,
             y = DWA_Ha)) +
  geom_bar(stat = "identity", fill="black") +
  labs(x = "Year",
       y = "Density Weighted Area (ha)") +
  theme_classic()

z<-SAV_FILE %>% 
  read_csv() %>% 
  group_by(Year) %>%
  summarise(totgrass = sum(DWA_Ha))
mean(z$totgrass)
sd(z$totgrass)

ggsave("Figures/FigureS2.png", plot = a, height = 3, width = 6)