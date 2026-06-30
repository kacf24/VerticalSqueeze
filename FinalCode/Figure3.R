# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)

# 2. Configuration & Constants --------------------------------------------

setwd("C:/Users/Rocky/Desktop/VerticalSqueeze")

# File Paths
DATA_DIR <- "Data"
PROD_DIR <- "Products"
SAV_FILE <- file.path(DATA_DIR, "mapped_SAV.csv")
Z_FILE <- file.path(PROD_DIR,"Zmetrics.csv")


b <- Z_FILE %>% read_csv() %>%
  ggplot(aes(x=Year))+
  geom_point(aes(y=ZTemp), col = "#E76F51")+
  geom_smooth(aes(y=ZTemp), col = "#E76F51", fill = "#E76F51", method = "lm")+
  geom_point(aes(y=MeanZKD), col = "#EBCC2AFF") +
  geom_smooth(aes(y=MeanZKD), col = "#EBCC2AFF", fill = "#EBCC2AFF", method = "lm")+
  theme_classic(base_size = 12) + 
  ylab("Environmental Variation (Z-score)") +
  xlab("Year") + labs(tag = "A") +
  # Upper left labels
  annotate("text", x = -Inf, y = Inf, label = "SST", color = "#E76F51", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Kd", color = "#EBCC2AFF", hjust = -0.2, vjust = 3.5, fontface = "bold")

c <- Z_FILE %>% read_csv() %>%
  ggplot(aes(x=Year))+
  geom_point(aes(y=MeanZDeep), col = "#2A9D8F")+
  geom_smooth(aes(y=MeanZDeep), col = "#2A9D8F", method = "gam", fill = "#2A9D8F")+
  geom_point(aes(y=Mean_ZDeep), col = "#264653") +
  geom_smooth(aes(y=Mean_ZDeep), col = "#264653", method = "gam", fill = "#264653")+
  theme_classic(base_size = 12) + 
  ylab("Deep Edge Depth (Z-score)") +
  xlab("Year") + labs(tag = "C") +
  # Upper left labels
  annotate("text", x = -Inf, y = Inf, label = "Mapped SAV", color = "#2A9D8F", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Transects", color = "#264653", hjust = -0.2, vjust = 3.5, fontface = "bold")

d <- Z_FILE %>% read_csv() %>%
  ggplot(aes(x=Year))+
  geom_point(aes(y=MeanZTDWA), col = "#2A9D8F")+
  geom_smooth(aes(y=MeanZTDWA), col = "#2A9D8F", method = "gam", fill = "#2A9D8F")+
  geom_point(aes(y=Mean_ZCalc), col = "#264653") +
  geom_smooth(aes(y=Mean_ZCalc), col = "#264653", method = "gam", fill = "#264653")+
  theme_classic(base_size = 12) +
  ylab("Seagrass Coverage (Z-score)") +
  xlab("Year") + labs(tag = "B") +
  # Upper left labels
  annotate("text", x = -Inf, y = Inf, label = "Mapped SAV", color = "#2A9D8F", hjust = -0.2, vjust = 1.5, fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, label = "Transects", color = "#264653", hjust = -0.2, vjust = 3.5, fontface = "bold")

e<-b/d/c
e

ggsave("Figures/Figure3.png", plot = e, height = 12, width = 9)

temp <- Z_FILE %>% read_csv()
summary(lm(temp$MeanZKD~temp$Year))  
summary(lm(temp$ZTemp~temp$Year))  

summary(lm(temp$MeanZDeep~temp$MeanZKD))  
summary(lm(temp$Mean_ZDeep~temp$MeanZKD)) 
summary(lm(temp$MeanZTDWA~temp$MeanZKD))  
summary(lm(temp$Mean_ZCalc~temp$MeanZKD))  
