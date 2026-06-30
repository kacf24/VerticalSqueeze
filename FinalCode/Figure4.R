# 1. Setup & Libraries ----------------------------------------------------
library(tidyverse)
library(patchwork)
library(mgcv)
library(mgcViz)


setwd("C:/Users/Rocky/Desktop/VerticalSqueeze")

# 2. Configuration & Constants --------------------------------------------

# File Paths
PROD_DIR <- "Products"
DATA_DIR <- "Data"
Z_FILE  <- file.path(PROD_DIR, "Zmetrics.csv")
SAV_FILE <- file.path(DATA_DIR, "mapped_SAV.csv")




# 3. GAM Creation and Fitting --------------------------------------------

final_zscore<-Z_FILE %>% 
  read_csv() %>% 
  filter(Year > 1992)


mod_interaction <- gam(MeanZTDWA ~ te(MeanZKD, ZTemp), data = final_zscore)

mod_infl <- influence.gam(mod_interaction) 

# 2. Plot it to see if 2013 towers over everyone else
plot(final_zscore$Year, mod_infl, type = "h", lwd = 3,
     main = "Cook's Distance: Which Year is Breaking the Model?",
     ylab = "Influence", xlab = "Year")


final_zscore_sub <- final_zscore %>% 
  filter(!Year %in% c(1996, 2003, 2005, 2013, 2018, 2021)) 

mod_interaction <- gam(MeanZTDWA ~ te(MeanZKD, ZTemp), data = final_zscore_sub)
gam.check(mod_interaction)
summary(mod_interaction)

viz_model <- getViz(mod_interaction)

# Define your new expanded Y-axis and X-axis limits
y_bounds <- c(-2, 2)
x_bounds <- c(-2, 2)

start <- 1.7
end <- -1.20
spacer <- (start - end)/3 


# 2. Build the main plot over the EXPANDED grid
plot(sm(viz_model, 1), too.far = 1, ylim = y_bounds, xlim = x_bounds) + 
  l_fitRaster() + 
  
  # 3. NEW: Draw a 95% confidence ellipse around the points
  stat_ellipse(
    data = final_zscore_sub,
    aes(x = MeanZKD, y = ZTemp),
    type = "t",       # "t" is the default. You can also use "norm"
    level = 0.90,     # This represents a 95% confidence interval
    color = "black", 
    linewidth = 0.5,
    inherit.aes = FALSE 
  ) +
  
  # 5. Add the year labels slightly above each point
  geom_point(
    data = final_zscore_sub,
    aes(x = MeanZKD, y = ZTemp, label = Year), 
    color = "black",
    size = 1,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  # -------------------------------------------------------------------

labs(x = "Light Attenuation (Z-Score)",
     y = "Summer SST (Z-Score)",
     title = "") +
  
  scale_fill_gradient2(
    low = "darkred", 
    mid = "white", 
    high = "darkblue", 
    midpoint = 0,
    name = "Partial Effect",
    
    guide = guide_colorbar(
      frame.colour = "black", 
      ticks.colour = "black",
      barheight = unit(0.75, "npc"), 
      barwidth = unit(0.25, "cm"),
      title.position = "right",
      title.theme = element_text(angle = 270, hjust = 0.5, vjust = 0.5)
    )
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    legend.position = "right"
  ) + 
  geom_hline(aes(yintercept = 1.5), linetype = "dashed")+
  geom_segment(aes(x = start, xend = end, y = -2.5, yend = -2.5), linewidth = 1)+
  geom_text(aes(x=start - (spacer *0),y=-2.2,label="1990s"), size = 3) +
  geom_segment(aes(x = start - (spacer *0), xend = start - (spacer *0), y = -2.5, yend = -2.35), color = "black", linewidth = 0.75)+
  geom_segment(aes(x = start - (spacer *1), xend = start - (spacer *1), y = -2.5, yend = -2.35), color = "black", linewidth = 0.75)+
  geom_segment(aes(x = start - (spacer *2), xend = start - (spacer *2), y = -2.5, yend = -2.35), color = "black", linewidth = 0.75)+
  geom_segment(aes(x = start - (spacer *3), xend = start - (spacer *3), y = -2.5, yend = -2.35), color = "black", linewidth = 0.75)+
  geom_text(aes(x=start - (spacer *1),y=-2.2,label="2000s"), size = 3) +
  geom_text(aes(x=start - (spacer *2),y=-2.2,label="2010s"), size = 3) +
  geom_text(aes(x=start - (spacer *3),y=-2.2,label="2020s"), size = 3) +
  geom_text(aes(x=1.75, y=1.65,label="2050s level SST"), size = 3) +
  geom_text(aes(x=(start + end)/2,y=-2.75,label="Sampling Year"), size = 3) +
  ylim(c(-3, 2))





ggsave("Figures/Figure4.png", height = 3, width = 6)


