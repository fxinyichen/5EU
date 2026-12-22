
library(dlnm)
library(splines)
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(viridis)
library(stringr)

#==============================================================================
# Code for plots (AF: attributable fraction; LLE: loss in life expectancy)
# 1) region-year variations
# 2) regional annual average
# 3) yearly country-level trend 
# Note: the example for 65+ group and heat effect is shown here,
# the functions can be applied to other age groups or cold/net effect
#==============================================================================


# AF -----
## Region-Year -----
AF_STVdf <- bind_rows(df_metric_GE65_list, .id = "country") %>%
  select(country, sample, id_region, year, AFH, AFC, AFN) %>%
  pivot_longer(
    cols = c(AFH, AFC, AFN),
    names_to = "temp_type",
    values_to = "AF") %>%
  mutate(temp_type = recode(temp_type,
                            AFH = "heat", AFC = "cold", AFN = "net"))

overall_AFmeans <- AF_STVdf %>%
  filter(!year %in% c(2020,2021)) %>%
  group_by(temp_type) %>%
  summarise(overall_AFmean = mean(AF),
            .groups = "drop" )
overall_AFmeans

AF_mapYr <- AF_STVdf %>%
  filter(!year %in% c(2020,2021)) %>%
  left_join(overall_AFmeans, by = "temp_type") %>%
  group_by(country, id_region, year, temp_type) %>%
  summarise(
    AF_med = median(AF),
    AF_post = mean(AF > overall_AFmean),
    .groups = "drop"
  )

quantile(AF_mapYr$AF_med, probs = seq(0,1,0.1))

# breaks and colors
## AF - heat
breaks_AFH <- c(-Inf, 0, 1,2,3,4,5,Inf)
labels_AFH <- sapply(seq_along(breaks_AFH[-1]), function(i) {
  if(is.infinite(breaks_AFH[i+1])) return(paste0(">", breaks_AFH[i]))
  paste0(breaks_AFH[i], "-", breaks_AFH[i+1])
})
labels_AFH[1] <- "<0"

colors_AFH <-c(
  colorRampPalette(brewer.pal(9, "Greys"))(length(labels_AFH))[2],
  colorRampPalette(brewer.pal(9, "Reds"))(length(labels_AFH))[-1]) 
names(colors_AFH) <- labels_AFH


## AF - cold/net
breaks_AFCN <- c(-Inf, 0, 1,2,3,4,5,Inf)*3
labels_AFCN <- sapply(seq_along(breaks_AFCN[-1]), function(i) {
  if(is.infinite(breaks_AFCN[i+1])) return(paste0(">", breaks_AFCN[i]))
  paste0(breaks_AFCN[i], "-", breaks_AFCN[i+1])
})
labels_AFCN[1] <- "<0"

colors_AFC <-c(
  colorRampPalette(brewer.pal(9, "Greys"))(length(labels_AFCN))[2],
  colorRampPalette(brewer.pal(9, "Blues"))(length(labels_AFCN))[-1]) 
names(colors_AFC) <- labels_AFCN

colors_AFN <-c(
  colorRampPalette(brewer.pal(9, "Greys"))(length(labels_AFCN))[2],
  colorRampPalette(brewer.pal(9, "Purples"))(length(labels_AFCN))[-1]) 
names(colors_AFN) <- labels_AFCN


## post - shared
post_breaks <- c(0, 0.05, 0.2, 0.8, 0.95,1)
post_labels <- c("0.00-0.05","0.05-0.20", "0.20-0.80", "0.80-0.95","0.95-1.00")

colors_post <- colorRampPalette(brewer.pal(9, "Greens"))(length(post_labels)+1)[-1]
names(colors_post) <- post_labels


AFH_mapYr <- AF_mapYr %>% filter(temp_type == "heat") %>%
  mutate(
    AF_cut = cut(AF_med*100, breaks = breaks_AFH,labels = labels_AFH,
                 include.lowest = TRUE),
    # Posterior probability
    AF_post_cut = cut(AF_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE))

AFC_mapYr <- AF_mapYr %>% filter(temp_type == "cold") %>%
  mutate(
    AF_cut = cut(AF_med*100, breaks = breaks_AFCN,labels = labels_AFCN,
                 include.lowest = TRUE),
    # Posterior probability
    AF_post_cut = cut(AF_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )

AFN_mapYr <- AF_mapYr %>% filter(temp_type == "net") %>%
  mutate(
    AF_cut = cut(AF_med*100, breaks = breaks_AFCN,labels = labels_AFCN,
                 include.lowest = TRUE),
    # Posterior probability
    AF_post_cut = cut(AF_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )


Bound_nuts2 <- bound_5EU %>%
  mutate(NUTS2 = substr(NUTS_ID, 1, 4)) %>%
  group_by(NUTS2) %>%
  summarise(geometry = st_union(geometry),.groups = "drop")

AF_heat_map <- bound_5EU %>%
  left_join(AFH_mapYr, by = c("Country" = "country", "id_region"))
AF_cold_map <- bound_5EU %>%
  left_join(AFC_mapYr, by = c("Country" = "country", "id_region"))
AF_net_map <- bound_5EU %>%
  left_join(AFN_mapYr, by = c("Country" = "country", "id_region"))

year_labs <- data.frame(
  year = unique(AF_heat_map$year),
  x = bb["xmax"] - 0.1 * (bb["xmax"] - bb["xmin"]),
  y = bb["ymax"] - 0.02 * (bb["ymax"] - bb["ymin"])
)


## PLOT STV-AF (USE HEAT AS AN EXAMPLE, COLD/NET EFFECT PLOTS ARE SIMILAR)
p_STV_AFH <- ggplot(AF_heat_map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = AF_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  geom_label(data = year_labs,
             aes(x = x, y = y, label = year),##
             inherit.aes = FALSE,
             hjust = 0,
             vjust = 0.5,
             fontface = "bold",
             size = 3,
             label.size = 0,
             fill = scales::alpha("white", 0.7)) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_AFH,
    drop = TRUE,
    guide = guide_legend(nrow = 1)
  ) +
  facet_wrap(~year, ncol = 4) +
  labs(title = "A. Heat-related attributable fraction (%) for people aged 65+") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )


p_STV_AFHpost <- ggplot(AF_heat_map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = AF_post_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  geom_label(data = year_labs,
             aes(x = x, y = y, label = year),##
             inherit.aes = FALSE,
             hjust = 0,
             vjust = 0.5,
             fontface = "bold",
             size = 3,
             label.size = 0,
             fill = scales::alpha("white", 0.7)) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_post,
    drop = TRUE,
    guide = guide_legend(nrow = 1)
  ) +
  facet_wrap(~year, ncol = 4) +
  labs(title = "B. Probability that heat-related attributable fraction is higher than the overall mean for 65+") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )


## Regional ----
map_AFregional <- left_join(bound_5EU, summary_AF_REG, 
                            by = c("id_region", "Country"))


## [ 65+ ]
# Heat
p_AFregional_Heat_GE65 <- 
  ggplot(map_AFregional %>% filter (AgeGroup== "65+")) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = AFH_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_AFH,
    drop = TRUE,
    guide = guide_legend(ncol = 1)
  ) +
  labs(title = "A. Heat-related AF (%)") +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

# heat post
p_AFregional_Heatpost_GE65 <- 
  ggplot(map_AFregional %>% filter (AgeGroup== "65+")) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = AFH_post_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_post,
    drop = TRUE,
    guide = guide_legend(ncol = 1)
  ) +
  labs(title = " ") +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_blank(),
    axis.text= element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

## Trend -----
temp_cols <- c(
  heat = colorRampPalette(brewer.pal(9, "Reds"))(5)[4],
  cold = colorRampPalette(brewer.pal(9, "Blues"))(5)[4],
  net  = colorRampPalette(brewer.pal(9, "Purples"))(5)[4]
)

## adjust places to put the max/min label
AFmax_lab65 <- AF_byYr_65df %>%
  group_by(Country, temp_type) %>%
  slice_max(order_by = med, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    max_lab = sprintf("%.1f%% ('%02d)", med, year %% 100),
    offset_x = case_when(
      year <= 2006 ~ 0.5, 
      year >= 2022 ~ -0.35,
      TRUE ~ 0.35
    ),
    offset_y = 0.25
  ) %>%
  mutate(
    offset_x = case_when(
      Country == "Spain"    & temp_type == "heat" ~ -0.45,
      Country == "Portugal" & temp_type == "heat" ~ -0.45,
      Country == "France"   & temp_type == "cold" ~ 0.45,
      TRUE ~ offset_x
    ),
    offset_y = case_when(
      Country == "Spain"    & temp_type == "heat" ~ -0.30,
      Country == "Greece"    & temp_type == "net" ~ -1.50,
      Country == "Portugal" & temp_type == "heat" ~  0.25,
      Country == "France"   & temp_type == "cold" ~  0.35,
      TRUE ~ offset_y
    ),
    lab_x = year + offset_x,
    lab_y = med + offset_y,
    hjust_lab = if_else(offset_x < 0, 1, 0)
  )

AFmin_lab65 <- AF_byYr_65df %>%
  group_by(Country, temp_type) %>%
  slice_min(order_by = med, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    min_lab = sprintf("%.1f%% ('%02d)", med, year %% 100),
    offset_x = case_when(
      year <= 2006 ~ 0.35,
      year >= 2022 ~ -0.35,
      TRUE ~ 0.35
    ),
    offset_y = -0.25
  ) %>%
  mutate(
    offset_x = case_when(
      Country == "France" & temp_type == "heat" ~ 0.55,
      Country == "Italy"  & temp_type == "heat" ~ 0.45,
      Country == "Spain"  & temp_type == "net"  ~ -0.45,
      TRUE ~ offset_x
    ),
    offset_y = case_when(
      Country == "France" & temp_type == "heat" ~  0.60,
      Country == "Italy"  & temp_type == "heat" ~ -0.15,
      Country == "Spain"  & temp_type == "net"  ~ -0.20,
      TRUE ~ offset_y
    ),
    lab_x = year + offset_x,
    lab_y = med + offset_y,
    hjust_lab = if_else(offset_x < 0, 1, 0)
  )


library(ggh4x)
pp_AF_HCN_byYr_GE65 <- ggplot(AF_byYr_65df, aes(x = year, y = med)) +
  geom_ribbon(
    data = AF_byYr_65df %>% filter(year <= 2019),
    aes(ymin = LL, ymax = UL, fill = temp_type,
        group = interaction(AgeGroup, Country)),
    alpha = 0.20
  ) +
  geom_line(
    data = AF_byYr_65df %>% filter(year <= 2019),
    aes(color = temp_type, group = interaction(AgeGroup, Country)),
    linewidth = 0.9
  ) +
  geom_ribbon(
    data = AF_byYr_65df %>% filter(year >= 2022),
    aes(ymin = LL, ymax = UL, fill = temp_type,
        group = interaction(AgeGroup, Country)),
    alpha = 0.20
  ) +
  geom_line(
    data = AF_byYr_65df %>% filter(year >= 2022),
    aes(color = temp_type, group = interaction(AgeGroup, Country)),
    linewidth = 0.9
  ) +
  geom_ribbon(
    data = AFtrend_summary,
    aes(ymin = LL, ymax = UL, group = Country),
    fill = "grey70", alpha = 0.30
  ) +
  geom_line(
    data = AFtrend_summary,
    aes(y = med, group = Country),
    color = "grey40", linewidth = 0.7, linetype = "dashed"
  ) +
  geom_text(
    data = AFslopes_long,
    aes(label = slope_lab),
    x = Inf, y = Inf, hjust = 1.05, vjust = 1.8,
    inherit.aes = FALSE, size = 3
  ) +
  geom_point(
    data = AFmax_lab65,
    aes(x = year, y = med),
    inherit.aes = FALSE, color = "black", size = 1.8
  ) +
  geom_text(
    data = AFmax_lab65,
    aes(x = lab_x, y = lab_y, label = max_lab, hjust = hjust_lab),
    inherit.aes = FALSE, size = 3, color = "black", vjust = -0.2
  ) +
  geom_point(
    data = AFmin_lab65,
    aes(x = year, y = med),
    inherit.aes = FALSE, color = "black", size = 1.8
  ) +
  geom_text(
    data = AFmin_lab65,
    aes(x = lab_x, y = lab_y, label = min_lab, hjust = hjust_lab),
    inherit.aes = FALSE, size = 3, color = "black", vjust = 1.0
  ) +
  facet_grid(
    temp_type ~ Country,
    scales = "free_y",
    labeller = labeller(
      temp_type = c(heat = "Heat", cold = "Cold", net = "Net")
    )
  ) +
  ggh4x::facetted_pos_scales(
    y = list(
      temp_type == "heat" ~ scale_y_continuous(
        limits = c(0, 6),
        breaks = seq(0, 6, by = 1)
      ),
      temp_type == "cold" ~ scale_y_continuous(
        limits = c(0, 18),
        breaks = seq(0, 18, by = 3)
      ),
      temp_type == "net" ~ scale_y_continuous(
        limits = c(0, 18),
        breaks = seq(0, 18, by = 3)
      )
    )
  ) +
  scale_x_continuous(
    breaks = c( 2004, 2010, 2015, 2020, 2024),
    limits = c(2004, 2024)
  ) +
  scale_color_manual(values = temp_cols) +
  scale_fill_manual(values = temp_cols) +
  theme_bw() +
  labs(
    y = "",
    x = "",
    title = "Temporal trends of AF (%) for 65+"
  ) +
  theme(
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 12),
    strip.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  )

pp_AF_HCN_byYr_GE65

# LLE -----
## Region-Year ----
overall_meansLife <- lifeBurden_df %>% filter(!year %in% c(2020,2021))%>%
  group_by(temp_type) %>% # different overall means for heat and cold
  summarise(
    overall_YLLmean = mean(YLL),
    overall_Lossmean = mean(Loss_ex),
    .groups = "drop"
  )

lifeBurden_mapYr <- lifeBurden_df %>% filter(!year %in% c(2020,2021))%>%
  left_join(overall_meansLife, by = "temp_type") %>%
  group_by(country, id_region, year, temp_type) %>%
  summarise(
    YLL_med = median(YLL),
    Loss_ex_med = median(Loss_ex),
    YLL_post = mean(YLL > overall_YLLmean),
    Loss_post = mean(Loss_ex > overall_Lossmean),
    .groups = "drop"
  )
# colors and breaks
breaks_LLEH <-c(-Inf,0, 3,6,9,12,15,Inf)# in months (break by year but label by month)
labels_LLEH <- sapply(seq_along(breaks_LLEH[-1]), function(i) {
  if(is.infinite(breaks_LLEH[i+1])) return(paste0(">", breaks_LLEH[i]))
  paste0(breaks_LLEH[i], "-", breaks_LLEH[i+1])
})
labels_LLEH[1] <- "<0"
colors_LLEH <- c(colorRampPalette(brewer.pal(9, "Greys"))(length(labels_LLEH))[2],
                 colorRampPalette(brewer.pal(9, "Reds"))(length(labels_LLEH))[-1])
names(colors_LLEH) <- labels_LLEH


breaks_LLEC <-c(-Inf,0,3,6,9,12,15,Inf)*2
labels_LLEC <- sapply(seq_along(breaks_LLEC[-1]), function(i) {
  if(is.infinite(breaks_LLEC[i+1])) return(paste0(">", breaks_LLEC[i]))
  paste0(breaks_LLEC[i], "-", breaks_LLEC[i+1])
})
labels_LLEC[1] <- "<0"
colors_LLEC <- c(colorRampPalette(brewer.pal(9, "Greys"))(length(labels_LLEC))[2],
                 colorRampPalette(brewer.pal(9, "Blues"))(length(labels_LLEC))[-1])
names(colors_LLEC) <- labels_LLEC

breaks_LLEN <-c(-Inf,0,3,6,9,12,15,Inf)*2
labels_LLEN <- sapply(seq_along(breaks_LLEN[-1]), function(i) {
  if(is.infinite(breaks_LLEN[i+1])) return(paste0(">", breaks_LLEN[i]))
  paste0(breaks_LLEN[i], "-", breaks_LLEN[i+1])
})
labels_LLEN[1] <- "<0"
colors_LLEN <- c(colorRampPalette(brewer.pal(9, "Greys"))(length(labels_LLEN))[2],
                 colorRampPalette(brewer.pal(9, "Purples"))(length(labels_LLEN))[-1])
names(colors_LLEN) <- labels_LLEN

# prepare for plot  
## heat
LLEH_mapYr <- lifeBurden_mapYr %>% 
  filter(temp_type == "heat") %>%
  mutate(
    LLE_cut = cut(Loss_ex_med,breaks = breaks_LLEH/12,labels = labels_LLEH, include.lowest = TRUE ),
    # Posterior probability
    LLE_post_cut = cut(Loss_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )
# cold
LLEC_mapYr <- lifeBurden_mapYr %>% 
  filter(temp_type == "cold") %>%
  mutate(
    LLE_cut = cut(Loss_ex_med,breaks = breaks_LLEC/12,labels = labels_LLEC, include.lowest = TRUE ),
    # Posterior probability
    LLE_post_cut = cut(Loss_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )
#net
LLEN_mapYr <- lifeBurden_mapYr %>% 
  filter(temp_type == "net") %>%
  mutate(
    LLE_cut = cut(Loss_ex_med,breaks = breaks_LLEN/12,labels = labels_LLEN, include.lowest = TRUE ),
    # Posterior probability
    LLE_post_cut = cut(Loss_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )

LLE_heat_map <- bound_5EU %>%
  left_join(LLEH_mapYr, by = c("Country" = "country", "id_region"))
LLE_cold_map <- bound_5EU %>%
  left_join(LLEC_mapYr, by = c("Country" = "country", "id_region"))
LLE_net_map <- bound_5EU %>%
  left_join(LLEN_mapYr, by = c("Country" = "country", "id_region"))

year_labs <- data.frame(
  year = unique(LLE_heat_map$year),
  x = bb["xmax"] - 0.1 * (bb["xmax"] - bb["xmin"]),
  y = bb["ymax"] - 0.02 * (bb["ymax"] - bb["ymin"])
)

p_STV_LLEH <- ggplot(LLE_heat_map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = LLE_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  geom_label(data = year_labs,
             aes(x = x, y = y, label = year),##
             inherit.aes = FALSE,
             hjust = 0,
             vjust = 0.5,
             fontface = "bold",
             size = 3,
             label.size = 0,
             fill = scales::alpha("white", 0.7)) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_LLEH,
    drop = TRUE,
    guide = guide_legend(nrow = 1)
  ) +
  facet_wrap(~year, ncol = 4) +
  labs(title = "A. Heat-related loss in life expectancy (in months) for people aged at 65") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )


p_STV_LLEHpost <- ggplot(LLE_heat_map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = LLE_post_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  geom_label(data = year_labs,
             aes(x = x, y = y, label = year),##
             inherit.aes = FALSE,
             hjust = 0,
             vjust = 0.5,
             fontface = "bold",
             size = 3,
             label.size = 0,
             fill = scales::alpha("white", 0.7)) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_post,
    drop = TRUE,
    guide = guide_legend(nrow = 1)
  ) +
  facet_wrap(~year, ncol = 4) +
  labs(title = "B. Probability that heat-related loss in life expectancy is higher than the overall mean for people at 65") +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

## Regional -----
# heat LLE
LLEH_Map <- LLE_Map %>% filter(temp_type== "heat") %>%
  mutate(
    LLE_cut = cut(LLE_med, breaks = breaks_LLEH/12, labels = labels_LLEH, include.lowest = TRUE), ###
    LLE_post_cut = cut(LLE_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE)
  )

LLEH_Map<- left_join(
  bound_5EU,
  LLEH_Map,
  by = c("id_region", "Country" = "country")
)

p_LLEregional_Heat_65 <- 
  ggplot(LLEH_Map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = LLE_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_LLEH,
    drop = TRUE,
    guide = guide_legend(ncol = 1)
  ) +
  labs(title = "A. Heat-related LLE (in months)") +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

p_LLEregional_Heatpost_65 <- 
  ggplot(LLEH_Map) +
  geom_sf(data = EU_shp, fill = "darkgrey", alpha = 0.2, color = "white") +
  geom_sf(aes(fill = LLE_post_cut), color = NA) +
  geom_sf(data = Bound_nuts2, fill = NA, color = "grey") +
  geom_sf(
    data = bound_5EU %>% group_by(Country) %>% summarise(),
    fill = NA, color = "black"
  ) +
  coord_sf(
    xlim = c(bb["xmin"], bb["xmax"]),
    ylim = c(bb["ymin"], bb["ymax"]),
    expand = TRUE
  ) +
  scale_fill_manual(
    name = "",
    values = colors_post,
    drop = TRUE,
    guide = guide_legend(ncol = 1)
  ) +
  labs(title = "") +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

## Trend -----
LLE_byYr_65df <- df_LLE_Yr %>%
  pivot_longer(
    cols = c(LLEH, LLEC, LLEN),
    names_to = "temp_type",
    values_to = "value"
  ) %>%
  mutate(
    temp_type = recode(temp_type,
                       LLEH = "heat",
                       LLEC = "cold",
                       LLEN = "net"
    ),
    metric = "LLE"
  ) %>%
  group_by(year, Country, Age, temp_type, metric) %>%
  summarise(
    med = median(value),
    LL = quantile(value, 0.025),
    UL = quantile(value, 0.975),
    .groups = "drop"
  )

temp_cols <- c(
  heat = colorRampPalette(brewer.pal(9, "Reds"))(5)[4],
  cold = colorRampPalette(brewer.pal(9, "Blues"))(5)[4],
  net  = colorRampPalette(brewer.pal(9, "Purples"))(5)[4]
)

## adjust places to put the max/min label
LLEmax_lab65 <- LLE_byYr_65df %>%
  group_by(Country, temp_type) %>%
  slice_max(order_by = med, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    max_lab = sprintf("%.1f ('%02d)", med*12, year %% 100),
    offset_x = case_when(
      year <= 2006 ~ 0.45,
      year >= 2022 ~ -0.45,
      TRUE ~ 0.35
    ),
    offset_y = 0.8
  ) %>%
  mutate(
    offset_x = case_when(
      Country == "France"   & temp_type == "cold" ~  0.45,
      Country == "Spain"    & temp_type == "cold" ~  0.40,
      Country == "Spain"    & temp_type == "heat" ~ -0.55,
      Country == "Portugal" & temp_type == "heat" ~ -0.45,
      Country == "Greece"   & temp_type == "net"  ~  0.5,
      TRUE ~ offset_x
    ),
    offset_y = case_when(
      Country == "France"   & temp_type == "cold" ~  1.4,
      Country == "Spain"    & temp_type == "cold" ~ -1.6,
      Country == "Spain"    & temp_type == "heat" ~ -1.2,
      Country == "Portugal" & temp_type == "heat" ~ -0.9,
      Country == "Greece"   & temp_type == "cold" ~ -1.0,
      Country == "Greece"   & temp_type == "net"  ~ -1.2,
      Country == "Italy"    & temp_type == "net"  ~ -1.1,
      TRUE ~ offset_y
    ),
    lab_x = year + offset_x,
    lab_y = med * 12 + offset_y,
    hjust_lab = if_else(offset_x < 0, 1, 0)
  )

LLEmin_lab65 <- LLE_byYr_65df %>%
  group_by(Country, temp_type) %>%
  slice_min(order_by = med, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    min_lab = sprintf("%.1f ('%02d)", med*12, year %% 100),
    offset_x = case_when(
      year <= 2006 ~ 0.45,
      year >= 2022 ~ -0.45,
      TRUE ~ 0.35
    ),
    offset_y = -0.9
  ) %>%
  mutate(
    offset_x = case_when(
      Country == "France"   & temp_type == "heat" ~  0.5,
      Country == "France"   & temp_type == "cold" ~  0.35,
      Country == "Greece"   & temp_type == "cold" ~  0.45,
      Country == "Italy"    & temp_type == "heat" ~  0.50,
      Country == "Italy"    & temp_type == "cold" ~ -0.50,
      Country == "Portugal" & temp_type == "cold" ~ -0.45,
      Country == "Spain"    & temp_type == "net"  ~  -0.45,
      TRUE ~ offset_x
    ),
    offset_y = case_when(
      Country == "France"   & temp_type == "heat" ~ 1.5,
      Country == "France"   & temp_type == "cold" ~ -1.5,
      Country == "France"   & temp_type == "net"  ~ -1.3,
      Country == "Greece"   & temp_type == "heat" ~ -0.5,
      Country == "Greece"   & temp_type == "cold" ~ -1.2,
      Country == "Italy"    & temp_type == "heat" ~ -0.1,
      Country == "Italy"    & temp_type == "cold" ~ -1.0,
      Country == "Italy"    & temp_type == "net"  ~ -0.8,
      Country == "Portugal" & temp_type == "heat" ~ -0.3,
      Country == "Portugal" & temp_type == "cold" ~ -0.6,
      Country == "Portugal" & temp_type == "net"  ~ -0.5,
      Country == "Spain"    & temp_type == "cold" ~ -1.0,
      Country == "Spain"    & temp_type == "net"  ~ -1.2,
      TRUE ~ offset_y
    ),
    lab_x = year + offset_x,
    lab_y = med * 12 + offset_y,
    hjust_lab = if_else(offset_x < 0, 1, 0)
  )
LLEslopes_long <- LLEslopes %>% # already translated to month
  pivot_longer(
    cols = -c(Country, Age),
    names_to = c("temp_type", ".value"),
    names_pattern = "LLE([HCN])_slope_(median|LB|UB)"
  ) %>%
  mutate(
    temp_type = recode(temp_type,
                       H = "heat",
                       C = "cold",
                       N = "net"
    ),
    slope_lab = sprintf(
      "Slope: %.2f (%.2f, %.2f)",
      median, LB, UB
    )
  )

LLEmax_lab65 <- LLEmax_lab65%>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))

LLEmin_lab65 <- LLEmin_lab65%>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))


LLEslopes_long <- LLEslopes_long %>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))

LLEtrend_summary <- LLEtrend_summary %>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))

LLE_byYr_65df <- LLE_byYr_65df %>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))



library(ggh4x)
pp_LLE_HCN_byYr_65 <- 
  ggplot(LLE_byYr_65df, aes(x = year, y = med*12)) +
  geom_ribbon(
    data = LLE_byYr_65df %>% filter(year <= 2019),
    aes(ymin = LL*12, ymax = UL*12, fill = temp_type,
        group = interaction(Age, Country)),
    alpha = 0.20
  ) +
  geom_line(
    data = LLE_byYr_65df %>% filter(year <= 2019),
    aes(color = temp_type, group = interaction(Age, Country)),
    linewidth = 0.9
  ) +
  geom_ribbon(
    data = LLE_byYr_65df %>% filter(year >= 2022),
    aes(ymin = LL*12, ymax = UL*12, fill = temp_type,
        group = interaction(Age, Country)),
    alpha = 0.20
  ) +
  geom_line(
    data = LLE_byYr_65df %>% filter(year >= 2022),
    aes(color = temp_type, group = interaction(Age, Country)),
    linewidth = 0.9
  ) +
  geom_ribbon(
    data = LLEtrend_summary,
    aes(ymin = LL*12, ymax = UL*12, group = Country),
    fill = "grey70", alpha = 0.30
  ) +
  geom_line(
    data = LLEtrend_summary,
    aes(y = med*12, group = Country),
    color = "grey40", linewidth = 0.7, linetype = "dashed"
  ) +
  geom_text(
    data = LLEslopes_long,
    aes(label = slope_lab),
    x = Inf, y = Inf, hjust = 1.05, vjust = 1.8,
    inherit.aes = FALSE, size = 3
  ) +
  geom_point(
    data = LLEmax_lab65,
    aes(x = year, y = med*12),
    inherit.aes = FALSE, color = "black", size = 1.8
  ) +
  geom_text(
    data = LLEmax_lab65,
    aes(x = lab_x, y = lab_y, label = max_lab, hjust = hjust_lab),
    inherit.aes = FALSE, size = 3, color = "black", vjust = -0.2
  ) +
  geom_point(
    data = LLEmin_lab65,
    aes(x = year, y = med*12),
    inherit.aes = FALSE, color = "black", size = 1.8
  ) +
  geom_text(
    data = LLEmin_lab65,
    aes(x = lab_x, y = lab_y, label = min_lab, hjust = hjust_lab),
    inherit.aes = FALSE, size = 3, color = "black", vjust = 1.0
  ) +
  facet_grid(
    temp_type ~ Country,
    scales = "free_y",
    labeller = labeller(
      temp_type = c(heat = "Heat", cold = "Cold", net = "Net")
    )
  ) +
  ggh4x::facetted_pos_scales(
    y = list(
      temp_type == "heat" ~ scale_y_continuous(
        limits = c(0, 9),
        breaks = seq(0, 9, by = 3)
      ),
      temp_type == "cold" ~ scale_y_continuous(
        limits = c(0, 27),
        breaks = seq(0, 27, by = 9)
      ),
      temp_type == "net" ~ scale_y_continuous(
        limits = c(0, 27),
        breaks = seq(0, 27, by = 9)
      )
    )
  ) +
  scale_x_continuous(
    breaks = c( 2004, 2010, 2015, 2020, 2024),
    limits = c(2004, 2024)
  ) +
  scale_color_manual(values = temp_cols) +
  scale_fill_manual(values = temp_cols) +
  theme_bw() +
  labs(
    y = "",
    x = "",
    title = "Temporal trends of LLE (in months) for people at 65"
  ) +
  theme(
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 12),
    strip.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  )



