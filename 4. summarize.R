
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)
library(stringr)

#==============================================================================
# Code for summarize health impacts
# 1) nationwide impact
# 2) yearly country-level trend (trend analysis)
# 3) regional annual average (posterior probabilities)
# Note: the example for 65+ group is shown here,
# the functions can be applied to other age groups
#==============================================================================

# AF -----
# function to summarize metric from posterior samples to mean, med, LL,UL, post
summarize_metric <- function(df, metric, overall_mean = NULL, group_cols = c()) {
  df %>%
    group_by(across(all_of(group_cols))) %>% # id_region or year 
    summarise(
      mean   = mean(.data[[metric]]),
      med = median(.data[[metric]]),
      LL         = quantile(.data[[metric]], 0.025),
      UL         = quantile(.data[[metric]], 0.975),
      post       = if (!is.null(overall_mean)) mean(.data[[metric]] > overall_mean) else NA,
      death_sum  = first(.data$death_sum),
      pop_mean   = first(.data$pop_mean),
      .groups = "drop"
    ) %>%
    rename_with(~paste0(metric, "_", .), .cols = c("mean", "med", "LL", "UL", "post"))
}


post_summarize_level <- function(df_level, metrics, overall_mean_vec, group_cols = c()) {
  summary_df <- NULL
  
  for (m in metrics) {
    tmp <- summarize_metric(
      df = df_level, #yearly, regional, nationwide
      metric = m,# name of specific metrics
      overall_mean = overall_mean_vec[m],
      group_cols = group_cols
    )
    
    if (is.null(summary_df)) {
      summary_df <- tmp # save the first metric results
    } else {
      # Append only metric columns, keep group/death/pop once
      metric_cols <- setdiff(names(tmp), c(group_cols, "death_sum", "pop_mean"))
      summary_df <- cbind(summary_df, tmp[, metric_cols, drop = FALSE]) # bind all the other metric results
    }
  }
  
  # Add death_sum and pop_mean once
  if ("death_sum" %in% names(tmp)) summary_df$death_sum <- tmp$death_sum
  if ("pop_mean" %in% names(tmp)) summary_df$pop_mean <- tmp$pop_mean
  
  return(summary_df)
}

post_country <- function(country_data, metrics, overall_mean_vec) {
  list(
    Yearly     = post_summarize_level(country_data$Yearly, metrics, overall_mean_vec, group_cols = "year"),
    Regional   = post_summarize_level(country_data$Regional, metrics, overall_mean_vec, group_cols = "id_region"),
    Nationwide = post_summarize_level(country_data$Nationwide, metrics, overall_mean_vec, group_cols = NULL)
  )
}


metrics <- c("AFH","AFC","ERH","ERC","ECH","ECC",
             # net effect 
             "ECN", "AFN", "ERN") 

## 65+
overall_mean_vec_GE65 <- sapply(metrics, function(m) {
  all_nationwide <- lapply(pooled_metric_GE65_results, ##
                           function(x) x$Nationwide[[m]])# all countries (2020 excluded)
  mean(unlist(all_nationwide))
})
print("65+ overall mean: ")
overall_mean_vec_GE65

summary_all_GE65 <- lapply(pooled_metric_GE65_results, function(x) {
  post_country(x, metrics, overall_mean_vec_GE65)
}) # final results of epi metric



## Regional ----
summary_all_REG <- bind_rows(
  
  bind_rows(lapply(names(summary_all_GE65), function(ctry){
    df <- summary_all_GE65[[ctry]][["Regional"]]
    df$Country <- ctry
    df$AgeGroup <- "65+"
    df
  })),
  
  bind_rows(lapply(names(summary_all_65_84), function(ctry){
    df <- summary_all_65_84[[ctry]][["Regional"]]
    df$Country <- ctry
    df$AgeGroup <- "65-84"
    df
  })),
  
  bind_rows(lapply(names(summary_all_GE85), function(ctry){
    df <- summary_all_GE85[[ctry]][["Regional"]]
    df$Country <- ctry
    df$AgeGroup <- "85+"
    df
  }))
  
)


summary_AF_REG <- summary_all_REG %>%
  select(Country, AgeGroup, id_region, AFH_med, AFH_post, 
         AFC_med, AFC_post, AFN_med, AFN_post) %>%
  mutate(
    # AF
    AFH_cut  = cut(AFH_med*100, breaks = breaks_AFH, labels = labels_AFH, include.lowest = TRUE),
    AFC_cut  = cut(AFC_med*100, breaks = breaks_AFCN, labels = labels_AFCN, include.lowest = TRUE),
    ## net
    AFN_cut  = cut(AFN_med*100, breaks = breaks_AFCN, labels = labels_AFCN, include.lowest = TRUE),
    
    # Posterior probability
    AFH_post_cut = cut(AFH_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE),
    AFC_post_cut = cut(AFC_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE),
    ## net
    AFN_post_cut = cut(AFN_post, breaks = post_breaks, labels = post_labels, include.lowest = TRUE),
    
  )

## Trend ----
df_Yr_65 <- do.call(rbind, lapply(names(pooled_metric_GE65_results), function(cty) {
  x <- pooled_metric_GE65_results[[cty]][["Yearly"]]%>%select(year, sample, AFH, AFC, AFN)
  x$Country <- cty
  x$AgeGroup <- "65+"
  x
}))

rownames(df_Yr_65) <- NULL
# head(df_Yr_65)

cty_smp_grp <- split(df_Yr_65, list(df_Yr_65$Country, df_Yr_65$sample), drop = TRUE) # 5*1000

## fit AFH and AFC linear trends by year
t_0 <- Sys.time()
trendAF_res <- lapply(cty_smp_grp, function(z) {
  m_afh <- lm(AFH ~ year, data = z)
  m_afc <- lm(AFC ~ year, data = z)
  m_afn <- lm(AFN ~ year, data = z)
  
  data.frame(
    Country = z$Country[1],
    AgeGroup = z$AgeGroup[1],
    sample = z$sample[1],
    AFH_intercept = coef(m_afh)[1],
    AFH_slope = coef(m_afh)[2],
    AFC_intercept = coef(m_afc)[1],
    AFC_slope = coef(m_afc)[2],
    AFN_intercept = coef(m_afn)[1],
    AFN_slope = coef(m_afn)[2]
  )
})
t_1 <- Sys.time()
t_1-t_0 # 5secs

coef_df_trendAF <- do.call(rbind, trendAF_res)
rownames(coef_df_trendAF) <- NULL

head(coef_df_trendAF)

AFslopes <- coef_df_trendAF %>%
  group_by(Country, AgeGroup) %>%
  summarise(
    AFH_slope_median = median(AFH_slope)*100,
    AFH_slope_LB = quantile(AFH_slope, 0.025)*100,
    AFH_slope_UB = quantile(AFH_slope, 0.975)*100,
    
    AFC_slope_median = median(AFC_slope)*100,
    AFC_slope_LB = quantile(AFC_slope, 0.025)*100,
    AFC_slope_UB = quantile(AFC_slope, 0.975)*100,
    
    AFN_slope_median = median(AFN_slope)*100,
    AFN_slope_LB = quantile(AFN_slope, 0.025)*100,
    AFN_slope_UB = quantile(AFN_slope, 0.975)*100,
    
    .groups = "drop"
  )

print(AFslopes)

AFslopes_long <- AFslopes %>% 
  pivot_longer(
    cols = -c(Country, AgeGroup),
    names_to = c("temp_type", ".value"),
    names_pattern = "AF([HCN])_slope_(median|LB|UB)"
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
  )  %>% 
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))


AFtrend_fitted_list <- lapply(seq_len(nrow(coef_df_trendAF)), function(i) { # per sample, per country
  cty <- coef_df_trendAF$Country[i]
  smp <- coef_df_trendAF$sample[i]
  
  yrs <- unique(pooled_metric_GE65_results[[cty]][["Yearly"]]$year) # 2020,2021 already excluded
  yrs <- sort(yrs)
  
  data.frame(
    Country = cty,
    AgeGroup = coef_df_trendAF$AgeGroup[i],
    sample = smp,
    year = yrs,
    AFH_fit = coef_df_trendAF$AFH_intercept[i] + coef_df_trendAF$AFH_slope[i] * yrs,
    AFC_fit = coef_df_trendAF$AFC_intercept[i] + coef_df_trendAF$AFC_slope[i] * yrs,
    AFN_fit = coef_df_trendAF$AFN_intercept[i] + coef_df_trendAF$AFN_slope[i] * yrs
  )
})

AFtrend_fitted_df <- do.call(rbind, AFtrend_fitted_list)
rownames(AFtrend_fitted_df) <- NULL

head(AFtrend_fitted_df)

AF_byYr_65df <- df_Yr_65 %>%
  group_by(year, Country, AgeGroup) %>%
  summarise(
    AFH_LL  = quantile(AFH, 0.025)*100,
    AFH_med = median(AFH)*100,
    AFH_UL  = quantile(AFH, 0.975)*100,
    AFC_LL  = quantile(AFC, 0.025)*100,
    AFC_med = median(AFC)*100,
    AFC_UL  = quantile(AFC, 0.975)*100,
    AFN_LL  = quantile(AFN, 0.025)*100,
    AFN_med = median(AFN)*100,
    AFN_UL  = quantile(AFN, 0.975)*100,
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(AFH_LL, AFH_med, AFH_UL,
             AFC_LL, AFC_med, AFC_UL,
             AFN_LL, AFN_med, AFN_UL),
    names_to = c("temp_code", ".value"),
    names_pattern = "(AFH|AFC|AFN)_(LL|med|UL)"
  ) %>%
  mutate(
    metric = "AF",
    AgeGroup= AgeGroup,
    temp_type = recode(temp_code, 
                       AFH = "heat",AFC = "cold",AFN = "net")) %>%       mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net"))) %>%
  select(year, Country, AgeGroup, metric, temp_type, LL, med, UL)


# plot linear trend
AFHtrend_summary <- AFtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(AFH_fit)*100,
    LL = quantile(AFH_fit, 0.025)*100,
    UL = quantile(AFH_fit, 0.975)*100,
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "heat",
    AgeGroup = "65+"
  )

AFCtrend_summary <- AFtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(AFC_fit)*100,
    LL = quantile(AFC_fit, 0.025)*100,
    UL = quantile(AFC_fit, 0.975)*100,
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "cold",
    AgeGroup = "65+"
  )


AFNtrend_summary <- AFtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(AFN_fit)*100,
    LL = quantile(AFN_fit, 0.025)*100,
    UL = quantile(AFN_fit, 0.975)*100,
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "net",
    AgeGroup = "65+"
  )

AFtrend_summary <- bind_rows(AFHtrend_summary, AFCtrend_summary, AFNtrend_summary) %>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))

rm(AFHtrend_summary, AFCtrend_summary, AFNtrend_summary)

# LLE ------
lifemetric_files <- list.files(
  "main_res/6585/lifeBurden_HCN", ### the file path save life burden results from 3. LLE+YLL
  pattern = "\\.rds$",
  full.names = TRUE
)

lifeBurden_list <- do.call(c, lapply(lifemetric_files, readRDS))

lifeBurden_df <- bind_rows(lifeBurden_list)
rm(lifeBurden_list)

head(lifeBurden_df)

## Regional -----
overall_meansLife <- lifeBurden_df %>% filter(!year %in% c(2020,2021))%>%
  group_by(temp_type) %>% # different overall means for heat and cold
  summarise(
    overall_YLLmean = mean(YLL),
    overall_Lossmean = mean(Loss_ex),
    .groups = "drop"
  )
# map: mean across years by region
LLE_region_sample <- lifeBurden_df %>%
  filter(!year %in% c(2020, 2021)) %>%
  rename(LLE = Loss_ex) %>%
  group_by(country, id_region, temp_type, sample) %>% # mean across years
  summarise(
    LLE_mean = mean(LLE),
    .groups = "drop"
  ) %>%
  left_join(overall_meansLife, by = "temp_type")  %>%
  mutate(
    LLE_post = LLE_mean > overall_Lossmean
  )


LLE_Map <- LLE_region_sample %>%
  group_by(country, id_region, temp_type) %>% # summarize across samples
  summarise(
    LLE_med = median(LLE_mean),
    LLE_post = mean(LLE_post),
    .groups = "drop"
  ) 

## Trend ------ 
df_LLE_Yr <- lifeBurden_df %>%
  filter(!year%in% c(2020,2021)) %>% ## exclude 2020, 2021
  group_by(country, year, temp_type, sample, Age) %>% 
  summarise(
    LLE = mean(Loss_ex),
    .groups = "drop"
  ) %>% 
  mutate(temp_type = recode(temp_type,heat = "H",cold = "C",net  = "N"),
         Country = country) %>%
  select(year, sample, Country, Age, temp_type, LLE) %>%
  pivot_wider(
    names_from = temp_type,
    values_from = LLE,
    names_prefix = "LLE"
  )

head(df_LLE_Yr)

cty_smp_grp_LLE <- split(df_LLE_Yr, list(df_LLE_Yr$Country, df_LLE_Yr$sample), drop = TRUE) # 5*1000

## fit LLE linear trends by year
t_0 <- Sys.time()
trendLLE_res <- lapply(cty_smp_grp_LLE, function(z) {
  m_lleh <- lm(LLEH ~ year, data = z)
  m_llec <- lm(LLEC ~ year, data = z)
  m_llen <- lm(LLEN ~ year, data = z)
  
  data.frame(
    Country = z$Country[1],
    Age = z$Age[1],
    sample = z$sample[1],
    LLEH_intercept = coef(m_lleh)[1],
    LLEH_slope = coef(m_lleh)[2],
    LLEC_intercept = coef(m_llec)[1],
    LLEC_slope = coef(m_llec)[2],
    LLEN_intercept = coef(m_llen)[1],
    LLEN_slope = coef(m_llen)[2]
  )
})
t_1 <- Sys.time()
t_1-t_0 # 8secs



coef_df_trendLLE <- do.call(rbind, trendLLE_res)
rownames(coef_df_trendLLE) <- NULL

head(coef_df_trendLLE)

LLEslopes <- coef_df_trendLLE %>%
  group_by(Country, Age) %>%
  summarise(
    LLEH_slope_median = median(LLEH_slope)*12, ## in month
    LLEH_slope_LB = quantile(LLEH_slope, 0.025)*12,
    LLEH_slope_UB = quantile(LLEH_slope, 0.975)*12,
    
    LLEC_slope_median = median(LLEC_slope)*12,
    LLEC_slope_LB = quantile(LLEC_slope, 0.025)*12,
    LLEC_slope_UB = quantile(LLEC_slope, 0.975)*12,
    
    LLEN_slope_median = median(LLEN_slope)*12,
    LLEN_slope_LB = quantile(LLEN_slope, 0.025)*12,
    LLEN_slope_UB = quantile(LLEN_slope, 0.975)*12,
    
    .groups = "drop"
  )

print(LLEslopes)

LLEtrend_fitted_list <- lapply(seq_len(nrow(coef_df_trendLLE)), function(i) { # per sample, per country
  cty <- coef_df_trendLLE$Country[i]
  smp <- coef_df_trendLLE$sample[i]
  
  yrs <- df_LLE_Yr %>%filter(Country == cty) %>%pull(year) %>% unique() %>% as.numeric()
  ####unique(pooled_metric_GE65_results[[cty]][["Yearly"]]$year) # 2020,2021 already excluded
  yrs <- sort(yrs)
  
  data.frame(
    Country = cty,
    Age = coef_df_trendLLE$Age[i],
    sample = smp,
    year = yrs,
    LLEH_fit = coef_df_trendLLE$LLEH_intercept[i] + coef_df_trendLLE$LLEH_slope[i] * yrs,
    LLEC_fit = coef_df_trendLLE$LLEC_intercept[i] + coef_df_trendLLE$LLEC_slope[i] * yrs,
    LLEN_fit = coef_df_trendLLE$LLEN_intercept[i] + coef_df_trendLLE$LLEN_slope[i] * yrs
  )
})

LLEtrend_fitted_df <- do.call(rbind, LLEtrend_fitted_list)
rownames(LLEtrend_fitted_df) <- NULL

head(LLEtrend_fitted_df)

# plot linear trend
LLEHtrend_summary <- LLEtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(LLEH_fit), # in month
    LL = quantile(LLEH_fit, 0.025),
    UL = quantile(LLEH_fit, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "heat",
    Age = "65"
  )

LLECtrend_summary <- LLEtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(LLEC_fit),
    LL = quantile(LLEC_fit, 0.025),
    UL = quantile(LLEC_fit, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "cold",
    Age = "65"
  )


LLENtrend_summary <- LLEtrend_fitted_df %>%
  group_by(Country, year) %>%
  summarise(
    med = median(LLEN_fit),
    LL = quantile(LLEN_fit, 0.025),
    UL = quantile(LLEN_fit, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    temp_type = "net",
    Age = "65"
  )

LLEtrend_summary <- bind_rows(LLEHtrend_summary, LLECtrend_summary, LLENtrend_summary) %>%
  mutate(temp_type = factor(temp_type, levels = c("heat", "cold", "net")))

rm(LLEHtrend_summary, LLECtrend_summary, LLENtrend_summary)

