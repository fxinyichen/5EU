library(dlnm)
library(splines)
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)
library(stringr)


#==============================================================================
# Code for summarize the age-, space-time specific, heat/cold-related metrics
# (EC, AF and ER) after calculating the region-year specific estimations
# summarize to:
# 1) nationwide impact
# 2) yearly country-level trend
# 3) regional annual average
#==============================================================================

# this function is just for formatting the metrics in a df per region, year, and sample 
# the outcome wil be used in later stages
derive_country_metrics <- function(country_name, 
                                   all_metrics_byGroups, 
                                   data_list,
                                   selected_age) {
  
  metrics_res <- all_metrics_byGroups[[country_name]][[selected_age]][["RegYear"]][["Metrics"]] #res in each regYr combination
  
  data_country <- data_list[[country_name]][[selected_age]] %>%
    mutate(id_region = as.numeric(as.factor(NUTS_ID)))
  
  nm_list <- names(metrics_res) #id_regionX_yearY
  res_temp_list <- lapply(nm_list, function(nm) {
    id_region <- as.numeric(str_extract(nm, "(?<=id_region)\\d+"))
    year      <- as.numeric(str_extract(nm, "(?<=year)\\d+"))
    res_heat <- as.data.frame(metrics_res[[nm]]$res_mat_Heat)
    res_cold <- as.data.frame(metrics_res[[nm]]$res_mat_Cold)
    
    res_temp <- bind_cols(res_heat, res_cold)
    res_temp$sample <- seq_len(nrow(res_temp))
    res_temp$id_region <- id_region
    res_temp$year <- year
    
    return(res_temp)
  })
  
  # combine all region-year results
  df_metric <- bind_rows(res_temp_list)
  
  #add total death and mean pop
  summary_info <- data_country %>%
    group_by(id_region, year) %>%
    summarise(
      total_death = sum(deaths),
      mean_pop = mean(population),
      .groups = "drop"
    ) 
  
  # link 
  df_metric <- df_metric %>%
    left_join(summary_info, by = c("id_region", "year"))
  
  return(df_metric)
}

# summary function -----
# this pool function derive the reg-year specific metrics to yearly, regional and nationwide PER SAMPLE
pool_metrics_country <- function(df_country) {
  
  df_country <-df_country%>% filter(!year %in% c(2020,2021))  # exclude 2020, 2021
  
  #  Yearly pooling across regions
  yearly <- df_country %>%
    group_by(year, sample) %>%
    summarise(
      ECH = sum(ECH),
      ECC = sum(ECC),
      death_sum = sum(total_death),
      pop_mean  = sum(mean_pop),
      .groups = "drop"
    ) %>%
    mutate(
      AFH = ECH / death_sum,
      AFC = ECC / death_sum,
      ERH = ECH / pop_mean,
      ERC = ECC / pop_mean,
      ## add net effect ##
      ECN = ECH + ECC,
      AFN = AFH + AFC,
      ERN = ERH + ERC
    ) %>%
    ungroup()
  
  #  Regional average across years
  regional <- df_country %>%
    group_by(id_region, year, sample) %>%
    summarise(
      ECH = sum(ECH),
      ECC = sum(ECC),
      death_sum = sum(total_death),
      pop_mean = sum(mean_pop),
      .groups = "drop"
    ) %>%
    mutate(
      AFH = ECH / death_sum,
      AFC = ECC / death_sum,
      ERH = ECH / pop_mean,
      ERC = ECC / pop_mean,
      ## add net effect ##
      ECN = ECH + ECC,
      AFN = AFH + AFC,
      ERN = ERH + ERC
    ) %>% # STV by sample
    group_by(id_region, sample) %>% # by region (mean across years)
    summarise(
      ECH = mean(ECH),
      ECC = mean(ECC),
      death_sum = mean(death_sum),
      pop_mean = mean(pop_mean),
      AFH = mean(AFH),
      AFC = mean(AFC),
      ERH = mean(ERH),
      ERC = mean(ERC),
      ## add net effect ##
      ECN = mean(ECN),
      AFN = mean(AFN),
      ERN = mean(ERN),
      .groups = "drop"
    )
  
  # nationwide pooling (mean across years)
  nationwide <- df_country %>%
    group_by(year, sample) %>% # sum across regions to NW for each year
    summarise(
      ECH = sum(ECH),
      ECC = sum(ECC),
      death_sum = sum(total_death),
      pop_mean = sum(mean_pop),
      .groups = "drop"
    ) %>%
    mutate( # yearly nationwide
      AFH = ECH / death_sum,
      AFC = ECC / death_sum,
      ERH = ECH / pop_mean,
      ERC = ECC / pop_mean,
      ## add net effect ##
      ECN = ECH + ECC,
      AFN = AFH + AFC,
      ERN = ERH + ERC
    ) %>%
    group_by(sample) %>%
    summarise( # mean by sample across years
      ECH = mean(ECH),
      ECC = mean(ECC),
      death_sum = mean(death_sum),
      pop_mean = mean(pop_mean),
      AFH = mean(AFH),
      AFC = mean(AFC),
      ERH = mean(ERH),
      ERC = mean(ERC),
      ## add net effect ##
      ECN = mean(ECN),
      AFN = mean(AFN),
      ERN = mean(ERN),
      .groups = "drop"
    )
  
  # Return all three levels
  return(list(
    Yearly = yearly,
    Regional = regional,
    Nationwide = nationwide
  ))
}

# call the function ----
## 65+
df_metric_GE65_list <- lapply(names(all_metrics_6585_STV), ##
                              derive_country_metrics, # function
                              all_metrics_byGroups = all_metrics_6585_STV,
                              data_list = data_list,
                              selected_age = "65+"
) # ST-spec results

names(df_metric_GE65_list) <- names(all_metrics_6585_STV)

pooled_metric_GE65_results <- lapply(df_metric_GE65_list, pool_metrics_country) #regional, yearly, nationwide samples (2020/21 excluded)

## 65-84
df_metric_65_84_list <- lapply(names(all_metrics_6585_STV), ##
                               derive_country_metrics, # function
                               all_metrics_byGroups = all_metrics_6585_STV,
                               data_list = data_list,
                               selected_age = "65-84"
) # ST-spec results

names(df_metric_65_84_list) <- names(all_metrics_6585_STV)

pooled_metric_65_84_results <- lapply(df_metric_65_84_list, pool_metrics_country) #regional, yearly, nationwide samples (2020/21 excluded)

## 85+
df_metric_GE85_list <- lapply(names(all_metrics_6585_STV), ##
                              derive_country_metrics, # function
                              all_metrics_byGroups = all_metrics_6585_STV,
                              data_list = data_list,
                              selected_age = "85+"
) # ST-spec results

names(df_metric_GE85_list) <- names(all_metrics_6585_STV)

pooled_metric_GE85_results <- lapply(df_metric_GE85_list, pool_metrics_country) #regional, yearly, nationwide samples (2020/21 excluded)
