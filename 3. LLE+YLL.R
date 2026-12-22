library(dplyr)
library(spdep)
library(tidyr)
library(stringr)
library(future)
library(future.apply)
library(data.table)

#==============================================================================
# Code for calculating the age-, space-time specific, heat/cold-related effect
# and also the net non-optimal temperature effect on 
# YLL: years of life lost
# LLE: loss in life expectancy
#
# after getting estimations on 
# EC: excess deaths counts
# AF: attributable fraction
# ER: excess deaths rate 
#==============================================================================



## ADD NET EFFECT ON df_metrics_AGE_list ###
df_metric_GE85_list <- lapply(df_metric_GE85_list, function(df) {
  df$AFN <- df$AFH + df$AFC
  df$ECN <- df$ECH + df$ECC
  df$ERN <- df$ERH + df$ERC
  df
})

df_metric_65_84_list <- lapply(df_metric_65_84_list, function(df) {
  df$AFN <- df$AFH + df$AFC
  df$ECN <- df$ECH + df$ECC
  df$ERN <- df$ERH + df$ERC
  df
})

# ==
# life expectancy functions ------
# YLLfun: Years of Life Lost (YLL) per 100,000 population
#         above a given age threshold
#
# Arguments:
#   X   : data.frame as described above
#   age : age threshold above which the computation is performed
#   k   : denominator (default 100,000)
#
# Returns: data.frame with the age threshold, total exposure,
#          and YLL per 100,000 population
# ==
YLLfun <- function(X, age, k = 100000) {
  X <- subset(X, Age >= age)
  x <- as.numeric(X$Age)
  
  y_pre  <- X$Dx - X$Value
  mx_obs <- X$Dx  / X$Ex
  mx_pre <- y_pre / X$Ex
  
  ex <- exFUN_classic(x, mx_pre)
  
  YLL_abs <- X$Ex * (mx_obs - mx_pre) * ex 
  
  YLL_rate <- sum(YLL_abs) / sum(X$Ex) * k
  
  data.frame(Age = age, Ex = sum(X$Ex), Value = YLL_rate)
}


# ==
# Loss.ex.fun: Loss in life expectancy at a given age
#              attributable to the cause of interest
#
# Arguments:
#   X   : data.frame as described above
#   age : age at which the loss in life expectancy is computed
#
# Returns: data.frame with the age, total exposure,
#          and loss in life expectancy (in years)
# ==
Loss.ex.fun <- function(X, age) {
  
  # Restrict to age groups >= threshold age
  X <- subset(X, Age >= age)
  x <- as.numeric(X$Age)
  
  # Counterfactual deaths
  y_pre <- X$Dx - X$Value
  
  # Observed and counterfactual mortality rates
  mx_obs <- X$Dx  / X$Ex
  mx_pre <- y_pre / X$Ex
  
  # Observed and counterfactual remaining life expectancy at each age
  ex.obs <- exFUN_classic(x, mx_obs)
  ex.pre <- exFUN_classic(x, mx_pre)
  
  # Loss in life expectancy at each age = difference between the counterfactual
  # scenario (without the cause) and the observed scenario
  Loss.ex <- data.frame(Age  = x,
                        Loss = ex.pre - ex.obs)
  
  Loss.ex <- subset(Loss.ex, Age == age, select = Loss)
  
  Final <- cbind(Age = age, Ex = sum(X$Ex), Value = Loss.ex)
  return(Final)
}


# ==
# exFUN_classic: Remaining life expectancy computed via a standard life table
#                from mortality rates provided in five-year age groups
#
# The method follows the classical actuarial/demographic life table approach:
# mx -> qx -> lx -> dx -> Lx -> Tx -> ex
#
# Arguments:
#   x  : vector of ages (start of each five-year age group)
#   mx : vector of corresponding mortality rates (m_x)
#
# Returns: vector of remaining life expectancy ex
#          at the start of each age group
# ==
exFUN_classic <- function(x, mx) {
  
  n <- length(x)
  
  # Width of each age interval (5 years, except the last which is open-ended)
  age_width <- c(diff(x), NA)
  
  # --- mx -> qx : probability of dying within the age interval ---
  # Standard formula for five-year groups: qx = (n * mx) / (1 + (n/2) * mx)
  # For the last (open-ended) age group: qx = 1 (everyone dies)
  qx <- ifelse(is.na(age_width),1,(age_width * mx) / (1 + (age_width / 2) * mx))
  
  # --- lx : survivors at the start of each age group ---
  # Radix l0 = 100,000 (arbitrary, cancels out in ex computation)
  lx <- numeric(n)
  lx[1] <- 100000
  for (i in 2:n) {
    lx[i] <- lx[i - 1] * (1 - qx[i - 1])
  }
  
  # --- dx : deaths within each age interval ---
  dx <- lx * qx
  
  # --- Lx : person-years lived within each age interval ---
  # For standard intervals: average of survivors at start and end, times width
  # For the last open-ended group: Lx = lx[last] / mx[last]  (with guard vs mx = 0)
  Lx <- numeric(n)
  for (i in 1:(n - 1)) {
    Lx[i] <- age_width[i] * (lx[i] - dx[i] / 2)
  }
  Lx[n] <- lx[n] / ifelse(mx[n] == 0, 10^8, mx[n])
  
  # --- Tx : total person-years lived from age x onwards ---
  # Cumulative sum of Lx from the bottom of the table upward
  Tx <- rev(cumsum(rev(Lx)))
  
  # --- ex : remaining life expectancy at the start of each age group ---
  ex <- Tx / lx
  
  return(ex)
}


# Prepare the data set for life metric calculation -----
# [Calc life expectancy by NUTS_ID, year, AgeGroup]
lifeExp_byYr_list <- lapply(names(mortRate_byYr_list), function(country_name) {
  df <- mortRate_byYr_list[[country_name]] #mortRate by year df
  age_groups <- unique(df$AgeGroup)
  # x_age sequence based on the data
  x_age <- as.numeric(substr(age_groups, 1, 2))  # extract the first 2 characters
  x_age <- sort(x_age)
  # calculate life expectancy 
  df <- df %>%
    arrange(NUTS_ID, year, AgeGroup) %>%   
    group_by(NUTS_ID, year) %>%
    mutate(lifeExp = exFUN_classic(x = x_age, mx = mortRate)) %>%
    ungroup()
  return(df)
})
names(lifeExp_byYr_list) <- names(mortRate_byYr_list)

rm(mortRate_byYr_list)

df_metric_6585_list <- list() # combine 65_84, and 85+ list by region and year
df_metric_6585_list <- lapply(names(df_metric_65_84_list), function(country_name) {
  df_65_84 <- df_metric_65_84_list[[country_name]]
  df_65_84$AgeGroup <- "65-84"
  df_GE85 <- df_metric_GE85_list[[country_name]]
  df_GE85$AgeGroup <- "85+"
  df_combined <- bind_rows(df_65_84, df_GE85)
  return(df_combined)
})

names(df_metric_6585_list) <- names(df_metric_65_84_list)

rm(df_metric_65_84_list, df_metric_GE85_list)

head(df_metric_6585_list[[1]])

# [add EC per sample by small age groups (5-/10-years) based on AF]
merge_epiMetric2lifeExp <- function(lifeExp_df, STmetric_df) {
  lifeExp_df %>%
    mutate(
      id_region = as.numeric(as.factor(NUTS_ID)),
      year = as.numeric(year),
      AgeGroup_join = case_when(
        AgeGroup %in% c("65-69", "70-74", "75-79", "80-84",
                        "65-74", "75-84") ~ "65-84",
        AgeGroup == "85+" ~ "85+"
      )
    ) %>%
    left_join(
      STmetric_df %>%
        mutate(AgeGroup_join = AgeGroup,# 65-84, 85+
               year = as.numeric(year)) %>% 
        select(sample, id_region, year, AgeGroup_join, AFC, AFH, AFN) %>%
        pivot_longer(
          cols = c(AFC, AFH, AFN), ### add AFN here ### 2026Jul
          names_to = "metric",
          values_to = "value"
        ) %>%
        mutate(metric_sample = paste0(metric, "_s", sample)) %>%
        select(-sample, -metric) %>%
        pivot_wider(
          names_from = metric_sample,
          values_from = value
        ),
      by = c("id_region", "year", "AgeGroup_join")
    ) %>%
    select(-AgeGroup_join)
}

lifeExp_epiMetricSmp_list <- lapply(
  intersect(names(lifeExp_byYr_list), names(df_metric_6585_list)),
  function(ctry) merge_epiMetric2lifeExp(
    lifeExp_byYr_list[[ctry]],
    df_metric_6585_list[[ctry]]
  )
)

names(lifeExp_epiMetricSmp_list) <- intersect(names(lifeExp_byYr_list), names(df_metric_6585_list))

# rearrange te lifeExp_epiMetric_list to fit the function of YLL
prep_YLL_long <- function(df, country_name) {
  df %>%
    mutate(
      country = country_name,
      Age = case_when(
        AgeGroup %in% c("65-69", "65-74")~ 65,
        AgeGroup == "70-74" ~ 70,
        AgeGroup %in% c("75-79", "75-84") ~ 75,
        AgeGroup == "80-84" ~ 80,
        AgeGroup == "85+"   ~ 85
      ),
      Dx = total_deaths,
      Ex = round(population) ##
    ) %>%
    pivot_longer(
      cols = matches("^(AFH|AFC|AFN)_s\\d+$"), ##
      names_to = c("metric", "sample"),
      names_pattern = "(AFH|AFC|AFN)_s(\\d+)", ## 
      values_to = "AF"
    ) %>%
    mutate(
      sample = as.integer(sample),
      Value = round(AF * Dx), ##
      temp_type = case_when(
        metric == "AFH" ~ "heat",
        metric == "AFC" ~ "cold",
        metric == "AFN" ~ "net" ##
      )
    ) %>%
    select(country, NUTS_ID, id_region, year, AgeGroup, Age, Dx, Ex, sample, temp_type, Value)
}


lifeExpMetric_input_all <- lapply(names(lifeExp_epiMetricSmp_list), function(ctry) {
  prep_YLL_long(lifeExp_epiMetricSmp_list[[ctry]], country_name = ctry)
})



names(lifeExpMetric_input_all) <- names(lifeExp_epiMetricSmp_list)



##### split the large input list into smaller lists 
## run the small lists separately on hpc

# split df by row according to size limit
split_df_by_rows <- function(df, max_rows) {
  n <- nrow(df)
  starts <- seq(1, n, by = max_rows)
  
  lapply(starts, function(i) {
    df[i:min(i + max_rows - 1, n), , drop = FALSE]
  })
}

split_large_list_elements <- function(input_list, max_rows ) {
  out <- list()
  
  for (ctry in names(input_list)) {
    df <- input_list[[ctry]]
    
    if (nrow(df) <= max_rows) {
      out[[ctry]] <- df
    } else {
      chunks <- split_df_by_rows(df, max_rows) ## apply function split df
      
      for (i in seq_along(chunks)) {
        out[[paste0(ctry, "_", i)]] <- chunks[[i]]
      }
    }
  }
  
  out
}

# lifeExpMetric_input_split <- split_large_list_elements(
#   lifeExpMetric_input_all,
#   max_rows = 2000000
# )
lifeExpMetric_input_split <- split_large_list_elements(
  lifeExpMetric_input_all[names(lifeExpMetric_input_all) != "Spain"],
  max_rows = 3000000
)


names(lifeExpMetric_input_split)


# For spain
lifeExpMetric_ES_input_split <- split_large_list_elements(
  lifeExpMetric_input_all["Spain"],
  max_rows = 900000 # as Spain has 3 10-year agegroup
)
names(lifeExpMetric_ES_input_split)



# Calc the life burden metrics -----
## [run the list element separately due to the computational cost]
# one group: country-region-year-spec heat/cold/net
calc_lifeBurden_one_group <- function(group_df, age_threshold = 65, k = 100000) {
  # call functions
  X <- group_df%>%select(Age, Dx,Ex,Value)
  yll_out  <- YLLfun(X, age = age_threshold, k = k) # group_df = X
  loss_out <- Loss.ex.fun(X, age = age_threshold)
  
  data.frame(
    country   = group_df$country[1],
    NUTS_ID   = group_df$NUTS_ID[1],
    id_region = group_df$id_region[1],
    year      = group_df$year[1],
    temp_type = group_df$temp_type[1],
    sample = group_df$sample[1], #### save sample idx
    Age       = loss_out$Age[1],
    Ex        = yll_out$Ex[1],
    YLL       = yll_out$Value[1], # above 65
    Loss_ex   = loss_out$Loss[1] # at 65
  ) #%>%print()
}

## one country
calc_lifeBurden_country <- function(input_df, age_threshold = 65, k = 100000) {
  
  dt <- as.data.table(input_df)
  group_keys <- unique(
    dt[, .(country, NUTS_ID, id_region, year, temp_type, sample)]
  )
  
  
  
  # loop over groups (n_group = n_group_keys)
  group_results <- vector("list", nrow(group_keys))
  
  for (g in seq_len(nrow(group_keys))) {
    
    this_country <- group_keys$country[g]
    this_nuts <- group_keys$NUTS_ID[g]
    this_region  <- group_keys$id_region[g]
    this_year    <- group_keys$year[g]
    this_temp    <- group_keys$temp_type[g]
    this_sample <-group_keys$sample[g]
    
    message(paste0("Processing:",this_country,"-",this_region,"-", this_year, "-",this_temp, "(", this_sample,")" ))
    
    t_0 <- Sys.time()
    
    group_df <- input_df[
      input_df$country   == this_country &
        input_df$NUTS_ID == this_nuts & 
        input_df$id_region == this_region &
        input_df$year      == this_year &
        input_df$temp_type == this_temp &
        input_df$sample == this_sample,
      ,
      drop = FALSE
    ]
    
    group_results[[g]] <- calc_lifeBurden_one_group(
      group_df,
      age_threshold = age_threshold,
      k = k
    )
  }
  t_1<- Sys.time()
  
  message(t_1-t_0)
  
  out <- do.call(rbind, group_results)
  out <- as.data.frame(out)
  rownames(out) <- NULL
  
  return(out)
}

# call functions
availableCores()
plan(multicore, workers = availableCores()-1)

t_00 <- Sys.time()


lifeBurden_list <- future_lapply(
  lifeExpMetric_input_split["Italy_1"], ### apply this for each country's lists 
  ## "Greece_1"   "Greece_2"   "Greece_3"   "Greece_4",...  
  ## "Portugal_1" "Portugal_2" 
  ## "Italy_1"   "Italy_2"    "Italy_3"    "Italy_4"   
  ## "Italy_5"    "Italy_6"    "Italy_7"    "Italy_8",...  
  ## "France_1"   "France_2"   "France_3"  "France_4"   "France_5"  
  ## "France_6"   "France_7"   "France_8"   "France_9"   "France_10",..
  function(country_df) {
    calc_lifeBurden_country(
      input_df = country_df,
      age_threshold = 65,
      k = 100000
    )
  }
)


# lifeBurden_list <- future_lapply(
#   lifeExpMetric_input_split["Spain_1"], ###
#   ## "Spain_1"    "Spain_2"    "Spain_3"    "Spain_4"  "Spain_5" "Spain_6",...
#   function(country_df) {
#     calc_lifeBurden_country(
#       input_df = country_df,
#       age_threshold = 65,
#       k = 100000
#     )
#   }
# )

t_11 <- Sys.time()
message(t_11 - t_00)

saveRDS(lifeBurden_list,"lifeBurden_list_IT1.rds") ###lifeBurden_list_ES5.rds
