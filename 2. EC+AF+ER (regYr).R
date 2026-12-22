library(dlnm)
library(splines)
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)
library(stringr)


#==============================================================================
# Code for calculating the age-, space-time specific, heat/cold-related metrics 
# after getting the modelling results from 1. STVMod.R
# EC: excess deaths counts
# AF: attributable fraction
# ER: excess deaths rate 
#==============================================================================

### load data and results ----
Bound_list <- list(
  # "Greece" = readRDS("bound_5EU.rds")%>% filter(Country == "Greece"),
  # "Portugal" = readRDS("bound_5EU.rds")%>% filter(Country == "Portugal"),
  "Italy" = readRDS("bound_5EU.rds")%>% filter(Country == "Italy") #,
  # "Spain" = readRDS("bound_5EU.rds")%>% filter(Country == "Spain"),
  # "France" = readRDS("bound_5EU.rds")%>% filter(Country == "France")
)


#### For countries except Italy, deaths data need to be added before running
data_list <- list(
  # "Greece" = list("65+" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="65+"),
  #                 "65-84" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="65-84"),
  #                 "85+" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="85+")),
  # "Portugal" = list("65+" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="65+"),
  #                   "65-84" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="65-84"),
  #                   "85+" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="85+")),
  "Italy" = list("65+" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="65+"),
                 "65-84" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="65-84"),
                 "85+" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="85+")) #,
  # "Spain" = list("65+" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="65+"),
  #                "65-84" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="65-84"),
  #                "85+" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="85+")) ,
  # "France" =list("65+" = readRDS("France_dat.rds")%>%filter(AGEgroup=="65+"),
  #                "65-84" = readRDS("France_dat.rds")%>%filter(AGEgroup=="65-84"),
  #                "85+" = readRDS("France_dat.rds")%>%filter(AGEgroup=="85+"))
)


# function to load all the available results for each country
load_res <- function(dir_path) {
  
  file_names <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE)
  names <- sub(".*STVC_", "", basename(file_names))
  names <- sub("\\.rds$", "", names)
  names <- sub("^[A-Z]{2}_", "", names)  # remove country code
  
  res_list <- lapply(file_names, readRDS)
  names(res_list) <- names
  
  return(res_list)
}

# these results can be obtained after running modes in 1.STVMod.R
res_list <- list(
  # "Greece"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Greece_res/ERA5_res/6585"), ##
  # "Portugal"= load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Portugal_res/ERA5_res/6585"), ##
  "Italy"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Italy_res/ERA5_res/6585") #, ##
  # "Spain"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Spain_res/ERA5_res/6585") , ##
  # "France"  = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/France_res/ERA5_res/6585") ##
)


## functions -----
###[FUNCTION TO CALCULATE COFFICIENTS ON THE CROSSBASIS 
### VARY BY SPACE AND TIME]
calc_coef_byST <- function(data, res_df, n_basis,
                           Basis_name,
                           space_random_name,
                           time_random_name) {
  
  region_ids <- sort(unique(data$id_region))      # model index
  year_ids   <- sort(unique(data$id_year))       # model index
  real_years <- sort(unique(data$year))          # calendar year
  
  coef_list <- vector("list", length(year_ids))
  names(coef_list) <- paste0("year", real_years)   # REAL YEARS
  
  for (t in seq_along(year_ids)) {
    
    coef_list[[t]] <- vector("list", length(region_ids))
    names(coef_list[[t]]) <- paste0("id_region", region_ids)
    
    for (basis_num in 1:n_basis) {
      
      Basis_fix <- paste0(Basis_name, basis_num, ":1")
      
      for (s in seq_along(region_ids)) {
        
        Basis_random_time  <- paste0(time_random_name, basis_num, ":", t)
        Basis_random_space <- paste0(space_random_name, basis_num, ":", s)
        
        coef_vec <- res_df[[Basis_fix]] +
          res_df[[Basis_random_time]] +
          res_df[[Basis_random_space]]
        
        col_name <- paste0("coef_", basis_num)
        
        if (basis_num == 1) {
          coef_list[[t]][[s]] <- data.frame(coef_1 = coef_vec)
        } else {
          coef_list[[t]][[s]][[col_name]] <- coef_vec
        }
      }
    }
  }
  
  return(coef_list)
}

###[FUNCTION TO RESTRUCTURE THE COEFFICIENT LIST]
flatten_coef_byST <- function(coef_byST_list) {
  
  flat_list <- list()
  
  for (time_name in names(coef_byST_list)) {
    
    real_year <- gsub("year", "", time_name)
    
    for (region_name in names(coef_byST_list[[time_name]])) {
      
      region_id <- gsub("id_region", "", region_name)
      
      new_name <- paste0("id_region", region_id,
                         "_year", real_year)
      
      flat_list[[new_name]] <- 
        coef_byST_list[[time_name]][[region_name]]
    }
  }
  
  return(flat_list)
}

### [FUNCTION TO CALCULATE THE REDUCED NEWCOEFS ON THE TEMPERATURE BASIS
### BY UNIT - HERE UNIT REFERS TO SPACE-TIME COMBINATIONS]
calc_newCoef_byUnit <- function(coefCB_list_byUnit, data, res_df,
                                temp_knots, lag_max, n_lagknots){
  n_unit <- length(coefCB_list_byUnit)
  newCoef_list <- vector("list", n_unit)
  names(newCoef_list) <- names(coefCB_list_byUnit)
  
  # M matrix to reduce the dim
  # temp-dim basis
  temp_q <- quantile(data$lag0, probs = seq(0,1,0.01))
  tb_NW_q <- onebasis(temp_q , fun = "ns", 
                      knots = quantile(temp_q,probs = temp_knots) )
  colnames(tb_NW_q) <- paste0("T",1:ncol(tb_NW_q))
  n_tb <- ncol(tb_NW_q)
  
  
  
  # cross-basis
  n_cb <-sum(startsWith(colnames(res_df), "CB_"))
  lag <- c(0,lag_max)
  cb_NW <- crossbasis(data[, paste0("lag", 0:lag_max)],
                      argvar = list(fun = "ns", 
                                    knots = quantile(temp_q ,probs = temp_knots)),
                      arglag = list(fun = "ns", 
                                    knots = logknots(x=lag_max, nk=n_lagknots))
  )
  attr<- attributes(cb_NW)
  lb <- do.call("onebasis", c(list(x=seq(from = lag[1],to = lag[2], 
                                         by = 1)),attr$arglag))
  
  # check (should be TRUE)
  print(ncol(cb_NW) == sum(startsWith(colnames(res_df), "CB_")))
  
  # this matrix is used to reduce the dim of coefs
  M<- diag(ncol(cb_NW)/ncol(lb)) %x% (t(rep(1,diff(lag)+1))%*%lb) 
  
  
  for (unit_name in names(coefCB_list_byUnit)){
    coefCB_u <- coefCB_list_byUnit[[unit_name]]
    newCoef_u <-  M %*% t(coefCB_u)
    newCoef_u <- newCoef_u %>%t()%>%as.data.frame()
    colnames(newCoef_u) <- paste0("coef_TB",1:ncol(newCoef_u))
    newCoef_list[[unit_name]] <- newCoef_u
  }
  return(newCoef_list)
}

### [FUNCTION TO GET THE TEMPERATURE BASIS BY SPACE-TIME COMBINATION UNIT,
### NOTE THAT ALL THE TEMPERATURE VALUES PER UNIT ARE SELECTED HERE]
get_TB4metric_byUnit <- function(data, temp_knots, unit_id_name, temp_colname) {
  unit_ids <- unique(data[[unit_id_name]])
  list_names <- paste0(unit_id_name, unit_ids)
  
  # data$id_reg_year: "id_region<r>_year<t>"
  if (unit_id_name == "id_reg_year") {
    list_names <- as.character(unit_ids)
  }
  
  n_unit <- length(unit_ids)
  unit_list <- vector("list", n_unit)
  names(unit_list) <- list_names
  
  for (i in seq_along(unit_ids)) {
    u <- unit_ids[i]
    data_u <- data[data[[unit_id_name]] == u, ]
    
    temp_knots_u <- quantile(data_u[[temp_colname]], probs = temp_knots)
    TB_u <- onebasis(data_u[[temp_colname]], fun = "ns", knots = temp_knots_u)
    colnames(TB_u) <- paste0("TB", 1:ncol(TB_u))
    
    pop_u <- data_u$population
    deaths_u <- data_u$deaths
    
    unit_list[[i]] <- cbind(
      temp   = data_u[[temp_colname]],
      deaths = deaths_u,
      pop    = pop_u,
      TB_u
    ) %>% as.data.frame()
  }
  
  return(unit_list)
}

### [FUNCTION TO CALCULATE UNSCALED LOGRR CURVES (ERFS) BY UNIT]
calc_logRR4metric_byUnit <- function(Coef_list_byUnit, TB_byUnit_list) {
  n_unit <- length(Coef_list_byUnit)
  logRR_list <- vector("list", n_unit)
  names(logRR_list) <- names(Coef_list_byUnit)
  
  for (unit_name in names(Coef_list_byUnit)) {
    coef_u <- Coef_list_byUnit[[unit_name]] %>% as.matrix()
    data_u <- TB_byUnit_list[[unit_name]]
    TB_u <- data_u %>% select(starts_with("TB")) %>% as.matrix()
    temp_u <- data_u$temp
    deaths_u <- data_u$deaths
    pop_u <- data_u$pop
    
    logRR_mat <- TB_u %*% t(coef_u) # n_obs * n_sample
    n_sample <- ncol(logRR_mat)
    logRR_wTemp <- cbind(temp_u, deaths_u, pop_u, logRR_mat)
    
    colnames(logRR_wTemp) <- c("temp", "deaths", "population", paste0("sample", 1:n_sample))
    logRR_list[[unit_name]] <- logRR_wTemp %>% as.data.frame()
  }
  return(logRR_list)
}

### [FUNCTION TO IDENTIFY MMT PER UNIT AND SAMPLE WITH A PREDEFINED MMT RANGE]
calc_MMT_byUnit <- function(logRR_list, MMT_range) {
  MMT_list <- vector("list", length(logRR_list))
  names(MMT_list) <- names(logRR_list)
  
  for (unit_name in names(logRR_list)) {
    logRR_df <- logRR_list[[unit_name]] %>% as.data.frame()
    temp_vec <- logRR_df$temp
    range4MMT <- quantile(temp_vec, probs = MMT_range) # range for MMT
    logRR_samples <- logRR_df %>% select(starts_with("sample"))
    n_sample <- ncol(logRR_samples)
    
    logRR4MMT <- logRR_df %>%
      filter(temp >= range4MMT[1] & temp <= range4MMT[2])
    temp4MMT <- logRR4MMT$temp
    logRR4MMT_samples <- logRR4MMT %>% select(starts_with("sample"))
    
    MMT_df <- data.frame(
      MMT = numeric(n_sample),
      logRR_at_MMT = numeric(n_sample),
      MMP = numeric(n_sample)
    )
    
    for (s in 1:n_sample) {
      sample_s <- logRR4MMT_samples[, s]
      idx_min <- which.min(sample_s)
      MMT_df$logRR_at_MMT[s] <- sample_s[idx_min]
      MMT_df$MMT[s] <- temp4MMT[idx_min]
      MMT_df$MMP[s] <- ecdf(temp_vec)(temp4MMT[idx_min]) * 100
    }
    
    MMT_list[[unit_name]] <- MMT_df # include MMT samples for each region
  }
  
  return(MMT_list)
}

### [FUNCTION TO ADJUST MMT TO A FIXED REGIONAL MMT]
adj_MMT_byUnit <- function(logRR_list, fix_regionalMMT) { ### this is the adjusted (updated MMT)
  adjMMT_list <- vector("list", length(logRR_list))
  names(adjMMT_list) <- names(logRR_list)
  
  for (unit_name in names(logRR_list)) {
    reg_id <- sub(".*id_region([0-9]+)_year.*", "\\1", unit_name)%>% as.numeric()
    yr      <- sub(".*year([0-9]+).*", "\\1", unit_name) %>% as.numeric()
    logRR_df <- logRR_list[[unit_name]] %>% as.data.frame()
    temp_vec <- logRR_df$temp
    adjMMT <- fix_regionalMMT %>% filter(id_region == reg_id) %>% pull(MMT_medXYr)
    logRR_samples <- logRR_df %>% select(starts_with("sample"))
    n_sample <- ncol(logRR_samples)
    
    adjMMT_df <- data.frame(
      MMT = numeric(n_sample),
      logRR_at_MMT = numeric(n_sample),
      MMP = numeric(n_sample)
    )
    
    for (i in 1:n_sample) {
      sample_i <- logRR_samples[, i]
      adjMMT_i <- adjMMT # this is shared across samples
      idx_adjMMT <- which.min(abs(temp_vec-adjMMT_i ))
      adjMMT_df$logRR_at_MMT[i] <- sample_i[idx_adjMMT]
      adjMMT_df$MMT[i] <- temp_vec[idx_adjMMT]
      adjMMT_df$MMP[i] <- ecdf(temp_vec)(temp_vec[idx_adjMMT]) * 100
    }
    
    adjMMT_list[[unit_name]] <- adjMMT_df # include MMT samples for each region
  }
  
  return(adjMMT_list)
}

### [FUNCTION TO CALCULATE HEAT/COLD-SPECIFIC EC, AF, ER METRICS BY SPACE-TIME COMBINATION UNIT]
calc_metric_list_byUnit <- function(MMT_list_byUnit, logRR4metric_list_byUnit) {
  metric_list <- vector("list", length(MMT_list_byUnit))
  names(metric_list) <- names(MMT_list_byUnit)
  
  for (unit_name in names(MMT_list_byUnit)) {
    MMT_df <- MMT_list_byUnit[[unit_name]] # contain MMT and logRR_at_MMT samples for each region
    df_u <- logRR4metric_list_byUnit[[unit_name]]
    logRR_samples <- df_u %>% select(starts_with("sample"))
    temp_vec <- df_u$temp
    n_sample <- ncol(logRR_samples)
    res_mat_Heat <- res_mat_Cold <- matrix(0, nrow = n_sample, ncol = 3) # matrix to save results
    
    colnames(res_mat_Heat) <- c("ECH", "AFH", "ERH")
    colnames(res_mat_Cold) <- c("ECC", "AFC", "ERC")
    
    # filter data with at least 1 death, which will contribute to metric calculation
    valid_idx <- which(df_u$deaths != 0)
    
    if (length(valid_idx) == 0) { # some regions might have no valid data, due to no death
      metric_list[[unit_name]] <- list(
        res_mat_Heat = res_mat_Heat,
        res_mat_Cold = res_mat_Cold
      ) # assign 0 for metric for these regions
      next
    }
    
    # filter valid data for metric calculation (and also improve efficiency)
    logRR_samples <- logRR_samples[valid_idx, , drop = FALSE]
    temp_vec <- temp_vec[valid_idx]
    deaths_x <- df_u$deaths[valid_idx]
    pop_x <- df_u$population[valid_idx]
    
    sum_death <- sum(deaths_x) # sum of death in one unit
    mean_pop <- mean(pop_x) # mean population in one unit
    
    for (s in 1:n_sample) {
      logRR_x <- logRR_samples[, s]
      MMT_s <- MMT_df$MMT[s] # value of MMT sample s in one unit
      
      logRR_MMT <- MMT_df$logRR_at_MMT[s] # for sample s, logRR at MMT
      logRR_new <- logRR_x - logRR_MMT # rescale logRR
      RR_x <- exp(logRR_new)
      AF_x <- 1 - 1 / RR_x # daily AF attributable to temperature x exposure
      EC_x <- AF_x * deaths_x # daily excess death counts (also called attributable number)
      
      ## HEAT res
      heat_index <- (temp_vec >= MMT_s) # identify heat
      ECH <- sum(EC_x[heat_index]) # excess death counts due to heat
      AFH <- if (sum_death != 0) ECH / sum_death else 0 # some regions might have no death cases, assign 0
      ERH <- ECH / mean_pop
      
      res_mat_Heat[s, ] <- c(ECH, AFH, ERH)
      
      ## COLD res
      cold_index <- (temp_vec < MMT_s) # identify cold
      ECC <- sum(EC_x[cold_index]) # excess death counts due to cold
      AFC <- if (sum_death != 0) ECC / sum_death else 0 # some regions/years might have no death cases, assign 0
      ERC <- ECC / mean_pop
      
      res_mat_Cold[s, ] <- c(ECC, AFC, ERC)
    }
    
    metric_list[[unit_name]] <- list(
      res_mat_Heat = res_mat_Heat,
      res_mat_Cold = res_mat_Cold
    )
  }
  
  return(metric_list)
}

### [CALL ALL THE FUNCTIONS ABOVE WITH THIS RUN FUNCTION BELOW]
run_all_metrics_byGroups <- function(data_list, res_list,
                                     temp_knots = c(10, 75, 90)/100,
                                     lag_max = 21,
                                     n_lagknots = 2,
                                     MMT_range = c(0.01, 0.99),
                                     temp_colname = "lag0") {
  
  results_all <- lapply(names(data_list), function(CTRY) {
    message("Processing country: ", CTRY)
    
    # Groups available in both data_list and res_list
    groups <- intersect(names(data_list[[CTRY]]), names(res_list[[CTRY]])) 
    
    group_results <- lapply(groups, function(grp) {
      message("  Group: ", grp)
      
      data_grp   <- data_list[[CTRY]][[grp]]
      res_df_grp <- res_list[[CTRY]][[grp]]
      
      n_cb <- sum(startsWith(colnames(res_df_grp), "CB_"))
      
      data_grp$id_region <- as.numeric(as.factor(data_grp$NUTS_ID))
      data_grp$id_year   <- as.numeric(as.factor(data_grp$year))
      data_grp$id_reg_year <- paste0("id_region", data_grp$id_region,
                                     "_year", data_grp$year)
      
      message("   RegYear ST coefs...")
      t_0 <- Sys.time()
      coefCB_byST <- calc_coef_byST(
        data = data_grp,
        res_df = res_df_grp,
        n_basis = n_cb,
        Basis_name = "CB_",
        space_random_name = "id_reg_cb",
        time_random_name  = "id_year_cb"
      )
      
      coefCB_byRegYr <- flatten_coef_byST(coefCB_byST)
      
      newCoef_byRegYr <- calc_newCoef_byUnit(
        coefCB_list_byUnit = coefCB_byRegYr,
        data = data_grp,
        temp_knots = temp_knots,
        lag_max = lag_max,
        n_lagknots = n_lagknots,
        res_df = res_df_grp
      )
      t_1 <- Sys.time()
      print(t_1 - t_0)
      
      message("   RegYear TB basis...")
      TB_byRegYr <- get_TB4metric_byUnit(
        data = data_grp,
        temp_knots = temp_knots,
        unit_id_name = "id_reg_year",  # must match the IDs used to name coefCB_byRegYr
        temp_colname = temp_colname
      )
      
      message("   RegYear RR...")
      t_0 <- Sys.time()
      logRR_byRegYr <- calc_logRR4metric_byUnit(
        Coef_list_byUnit = newCoef_byRegYr,
        TB_byUnit_list   = TB_byRegYr
      )
      t_1 <- Sys.time()
      print(t_1 - t_0)
      
      message("   RegYear MMT...")
      t_0 <- Sys.time()
      MMT_byRegYr <- calc_MMT_byUnit(
        logRR_list = logRR_byRegYr,
        MMT_range  = MMT_range
      )
      t_1 <- Sys.time()
      print(t_1 - t_0)
      
      
      #### Update MMT here
      message("      Update MMT..")
      MMT_byRegYr <- MMT_byRegYr[!grepl("_year(2020|2021)$", names(MMT_byRegYr))]
      MMT_res <- list()
      for (name in names(MMT_byRegYr)) {
        MMT_df <- MMT_byRegYr[[name]] %>% mutate(sample = 1:nrow(MMT_byRegYr[[name]]))
        MMT_res[[name]] <- data.frame(
          id_region = sub("id_region([0-9]+)_year.*", "\\1", name),
          year = sub(".*_year([0-9]+)", "\\1", name),
          sample = MMT_df$sample,
          MMT_val = MMT_df$MMT,
          MMP_val = MMT_df$MMP
        )
      }
      MMT_res_df <- do.call(rbind, MMT_res)
      rm(MMT_res)
      rownames(MMT_res_df) <- NULL
      
      fix_regionalMMT <- MMT_res_df %>%
        group_by(id_region) %>%
        summarize(MMT_medXYr = median(MMT_val),
                  .groups = "drop")
      
      message("   Adjusting MMT by regional median...")
      t_0 <- Sys.time()
      adj_MMT_byRegYr <- adj_MMT_byUnit(logRR_list = logRR_byRegYr[!grepl("_year(2020|2021)$", names(logRR_byRegYr))], 
                                        fix_regionalMMT = fix_regionalMMT)
      
      t_1 <- Sys.time()
      print(t_1 - t_0)
      
      
      message("   RegYear epi metrics...")
      t_0 <- Sys.time()
      
      #[NOTE THAT HERE WE APPLY ADJUESTED MMT AND EXCLUDE 2020-21]
      metrics_byRegYr <- calc_metric_list_byUnit(
        MMT_list_byUnit          = adj_MMT_byRegYr, ###
        logRR4metric_list_byUnit = logRR_byRegYr[!grepl("_year(2020|2021)$", names(logRR_byRegYr))]
      )
      
      t_1 <- Sys.time()
      print(t_1 - t_0)
      
      # Only return RegYear results
      list(
        RegYear = list(
          MMT     = adj_MMT_byRegYr, ###
          Metrics = metrics_byRegYr
        )
      )
    })
    
    names(group_results) <- groups
    group_results
  })
  
  names(results_all) <- names(data_list)
  return(results_all)
}

all_metrics_6585 <- run_all_metrics_byGroups(
  data_list   = data_list, ##
  res_list    = res_list, ##
  temp_knots  = c(10, 75, 90) / 100,
  lag_max     = 21,
  n_lagknots  = 2,
  MMT_range   = c(0.01, 0.99),
  temp_colname = "lag0"
)

# saveRDS(all_metrics_6585, "all_metrics_6585_STV_UPD.rds")



