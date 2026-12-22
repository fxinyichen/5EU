
library(dlnm)
library(splines)
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)
library(ggplot2)
library(stringr)

#==============================================================================
# Code for calculating exposure-response functions (ERFs) 
# on a selected temperature grid
# after getting the modelling results from 1. STVMod.R
# 1) spatio-temporally varying curves
# 2) spatially varying curves
# with the example of 65+ age group
#==============================================================================


### load data and results ----
#### Only temperature data, and the coefficients on basis functions 
#### from the main model are needed to obtain the ERFs
data_list <- list(
  "Greece" = list("65+" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="65+"),
                  "65-84" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="65-84"),
                  "85+" = readRDS("Greece_dat.rds")%>%filter(AGEgroup=="85+")),
  "Portugal" = list("65+" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="65+"),
                    "65-84" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="65-84"),
                    "85+" = readRDS("Portugal_dat.rds")%>%filter(AGEgroup=="85+")),
  "Italy" = list("65+" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="65+"),
                 "65-84" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="65-84"),
                 "85+" = readRDS("Italy_dat.rds")%>%filter(AGEgroup=="85+")),
  "Spain" = list("65+" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="65+"),
                 "65-84" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="65-84"),
                 "85+" = readRDS("Spain_dat.rds")%>%filter(AGEgroup=="85+")) ,
  "France" =list("65+" = readRDS("France_dat.rds")%>%filter(AGEgroup=="65+"),
                 "65-84" = readRDS("France_dat.rds")%>%filter(AGEgroup=="65-84"),
                 "85+" = readRDS("France_dat.rds")%>%filter(AGEgroup=="85+"))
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
  "Greece"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Greece_res/ERA5_res/6585"), ##
  "Portugal"= load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Portugal_res/ERA5_res/6585"), ##
  "Italy"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Italy_res/ERA5_res/6585"), ##
  "Spain"   = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/Spain_res/ERA5_res/6585") , ##
  "France"  = load_res("F:/OneDrive - Imperial College London/PGR/EUtemp/France_res/ERA5_res/6585") ##
)

# STVRR ------
## STV generic funs ----
# [FUNCTION TO CALCULATE COEFFICIENTS ON CROSSBASIS BY SPACE-TIME COMBINATIONS]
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

# [FUNCTION TO RESTRUCTURE THE COEFFICIENT LIST TO FIT THE LOGRR CALCULATION]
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

# [FUNCTION TO CALCULATE REDUCED COEFFICIENTS ON TEMPERATURE BASIS]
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
  attr_arglag <- list(fun = "ns",  
                      knots = 0 + exp(((1 + log(lag_max-0))/(n_lagknots + 1)) * seq(n_lagknots) - 1), 
                      intercept = TRUE, Boundary.knots = c(0,lag_max)) #  n_lagknots = 2
  lb <- do.call("onebasis", c(list(x=seq(from = lag[1],to = lag[2], by = 1)),attr_arglag))
  
  # check (should be TRUE)
  # print(ncol(cb_NW) == sum(startsWith(colnames(res_df), "CB_")))
  print(n_cb == sum(startsWith(colnames(res_df), "CB_")))
  
  # this matrix is used to reduce the dim of coefs
  M<- diag(n_cb/ncol(lb)) %x% (t(rep(1,diff(lag)+1))%*%lb) 
  
  
  
  for (unit_name in names(coefCB_list_byUnit)){
    coefCB_u <- coefCB_list_byUnit[[unit_name]]
    newCoef_u <-  M %*% t(coefCB_u)
    newCoef_u <- newCoef_u %>%t()%>%as.data.frame()
    colnames(newCoef_u) <- paste0("coef_TB",1:ncol(newCoef_u))
    newCoef_list[[unit_name]] <- newCoef_u
  }
  return(newCoef_list)
}

# [FUNCTION TO GET THE TEMPERATURE BASIS ON A SELECTED TEMPERATURE GRID PER REGION-YEAR]
addTB_byRegYr <- function(data, temp_knots){
  
  reg_ids <- sort(unique(data$id_region))
  yr_ids  <- sort(unique(data$year))
  
  ST_list <- vector("list", length(reg_ids) * length(yr_ids))
  idx <- 1
  
  for (r in reg_ids) {
    for (t in yr_ids) {
      
      data_r_t <- subset(data, id_region == r & year == t)
      temp_obs <- data_r_t$lag0 ## 
      temp_quant <- seq(0, 1, 0.01)
      temp_q <- quantile(temp_obs, probs = temp_quant)
      
      TB_q <- onebasis(
        temp_q,
        fun = "ns",
        knots = quantile(temp_obs, probs = temp_knots)
      )
      
      colnames(TB_q) <- paste0("TB_", 1:ncol(TB_q))
      
      ST_list[[idx]] <- data.frame(
        temp_q = as.numeric(temp_q),
        temp_quant = temp_quant,
        TB_q
      )
      
      names(ST_list)[idx] <- paste0("id_region", r, "_year", t)
      idx <- idx + 1
    }
  }
  
  return(ST_list)
}

# [FUNCTION TO CALCULATE LOGRR PER REGION-YEAR]
calc_logRR_byUnit <- function(Coef_list_byUnit, TB_byUnit_list) {
  n_unit <- length(Coef_list_byUnit)
  logRR_list <- vector("list",n_unit)
  names(logRR_list)<- names(Coef_list_byUnit)
  temp_quant <- seq(0,1,0.01)
  for (unit_name in names(Coef_list_byUnit)){
    coef_u <- Coef_list_byUnit[[unit_name]]%>%as.matrix()
    TB_q <- TB_byUnit_list[[unit_name]]%>% select(starts_with("TB"))%>%as.matrix()
    temp_q <- TB_byUnit_list[[unit_name]]%>% select("temp_q")
    temp_quant <- TB_byUnit_list[[unit_name]]%>% select("temp_quant")
    logRR_mat <- TB_q %*% t(coef_u) #n_obs* n_sample
    # logRR med with 95% CrIs
    logRR_med = apply(logRR_mat, 1, median)#by row
    logRR_LL = apply(logRR_mat, 1, function(x) quantile(x, probs = 0.025))
    logRR_UL = apply(logRR_mat, 1, function(x) quantile(x, probs = 0.975))
    
    n_sample <- ncol(logRR_mat)
    logRR_wTemp<- cbind(temp_q,temp_quant,logRR_LL,logRR_med,logRR_UL,logRR_mat)
    
    colnames(logRR_wTemp)<- c("temp_q","temp_quant","logRR_LL","logRR_med","logRR_UL",
                              paste0("sample", 1:n_sample))##
    logRR_list[[unit_name]]<- logRR_wTemp
  }
  return (logRR_list)
}

# [FUNCTION TO RESCALE LOGRR WITH A PREDEFINIED MMT RANGE]
rescale_logRR <- function(logRR_list, n_sample, MMT_LL_q, MMT_UL_q){
  n <- length(logRR_list)
  rescaled_logRR_list <- vector("list", n)
  names(rescaled_logRR_list) <- names(logRR_list)
  for (name in names(logRR_list)){
    logRR <-logRR_list[[name]]
    temp_q <- logRR[,"temp_q"]
    temp_quant <- logRR[,"temp_quant"]
    valid_lines <- logRR[,"temp_quant"]>=MMT_LL_q &logRR[,"temp_quant"]<=MMT_UL_q ###MMT range
    MMT_idx  <- which(valid_lines)[which.min(logRR[valid_lines,"logRR_med"])]
    ### save MMT, MMP [new lines]
    MMT_val <- temp_q[MMT_idx]
    MMP_val <- temp_quant[MMT_idx]*100
    ###
    logRR_mat <- logRR[,paste0("sample", 1:n_sample)]%>%as.matrix()
    logRR_MMT <- logRR_mat[MMT_idx,]
    logRR_mat_rescaled <- sweep(logRR_mat, 2, logRR_MMT, "-") 
    logRR_med = apply(logRR_mat_rescaled, 1, median)#by row
    logRR_LL = apply(logRR_mat_rescaled, 1, function(x) quantile(x, probs = 0.025))
    logRR_UL = apply(logRR_mat_rescaled, 1, function(x) quantile(x, probs = 0.975))
    rescaled_logRR_list[[name]] <- cbind(temp_q = temp_q, temp_quant,
                                         MMT_val = MMT_val, MMP_val = MMP_val, ###
                                         logRR_LL, logRR_med, logRR_UL, 
                                         logRR_mat_rescaled)%>%as.data.frame()
  }
  return(rescaled_logRR_list)
}

# [ALTERNATIVE FUNCTION TO RESCALE LOGRR AT FIXED REGIONAL MMT ACROSS YEARS]
adjRescale_logRR <- function(rescaled_logRR_list, n_sample, fix_regionalMMT){
  n <- length(rescaled_logRR_list)
  adj_logRR_list <- vector("list", n)
  names(adj_logRR_list) <- names(rescaled_logRR_list)
  for (name in names(rescaled_logRR_list)){
    reg_id <- sub(".*id_region([0-9]+)_year.*", "\\1", name)%>% as.numeric()
    yr      <- sub(".*year([0-9]+).*", "\\1", name) %>% as.numeric()
    logRR <-rescaled_logRR_list[[name]] %>% select(-MMT_val, -MMP_val)
    temp_q <- logRR[,"temp_q"]
    temp_quant <- logRR[,"temp_quant"]
    MMT_adj <- fix_regionalMMT%>% 
      filter(id_region== reg_id) %>% pull(MMT_medXYr) ####
    MMT_idx  <- which.min(abs(logRR$temp_q -MMT_adj)) # in case of approx
    MMT_val <- temp_q[MMT_idx]
    ###
    logRR_mat <- logRR[,paste0("sample", 1:n_sample)]%>%as.matrix()
    logRR_MMT <- logRR_mat[MMT_idx,]
    logRR_mat_adj <- sweep(logRR_mat, 2, logRR_MMT, "-") 
    logRR_med = apply(logRR_mat_adj, 1, median)#by row
    logRR_LL = apply(logRR_mat_adj, 1, function(x) quantile(x, probs = 0.025))
    logRR_UL = apply(logRR_mat_adj, 1, function(x) quantile(x, probs = 0.975))
    adj_logRR_list[[name]] <- cbind(temp_q = temp_q, temp_quant,
                                    MMT_val = MMT_val, ###
                                    logRR_LL, logRR_med, logRR_UL, 
                                    logRR_mat_adj)%>%as.data.frame()
  }
  return(adj_logRR_list)
}

## run STVRR funs ----
run_STVRR <- function(data, res_df_STV) {
  n_cb <- sum(startsWith(colnames(res_df_STV), "CB_"))
  
  data$id_region <- as.numeric(as.factor(data$NUTS_ID))
  data$id_year   <- as.numeric(as.factor(data$year))
  
  coefCB_byST <- calc_coef_byST(
    data = data,
    res_df = res_df_STV,
    n_basis = n_cb,
    Basis_name = "CB_",
    space_random_name = "id_reg_cb",
    time_random_name = "id_year_cb"
  ) # SV coefs are nested in each year list
  
  coefCB_byRegYr <- flatten_coef_byST(coefCB_byST) # the list element now is id_regionX_yearY
  
  newCoef_byRegYr <- calc_newCoef_byUnit(
    coefCB_list_byUnit = coefCB_byRegYr,
    data = data,
    temp_knots = c(10, 75, 90) / 100,
    lag_max = 21,
    n_lagknots = 2,
    res_df = res_df_STV) # the coefs are now on TBs
  
  TB_byRegYr <- addTB_byRegYr(
    data = data,
    temp_knots = c(10, 75, 90) / 100
  )
  
  
  
  if (!identical(sort(names(newCoef_byRegYr)),
                 sort(names(TB_byRegYr)))) {
    
    print(setdiff(names(newCoef_byRegYr), names(TB_byRegYr)))
    print(setdiff(names(TB_byRegYr), names(newCoef_byRegYr)))
    
    stop("Names between coefficients and TB basis do not match.")
  }
  
  
  logRR_byRegYr <- calc_logRR_byUnit(
    Coef_list_byUnit = newCoef_byRegYr,
    TB_byUnit_list   = TB_byRegYr
  )
  
  rescaled_logRR_byRegYr <- rescale_logRR(
    logRR_list = logRR_byRegYr,
    n_sample   = nrow(res_df_STV),
    MMT_LL_q   = 0.01, ##
    MMT_UL_q   = 0.99 ##
  )
  
  rescaleRR_MMT <- do.call(rbind,lapply(names(rescaled_logRR_byRegYr), function(list_name) {
    id_region <- sub(".*id_region([0-9]+)_year.*", "\\1", list_name)
    year      <- sub(".*year([0-9]+).*", "\\1", list_name)
    MMT_MMP_vals <- unique(rescaled_logRR_byRegYr[[list_name]][, c("MMT_val", "MMP_val")])
    data.frame(
      id_region = as.integer(id_region),
      year      = as.integer(year),
      MMT_val   = MMT_MMP_vals$MMT_val,
      MMP_val   = MMT_MMP_vals$MMP_val,
      row.names = NULL
    )
  })
  ) %>% filter(!year%in% c(2020:2021))
  
  fix_regionalMMT <- rescaleRR_MMT %>%
    group_by(id_region) %>%
    summarize(MMT_medXYr = median(MMT_val),
              .groups = "drop")
  
  adjRescale_logRR_byRegYr <- adjRescale_logRR(
    rescaled_logRR_list = rescaled_logRR_byRegYr[!grepl("_year(2020|2021)$", names(rescaled_logRR_byRegYr))], 
    n_sample = nrow(res_df_STV), 
    fix_regionalMMT = fix_regionalMMT)
  ####
  return(list(
    coefCB_byRegYr =coefCB_byRegYr,
    newCoef_byRegYr = newCoef_byRegYr,
    adjRescale_logRR_byRegYr = adjRescale_logRR_byRegYr
  ))
}

## 65+ (these lines call the function above)
STVRR_5EU_GE65_list <- lapply(names(data_list), function(country) {
  run_STVRR(
    data       = data_list[[country]][["65+"]],
    res_df_STV = res_list[[country]][["65+"]]
  )
})

names(STVRR_5EU_GE65_list) <- names(data_list)

# SVRR -----
# load results
load_res_SV <- function(dir_path) {
  
  file_names <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE)
  names <- sub(".*SVC_", "", basename(file_names))
  names <- sub("\\.rds$", "", names)
  names <- sub("^[A-Z]{2}_", "", names)  # remove country code
  
  res_list <- lapply(file_names, readRDS)
  names(res_list) <- names
  
  return(res_list)
}

SVres_list <- list(
  "Greece"   = load_res_SV("F:/OneDrive - Imperial College London/PGR/EUtemp/SVmodelcoefs/Greece"), ##
  "Portugal"= load_res_SV("F:/OneDrive - Imperial College London/PGR/EUtemp/SVmodelcoefs/Portugal"), ##
  "Italy"   = load_res_SV("F:/OneDrive - Imperial College London/PGR/EUtemp/SVmodelcoefs/Italy"), ##
  "Spain"   = load_res_SV("F:/OneDrive - Imperial College London/PGR/EUtemp/SVmodelcoefs/Spain") , ##
  "France"  = load_res_SV("F:/OneDrive - Imperial College London/PGR/EUtemp/SVmodelcoefs/France") ##
)

calc_coef_byUnit <- function(data, res_df, n_basis,
                             Basis_name, random_name, unit_id_name){
  n_unit <- length(unique(data[[unit_id_name]]))
  coef_list <- vector("list", n_unit)
  unit_ids <- unique(data[[unit_id_name]])# ids for year or region, "id_region" or "id_year"
  names(coef_list) <- paste0(unit_id_name, unit_ids)
  for (basis_num in 1:n_basis) {
    # colnames of fixed effects
    Basis_fix <- paste0(Basis_name, basis_num, ":1")
    
    for (i in 1:n_unit) {
      # colnames of random effects
      Basis_random <- paste0(random_name, basis_num, ":", i)
      # varying coefficients across small areas / year
      coef_vec <- res_df[[Basis_fix]] + res_df[[Basis_random]]
      
      col_name <- paste0("coef_", basis_num)
      
      # put coefficients in list
      if (basis_num == 1) {
        coef_list[[i]] <- data.frame(coef_1 = coef_vec)
      } else {
        coef_list[[i]][[col_name]] <- coef_vec
      }
    }
  }
  
  return(coef_list)
}

addTB_byUnit <- function(data, temp_knots, unit_id_name) {
  unit_ids <- unique(data[[unit_id_name]])# ids for year or region, "id_region" or "id_year"
  n_unit <- length(unit_ids)
  unit_list <- vector("list", n_unit)  # output list
  names(unit_list) <- paste0(unit_id_name, unit_ids)
  
  for (i in seq_along(unit_ids)) {
    u <- unit_ids[i] #1~n_unit
    data_u <- data[data[[unit_id_name]] == u, ]
    temp_obs <- data_u$lag0
    temp_quant <- seq(0, 1, 0.01)
    temp_q <- quantile(temp_obs, probs = temp_quant)
    TB_q <- onebasis(temp_q, fun = "ns",
                     knots = quantile(temp_obs, probs = temp_knots))
    colnames(TB_q) <- paste0("TB_", 1:ncol(TB_q))
    
    # store result
    unit_list[[i]] <- cbind(
      temp_q = temp_q,
      temp_quant = temp_quant,
      TB_q) %>%as.data.frame()
  }
  
  return(unit_list)
}

run_SVRR <- function(data, res_df_SV) {
  n_cb <- sum(startsWith(colnames(res_df_SV), "CB_"))
  
  data$id_region <- as.numeric(as.factor(data$NUTS_ID))
  # data$id_year   <- as.numeric(as.factor(data$year))
  
  coefCB_byReg <- calc_coef_byUnit(data = data, 
                                   res_df = res_df_SV, 
                                   n_basis = n_cb,
                                   Basis_name = "CB_", 
                                   random_name = "id_reg_cb", 
                                   unit_id_name = "id_region")
  
  newCoef_byReg <- calc_newCoef_byUnit(
    coefCB_list_byUnit = coefCB_byReg,
    data = data,
    temp_knots = c(10, 75, 90) / 100,
    lag_max = 21,
    n_lagknots = 2,
    res_df = res_df_SV) # the coefs are now on TBs
  
  TB_byReg <- addTB_byUnit(
    data = data,
    temp_knots = c(10, 75, 90) / 100,
    unit_id_name = "id_region"
  )
  
  
  if (!identical(sort(names(newCoef_byReg)),
                 sort(names(TB_byReg)))) {
    
    print(setdiff(names(newCoef_byReg), names(TB_byReg)))
    print(setdiff(names(TB_byReg), names(newCoef_byReg)))
    
    stop("Names between coefficients and TB basis do not match.")
  }
  
  
  logRR_byReg <- calc_logRR_byUnit(
    Coef_list_byUnit = newCoef_byReg,
    TB_byUnit_list   = TB_byReg
  )
  
  rescaled_logRR_byReg <- rescale_logRR(
    logRR_list = logRR_byReg,
    n_sample   = nrow(res_df_SV),
    MMT_LL_q   = 0.01, ##
    MMT_UL_q   = 0.99 ##
  )
  
  
  return(list(
    coefCB_byReg =coefCB_byReg,
    newCoef_byReg = newCoef_byReg,
    rescaled_logRR_byReg = rescaled_logRR_byReg
  ))
}

## 65+ 
SVRR_5EU_GE65_list <- lapply(names(data_list), function(country) {
  run_SVRR(
    data       = data_list[[country]][["65+"]],
    res_df_SV = SVres_list[[country]][["65+"]]
  )
})

names(SVRR_5EU_GE65_list) <- names(data_list)


# plot example----
# ## compare STV and SV
# country <- "France"
# regID <- 1
# 
# # SV 
# sv <- SVRR_5EU_GE65_list[[country]][["rescaled_logRR_byReg"]][[paste0("id_region", regID)]] %>%
#   as.data.frame() %>%
#   mutate(
#     Model = "SV",
#     Year = "SV",
#     Country = country,
#     id_region = regID)
# 
# # STV 
# stv_all <- STVRR_5EU_GE65_list[[country]][["adjRescale_logRR_byRegYr"]]
# 
# stv <- stv_all[grepl(paste0("^id_region", regID, "_year"),
#                      names(stv_all)
# )]
# 
# stv <- bind_rows(lapply(names(stv), function(nm) {
#   as.data.frame(stv[[nm]]) %>%
#     mutate(
#       Model = "STV",
#       Year = sub(".*_year", "", nm),
#       Country = country,
#       id_region = regID
#     )
# }))
# 
# ggplot() +
#   geom_ribbon(data = sv,
#               aes(x = temp_q, ymin = exp(logRR_LL), ymax = exp(logRR_UL),
#                   fill = interaction(Model, Year), group = interaction(Model, Year)), alpha = 0.5, fill = "grey") +
#   geom_line(data = sv,
#             aes(x = temp_q, y = exp(logRR_med)),
#             linewidth = 0.8) +
#   geom_line(data = stv,
#             aes(x = temp_q, y = exp(logRR_med),
#                 colour = interaction(Model, Year),
#                 linetype = Model,
#                 group = interaction(Model, Year)),
#             linewidth = 0.8,alpha = 0.3) 

