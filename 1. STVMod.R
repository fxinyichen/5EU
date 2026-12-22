library(dlnm)
library(splines)
library(INLA)
library(dplyr)
library(spdep)
library(lubridate)
library(tidyr)

#==============================================================================
# Code for the main model capturing spatio-temporally 
# varying effects of temperature on health 
# Bound: shape file
# data: include exposure, population, covariates, and health outcome
#==============================================================================

Bound <- readRDS("bound_5EU.rds")%>% filter(Country == "Italy")

data <- readRDS("Italy_dat.rds" )

## select subgroups ###
age_grp <- c("65+", "65-84", "85+")
for (grp in age_grp){
  message(grp)
  data_ts <- data%>%filter(AGEgroup == grp)  ### 65+, 65-84, 85+
  
  # add random effect ids
  data_ts$id_region<-data_ts$NUTS_ID%>%as.factor()%>%as.numeric() 
  data_ts$id_year <- data_ts$year %>%as.factor()%>% as.numeric()
  data_ts$dow <- wday(data_ts$date)
  data_ts$doy <- yday(data_ts$date)
  data_ts <- data_ts %>% mutate(
    id_doy = as.numeric(as.factor(doy)) 
  )
  range(data_ts$id_doy)# 
  
  
  
  
  # PC prior
  hyper_iid <- list(theta = list(prior="pc.prec", param=c(1, 0.01)))
  hyper_bym <- list(theta1 = list('PCprior', c(1, 0.01)), 
                    theta2 = list('PCprior', c(0.5, 0.5)))
  hyper_rw<- list(theta = list(prior="pc.prec", param=c(1, 0.01)))
  
  # graph structure
  nb <- spdep::poly2nb(Bound) 
  summary(nb)
  nb2INLA("map_adj", nb) # adjacency map
  graph <- inla.read.graph(filename = "map_adj")
  
  
  # Step 3. Spatiotemporal varying effect of temperature across the whole year
  # add the region-year-specific two-dim crossbasis 
  addCB_byRegYr <- function(data, temp_knots,lag_max, n_lagknots){
    reg_ids <- unique(data$id_region)#1~n_region
    yr_ids <- unique(data$year)
    n_region <- length(reg_ids)
    n_yr <- length(yr_ids)
    ST_list <-vector("list", n_region*n_yr)
    names(ST_list) <- paste0(rep(reg_ids, each = length(yr_ids)), "_", 
                             rep(yr_ids, times = length(reg_ids)))
    
    idx <- 1 #start with 1
    for (r in reg_ids) {
      for (t in yr_ids) {
        data_r_t <- subset(data, id_region == r & year == t)
        
        #crossbasis by region and year
        cb_r_t <- crossbasis(
          data_r_t[, paste0("lag", 0:lag_max)],
          argvar = list(fun = "ns", knots = quantile(data_r_t$lag0, probs = temp_knots)),
          arglag = list(fun = "ns", knots = logknots(lag_max, n_lagknots))
        )
        
        colnames(cb_r_t) <- paste0("CB_", 1:ncol(cb_r_t))
        data_r_t <- cbind(data_r_t, cb_r_t)
        
        ST_list[[idx]] <- data_r_t
        names(ST_list)[idx] <- paste0("id_region", r, "_year", t)
        idx <- idx + 1
      }
    }
    
    return(ST_list)
  }
  
  list_dataWcb_byRegYr <- addCB_byRegYr(data = data_ts, 
                                        temp_knots = c(10,75,90)/100, 
                                        lag_max = 21, 
                                        n_lagknots = 2)
  
  
  dataWcb <- do.call(rbind, list_dataWcb_byRegYr)
  rownames(dataWcb) <- 1:nrow(dataWcb)
  rm(list_dataWcb_byRegYr)
  sum(is.na(dataWcb)) # should be 0
  
  rm(data_ts)
  
  # add ids for CBs varying by space and time 
  n_cb <- length(grep("^CB", colnames(dataWcb)))
  for (i in 1:n_cb) {
    col_name_space <- paste0("id_reg_cb", i)
    col_name_year <- paste0("id_year_cb",i)
    
    dataWcb[[col_name_space]] <- dataWcb$id_region
    dataWcb[[col_name_year]] <- dataWcb$id_year
  }
  rm(i, col_name_space, col_name_year)
  
  
  # Model (whole year STV by year) ---
  TS_formula_STV_Year<- paste0(
    "deaths ~ 1"," +",
    "offset(log(population))" ," +",
    "factor(NH)", " +",### add national holiday
    "factor(dow)", " +",### add day of week
    # fixed effect
    paste0("CB_", 1:n_cb, collapse = " + ") ," +",
    # spatial random effect
    paste0("f(id_reg_cb",1:n_cb,", CB_",1:n_cb,
           ", model='bym2', graph=graph, hyper = hyper_bym, 
    scale.model = TRUE, constr = TRUE)", collapse = "+")," +",
    # temporal random effect by periods
    paste0("f(id_year_cb",1:n_cb,", CB_",1:n_cb,
           ", model='rw2', scale.model=TRUE, constr=TRUE, hyper=hyper_rw)", collapse = "+")," +",
    # residuals
    "f(id_doy, model='rw2', scale.model=TRUE, constr=TRUE, hyper=hyper_rw)"," +",
    "f(id_year, model='iid',  constr=TRUE, hyper=hyper_iid)"," +",
    "f(id_region, model='bym2', graph=graph, hyper=hyper_bym,scale.model=TRUE, constr=TRUE) "
  )%>%as.formula()
  
  # M3
  t_0 <- Sys.time()
  mod_TS_STVC_year<-  inla(formula = TS_formula_STV_Year,###
                           family="Poisson",
                           data=dataWcb,###
                           verbose = T,
                           control.family=inla.set.control.family.default(),
                           control.compute=list(config = TRUE, dic=TRUE, waic=TRUE),
                           control.mode=list(restart=T),
                           num.threads = "32:4",# (need 128 cores), otherwise adjust or use: round(parallel::detectCores()*.8),
                           control.predictor = list(link = 1))
  
  t_1 <- Sys.time()
  message(t_1 - t_0) 
  
  # save results -----
  # posterior results
  t_0 <- Sys.time()
  res_STVC_year <- inla.posterior.sample(n = 1000, result =mod_TS_STVC_year)
  t_1 <- Sys.time()
  message(t_1-t_0) #
  
  lapply(res_STVC_year, function(X){
    X$latent[!startsWith(rownames(X$latent), "Predictor"),] %>% return()
  }) -> res_samples_STVC_year
  
  res_df_STVC_year <- as.data.frame(do.call(rbind, res_samples_STVC_year))
  
  # saveRDS(res_df_STVC_year, paste0("res_df_STVC_IT_",grp,".rds"))###
  
  rm(mod_TS_STVC_year, res_STVC_year,  res_df_STVC_year)
}

