# Apply a pretrained normative model (one gamlss model per ROI or folding
# metric) to new data, calibrating to each new site using its healthy controls.
#
# run_gamlss_new_all_zscore(gamlss_NM, data.new, vars, data.NM,
#                           reference_site = "NKI", return_NM_zscores = TRUE)
#
# Arguments
#   gamlss_NM          list of fitted gamlss models, named by variable
#   data.new           new data; needs SubjectID, age, sex, group, site, dataset
#                      and one column per variable in `vars`. Healthy controls
#                      (group == "HC") are used to calibrate each site.
#   vars               names of the variables (ROIs/metrics) to z-score
#   data.NM            training data of the normative model (same columns)
#   reference_site     training site whose site effect is used to predict the
#                      new data before site calibration
#   return_NM_zscores  also compute z-scores for the training data? This is
#                      slow and unnecessary if only the new-data z-scores are
#                      needed
#
# Returns a list with
#   zscores     z-scores of the new data, calibrated per site
#   zscores_NM  z-scores of the training data (NULL if return_NM_zscores = FALSE)

library(dplyr)
library(gamlss)
library(gamlss.dist)

run_gamlss_new_all_zscore <- function(gamlss_NM, data.new, vars, data.NM,
                                      reference_site = "NKI",
                                      return_NM_zscores = TRUE){
  # set as another site for predicting
  data.new$site <- factor(data.new$site)
  data.new$fitSite <- reference_site
  data.new$fitSite <- factor(data.new$fitSite)
  data.NM$fitSite <- factor(data.NM$site)
  
  data.new <- as_tibble(data.new)
  data.NM <- as_tibble(data.NM)
  
  # create empty dataframe to store z-scores
  zscores <- data.new %>% select(SubjectID, age, sex, group, site, dataset)
  zscoresNM <- if (return_NM_zscores) data.NM %>% select(SubjectID, age, sex, group, site, dataset)
  
  # for each variable (e.g. ROIs or folding metrics)
  for (tmp.var in vars){
    # train the normative model for the current variable
    tmp.m <- gamlss_NM[[tmp.var]]
    
    ### Get normative z-scores ###
    if (return_NM_zscores) {
      predictionsNorm <- predictAll(tmp.m, newdata = data.NM, data = data.NM, type = "response")
      data.NM <- data.NM %>% mutate(mu_prediction_NM = predictionsNorm$mu, sigma_prediction_NM = predictionsNorm$sigma,
                                    nu_prediction_NM = predictionsNorm$nu, tau_prediction_NM = predictionsNorm$tau)
      
      cumu_prob <- pSHASHo2(
        q = data.NM[[tmp.var]],
        mu = data.NM$mu_prediction_NM,
        sigma = data.NM$sigma_prediction_NM,
        nu = data.NM$nu_prediction_NM,
        tau = data.NM$tau_prediction_NM
      )
      zscoresNM[[tmp.var]] <- qnorm(cumu_prob)
    }
    
    
    ### Get new data z-scores ###
    
    ### correct using pretrained gamlss model ###
    # (use link because the predicted values will be used as offset)
    predictionsNew <- predictAll(tmp.m, newdata=data.new[,c("age", "sex", "fitSite")], data = data.NM, type = "link")
    data.new <- data.new %>% mutate(mu_prediction_NM = predictionsNew$mu, sigma_prediction_NM = predictionsNew$sigma,
                                    nu_prediction_NM = predictionsNew$nu, tau_prediction_NM = predictionsNew$tau)
    
    data.new <- data.new %>% mutate(mean_sigma = mean(tmp.m$sigma.coefSmo[[2]]$coef)) # mean std from other sites
    
    # split HC and not
    data.new.HC <- data.new %>% filter(group == "HC")
    
    # Train new model on HC
    newSites <- unique(data.new$site)
    data.new$cumu_probNew <- NaN
    for (tmp.site in newSites){
      
      training_new <- data.new.HC %>% filter(site == tmp.site)
      data.new.site <- data.new %>% filter(site == tmp.site)
      
      tmp.m_calibrate <- gamlss(training_new[[tmp.var]] ~ 1 + offset(mu_prediction_NM),
                                sigma.formula = ~ 1 + offset(sigma_prediction_NM), # sigma depends on site
                                nu.formula = ~ - 1 + offset(nu_prediction_NM),
                                tau.formula = ~ - 1 + offset(tau_prediction_NM),
                                family = SHASHo2(), method=mixed(),
                                data=training_new)

      # Predict all
      predictionsNewCali <- predictAll(tmp.m_calibrate, newdata=data.new.site[,c("age", "sex", "site", "mu_prediction_NM", "mean_sigma",
                                                                                 "sigma_prediction_NM", "nu_prediction_NM", "tau_prediction_NM")],
                                       data = training_new, type = "response") # (use response to get actual values of sigma etc)
      data.new.site <- data.new.site %>% mutate(mu_prediction = predictionsNewCali$mu, sigma_prediction = predictionsNewCali$sigma,
                                                nu_prediction = predictionsNewCali$nu, tau_prediction = predictionsNewCali$tau)
      
      # Calculate cumulative probability
      cumu_probNew <- pSHASHo2(
        q = data.new.site[[tmp.var]],
        mu = data.new.site$mu_prediction,
        sigma = data.new.site$sigma_prediction,
        nu = data.new.site$nu_prediction,
        tau = data.new.site$tau_prediction
      )
      
      data.new[data.new$site == tmp.site,]$cumu_probNew <- cumu_probNew
    }
    
    # Calculate z-score
    zscores[[tmp.var]] <- qnorm(data.new$cumu_probNew)
  }
  
  # return list of outputs
  return(list(
    "zscores"=zscores,
    "zscores_NM"=zscoresNM
  ))
}
