multivariate_plots_v1
================
Audrey Thellman
2026-12-01

# Model definitions

## define years since burned

``` r
invert.yrs <- 
  invert %>% 
  mutate(burn_cat = as.factor(burn_cat)) %>%
  mutate(year_cat = ifelse(yrs_since_burned <= 1.1, "0.1-1.1", 
                             ifelse(yrs_since_burned >1.1 & yrs_since_burned <= 8.9, "1.7-8.9", 
                                    #what happened to 1.1 to 1.7 
                                    ifelse(yrs_since_burned > 8.9, "10+", "undf"))),
           year = as.factor(year), 
           code = as.factor(code)) 

#create a dataframw with no duplicates, note that most analyses are done by dataset 
#this is if you want to use one dataset for both
invert$dup_id <- 1:nrow(invert) 
invert_dup <- invert %>% select(code, year, sitetime, specific_conductance, dup_id) %>% distinct(across(-dup_id), .keep_all = T) #153 site-years 

invert_clean <- left_join(invert_dup %>% select(sitetime, dup_id), invert) %>% 
  mutate(burn_cat = as.factor(burn_cat)) %>%
  mutate(year_cat = ifelse(yrs_since_burned <= 1.1, "0.1-1.1", 
                             ifelse(yrs_since_burned >1.1 & yrs_since_burned <= 8.9, "1.7-8.9", 
                                    #what happened to 1.1 to 1.7 
                                    ifelse(yrs_since_burned > 8.9, "10+", "undf"))),
           year = as.factor(year), 
           code = as.factor(code)) 
```

    ## Joining with `by = join_by(sitetime, dup_id)`

## get n

``` r
#there is a unique site per year (e.g. no sites re-sampled per year)
#if you include both datasets (2009 and 2013) there are duplicates 
cli::cli_text("{.2013 No. of sites by category:}")
invert.yrs %>%  filter(dataset == 2013) %>% group_by(year_cat, burn_cat) %>% summarise(n = length(code), .groups= 'drop_last') %>% tidyr::pivot_wider(names_from = burn_cat, values_from = n)
```

    ## # A tibble: 3 × 5
    ## # Groups:   year_cat [3]
    ##   year_cat   bdf   brb   bri    un
    ##   <chr>    <int> <int> <int> <int>
    ## 1 0.1-1.1      5     3     3    NA
    ## 2 1.7-8.9     11    14    21     1
    ## 3 10+         NA     8    13    29

``` r
cli::cli_text("{.2009 No. of sites by category:}")
invert.yrs %>%  filter(dataset == 2009) %>% group_by(year_cat, burn_cat) %>% summarise(n = length(code)) %>% tidyr::pivot_wider(names_from = burn_cat, values_from = n)
```

    ## # A tibble: 3 × 5
    ## # Groups:   year_cat [3]
    ##   year_cat   bdf   brb   bri    un
    ##   <chr>    <int> <int> <int> <int>
    ## 1 0.1-1.1      5     7     5    NA
    ## 2 1.7-8.9     11    20    35     5
    ## 3 10+         NA     8    15    42

``` r
## try total #s dups removed 
cli::cli_text("{.Combinded No. of unique sites by category:}")
invert_clean %>% group_by(year_cat, burn_cat) %>% summarise(n = length(code)) %>% tidyr::pivot_wider(names_from = burn_cat, values_from = n)
```

    ## # A tibble: 3 × 5
    ## # Groups:   year_cat [3]
    ##   year_cat   bdf   brb   bri    un
    ##   <chr>    <int> <int> <int> <int>
    ## 1 0.1-1.1      5     7     5    NA
    ## 2 1.7-8.9     11    20    35     5
    ## 3 10+         NA     8    15    42

## model parameters

``` r
#view the count data 
response.vars <- c("avg_sed_depth", "pielous_j", "total_inverts","rarefied_richness", "biotic_index", "thermal_index", "collector_filterer", "grazer", "predator", "shredder", "collector_gatherer")

dists <- lapply(1:11, function(i) {
  ggplot(invert, aes(x = eval(as.name(response.vars[i])))) + 
    geom_histogram(fill = "white", color = "black") + 
    geom_density(color = "blue") + 
    xlab(response.vars[i]) + facet_grid(~dataset) + theme_classic() + 
    labs(title = response.vars[i])
})

library(gridExtra)
```

    ## 
    ## Attaching package: 'gridExtra'

    ## The following object is masked from 'package:dplyr':
    ## 
    ##     combine

``` r
#ggsave("response_var_dist.pdf", marrangeGrob(dists, nrow = 4, ncol = 1), width = 8.5, height = 11)

#https://www.uniqcret.com/post/glm-link-family-guide
#https://stats.oarc.ucla.edu/r/dae/mixed-effects-logistic-regression/

predictor.vars <- c("avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration")
preds <- lapply(1:2, function(i) {
  ggplot(invert, aes(x = eval(as.name(predictor.vars[i])))) + 
    geom_histogram(fill = "white", color = "black") + 
    geom_density(color = "blue") + 
    xlab(predictor.vars[i]) + facet_grid(~dataset) + theme_classic() + 
    labs(title = predictor.vars[i])
})
#ggsave("predictor_var_dist.pdf", marrangeGrob(preds, nrow = 4, ncol = 1), width = 8.5, height = 11)
```

## model scripts to generate plots

``` r
get_model_df <- function(response.var, dataset){
  #get model df
  m.response_vars <- response.var
  m.predictor_vars <- c("burn_cat",
                        "burn_debris",
                        "avg_daily_discharge_for_water_year_m3_s", 
                        "preceding_yr_dry_duration", 
                        "yrs_since_burned", 
                        "stream_inter_vs_per",
                        "year_cat")
  m.random_vars <- c("year", "code")
  
  #invert.yrs$dataset
  
  #get df for modelling
  
  invert_fil <- invert.yrs[invert.yrs$dataset == dataset,] %>%
    select(all_of(m.response_vars),
           all_of(m.predictor_vars),
           all_of(m.random_vars)) 
    
  
  logit <- function(p) {
    return(log(p+1 / (1 - p+1)))}
  
  #recommend not transforming the data 
  model_df <- invert_fil %>% mutate(
           discharge.log = log(avg_daily_discharge_for_water_year_m3_s+1), #not sure if necessary 
           drying.logit = logit(preceding_yr_dry_duration),
           drying.log = log(preceding_yr_dry_duration+1), #right skew toward 0 
           year_cat_numeric = case_when(yrs_since_burned <= 1.1 ~ 1, 
                                        yrs_since_burned > 1.1 & yrs_since_burned <= 8.9 ~ 2, 
                                        yrs_since_burned > 8.9 ~ 3))
  #https://sscc.wisc.edu/sscc/pubs/MM/MM_Models.html
  model_df$stream_inter_vs_per <-as.factor(model_df$stream_inter_vs_per) #0 is ref
  model_df$burn_debris <-as.factor(model_df$burn_debris) #un is ref
  model_df$year_cat_numeric <- relevel(as.factor(model_df$year_cat_numeric), ref = 3) #8+ years is reference 
 # colnames(model_df)[which(colnames(model_df) == m.response_vars)] <- "response"
  return(model_df)
  
}

model_params <- function(response.var, dataset) {

  #determine model params
 print(ggplot(invert.yrs, aes(x = eval(as.name(response.var)))) + 
      geom_histogram(fill = "white", color = "black") + 
      geom_density(color = "blue") + 
      xlab(response.var) + facet_grid(~dataset) + theme_classic() + 
      labs(title = response.var))
  
  varmean <-var(invert.yrs[invert.yrs$dataset == dataset,][[response.var]],
                na.rm = T)/mean(invert.yrs[invert.yrs$dataset == dataset,][[response.var]], 
                                na.rm = T)
  
  print(paste0("The variance/mean is ", round(varmean, digits = 2)))

}

#full model 
get_full_model <- function(response.var, dataset, family) {
  
  #response.var = "predator", dataset = 2009, family = poisson
  # response.var = "predator"
  # dataset = 2009
  # family = "poisson"

  #get model df 
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  #colnames(model_df)
  m.response_vars <- response.var
  
  print("full model: burn cat different?")
  
  #removing scales 
  
  if(family == "gaussian"){ #replaced scale(yrs_since_burned) with year_cat_numeric
    formula.string <- paste(m.response_vars, 
                          "~ burn_debris*scale(discharge.log) +
                          burn_debris*scale(drying.logit) + 
                          burn_debris*scale(yrs_since_burned) + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    mod.full <- glmer(formula.mod, model_df, family = family)
    print("gaussian model chosen")
  }else{
     formula.string <- paste(m.response_vars, 
                          "~ burn_debris*scale(avg_daily_discharge_for_water_year_m3_s) +
                          burn_debris*scale(preceding_yr_dry_duration) + 
                          burn_debris*scale(yrs_since_burned) + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    if(family == "nb"){
      mod.full <- glmer.nb(formula.mod, model_df)
      print("negative binomial model chosen")
    }else{
      mod.full <- glmer(formula.mod, model_df, family = family)
      print(paste0("non-linear ", family, " model chosen"))

    }
  }

  
    #print(plot(x = cat_df$preceding_yr_dry_duration, y = cat_df$drying.sqrt))
    #summary(mod.full)
  
  
  p.full <- p_value(mod.full) %>% mutate(sig = case_when(p <= 0.0001 ~ "****", 
                                        p > 0.0001 & p <=0.001 ~ "***", 
                                        p > 0.001 & p <= 0.01 ~ "**", 
                                        p >= 0.01 & p <= 0.05 ~ "*", 
                                        p > 0.05 ~ ""))
  #exp(fixef(mod.full))
  print("full model")
  if(family == "gaussian"){
    printCoefmat(coef(summary(mod.full)),digits=2)
    print(p.full)
  }else{
  printCoefmat(coef(summary(mod.full)),digits=2)
  }
  return(mod.full)
}

get_interaction_plots <- function(response.var, dataset, family, outliers = F){
  # Source - https://stackoverflow.com/a/49992012
  # Posted by Marcus Ritt
  # Retrieved 2026-04-07, License - CC BY-SA 3.0
  
  #  response.var = "algae_cpom_wet_wt"
  #  dataset = 2013
  #  family = "gaussian"
  # # 
  
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  
  if(outliers == T){
    Q1 <- quantile(model_df["algae_cpom_wet_wt"], 0.05, na.rm = TRUE)
    Q3 <- quantile(model_df["algae_cpom_wet_wt"], 0.95, na.rm = TRUE)
    model_df <- model_df %>% filter(!!sym(response.var) < Q3 + 1.5 * (Q3-Q1))
    print("outliers removed")
  }
  
  
  mod.summarized = model_df %>% group_by(year_cat) %>% 
    summarize(max.response =max(!!sym(response.var)))
  hsd=HSD.test(aov(as.formula(paste0(response.var, "~ year_cat")),
                   data=model_df), "year_cat", group=T)
    #print(hsd)
  mod.summarized <- left_join(mod.summarized,
                              tibble::rownames_to_column(hsd$groups,"year_cat"), 
                              by = "year_cat")
    
    print(ggplot(model_df,aes(x=year_cat,y=!!sym(response.var)))+
      geom_boxplot()+
      geom_text(data=mod.summarized,
                aes(x=year_cat,y=0.05*max.response+max.response,label=groups),
                vjust=0))
    
    if(dataset  == 2009){
      cat_mod_list <- list(cat.mod.1 = 1, cat.mod.2 = 2, cat.mod.3 = 3)
      cat_mod_vec <- c(1,2,3)
    }
    
    if(dataset == 2013){
      cat_mod_list <- list(cat.mod.1 = 1, cat.mod.2 = 2)
      cat_mod_vec <- c(1,2)
      print("only showing results from time 1-2")
    }

  #separate into categories 
  #cat_mod_list <- list(cat.mod.1 = 1, cat.mod.2 = 2, cat.mod.3 = 3)
  for(i in cat_mod_vec) {#unique(model_df$year_cat)
    
    #i = 1
    cat_df <- model_df %>% dplyr::filter(year_cat_numeric == i|burn_debris == 0) #"0-2 
    
    #colnames(cat_df)[which(colnames(cat_df) == m.response_vars)] <- "response"
    
    # print(paste0("n outcome for ", i))
    # 
    # print(cat_df %>% group_by(burn_debris, year_cat) %>% 
    #         summarise(n = length(response))) #
    
    if(family == "gaussian"){
      cat.string <- paste(response.var, 
                            "~ burn_debris*scale(discharge.log) +
                            burn_debris*scale(drying.logit) + 
                            (1|code) + (1|year)")
      cat.mod <- as.formula(cat.string)
      mod.sample <- glmer(cat.mod,cat_df, family = family)
      
    }else{
      cat.string <- paste0(response.var,
      "~burn_debris*scale(avg_daily_discharge_for_water_year_m3_s)+
                           burn_debris*scale(preceding_yr_dry_duration)+
                           (1|code)+(1|year)")
      cat.mod <- as.formula(cat.string)
    
      if(family == "nb"){
        mod.sample <- glmer.nb(cat.mod, cat_df)
      
      }else{
        mod.sample <- glmer(cat.mod, cat_df, family = family)
      }
    }
    
    #print(plot(x = cat_df$preceding_yr_dry_duration, y = cat_df$drying.sqrt))
    #print(summary(mod.sample))
    print(paste0("model summary for time since burned category ", i))
    #printCoefmat(coef(summary(mod.sample)),digits=2)
    p.full <- p_value(mod.sample) %>% mutate(sig = case_when(p <= 0.0001 ~ "****", 
                                        p > 0.0001 & p <=0.001 ~ "***", 
                                        p > 0.001 & p <= 0.01 ~ "**", 
                                        p >= 0.01 & p <= 0.05 ~ "*", 
                                        p > 0.05 ~ ""))
    if(family == "gaussian"){
      #printCoefmat(coef(summary(mod.full)),digits=2)
      print(p.full)
    }else{
      printCoefmat(coef(summary(mod.sample)),digits=2)
    }
    
    
    if(family == "gaussian") {
      pred <- ggpredict(mod.sample,  
                      terms = ~ discharge.log*burn_debris + 
                      burn_debris*drying.logit, bias_correction = T) 
    }else{
       pred <- ggpredict(mod.sample,  
                      terms = ~ avg_daily_discharge_for_water_year_m3_s*burn_debris + 
                      burn_debris*preceding_yr_dry_duration, bias_correction = T)}
    
    print(plot(pred))
    
     cat_mod_list[[i]] <- mod.sample
  }
  return(cat_mod_list)
}

get_model_noInteraction <- function(response.var, dataset, family) {
 
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  
  
  if(family == "gaussian"){
    formula.string <- paste(response.var, 
                          "~ burn_debris + 
                          scale(discharge.log) +
                          scale(drying.logit) + 
                          year_cat_numeric + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    mod.full <- glmer(formula.mod, model_df, family = family)
    print("gaussian model chosen")
    
  }else{
    formula.string <- paste(response.var, 
                      "~burn_debris +
                      scale(preceding_yr_dry_duration) +
                      scale(avg_daily_discharge_for_water_year_m3_s) +
                      year_cat_numeric +
                      (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    
    if(family == "nb"){
      mod.full <- glmer.nb(formula.mod, model_df)
      print("negative binomial model chosen")
    }else{
      mod.full <- glmer(formula.mod, model_df, family = family)
      print(paste0("non-linear ", family, " model chosen"))

    }
  }
  
    #print(plot(x = cat_df$preceding_yr_dry_duration, y = cat_df$drying.sqrt))
    #summary(mod.full)
  
  
  p.full <- p_value(mod.full) %>% mutate(sig = case_when(p <= 0.0001 ~ "****", 
                                        p > 0.0001 & p <=0.001 ~ "***", 
                                        p > 0.001 & p <= 0.01 ~ "**", 
                                        p >= 0.01 & p <= 0.05 ~ "*", 
                                        p > 0.05 ~ ""))
  print("full model")
 if(family == "gaussian"){
    printCoefmat(coef(summary(mod.full)),digits=2)
    print(p.full)
  }else{
  printCoefmat(coef(summary(mod.full)),digits=2)
  }
  
  return(mod.full)
}


## get alternate models based on intermittency 
get_full_model_int <- function(response.var, dataset, family) {
  
  #response.var = "predator", dataset = 2009, family = poisson
  # response.var = "total_inverts"
  #  dataset = 2009
  #  family = "poisson"

  #get model df 
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  #colnames(model_df)
  m.response_vars <- response.var
  
  print("full model: burn cat different?")
  
  #removing the scale to see if results change
  
  if(family == "gaussian"){
    formula.string <- paste(m.response_vars, 
                          "~ stream_inter_vs_per*scale(discharge.log) +
                          stream_inter_vs_per*scale(drying.logit) + 
                          stream_inter_vs_per*scale(yrs_since_burned) + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    mod.full_int <- glmer(formula.mod, model_df, family = family)
    print("gaussian model chosen")
  }else{
     formula.string <- paste(m.response_vars, 
                          "~ stream_inter_vs_per*scale(avg_daily_discharge_for_water_year_m3_s) +
                          stream_inter_vs_per*scale(preceding_yr_dry_duration) + 
                          stream_inter_vs_per*scale(yrs_since_burned) + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    if(family == "nb"){
      mod.full_int <- glmer.nb(formula.mod, model_df)
      print("negative binomial model chosen")
    }else{
      mod.full_int <- glmer(formula.mod, model_df, family = family)
      print(paste0("non-linear ", family, " model chosen"))

    }
  }

  
    #print(plot(x = cat_df$preceding_yr_dry_duration, y = cat_df$drying.sqrt))
    #summary(mod.full)
  
  
    p.full <- p_value(mod.full_int) %>% mutate(sig = case_when(p <= 0.0001 ~ "****", 
                                        p > 0.0001 & p <=0.001 ~ "***", 
                                        p > 0.001 & p <= 0.01 ~ "**", 
                                        p >= 0.01 & p <= 0.05 ~ "*", 
                                        p > 0.05 ~ ""))
  
    print("comparision of burn_debris with int/per overall")
    print("full model is mod.full_int")
    #printCoefmat(coef(summary(mod.sample)),digits=2)
    #print(AIC(mod.full, mod.full_int))
    print(performance::compare_performance(mod.full, mod.full_int))
}

get_interaction_model_int <- function(response.var, dataset, family, outliers = F){
  # Source - https://stackoverflow.com/a/49992012
  # Posted by Marcus Ritt
  # Retrieved 2026-04-07, License - CC BY-SA 3.0
  
   # response.var = "grazer"
   # dataset = 2009
   # family = "poisson"
  
  
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  
  if(outliers == T){
    Q1 <- quantile(model_df["algae_cpom_wet_wt"], 0.05, na.rm = TRUE)
    Q3 <- quantile(model_df["algae_cpom_wet_wt"], 0.95, na.rm = TRUE)
    model_df <- model_df %>% filter(!!sym(response.var) < Q3 + 1.5 * (Q3-Q1))
    print("outliers removed")
  }
  
  if(dataset  == 2009){
      cat_mod_vec <- c(1,2,3)
    }
    
    if(dataset == 2013){
      cat_mod_vec <- c(1,2)
      print("only showing results from time 1-2")
    }

  #separate into categories 
  for(i in cat_mod_vec) {#unique(model_df$year_cat)
    
    cat_df <- model_df %>% dplyr::filter(year_cat_numeric == i|burn_debris == 0) #"0-2 
    
    
    if(family == "gaussian"){
      cat.string <- paste(response.var, 
                            "~stream_inter_vs_per*scale(avg_daily_discharge_for_water_year_m3_s)+
                           stream_inter_vs_per*scale(preceding_yr_dry_duration)+
                           (1|code)+(1|year)")
      cat.mod <- as.formula(cat.string)
      mod.sample_int <- glmer(cat.mod, data = cat_df, family = family)
      
    }else{
      cat.string <- paste0(response.var,
      "~stream_inter_vs_per*scale(avg_daily_discharge_for_water_year_m3_s)+
                           stream_inter_vs_per*scale(preceding_yr_dry_duration)+
                           (1|code)+(1|year)")
      cat.mod <- as.formula(cat.string)
    
      if(family == "nb"){
        mod.sample_int <- glmer.nb(cat.mod, cat_df)
      
      }else{
        mod.sample_int <- glmer(cat.mod, cat_df, family = family)
      }
    }
    
    print(paste0("comparision of burn_debris with int/per for time bin: ", i))
    printCoefmat(coef(summary(mod.sample_int)),digits=2)
   # print(AIC(burn.debris.mod.list[[i]], mod.sample_int))
    burn.debris.mod <- burn.debris.mod.list[[i]]
    print(performance::compare_performance(burn.debris.mod, mod.sample_int))


  }
}

get_model_noInteraction_int <- function(response.var, dataset, family, 
                                        mod.print = FALSE) {
 
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  
  
  if(family == "gaussian"){
    formula.string <- paste(response.var, 
                          "~ stream_inter_vs_per + 
                          scale(discharge.log) +
                          scale(drying.logit) + 
                          year_cat_numeric + 
                          (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    mod.full_int <- glmer(formula.mod, model_df, family = family)
    print("gaussian model chosen")
    
  }else{
    formula.string <- paste(response.var, 
                      "~stream_inter_vs_per +
                      scale(preceding_yr_dry_duration) +
                      scale(avg_daily_discharge_for_water_year_m3_s) +
                      year_cat_numeric +
                      (1|code) + (1|year)")
    formula.mod <- as.formula(formula.string)
    
    if(family == "nb"){
      mod.full_int <- glmer.nb(formula.mod, model_df)
      print("negative binomial model chosen")
    }else{
      mod.full_int <- glmer(formula.mod, model_df, family = family)
      print(paste0("non-linear ", family, " model chosen"))

    }
  }
  
    #print(plot(x = cat_df$preceding_yr_dry_duration, y = cat_df$drying.sqrt))
    #summary(mod.full)
  
  
  p.full <- p_value(mod.full_int) %>% mutate(sig = case_when(p <= 0.0001 ~ "****",
                                        p > 0.0001 & p <=0.001 ~ "***",
                                        p > 0.001 & p <= 0.01 ~ "**",
                                        p >= 0.01 & p <= 0.05 ~ "*",
                                        p > 0.05 ~ ""))
  if(mod.print == TRUE){
    print("full model")
   if(family == "gaussian"){
      printCoefmat(coef(summary(mod.full_int)),digits=2)
      print(p.full)
    }else{
    printCoefmat(coef(summary(mod.full_int)),digits=2)
  }}

  print("AIC comparison for non-interaction model:")
 # print(AIC(mod.full, mod.full_int))
  print(performance::compare_performance(burn.debris.mod.list, mod.full_int))

}
# print plots
get_main_effect <- function(response.var, main_effect, dataset){
  # response.var = "avg_sed_depth"
  # main_effect = "burn_cat"
  # dataset = 2009
  
  model_df <- get_model_df(response.var = response.var, dataset = dataset)
  mod.summarized = model_df %>% group_by(!!sym(main_effect)) %>%
    summarize(max.response = max(!!sym(response.var), na.rm = T))
  hsd=HSD.test(aov(as.formula(paste0(response.var, "~", main_effect )),
                   data=model_df), main_effect, group=T)
    #print(hsd)
  #mod.summarized$burn_debris <- as.character(mod.summarized$burn_debris)
  mod.summarized <- left_join(mod.summarized,
                              tibble::rownames_to_column(hsd$groups, main_effect))
  print(ggplot()+ 
          geom_boxplot(data = model_df,
                       aes(x = as.factor(!!sym(main_effect)),
                           y=!!sym(response.var))) +
          geom_text(data=mod.summarized,
                aes(x=as.factor(!!sym(main_effect)),y=0.05*max.response+max.response,label=groups),
                vjust=0) + 
    labs(x = main_effect))
}
```

# Biotic Factors

These are options for main effect: burn_cat (char), burn_debris
(numeric), avg_daily_discharge_for_water_year_m3_s,
preceding_yr_dry_duration, yrs_since_burned, stream_inter_vs_per,
year_cat (char), year, code (site), discharge.log, drying.logit,
drying.log, year_cat_numeric (numeric)

## total inverts

Updated results (10/23) - in the full model, there are interactions and
there is a significant time effect in BRB, so we ran a binned model - in
the binned model, total inverts \> in 0-1.1 yrs than others - in yrs 0
to 1.1, there is sig impact of each debris category, and interaction
effect of each on dry duration and q (though not seen in the graphs,
scale issue?) - in yrs 1-8, brb and bdf are diff from un; but no other
sig interactions - in yrs 8+, no differences Only in time bin 3 did the
model with intermittent streams perform better

``` r
model_params(response.var = "total_inverts", dataset = 2009) #evidence of over-dispersion, so nb instead of poisson
```

![](categorical_output_v2_files/figure-gfm/total-1.png)<!-- -->

    ## [1] "The variance/mean is 2688.5"

``` r
mod.full <- get_full_model(response.var = "total_inverts", dataset = 2009, family = "nb")
```

    ## [1] "full model: burn cat different?"

    ## [1] "negative binomial model chosen"
    ## [1] "full model"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    6.321      0.204
    ## burn_debris1                                                  -0.022      0.240
    ## burn_debris2                                                  -1.278      0.611
    ## burn_debris3                                                  -2.185      1.938
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.093      0.184
    ## scale(preceding_yr_dry_duration)                              -0.020      0.139
    ## scale(yrs_since_burned)                                       -0.104      0.123
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    0.039      0.186
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.201      0.208
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    0.235      0.237
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.044      0.154
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.363      0.162
    ## burn_debris3:scale(preceding_yr_dry_duration)                  0.170      0.222
    ## burn_debris1:scale(yrs_since_burned)                          -0.038      0.173
    ## burn_debris2:scale(yrs_since_burned)                          -3.075      0.824
    ## burn_debris3:scale(yrs_since_burned)                          -4.398      2.982
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    31.0   <2e-16
    ## burn_debris1                                                   -0.1     0.93
    ## burn_debris2                                                   -2.1     0.04
    ## burn_debris3                                                   -1.1     0.26
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.5     0.61
    ## scale(preceding_yr_dry_duration)                               -0.1     0.88
    ## scale(yrs_since_burned)                                        -0.8     0.40
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     0.2     0.83
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.0     0.33
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     1.0     0.32
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.3     0.78
    ## burn_debris2:scale(preceding_yr_dry_duration)                   2.2     0.02
    ## burn_debris3:scale(preceding_yr_dry_duration)                   0.8     0.44
    ## burn_debris1:scale(yrs_since_burned)                           -0.2     0.82
    ## burn_debris2:scale(yrs_since_burned)                           -3.7    2e-04
    ## burn_debris3:scale(yrs_since_burned)                           -1.5     0.14
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                *  
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## scale(yrs_since_burned)                                        
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               *  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## burn_debris1:scale(yrs_since_burned)                           
    ## burn_debris2:scale(yrs_since_burned)                        ***
    ## burn_debris3:scale(yrs_since_burned)                           
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "total_inverts", dataset = 2009, family = "nb")  
```

![](categorical_output_v2_files/figure-gfm/total-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    6.317      0.057
    ## burn_debris1                                                  -0.352      0.062
    ## burn_debris2                                                   0.880      0.062
    ## burn_debris3                                                   1.163      0.062
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.035      0.050
    ## scale(preceding_yr_dry_duration)                              -0.012      0.048
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.848      0.064
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.161      0.060
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    1.430      0.062
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.423      0.056
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -0.655      0.058
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                   111.7   <2e-16
    ## burn_debris1                                                   -5.7    2e-08
    ## burn_debris2                                                   14.1   <2e-16
    ## burn_debris3                                                   18.6   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.7    0.485
    ## scale(preceding_yr_dry_duration)                               -0.3    0.800
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -13.3   <2e-16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     2.7    0.007
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    23.2   <2e-16
    ## burn_debris2:scale(preceding_yr_dry_duration)                   7.5    7e-14
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -11.2   <2e-16
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ** 
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## burn_debris3:scale(preceding_yr_dry_duration)               ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/total-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    6.294      0.153
    ## burn_debris1                                                   0.040      0.184
    ## burn_debris2                                                   0.503      0.193
    ## burn_debris3                                                   0.561      0.216
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.271      0.151
    ## scale(preceding_yr_dry_duration)                              -0.045      0.105
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.079      0.150
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.285      0.178
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -0.157      0.178
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.046      0.123
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.068      0.139
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    41.3   <2e-16
    ## burn_debris1                                                    0.2    0.826
    ## burn_debris2                                                    2.6    0.009
    ## burn_debris3                                                    2.6    0.009
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.8    0.073
    ## scale(preceding_yr_dry_duration)                               -0.4    0.668
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.5    0.598
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.6    0.109
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -0.9    0.376
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.4    0.707
    ## burn_debris2:scale(preceding_yr_dry_duration)                   0.5    0.624
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ** 
    ## burn_debris3                                                ** 
    ## scale(avg_daily_discharge_for_water_year_m3_s)              .  
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/total-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    6.327      0.128
    ## burn_debris1                                                  -0.252      0.220
    ## burn_debris2                                                  -0.140      0.278
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.051      0.179
    ## scale(preceding_yr_dry_duration)                              -0.062      0.114
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.037      0.198
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.104      0.242
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.179      0.150
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.283      0.168
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    49.4   <2e-16
    ## burn_debris1                                                   -1.1     0.25
    ## burn_debris2                                                   -0.5     0.61
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.3     0.77
    ## scale(preceding_yr_dry_duration)                               -0.5     0.58
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.2     0.85
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.4     0.67
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.2     0.23
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.7     0.09
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/total-5.png)<!-- -->

``` r
#get_full_model_int(response.var = "total_inverts", dataset = 2009, family = "nb")
get_interaction_model_int(response.var = "total_inverts", dataset = 2009, family = "nb")  
```

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                             6.84
    ## stream_inter_vs_per1                                                   -0.52
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.31
    ## scale(preceding_yr_dry_duration)                                        0.50
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.10
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.17
    ## stream_inter_vs_per1                                                      0.23
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.22
    ## scale(preceding_yr_dry_duration)                                          0.11
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.24
    ##                                                                     z value
    ## (Intercept)                                                            40.3
    ## stream_inter_vs_per1                                                   -2.3
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.4
    ## scale(preceding_yr_dry_duration)                                        4.5
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.4
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.02
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.16
    ## scale(preceding_yr_dry_duration)                                       7e-06
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.68
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                *  
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                    ***
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 955.7 (>.999) |  964.3 (>.999) | 985.9 (0.986)
    ## mod.sample_int  | glmerMod | 977.2 (<.001) |  979.8 (<.001) | 994.5 (0.014)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |     RMSE | Sigma
    ## --------------------------------------------------------------------
    ## burn.debris.mod |      0.773 |      0.539 | 0.509 |  605.799 | 5.953
    ## mod.sample_int  |      0.522 |      0.419 | 0.178 | 1475.237 | 2.784
    ## 
    ## Name            | Score_log | Score_spherical
    ## ---------------------------------------------
    ## burn.debris.mod |      -Inf |           0.106
    ## mod.sample_int  |      -Inf |           0.112

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                            6.368
    ## stream_inter_vs_per1                                                   0.221
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.177
    ## scale(preceding_yr_dry_duration)                                      -0.123
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.039
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.151
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.148
    ## stream_inter_vs_per1                                                     0.178
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.120
    ## scale(preceding_yr_dry_duration)                                         0.109
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.103
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.121
    ##                                                                     z value
    ## (Intercept)                                                            43.1
    ## stream_inter_vs_per1                                                    1.2
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.5
    ## scale(preceding_yr_dry_duration)                                       -1.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.4
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.3
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.2
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.1
    ## scale(preceding_yr_dry_duration)                                         0.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.7
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.2
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 1646.6 (0.983) | 1650.8 (0.941) | 1684.7 (0.058)
    ## mod.sample_int  | glmerMod | 1654.6 (0.017) | 1656.4 (0.059) | 1679.2 (0.942)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE | Sigma | Score_log | Score_spherical
    ## -------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.694 |      0.288 | 0.571 | 423.189 | 6.479 |      -Inf |           0.083
    ## mod.sample_int  |      0.624 |      0.138 | 0.564 | 448.373 | 5.504 |      -Inf |           0.079

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                            6.338
    ## stream_inter_vs_per1                                                  -0.128
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.039
    ## scale(preceding_yr_dry_duration)                                       0.050
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.036
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.100
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.115
    ## stream_inter_vs_per1                                                     0.187
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.085
    ## scale(preceding_yr_dry_duration)                                         0.098
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.136
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.128
    ##                                                                     z value
    ## (Intercept)                                                            55.3
    ## stream_inter_vs_per1                                                   -0.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.5
    ## scale(preceding_yr_dry_duration)                                        0.5
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.3
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.8
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.6
    ## scale(preceding_yr_dry_duration)                                         0.6
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.8
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.4
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 998.9 (0.452) | 1004.4 (0.193) | 1025.9 (0.027)
    ## mod.sample_int  | glmerMod | 998.6 (0.548) | 1001.6 (0.807) | 1018.8 (0.973)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE | Sigma | Score_log | Score_spherical
    ## -------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.457 |      0.146 | 0.363 | 379.700 | 6.446 |      -Inf |           0.111
    ## mod.sample_int  |      0.418 |      0.068 | 0.376 | 390.418 | 5.978 |      -Inf |           0.111

``` r
total <- get_model_df(response.var = "total_inverts", dataset = 2009)

ggplot(data = total %>% filter(year_cat_numeric == "1"|burn_cat == "un")) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = total_inverts, color = preceding_yr_dry_duration)) + facet_grid(~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) + 
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/total-6.png)<!-- -->

## rarefied_richness

- in full model, only bri different, so ran a main effect model
- only main effect of burn debris (un \> brb & bdf), no time since fire
- the model with intermittency explained variation better and by a lot,
  there, time since fire mattered

``` r
rm(burn.debris.mod.list)
model_params(response.var = "rarefied_richness", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/rare-1.png)<!-- -->

    ## [1] "The variance/mean is 0.71"

``` r
get_full_model(response.var = "rarefied_richness", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                           14.2763     0.7296    19.6
    ## burn_debris1                          -1.6026     0.7334    -2.2
    ## burn_debris2                           0.7718     2.3667     0.3
    ## burn_debris3                           5.8979    10.0998     0.6
    ## scale(discharge.log)                   0.4684     0.7644     0.6
    ## scale(drying.logit)                    0.0017     0.6228     0.0
    ## scale(yrs_since_burned)               -0.2538     0.4313    -0.6
    ## burn_debris1:scale(discharge.log)     -0.9015     0.7930    -1.1
    ## burn_debris2:scale(discharge.log)     -0.2964     0.8939    -0.3
    ## burn_debris3:scale(discharge.log)     -2.0118     1.0010    -2.0
    ## burn_debris1:scale(drying.logit)       0.0991     0.6953     0.1
    ## burn_debris2:scale(drying.logit)      -1.2974     0.7602    -1.7
    ## burn_debris3:scale(drying.logit)       0.1342     1.0861     0.1
    ## burn_debris1:scale(yrs_since_burned)   0.2972     0.5584     0.5
    ## burn_debris2:scale(yrs_since_burned)   5.4810     3.6850     1.5
    ## burn_debris3:scale(yrs_since_burned)  13.6871    15.2586     0.9
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 4.168784e-41 ****
    ## 2                          burn_debris1 3.061103e-02    *
    ## 3                          burn_debris2 7.448399e-01     
    ## 4                          burn_debris3 5.602249e-01     
    ## 5                  scale(discharge.log) 5.410699e-01     
    ## 6                   scale(drying.logit) 9.978580e-01     
    ## 7               scale(yrs_since_burned) 5.572266e-01     
    ## 8     burn_debris1:scale(discharge.log) 2.576232e-01     
    ## 9     burn_debris2:scale(discharge.log) 7.407548e-01     
    ## 10    burn_debris3:scale(discharge.log) 4.645770e-02    *
    ## 11     burn_debris1:scale(drying.logit) 8.868847e-01     
    ## 12     burn_debris2:scale(drying.logit) 9.019985e-02     
    ## 13     burn_debris3:scale(drying.logit) 9.018356e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 5.953803e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 1.392692e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 3.713226e-01

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: 
    ## rarefied_richness ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 691.3383
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.000   
    ##  year     (Intercept) 1.181   
    ##  Residual             2.445   
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                            14.276264                             -1.602623  
    ##                         burn_debris2                          burn_debris3  
    ##                             0.771843                              5.897936  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                             0.468426                              0.001675  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                            -0.253794                             -0.901538  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                            -0.296362                             -2.011769  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                             0.099090                             -1.297428  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                             0.134219                              0.297245  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                             5.480952                             13.687133  
    ## optimizer (nloptwrap) convergence code: 0 (OK) ; 0 optimizer warnings; 1 lme4 warnings

``` r
#no interactions & no impact of time since fire
burn.debris.mod.list <- get_model_noInteraction(response.var = "rarefied_richness", dataset = 2009, family = "gaussian")
```

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)            13.708      0.508    27.0
    ## burn_debris1           -1.293      0.701    -1.8
    ## burn_debris2           -2.256      0.783    -2.9
    ## burn_debris3           -3.019      1.117    -2.7
    ## scale(discharge.log)   -0.463      0.321    -1.4
    ## scale(drying.logit)    -0.224      0.224    -1.0
    ## year_cat_numeric1      -0.069      0.866    -0.1
    ## year_cat_numeric2       0.450      0.648     0.7
    ##              Parameter            p  sig
    ## 1          (Intercept) 1.017806e-57 ****
    ## 2         burn_debris1 6.699071e-02     
    ## 3         burn_debris2 4.550601e-03   **
    ## 4         burn_debris3 7.690202e-03   **
    ## 5 scale(discharge.log) 1.506651e-01     
    ## 6  scale(drying.logit) 3.193465e-01     
    ## 7    year_cat_numeric1 9.361180e-01     
    ## 8    year_cat_numeric2 4.885387e-01

``` r
# no main effect of time since fire 
get_main_effect(response.var = "rarefied_richness", main_effect = "burn_debris", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/rare-2.png)<!-- -->

``` r
get_model_noInteraction_int(response.var = "rarefied_richness", dataset = 2009, family = "gaussian", mod.print = T)
```

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)             13.05       0.50    26.4
    ## stream_inter_vs_per1     0.41       0.46     0.9
    ## scale(discharge.log)    -0.76       0.32    -2.4
    ## scale(drying.logit)     -0.42       0.24    -1.8
    ## year_cat_numeric1       -1.64       0.73    -2.2
    ## year_cat_numeric2       -0.91       0.46    -2.0
    ##              Parameter            p  sig
    ## 1          (Intercept) 5.723516e-57 ****
    ## 2 stream_inter_vs_per1 3.745484e-01     
    ## 3 scale(discharge.log) 1.809045e-02    *
    ## 4  scale(drying.logit) 7.497116e-02     
    ## 5    year_cat_numeric1 2.682956e-02    *
    ## 6    year_cat_numeric2 4.785151e-02    *
    ## [1] "AIC comparison for non-interaction model:"
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## # Comparison of Model Performance Indices
    ## 
    ## Name                 |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## -------------------------------------------------------------------------------
    ## burn.debris.mod.list | lmerMod | 741.9 (0.934) |  743.7 (0.913) | 775.2 (0.407)
    ## mod.full_int         | lmerMod | 747.2 (0.066) |  748.4 (0.087) | 774.4 (0.593)
    ## 
    ## Name                 | R2 (cond.) | R2 (marg.) |  RMSE | Sigma |   ICC
    ## ----------------------------------------------------------------------
    ## burn.debris.mod.list |      0.325 |      0.165 | 2.328 | 2.466 | 0.191
    ## mod.full_int         |            |      0.147 | 2.410 | 2.531 |

## biotic_index

ran model with no interactions (interactions not significant) - only
burn debris significant, different biotic index: bdf/bri \> un/bri -
stream int vs per performed better with differences in year cat numeric

``` r
rm(burn.debris.mod.list)
model_params(response.var = "biotic_index", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/bio-1.png)<!-- -->

    ## [1] "The variance/mean is 0.53"

``` r
get_full_model(response.var = "biotic_index", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                             5.694      0.523    10.9
    ## burn_debris1                            0.872      0.550     1.6
    ## burn_debris2                            0.993      1.414     0.7
    ## burn_debris3                            5.023      4.688     1.1
    ## scale(discharge.log)                    0.286      0.394     0.7
    ## scale(drying.logit)                     0.176      0.306     0.6
    ## scale(yrs_since_burned)                -0.132      0.305    -0.4
    ## burn_debris1:scale(discharge.log)      -0.361      0.379    -1.0
    ## burn_debris2:scale(discharge.log)      -0.647      0.418    -1.5
    ## burn_debris3:scale(discharge.log)      -0.654      0.479    -1.4
    ## burn_debris1:scale(drying.logit)       -0.338      0.344    -1.0
    ## burn_debris2:scale(drying.logit)       -0.019      0.361    -0.1
    ## burn_debris3:scale(drying.logit)        0.252      0.500     0.5
    ## burn_debris1:scale(yrs_since_burned)    0.389      0.464     0.8
    ## burn_debris2:scale(yrs_since_burned)   -1.284      1.902    -0.7
    ## burn_debris3:scale(yrs_since_burned)    5.842      7.105     0.8
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 3.771557e-20 ****
    ## 2                          burn_debris1 1.151847e-01     
    ## 3                          burn_debris2 4.836710e-01     
    ## 4                          burn_debris3 2.859061e-01     
    ## 5                  scale(discharge.log) 4.695680e-01     
    ## 6                   scale(drying.logit) 5.657272e-01     
    ## 7               scale(yrs_since_burned) 6.645468e-01     
    ## 8     burn_debris1:scale(discharge.log) 3.433536e-01     
    ## 9     burn_debris2:scale(discharge.log) 1.242337e-01     
    ## 10    burn_debris3:scale(discharge.log) 1.737981e-01     
    ## 11     burn_debris1:scale(drying.logit) 3.277131e-01     
    ## 12     burn_debris2:scale(drying.logit) 9.585198e-01     
    ## 13     burn_debris3:scale(drying.logit) 6.149394e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 4.022651e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 5.006860e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 4.124417e-01

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: biotic_index ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 505.5539
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.9969  
    ##  year     (Intercept) 0.8479  
    ##  Residual             1.0710  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                              5.69354                               0.87239  
    ##                         burn_debris2                          burn_debris3  
    ##                              0.99317                               5.02260  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                              0.28579                               0.17645  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                             -0.13246                              -0.36076  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                             -0.64656                              -0.65444  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                             -0.33825                              -0.01879  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                              0.25188                               0.38949  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                             -1.28443                               5.84187

``` r
burn.debris.mod.list <- get_model_noInteraction(response.var = "biotic_index", dataset = 2009, family = "gaussian")
```

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)             5.401      0.388    13.9
    ## burn_debris1            0.966      0.534     1.8
    ## burn_debris2            2.123      0.615     3.5
    ## burn_debris3            1.494      0.661     2.3
    ## scale(discharge.log)   -0.089      0.184    -0.5
    ## scale(drying.logit)    -0.045      0.110    -0.4
    ## year_cat_numeric1       0.158      0.453     0.3
    ## year_cat_numeric2       0.054      0.369     0.1
    ##              Parameter            p  sig
    ## 1          (Intercept) 2.550956e-28 ****
    ## 2         burn_debris1 7.265350e-02     
    ## 3         burn_debris2 7.273874e-04  ***
    ## 4         burn_debris3 2.531153e-02    *
    ## 5 scale(discharge.log) 6.297631e-01     
    ## 6  scale(drying.logit) 6.825783e-01     
    ## 7    year_cat_numeric1 7.275211e-01     
    ## 8    year_cat_numeric2 8.843590e-01

``` r
get_model_noInteraction_int(response.var = "biotic_index", dataset = 2009, family = "gaussian", mod.print = T)
```

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)             5.511      0.423    13.0
    ## stream_inter_vs_per1    0.791      0.498     1.6
    ## scale(discharge.log)   -0.046      0.193    -0.2
    ## scale(drying.logit)    -0.023      0.111    -0.2
    ## year_cat_numeric1       0.988      0.339     2.9
    ## year_cat_numeric2       0.834      0.233     3.6
    ##              Parameter            p  sig
    ## 1          (Intercept) 4.047779e-26 ****
    ## 2 stream_inter_vs_per1 1.142349e-01     
    ## 3 scale(discharge.log) 8.120507e-01     
    ## 4  scale(drying.logit) 8.361357e-01     
    ## 5    year_cat_numeric1 4.068178e-03   **
    ## 6    year_cat_numeric2 4.547092e-04  ***
    ## [1] "AIC comparison for non-interaction model:"
    ## # Comparison of Model Performance Indices
    ## 
    ## Name                 |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## -------------------------------------------------------------------------------
    ## burn.debris.mod.list | lmerMod | 532.6 (0.947) |  534.5 (0.930) | 565.9 (0.464)
    ## mod.full_int         | lmerMod | 538.4 (0.053) |  539.6 (0.070) | 565.6 (0.536)
    ## 
    ## Name                 | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## ----------------------------------------------------------------------
    ## burn.debris.mod.list |      0.672 |      0.186 | 0.597 | 0.935 | 1.062
    ## mod.full_int         |      0.674 |      0.109 | 0.633 | 0.951 | 1.075

``` r
#plot 
get_main_effect(response.var = "biotic_index", main_effect = "burn_debris", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/bio-2.png)<!-- -->

## thermal_index

- interaction between bdf & yrs since burned so ran interaction model

- time since burned cat 1 (nothing)

- time since burned cat 2 (nothing)

- time since burned cat 3 (nothing)

- went back to no-interaction plot

- thermal index greatest in bdf \> brb \> bri \> un

- and years 0-8.9 are equal, with slight decline in 10+ (only sig. in
  intermittent model)

- model warnings: model may suffer from singularity, so cannot compute
  random effect variances

``` r
rm(burn.debris.mod.list)
model_params(response.var = "thermal_index", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/therm-1.png)<!-- -->

    ## [1] "The variance/mean is 0.16"

``` r
#get_full_model(response.var = "thermal_index", dataset = 2009, family = "gaussian")
burn.debris.mod.list <- get_interaction_plots(response.var = "thermal_index", dataset = 2009, family = "gaussian")
```

![](categorical_output_v2_files/figure-gfm/therm-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 2.637541e-53 ****
    ## 2                       burn_debris1 1.869481e-03   **
    ## 3                       burn_debris2 9.556517e-07 ****
    ## 4                       burn_debris3 6.162252e-05 ****
    ## 5               scale(discharge.log) 8.068684e-01     
    ## 6                scale(drying.logit) 8.390509e-01     
    ## 7  burn_debris1:scale(discharge.log) 7.640216e-02     
    ## 8  burn_debris2:scale(discharge.log) 1.538955e-02    *
    ## 9  burn_debris3:scale(discharge.log) 7.531485e-01     
    ## 10  burn_debris2:scale(drying.logit) 7.212296e-02     
    ## 11  burn_debris3:scale(drying.logit) 2.537368e-01

![](categorical_output_v2_files/figure-gfm/therm-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 2.453659e-84 ****
    ## 2                       burn_debris1 1.057598e-02    *
    ## 3                       burn_debris2 1.434481e-09 ****
    ## 4                       burn_debris3 4.581381e-20 ****
    ## 5               scale(discharge.log) 9.992000e-01     
    ## 6                scale(drying.logit) 8.788842e-01     
    ## 7  burn_debris1:scale(discharge.log) 9.899731e-01     
    ## 8  burn_debris2:scale(discharge.log) 2.045397e-01     
    ## 9  burn_debris3:scale(discharge.log) 5.578788e-01     
    ## 10  burn_debris1:scale(drying.logit) 2.700892e-01     
    ## 11  burn_debris2:scale(drying.logit) 2.414933e-01

![](categorical_output_v2_files/figure-gfm/therm-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                           Parameter            p  sig
    ## 1                       (Intercept) 1.026963e-55 ****
    ## 2                      burn_debris1 8.914103e-02     
    ## 3                      burn_debris2 5.943193e-03   **
    ## 4              scale(discharge.log) 8.475115e-01     
    ## 5               scale(drying.logit) 9.567526e-01     
    ## 6 burn_debris1:scale(discharge.log) 2.837572e-01     
    ## 7 burn_debris2:scale(discharge.log) 8.392788e-01     
    ## 8  burn_debris1:scale(drying.logit) 4.013055e-01     
    ## 9  burn_debris2:scale(drying.logit) 8.030057e-01

![](categorical_output_v2_files/figure-gfm/therm-5.png)<!-- -->

``` r
get_interaction_model_int(response.var = "thermal_index", dataset = 2009, family = "gaussian")
```

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                            17.17
    ## stream_inter_vs_per1                                                   -0.13
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.85
    ## scale(preceding_yr_dry_duration)                                        0.56
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.49
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.40
    ## stream_inter_vs_per1                                                      0.49
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.50
    ## scale(preceding_yr_dry_duration)                                          0.19
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.46
    ##                                                                     t value
    ## (Intercept)                                                            43.4
    ## stream_inter_vs_per1                                                   -0.3
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.7
    ## scale(preceding_yr_dry_duration)                                        3.0
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.1
    ## Random effect variances not available. Returned R2 does not account for random effects.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 177.9 (>.999) |  186.5 (>.999) | 208.1 (>.999)
    ## mod.sample_int  | lmerMod | 222.7 (<.001) |  225.3 (<.001) | 239.9 (<.001)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |  RMSE | Sigma |   ICC
    ## -----------------------------------------------------------------
    ## burn.debris.mod |            |      0.728 | 0.594 | 0.722 |      
    ## mod.sample_int  |      0.613 |      0.246 | 0.857 | 1.021 | 0.487

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                            17.37
    ## stream_inter_vs_per1                                                    0.77
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.57
    ## scale(preceding_yr_dry_duration)                                        0.48
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.52
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -0.34
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.48
    ## stream_inter_vs_per1                                                      0.56
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.33
    ## scale(preceding_yr_dry_duration)                                          0.28
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.26
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.31
    ##                                                                     t value
    ## (Intercept)                                                            36.5
    ## stream_inter_vs_per1                                                    1.4
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.7
    ## scale(preceding_yr_dry_duration)                                        1.7
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -2.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -1.1
    ## Random effect variances not available. Returned R2 does not account for random effects.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 342.0 (>.999) |  346.3 (>.999) | 380.2 (>.999)
    ## mod.sample_int  | lmerMod | 415.7 (<.001) |  417.5 (<.001) | 440.3 (<.001)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |  RMSE | Sigma |   ICC
    ## -----------------------------------------------------------------
    ## burn.debris.mod |            |      0.708 | 0.796 | 0.899 |      
    ## mod.sample_int  |      0.717 |      0.105 | 0.916 | 1.080 | 0.684

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                            16.58
    ## stream_inter_vs_per1                                                    0.49
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.33
    ## scale(preceding_yr_dry_duration)                                       -0.18
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.45
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.25
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.28
    ## stream_inter_vs_per1                                                      0.48
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.14
    ## scale(preceding_yr_dry_duration)                                          0.19
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.26
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.26
    ##                                                                     t value
    ## (Intercept)                                                            58.4
    ## stream_inter_vs_per1                                                    1.0
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.3
    ## scale(preceding_yr_dry_duration)                                       -0.9
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.8
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.0
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 208.5 (0.845) |  214.0 (0.612) | 235.5 (0.157)
    ## mod.sample_int  | lmerMod | 211.9 (0.155) |  214.9 (0.388) | 232.1 (0.843)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |  RMSE | Sigma
    ## ---------------------------------------------------------
    ## burn.debris.mod |            |      0.402 | 0.712 | 0.834
    ## mod.sample_int  |            |      0.163 | 0.709 | 0.826

``` r
#make supplemental plots 
ggplot(data = get_model_df(response.var = "thermal_index", dataset = 2009)) + geom_boxplot(aes(x = year_cat, y = thermal_index, fill = stream_inter_vs_per))
```

![](categorical_output_v2_files/figure-gfm/therm-6.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "thermal_index", 
                                 dataset = 2009) %>% 
               filter(year_cat_numeric == 2|burn_cat == "un")) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = thermal_index, color = preceding_yr_dry_duration)) + 
  facet_grid(~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/therm-7.png)<!-- -->

## collector_filterer

- no time since fire significance, but there are differences in burn
  debris & Q

- time 1: burn debris different (bdf/brb different than un)

- time 2: bri has greater collector filterers as Q incr; bdf and brb
  diff than un/bri

- time 3: brb & bri diff that un; Q incr brb

- maybe should be negative binomial, model is rank deficient and had
  wonky R2s

``` r
rm(burn.debris.mod.list)
model_params(response.var = "collector_filterer", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/colfil-1.png)<!-- -->

    ## [1] "The variance/mean is 112.92"

``` r
#models 
get_full_model(response.var = "collector_filterer", dataset = 2009, family = "nb")
```

    ## [1] "full model: burn cat different?"

    ## [1] "negative binomial model chosen"
    ## [1] "full model"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                  -2.3575     0.0044
    ## burn_debris1                                                  1.2835     0.0044
    ## burn_debris2                                                 -0.5493     0.0044
    ## burn_debris3                                                  0.8577     0.0044
    ## scale(avg_daily_discharge_for_water_year_m3_s)                0.6366     0.0044
    ## scale(preceding_yr_dry_duration)                             -1.7409     0.0044
    ## scale(yrs_since_burned)                                      -0.0567     0.0044
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   0.2713     0.0044
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   1.0249     0.0044
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  -0.7225     0.0044
    ## burn_debris1:scale(preceding_yr_dry_duration)                 1.4866     0.0044
    ## burn_debris2:scale(preceding_yr_dry_duration)                 1.8445     0.0044
    ## burn_debris3:scale(preceding_yr_dry_duration)                 0.7430     0.0044
    ## burn_debris1:scale(yrs_since_burned)                         -0.2096     0.0044
    ## burn_debris2:scale(yrs_since_burned)                         -4.6987     0.0044
    ## burn_debris3:scale(yrs_since_burned)                         -5.3094     0.0044
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    -542   <2e-16
    ## burn_debris1                                                    295   <2e-16
    ## burn_debris2                                                   -126   <2e-16
    ## burn_debris3                                                    197   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  146   <2e-16
    ## scale(preceding_yr_dry_duration)                               -400   <2e-16
    ## scale(yrs_since_burned)                                         -13   <2e-16
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)      62   <2e-16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     236   <2e-16
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -166   <2e-16
    ## burn_debris1:scale(preceding_yr_dry_duration)                   342   <2e-16
    ## burn_debris2:scale(preceding_yr_dry_duration)                   424   <2e-16
    ## burn_debris3:scale(preceding_yr_dry_duration)                   171   <2e-16
    ## burn_debris1:scale(yrs_since_burned)                            -48   <2e-16
    ## burn_debris2:scale(yrs_since_burned)                          -1079   <2e-16
    ## burn_debris3:scale(yrs_since_burned)                          -1219   <2e-16
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            ***
    ## scale(yrs_since_burned)                                     ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               ***
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## burn_debris3:scale(preceding_yr_dry_duration)               ***
    ## burn_debris1:scale(yrs_since_burned)                        ***
    ## burn_debris2:scale(yrs_since_burned)                        ***
    ## burn_debris3:scale(yrs_since_burned)                        ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: Negative Binomial(0.5721)  ( log )
    ## Formula: 
    ## collector_filterer ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##  488.8592  546.4375 -225.4296  450.8592       134 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 0.6994  
    ##  year   (Intercept) 1.0435  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     -2.3575  
    ##                                                burn_debris1  
    ##                                                      1.2835  
    ##                                                burn_debris2  
    ##                                                     -0.5493  
    ##                                                burn_debris3  
    ##                                                      0.8577  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      0.6366  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                     -1.7409  
    ##                                     scale(yrs_since_burned)  
    ##                                                     -0.0567  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      0.2713  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      1.0249  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     -0.7225  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                      1.4866  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                      1.8445  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                      0.7430  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                     -0.2096  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                     -4.6987  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                     -5.3094  
    ## optimizer (Nelder_Mead) convergence code: 0 (OK) ; 0 optimizer warnings; 1 lme4 warnings

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "collector_filterer", dataset = 2009, family = "nb")
```

![](categorical_output_v2_files/figure-gfm/colfil-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    -2.26       0.59
    ## burn_debris1                                                    0.86       0.76
    ## burn_debris2                                                    2.00       0.80
    ## burn_debris3                                                    3.48       1.01
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.31       0.38
    ## scale(preceding_yr_dry_duration)                               -0.67       0.58
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.13       1.03
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -1.33       0.64
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     0.14       0.92
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.65       0.73
    ## burn_debris3:scale(preceding_yr_dry_duration)                   0.26       0.81
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    -3.9    1e-04
    ## burn_debris1                                                    1.1     0.26
    ## burn_debris2                                                    2.5     0.01
    ## burn_debris3                                                    3.4    6e-04
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.8     0.42
    ## scale(preceding_yr_dry_duration)                               -1.1     0.25
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.1     0.27
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -2.1     0.04
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     0.2     0.88
    ## burn_debris2:scale(preceding_yr_dry_duration)                   2.3     0.02
    ## burn_debris3:scale(preceding_yr_dry_duration)                   0.3     0.75
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                *  
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) *  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(preceding_yr_dry_duration)               *  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/colfil-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   -2.912      0.663
    ## burn_debris1                                                   1.292      0.514
    ## burn_debris2                                                   1.910      0.584
    ## burn_debris3                                                   5.364      0.566
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.775      0.439
    ## scale(preceding_yr_dry_duration)                              -1.050      0.634
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.024      0.426
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    1.696      0.549
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -1.436      0.431
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.079      0.730
    ## burn_debris2:scale(preceding_yr_dry_duration)                  1.136      0.660
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    -4.4    1e-05
    ## burn_debris1                                                    2.5    0.012
    ## burn_debris2                                                    3.3    0.001
    ## burn_debris3                                                    9.5   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.8    0.077
    ## scale(preceding_yr_dry_duration)                               -1.7    0.097
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1    0.956
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     3.1    0.002
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -3.3    9e-04
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.1    0.914
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.7    0.085
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                *  
    ## burn_debris2                                                ** 
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              .  
    ## scale(preceding_yr_dry_duration)                            .  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ** 
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/colfil-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    -2.67       0.75
    ## burn_debris1                                                    2.25       0.90
    ## burn_debris2                                                    1.24       1.94
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.92       0.78
    ## scale(preceding_yr_dry_duration)                               -0.81       0.93
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.33       0.81
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.59       1.11
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.05       1.03
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.06       1.50
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    -3.6    4e-04
    ## burn_debris1                                                    2.5     0.01
    ## burn_debris2                                                    0.6     0.52
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.2     0.24
    ## scale(preceding_yr_dry_duration)                               -0.9     0.38
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.4     0.68
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.5     0.60
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.0     0.31
    ## burn_debris2:scale(preceding_yr_dry_duration)                   0.7     0.48
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                *  
    ## burn_debris2                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/colfil-5.png)<!-- -->

``` r
#get_interaction_model_int(response.var = "collector_filterer", dataset = 2009, family = "nb")
# not enough data to do an interaction comparison? 

#plots
get_main_effect(response.var =  "collector_filterer", main_effect = "burn_cat", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/colfil-6.png)<!-- -->

``` r
cf <- get_model_df(response.var = "collector_filterer", dataset = 2009)
(y <- ggplot(data = cf) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = scale(collector_filterer), color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw())
```

![](categorical_output_v2_files/figure-gfm/colfil-7.png)<!-- -->

## grazer

- literally everything is significant in full model  
- in year 3: brb Q decreases grazers & is more intense when the prior
  year was very dry bri & un; Q incr grazers with similar prior year dry
  intensity
- in year 2: Q decreases grazers and brb \> bdf ~\>(un/bri)
- in year 1: all cats sign; Q increases grazers in bri and decreases
  them in bdf; more intense when prior year in dry

``` r
rm(burn.debris.mod.list)
model_params(response.var = "grazer", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/graz-1.png)<!-- -->

    ## [1] "The variance/mean is 278.92"

``` r
get_full_model(response.var = "grazer", dataset= 2009, family = "poisson") #settting family poisson here bc nb takes a long time 
```

    ## [1] "full model: burn cat different?"

    ## [1] "non-linear poisson model chosen"
    ## [1] "full model"

    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    2.771      0.355
    ## burn_debris1                                                   2.612      0.159
    ## burn_debris2                                                   3.041      0.164
    ## burn_debris3                                                   0.172      0.392
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.458      0.053
    ## scale(preceding_yr_dry_duration)                               0.152      0.054
    ## scale(yrs_since_burned)                                        0.746      0.040
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    0.466      0.049
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.348      0.048
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    0.500      0.053
    ## burn_debris1:scale(preceding_yr_dry_duration)                 -0.128      0.057
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.258      0.055
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -0.776      0.068
    ## burn_debris1:scale(yrs_since_burned)                           2.112      0.170
    ## burn_debris2:scale(yrs_since_burned)                           0.427      0.162
    ## burn_debris3:scale(yrs_since_burned)                          -3.896      0.555
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                     7.8    6e-15
    ## burn_debris1                                                   16.5   <2e-16
    ## burn_debris2                                                   18.6   <2e-16
    ## burn_debris3                                                    0.4    0.661
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -8.6   <2e-16
    ## scale(preceding_yr_dry_duration)                                2.8    0.005
    ## scale(yrs_since_burned)                                        18.6   <2e-16
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     9.5   <2e-16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     7.3    3e-13
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     9.4   <2e-16
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -2.3    0.024
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -4.7    3e-06
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -11.5   <2e-16
    ## burn_debris1:scale(yrs_since_burned)                           12.4   <2e-16
    ## burn_debris2:scale(yrs_since_burned)                            2.6    0.009
    ## burn_debris3:scale(yrs_since_burned)                           -7.0    2e-12
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            ** 
    ## scale(yrs_since_burned)                                     ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               *  
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## burn_debris3:scale(preceding_yr_dry_duration)               ***
    ## burn_debris1:scale(yrs_since_burned)                        ***
    ## burn_debris2:scale(yrs_since_burned)                        ** 
    ## burn_debris3:scale(yrs_since_burned)                        ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: poisson  ( log )
    ## Formula: 
    ## grazer ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##       Inf       Inf      -Inf       Inf       135 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 1       
    ##  year   (Intercept) 1       
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                      2.7708  
    ##                                                burn_debris1  
    ##                                                      2.6124  
    ##                                                burn_debris2  
    ##                                                      3.0408  
    ##                                                burn_debris3  
    ##                                                      0.1719  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     -0.4582  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                      0.1516  
    ##                                     scale(yrs_since_burned)  
    ##                                                      0.7461  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      0.4661  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      0.3476  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      0.5002  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                     -0.1275  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                     -0.2576  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                     -0.7765  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                      2.1124  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                      0.4269  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                     -3.8960  
    ## optimizer (Nelder_Mead) convergence code: 0 (OK) ; 3000 optimizer warnings; 1 lme4 warnings

``` r
#model
burn.debris.mod.list <- get_interaction_plots(response.var = "grazer", dataset = 2009, family = "nb")
```

![](categorical_output_v2_files/figure-gfm/graz-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    3.841      0.217
    ## burn_debris1                                                  -0.249      0.525
    ## burn_debris2                                                   1.438      0.517
    ## burn_debris3                                                   1.389      0.519
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.221      0.146
    ## scale(preceding_yr_dry_duration)                              -0.064      0.181
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.144      0.698
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.118      0.422
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -0.558      0.933
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.220      0.359
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -0.469      0.689
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    17.7   <2e-16
    ## burn_debris1                                                   -0.5    0.636
    ## burn_debris2                                                    2.8    0.005
    ## burn_debris3                                                    2.7    0.007
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -1.5    0.131
    ## scale(preceding_yr_dry_duration)                               -0.4    0.725
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.2    0.836
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.3    0.780
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -0.6    0.550
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.6    0.539
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -0.7    0.496
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ** 
    ## burn_debris3                                                ** 
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/graz-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    3.722      0.239
    ## burn_debris1                                                   0.562      0.332
    ## burn_debris2                                                   1.883      0.371
    ## burn_debris3                                                   1.649      0.359
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.232      0.243
    ## scale(preceding_yr_dry_duration)                              -0.130      0.211
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    0.197      0.270
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.544      0.331
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    0.305      0.286
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.391      0.253
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.092      0.276
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    15.6   <2e-16
    ## burn_debris1                                                    1.7     0.09
    ## burn_debris2                                                    5.1    4e-07
    ## burn_debris3                                                    4.6    4e-06
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -1.0     0.34
    ## scale(preceding_yr_dry_duration)                               -0.6     0.54
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     0.7     0.47
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.6     0.10
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     1.1     0.29
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.5     0.12
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.3     0.74
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                .  
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/graz-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    3.552      0.273
    ## burn_debris1                                                   0.452      0.499
    ## burn_debris2                                                   2.103      0.595
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.409      0.332
    ## scale(preceding_yr_dry_duration)                              -0.165      0.197
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    0.673      0.347
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.308      0.436
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.066      0.253
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.554      0.312
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    13.0   <2e-16
    ## burn_debris1                                                    0.9     0.37
    ## burn_debris2                                                    3.5    4e-04
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -1.2     0.22
    ## scale(preceding_yr_dry_duration)                               -0.8     0.40
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     1.9     0.05
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.7     0.48
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.3     0.79
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.8     0.08
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/graz-5.png)<!-- -->

``` r
get_interaction_model_int(response.var = "grazer", dataset = 2009, family = "nb") # not enough data? 
```

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                            4.041
    ## stream_inter_vs_per1                                                   0.209
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.102
    ## scale(preceding_yr_dry_duration)                                      -0.041
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.277
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.288
    ## stream_inter_vs_per1                                                     0.437
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.358
    ## scale(preceding_yr_dry_duration)                                         0.160
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.361
    ##                                                                     z value
    ## (Intercept)                                                            14.0
    ## stream_inter_vs_per1                                                    0.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.3
    ## scale(preceding_yr_dry_duration)                                       -0.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.8
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.6
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.8
    ## scale(preceding_yr_dry_duration)                                         0.8
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.4
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 684.5 (0.995) |  693.1 (0.907) | 714.7 (0.227)
    ## mod.sample_int  | glmerMod | 695.0 (0.005) |  697.6 (0.093) | 712.3 (0.773)
    ## 
    ## Name            |   RMSE | Sigma | Score_log | Score_spherical | R2 (cond.)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | 58.026 | 1.919 |      -Inf |           0.079 |           
    ## mod.sample_int  | 61.343 | 1.385 |      -Inf |           0.098 |      0.443
    ## 
    ## Name            | R2 (marg.) |   ICC
    ## ------------------------------------
    ## burn.debris.mod |            |      
    ## mod.sample_int  |      0.029 | 0.426

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                             4.30
    ## stream_inter_vs_per1                                                    0.69
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.31
    ## scale(preceding_yr_dry_duration)                                        0.18
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.33
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -0.27
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.25
    ## stream_inter_vs_per1                                                      0.37
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.20
    ## scale(preceding_yr_dry_duration)                                          0.23
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.20
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.26
    ##                                                                     z value
    ## (Intercept)                                                            16.9
    ## stream_inter_vs_per1                                                    1.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.5
    ## scale(preceding_yr_dry_duration)                                        0.8
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.6
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -1.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.06
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.12
    ## scale(preceding_yr_dry_duration)                                        0.43
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.11
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.29
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                .  
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 1284.5 (>.999) | 1288.8 (>.999) | 1322.7 (0.995)
    ## mod.sample_int  | glmerMod | 1308.6 (<.001) | 1310.3 (<.001) | 1333.1 (0.005)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE | Sigma | Score_log | Score_spherical
    ## -------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.700 |      0.388 | 0.510 | 120.811 | 1.812 |      -Inf |           0.061
    ## mod.sample_int  |      0.583 |      0.138 | 0.517 | 141.107 | 1.380 |      -Inf |           0.069

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                             3.85
    ## stream_inter_vs_per1                                                    0.63
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.24
    ## scale(preceding_yr_dry_duration)                                       -0.10
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.31
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.35
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.32
    ## stream_inter_vs_per1                                                      0.49
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.14
    ## scale(preceding_yr_dry_duration)                                          0.17
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.20
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.22
    ##                                                                     z value
    ## (Intercept)                                                            12.1
    ## stream_inter_vs_per1                                                    1.3
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.8
    ## scale(preceding_yr_dry_duration)                                       -0.6
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.5
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.6
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.20
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.08
    ## scale(preceding_yr_dry_duration)                                        0.54
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.13
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.10
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      .  
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 756.3 (0.981) |  761.8 (0.939) | 783.3 (0.643)
    ## mod.sample_int  | glmerMod | 764.2 (0.019) |  767.2 (0.061) | 784.5 (0.357)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.801 |      0.409 | 0.663 | 61.688 | 2.829 |      -Inf |           0.085
    ## mod.sample_int  |      0.795 |      0.120 | 0.767 | 64.459 | 2.728 |      -Inf |           0.085

``` r
#plots
get_main_effect(response.var = "grazer", main_effect = "burn_cat", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/graz-6.png)<!-- -->

``` r
g <- get_model_df(response.var = "grazer", dataset = 2009)
(y <- ggplot(data = g) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = grazer, color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw())
```

![](categorical_output_v2_files/figure-gfm/graz-7.png)<!-- -->

## predator

- many significant interactions in the main model
- year 1: it says there are a bunch of sig interactions, but I dont see
  them
- year 2: for bdf (nothing), for brb/un as Q incr so do predators, and
  less intense if the last year was dry, for bri as Q increases,
  predators decline with about the same intensity
- year 3: un if Q increases then so do predators (says there are prec yr
  dry duration effects, but I don’t see them)
- in all cases intermittency vs perrenial seem to fit the model better,
  but I think this is becasuse we are adding more dfs the model
  ![](categorical_output_v2_files/figure-gfm/pred-1.png)<!-- -->

<!-- -->

    ## [1] "The variance/mean is 75.33"

    ## [1] "full model: burn cat different?"

    ## [1] "negative binomial model chosen"
    ## [1] "full model"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    5.828      0.180
    ## burn_debris1                                                  -0.561      0.181
    ## burn_debris2                                                  -0.289      0.527
    ## burn_debris3                                                   2.069      1.880
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.181      0.181
    ## scale(preceding_yr_dry_duration)                               0.132      0.128
    ## scale(yrs_since_burned)                                       -0.246      0.106
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.306      0.174
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -0.222      0.187
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -0.478      0.210
    ## burn_debris1:scale(preceding_yr_dry_duration)                 -0.159      0.143
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.204      0.151
    ## burn_debris3:scale(preceding_yr_dry_duration)                  0.034      0.214
    ## burn_debris1:scale(yrs_since_burned)                           0.359      0.136
    ## burn_debris2:scale(yrs_since_burned)                           0.412      0.780
    ## burn_debris3:scale(yrs_since_burned)                           5.160      2.844
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    32.3   <2e-16
    ## burn_debris1                                                   -3.1    0.002
    ## burn_debris2                                                   -0.5    0.583
    ## burn_debris3                                                    1.1    0.271
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.0    0.315
    ## scale(preceding_yr_dry_duration)                                1.0    0.301
    ## scale(yrs_since_burned)                                        -2.3    0.020
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.8    0.079
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -1.2    0.237
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -2.3    0.023
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -1.1    0.266
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -1.4    0.177
    ## burn_debris3:scale(preceding_yr_dry_duration)                   0.2    0.873
    ## burn_debris1:scale(yrs_since_burned)                            2.6    0.008
    ## burn_debris2:scale(yrs_since_burned)                            0.5    0.597
    ## burn_debris3:scale(yrs_since_burned)                            1.8    0.070
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ** 
    ## burn_debris2                                                   
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## scale(yrs_since_burned)                                     *  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) *  
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## burn_debris1:scale(yrs_since_burned)                        ** 
    ## burn_debris2:scale(yrs_since_burned)                           
    ## burn_debris3:scale(yrs_since_burned)                        .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: Negative Binomial(4.5973)  ( log )
    ## Formula: 
    ## predator ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ## 1887.0378 1944.6161 -924.5189 1849.0378       134 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 0.1417  
    ##  year   (Intercept) 0.3063  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     5.82822  
    ##                                                burn_debris1  
    ##                                                    -0.56150  
    ##                                                burn_debris2  
    ##                                                    -0.28913  
    ##                                                burn_debris3  
    ##                                                     2.06855  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     0.18131  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                     0.13220  
    ##                                     scale(yrs_since_burned)  
    ##                                                    -0.24580  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.30598  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.22176  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.47776  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                    -0.15863  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                    -0.20446  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                     0.03427  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                     0.35862  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                     0.41248  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                     5.15985

![](categorical_output_v2_files/figure-gfm/pred-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   5.4944     0.1418
    ## burn_debris1                                                 -0.6352     0.2799
    ## burn_debris2                                                 -0.4620     0.2963
    ## burn_debris3                                                 -0.5592     0.4009
    ## scale(avg_daily_discharge_for_water_year_m3_s)               -0.0067     0.1073
    ## scale(preceding_yr_dry_duration)                              0.0653     0.1010
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.7870     0.4238
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  -0.1455     0.2429
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   0.5283     0.5005
    ## burn_debris2:scale(preceding_yr_dry_duration)                 0.1716     0.1951
    ## burn_debris3:scale(preceding_yr_dry_duration)                -0.4953     0.3928
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    38.7   <2e-16
    ## burn_debris1                                                   -2.3     0.02
    ## burn_debris2                                                   -1.6     0.12
    ## burn_debris3                                                   -1.4     0.16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -0.1     0.95
    ## scale(preceding_yr_dry_duration)                                0.6     0.52
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.9     0.06
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -0.6     0.55
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     1.1     0.29
    ## burn_debris2:scale(preceding_yr_dry_duration)                   0.9     0.38
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -1.3     0.21
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                *  
    ## burn_debris2                                                   
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/pred-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    5.605      0.161
    ## burn_debris1                                                  -0.237      0.154
    ## burn_debris2                                                  -0.042      0.169
    ## burn_debris3                                                  -1.049      0.273
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.147      0.146
    ## scale(preceding_yr_dry_duration)                               0.030      0.102
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.275      0.148
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -0.024      0.172
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -0.258      0.166
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.032      0.120
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.334      0.135
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    34.8   <2e-16
    ## burn_debris1                                                   -1.5     0.12
    ## burn_debris2                                                   -0.3     0.80
    ## burn_debris3                                                   -3.8    1e-04
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.0     0.31
    ## scale(preceding_yr_dry_duration)                                0.3     0.77
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.9     0.06
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1     0.89
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.6     0.12
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.3     0.79
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -2.5     0.01
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/pred-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   5.4953     0.1663
    ## burn_debris1                                                 -0.3128     0.2507
    ## burn_debris2                                                 -0.2580     0.3102
    ## scale(avg_daily_discharge_for_water_year_m3_s)                0.1789     0.2110
    ## scale(preceding_yr_dry_duration)                             -0.0043     0.1043
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.3199     0.2152
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  -0.5450     0.2632
    ## burn_debris1:scale(preceding_yr_dry_duration)                -0.1727     0.1438
    ## burn_debris2:scale(preceding_yr_dry_duration)                 0.1022     0.1675
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    33.0   <2e-16
    ## burn_debris1                                                   -1.2     0.21
    ## burn_debris2                                                   -0.8     0.41
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  0.8     0.40
    ## scale(preceding_yr_dry_duration)                                0.0     0.97
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.5     0.14
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -2.1     0.04
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -1.2     0.23
    ## burn_debris2:scale(preceding_yr_dry_duration)                   0.6     0.54
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) *  
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/pred-5.png)<!-- -->

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                           5.2804
    ## stream_inter_vs_per1                                                 -0.0275
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       -0.3104
    ## scale(preceding_yr_dry_duration)                                      0.0014
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   0.2677
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.1861
    ## stream_inter_vs_per1                                                    0.2549
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.2401
    ## scale(preceding_yr_dry_duration)                                        0.0978
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.2547
    ##                                                                     z value
    ## (Intercept)                                                            28.4
    ## stream_inter_vs_per1                                                   -0.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.3
    ## scale(preceding_yr_dry_duration)                                        0.0
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     1.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.2
    ## scale(preceding_yr_dry_duration)                                         1.0
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.3
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 815.6 (0.838) |  824.2 (0.209) | 845.8 (0.008)
    ## mod.sample_int  | glmerMod | 818.9 (0.162) |  821.5 (0.791) | 836.1 (0.992)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.632 |      0.263 | 0.500 | 78.306 | 5.588 |      -Inf |           0.103
    ## mod.sample_int  |      0.437 |      0.053 | 0.406 | 96.765 | 4.008 |      -Inf |           0.110

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                           5.3531
    ## stream_inter_vs_per1                                                  0.0313
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       -0.1623
    ## scale(preceding_yr_dry_duration)                                     -0.0510
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.0033
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 0.0643
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.1197
    ## stream_inter_vs_per1                                                    0.1658
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.1091
    ## scale(preceding_yr_dry_duration)                                        0.1204
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.1135
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.1352
    ##                                                                     z value
    ## (Intercept)                                                            44.7
    ## stream_inter_vs_per1                                                    0.2
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.5
    ## scale(preceding_yr_dry_duration)                                       -0.4
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.5
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.1
    ## scale(preceding_yr_dry_duration)                                         0.7
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      1.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.6
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 1397.0 (0.999) | 1401.3 (0.998) | 1435.2 (0.633)
    ## mod.sample_int  | glmerMod | 1411.8 (<.001) | 1413.5 (0.002) | 1436.3 (0.367)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.681 |      0.265 | 0.566 | 81.993 | 5.756 |      -Inf |           0.079
    ## mod.sample_int  |      0.381 |      0.076 | 0.330 | 94.941 | 4.083 |      -Inf |           0.079

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                          5.28357
    ## stream_inter_vs_per1                                                 0.14021
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      -0.12879
    ## scale(preceding_yr_dry_duration)                                    -0.18432
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) -0.00038
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                0.16328
    ##                                                                     Std. Error
    ## (Intercept)                                                            0.14238
    ## stream_inter_vs_per1                                                   0.19441
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.08855
    ## scale(preceding_yr_dry_duration)                                       0.09988
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.13087
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.12088
    ##                                                                     z value
    ## (Intercept)                                                            37.1
    ## stream_inter_vs_per1                                                    0.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.5
    ## scale(preceding_yr_dry_duration)                                       -1.8
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.4
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.47
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.15
    ## scale(preceding_yr_dry_duration)                                        0.06
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     1.00
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.18
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                    .  
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 881.9 (0.302) |  887.4 (0.112) | 908.9 (0.015)
    ## mod.sample_int  | glmerMod | 880.2 (0.698) |  883.2 (0.888) | 900.5 (0.985)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.718 |      0.170 | 0.660 | 70.106 | 8.208 |      -Inf |           0.096
    ## mod.sample_int  |      0.617 |      0.106 | 0.572 | 75.430 | 6.892 |      -Inf |           0.099

![](categorical_output_v2_files/figure-gfm/pred-6.png)<!-- -->![](categorical_output_v2_files/figure-gfm/pred-7.png)<!-- -->![](categorical_output_v2_files/figure-gfm/pred-8.png)<!-- -->

## shredder

- full model significant, so moved on to interaction plots
- Year 1: again the model is saying that there are differences in drying
  & Q, but they don’t show up on the plot
- Year 2: as Q inreases, shredders decrease in brb
- Year 3: as Q increases, shredders decrease in all burn cats
- again, int model performs better but I wonder about how much that has
  to do with dfs
  ![](categorical_output_v2_files/figure-gfm/shred-1.png)<!-- -->

<!-- -->

    ## [1] "The variance/mean is 192.78"

    ## [1] "full model: burn cat different?"

    ## [1] "negative binomial model chosen"
    ## [1] "full model"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.472      0.525
    ## burn_debris1                                                  -0.773      0.607
    ## burn_debris2                                                  -2.311      1.685
    ## burn_debris3                                                   8.128      5.110
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.182      0.466
    ## scale(preceding_yr_dry_duration)                               0.018      0.398
    ## scale(yrs_since_burned)                                        0.046      0.332
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.034      0.473
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.306      0.527
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -1.475      0.837
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.028      0.429
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.581      0.482
    ## burn_debris3:scale(preceding_yr_dry_duration)                  0.954      0.637
    ## burn_debris1:scale(yrs_since_burned)                          -0.122      0.482
    ## burn_debris2:scale(yrs_since_burned)                          -1.143      2.501
    ## burn_debris3:scale(yrs_since_burned)                          16.503      7.866
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                     8.5   <2e-16
    ## burn_debris1                                                   -1.3     0.20
    ## burn_debris2                                                   -1.4     0.17
    ## burn_debris3                                                    1.6     0.11
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -0.4     0.70
    ## scale(preceding_yr_dry_duration)                                0.0     0.96
    ## scale(yrs_since_burned)                                         0.1     0.89
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1     0.94
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.6     0.56
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.8     0.08
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.1     0.95
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -1.2     0.23
    ## burn_debris3:scale(preceding_yr_dry_duration)                   1.5     0.13
    ## burn_debris1:scale(yrs_since_burned)                           -0.3     0.80
    ## burn_debris2:scale(yrs_since_burned)                           -0.5     0.65
    ## burn_debris3:scale(yrs_since_burned)                            2.1     0.04
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## scale(yrs_since_burned)                                        
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## burn_debris1:scale(yrs_since_burned)                           
    ## burn_debris2:scale(yrs_since_burned)                           
    ## burn_debris3:scale(yrs_since_burned)                        *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: Negative Binomial(0.7606)  ( log )
    ## Formula: 
    ## shredder ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ## 1556.5582 1614.1365 -759.2791 1518.5582       134 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 0.9111  
    ##  year   (Intercept) 0.5726  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     4.47223  
    ##                                                burn_debris1  
    ##                                                    -0.77301  
    ##                                                burn_debris2  
    ##                                                    -2.31075  
    ##                                                burn_debris3  
    ##                                                     8.12825  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.18199  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                     0.01844  
    ##                                     scale(yrs_since_burned)  
    ##                                                     0.04639  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.03443  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     0.30597  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -1.47473  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                     0.02753  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                    -0.58140  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                     0.95353  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                    -0.12164  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                    -1.14320  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                    16.50296

![](categorical_output_v2_files/figure-gfm/shred-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.389      0.274
    ## burn_debris1                                                  -2.689      0.455
    ## burn_debris2                                                  -0.880      0.658
    ## burn_debris3                                                  -3.452      0.601
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -0.114      0.121
    ## scale(preceding_yr_dry_duration)                              -0.071      0.171
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.022      1.039
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -0.127      0.391
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    1.131      1.249
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -1.066      0.381
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -0.344      0.946
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    16.0   <2e-16
    ## burn_debris1                                                   -5.9    3e-09
    ## burn_debris2                                                   -1.3    0.181
    ## burn_debris3                                                   -5.7    9e-09
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -0.9    0.345
    ## scale(preceding_yr_dry_duration)                               -0.4    0.679
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0    0.983
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -0.3    0.745
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     0.9    0.365
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -2.8    0.005
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -0.4    0.717
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ***
    ## burn_debris2                                                   
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(preceding_yr_dry_duration)               ** 
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/shred-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                  4.6e+00    3.1e-01
    ## burn_debris1                                                -1.4e-03    4.2e-01
    ## burn_debris2                                                -6.7e+01    3.1e+02
    ## burn_debris3                                                -2.0e+00    4.8e-01
    ## scale(avg_daily_discharge_for_water_year_m3_s)              -1.0e-01    3.2e-01
    ## scale(preceding_yr_dry_duration)                            -1.5e-01    3.4e-01
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) -5.0e-01    3.9e-01
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) -5.4e-01    5.1e-01
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) -1.1e+00    5.5e-01
    ## burn_debris1:scale(preceding_yr_dry_duration)               -1.8e-01    3.9e-01
    ## burn_debris2:scale(preceding_yr_dry_duration)               -1.9e+02    9.0e+02
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    15.0   <2e-16
    ## burn_debris1                                                    0.0     1.00
    ## burn_debris2                                                   -0.2     0.83
    ## burn_debris3                                                   -4.1    5e-05
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -0.3     0.75
    ## scale(preceding_yr_dry_duration)                               -0.5     0.65
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.3     0.20
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -1.0     0.29
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.9     0.05
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -0.5     0.64
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.2     0.83
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/shred-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   4.4041     0.3641
    ## burn_debris1                                                 -1.1647     0.6947
    ## burn_debris2                                                 -2.8100     0.8799
    ## scale(avg_daily_discharge_for_water_year_m3_s)               -0.2452     0.3285
    ## scale(preceding_yr_dry_duration)                              0.0085     0.2310
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   0.0898     0.3527
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   0.3248     0.4639
    ## burn_debris1:scale(preceding_yr_dry_duration)                 0.2942     0.3043
    ## burn_debris2:scale(preceding_yr_dry_duration)                -0.0919     0.3298
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    12.1   <2e-16
    ## burn_debris1                                                   -1.7    0.094
    ## burn_debris2                                                   -3.2    0.001
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 -0.7    0.455
    ## scale(preceding_yr_dry_duration)                                0.0    0.971
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     0.3    0.799
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.7    0.484
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.0    0.334
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.3    0.780
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                .  
    ## burn_debris2                                                ** 
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/shred-5.png)<!-- -->

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                          4.08113
    ## stream_inter_vs_per1                                                 0.19843
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       0.00064
    ## scale(preceding_yr_dry_duration)                                    -0.40619
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) -0.26542
    ##                                                                     Std. Error
    ## (Intercept)                                                            0.42421
    ## stream_inter_vs_per1                                                   0.59336
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.38271
    ## scale(preceding_yr_dry_duration)                                       0.19386
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.42128
    ##                                                                     z value
    ## (Intercept)                                                             9.6
    ## stream_inter_vs_per1                                                    0.3
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0
    ## scale(preceding_yr_dry_duration)                                       -2.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.6
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.74
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.00
    ## scale(preceding_yr_dry_duration)                                        0.04
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.53
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                    *  
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 686.6 (>.999) |  695.1 (>.999) | 716.8 (>.999)
    ## mod.sample_int  | glmerMod | 729.0 (<.001) |  731.6 (<.001) | 746.3 (<.001)
    ## 
    ## Name            |   RMSE | Sigma | Score_log | Score_spherical
    ## --------------------------------------------------------------
    ## burn.debris.mod | 84.002 | 2.323 |      -Inf |           0.023
    ## mod.sample_int  | 99.629 | 0.798 |      -Inf |           0.079

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                             3.93
    ## stream_inter_vs_per1                                                   -0.22
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.18
    ## scale(preceding_yr_dry_duration)                                       -0.53
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.68
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.34
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.36
    ## stream_inter_vs_per1                                                      0.47
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.35
    ## scale(preceding_yr_dry_duration)                                          0.38
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.36
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.42
    ##                                                                     z value
    ## (Intercept)                                                            10.9
    ## stream_inter_vs_per1                                                   -0.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -3.4
    ## scale(preceding_yr_dry_duration)                                       -1.4
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     1.9
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.8
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.64
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         7e-04
    ## scale(preceding_yr_dry_duration)                                        0.16
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.06
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.42
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      ***
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 1199.1 (>.999) | 1203.4 (>.999) | 1237.3 (>.999)
    ## mod.sample_int  | glmerMod | 1228.8 (<.001) | 1230.6 (<.001) | 1253.4 (<.001)
    ## 
    ## Name            |    RMSE | Sigma | Score_log | Score_spherical | R2 (cond.)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | 101.042 | 0.705 |      -Inf |           0.015 |           
    ## mod.sample_int  |  97.770 | 0.597 |      -Inf |           0.025 |      0.614
    ## 
    ## Name            | R2 (marg.) |   ICC
    ## ------------------------------------
    ## burn.debris.mod |            |      
    ## mod.sample_int  |      0.321 | 0.432

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                             4.18
    ## stream_inter_vs_per1                                                   -1.01
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -0.18
    ## scale(preceding_yr_dry_duration)                                        0.23
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.01
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -0.24
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.42
    ## stream_inter_vs_per1                                                      0.69
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.15
    ## scale(preceding_yr_dry_duration)                                          0.20
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.25
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.25
    ##                                                                     z value
    ## (Intercept)                                                            10.0
    ## stream_inter_vs_per1                                                   -1.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.2
    ## scale(preceding_yr_dry_duration)                                        1.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -1.0
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.2
    ## scale(preceding_yr_dry_duration)                                         0.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      1.0
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.3
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 776.1 (0.883) |  781.6 (0.687) | 803.1 (0.206)
    ## mod.sample_int  | glmerMod | 780.2 (0.117) |  783.2 (0.313) | 800.4 (0.794)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.852 |      0.387 | 0.759 | 77.237 | 2.124 |      -Inf |           0.040
    ## mod.sample_int  |      0.838 |      0.102 | 0.820 | 77.828 | 2.024 |      -Inf |           0.048

![](categorical_output_v2_files/figure-gfm/shred-6.png)<!-- -->![](categorical_output_v2_files/figure-gfm/shred-7.png)<!-- -->![](categorical_output_v2_files/figure-gfm/shred-8.png)<!-- -->

## collector_gatherer

- full model significant
- Year 1: very significant, but hard to tell from plot
- Year 2: Q increases collector gatherers & is more extreme when it is
  dry before
- Year 3: Q increaes col gath & is more extreme when it is dry before
- model with per vs int streams did not perform better, despite having
  differences between them  
  ![](categorical_output_v2_files/figure-gfm/collgat-1.png)<!-- -->

<!-- -->

    ## [1] "The variance/mean is 4925.74"

    ## [1] "full model: burn cat different?"

    ## [1] "negative binomial model chosen"
    ## [1] "full model"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.634      0.383
    ## burn_debris1                                                  -0.035      0.451
    ## burn_debris2                                                  -1.942      1.234
    ## burn_debris3                                                  -3.476      3.651
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 1.045      0.374
    ## scale(preceding_yr_dry_duration)                              -0.237      0.259
    ## scale(yrs_since_burned)                                       -0.142      0.240
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.277      0.398
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -0.235      0.440
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -0.472      0.490
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.416      0.294
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.829      0.304
    ## burn_debris3:scale(preceding_yr_dry_duration)                  0.288      0.418
    ## burn_debris1:scale(yrs_since_burned)                          -0.383      0.356
    ## burn_debris2:scale(yrs_since_burned)                          -5.626      1.772
    ## burn_debris3:scale(yrs_since_burned)                          -8.824      5.611
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    12.1   <2e-16
    ## burn_debris1                                                   -0.1    0.939
    ## burn_debris2                                                   -1.6    0.116
    ## burn_debris3                                                   -1.0    0.341
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  2.8    0.005
    ## scale(preceding_yr_dry_duration)                               -0.9    0.361
    ## scale(yrs_since_burned)                                        -0.6    0.553
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.7    0.486
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -0.5    0.592
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.0    0.335
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.4    0.158
    ## burn_debris2:scale(preceding_yr_dry_duration)                   2.7    0.006
    ## burn_debris3:scale(preceding_yr_dry_duration)                   0.7    0.491
    ## burn_debris1:scale(yrs_since_burned)                           -1.1    0.282
    ## burn_debris2:scale(yrs_since_burned)                           -3.2    0.002
    ## burn_debris3:scale(yrs_since_burned)                           -1.6    0.116
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## burn_debris3                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ** 
    ## scale(preceding_yr_dry_duration)                               
    ## scale(yrs_since_burned)                                        
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               ** 
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## burn_debris1:scale(yrs_since_burned)                           
    ## burn_debris2:scale(yrs_since_burned)                        ** 
    ## burn_debris3:scale(yrs_since_burned)                           
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: Negative Binomial(1.1722)  ( log )
    ## Formula: 
    ## collector_gatherer ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ## 1961.4369 2019.0153 -961.7185 1923.4369       134 
    ## Random effects:
    ##  Groups Name        Std.Dev. 
    ##  code   (Intercept) 6.515e-01
    ##  year   (Intercept) 7.625e-06
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     4.63377  
    ##                                                burn_debris1  
    ##                                                    -0.03476  
    ##                                                burn_debris2  
    ##                                                    -1.94246  
    ##                                                burn_debris3  
    ##                                                    -3.47592  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     1.04526  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                    -0.23679  
    ##                                     scale(yrs_since_burned)  
    ##                                                    -0.14241  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.27739  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.23547  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.47196  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                     0.41554  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                     0.82870  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                     0.28804  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                    -0.38325  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                    -5.62580  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                    -8.82428  
    ## optimizer (Nelder_Mead) convergence code: 0 (OK) ; 0 optimizer warnings; 1 lme4 warnings

![](categorical_output_v2_files/figure-gfm/collgat-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.459      0.256
    ## burn_debris1                                                   0.659      0.460
    ## burn_debris2                                                   2.161      0.553
    ## burn_debris3                                                   3.528      0.572
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.577      0.159
    ## scale(preceding_yr_dry_duration)                              -0.143      0.189
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.731      0.848
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.028      0.451
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    1.836      0.906
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.657      0.361
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -1.156      0.686
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    17.4   <2e-16
    ## burn_debris1                                                    1.4     0.15
    ## burn_debris2                                                    3.9    9e-05
    ## burn_debris3                                                    6.2    7e-10
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  3.6    3e-04
    ## scale(preceding_yr_dry_duration)                               -0.8     0.45
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.9     0.39
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.1     0.95
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     2.0     0.04
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.8     0.07
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -1.7     0.09
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) *  
    ## burn_debris2:scale(preceding_yr_dry_duration)               .  
    ## burn_debris3:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/collgat-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   4.5314     0.2467
    ## burn_debris1                                                  0.0025     0.3534
    ## burn_debris2                                                  1.4765     0.4006
    ## burn_debris3                                                  2.2386     0.4617
    ## scale(avg_daily_discharge_for_water_year_m3_s)                0.8565     0.3047
    ## scale(preceding_yr_dry_duration)                             -0.2958     0.2240
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.1620     0.3330
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   0.0463     0.4765
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  -0.6272     0.3589
    ## burn_debris1:scale(preceding_yr_dry_duration)                 0.5100     0.2724
    ## burn_debris2:scale(preceding_yr_dry_duration)                 0.4699     0.3148
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    18.4   <2e-16
    ## burn_debris1                                                    0.0    0.994
    ## burn_debris2                                                    3.7    2e-04
    ## burn_debris3                                                    4.8    1e-06
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  2.8    0.005
    ## scale(preceding_yr_dry_duration)                               -1.3    0.187
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.5    0.627
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.1    0.923
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.7    0.081
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.9    0.061
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.5    0.136
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ** 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris1:scale(preceding_yr_dry_duration)               .  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/collgat-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                     4.78       0.25
    ## burn_debris1                                                   -1.11       0.48
    ## burn_debris2                                                   -1.41       0.60
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.20       0.37
    ## scale(preceding_yr_dry_duration)                               -0.24       0.24
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.27       0.43
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -0.53       0.50
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.47       0.31
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.01       0.34
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    19.2   <2e-16
    ## burn_debris1                                                   -2.3    0.021
    ## burn_debris2                                                   -2.4    0.018
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  3.2    0.001
    ## scale(preceding_yr_dry_duration)                               -1.0    0.322
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.6    0.523
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -1.1    0.285
    ## burn_debris1:scale(preceding_yr_dry_duration)                   1.5    0.127
    ## burn_debris2:scale(preceding_yr_dry_duration)                   3.0    0.003
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                *  
    ## burn_debris2                                                *  
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ** 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/collgat-5.png)<!-- -->

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                             5.71
    ## stream_inter_vs_per1                                                   -0.82
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.36
    ## scale(preceding_yr_dry_duration)                                        0.74
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.69
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.36
    ## stream_inter_vs_per1                                                      0.44
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.52
    ## scale(preceding_yr_dry_duration)                                          0.22
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.51
    ##                                                                     z value
    ## (Intercept)                                                            15.9
    ## stream_inter_vs_per1                                                   -1.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.6
    ## scale(preceding_yr_dry_duration)                                        3.4
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.4
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                   0.064
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.008
    ## scale(preceding_yr_dry_duration)                                       8e-04
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.174
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                .  
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      ** 
    ## scale(preceding_yr_dry_duration)                                    ***
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 818.6 (>.999) |  827.2 (>.999) | 848.8 (0.999)
    ## mod.sample_int  | glmerMod | 846.1 (<.001) |  848.7 (<.001) | 863.3 (<.001)
    ## 
    ## Name            |     RMSE | Sigma | Score_log | Score_spherical | R2 (cond.)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod |  536.700 | 1.762 |      -Inf |           0.067 |           
    ## mod.sample_int  | 1422.048 | 0.965 |      -Inf |           0.088 |      0.721
    ## 
    ## Name            | R2 (marg.) |   ICC
    ## ------------------------------------
    ## burn.debris.mod |            |      
    ## mod.sample_int  |      0.501 | 0.439

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                             4.90
    ## stream_inter_vs_per1                                                    0.52
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.76
    ## scale(preceding_yr_dry_duration)                                       -0.19
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.23
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.28
    ##                                                                     Std. Error
    ## (Intercept)                                                               0.28
    ## stream_inter_vs_per1                                                      0.31
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            0.32
    ## scale(preceding_yr_dry_duration)                                          0.24
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       0.28
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     0.26
    ##                                                                     z value
    ## (Intercept)                                                            17.6
    ## stream_inter_vs_per1                                                    1.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.4
    ## scale(preceding_yr_dry_duration)                                       -0.8
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.8
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                    0.10
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.02
    ## scale(preceding_yr_dry_duration)                                        0.42
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.40
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.29
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                .  
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      *  
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 1417.4 (>.999) | 1421.7 (>.999) | 1455.6 (0.997)
    ## mod.sample_int  | glmerMod | 1442.4 (<.001) | 1444.1 (<.001) | 1466.9 (0.003)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE | Sigma | Score_log | Score_spherical
    ## -------------------------------------------------------------------------------------------------
    ## burn.debris.mod |      0.732 |      0.582 | 0.359 | 438.601 | 1.274 |      -Inf |           0.062
    ## mod.sample_int  |      0.636 |      0.274 | 0.499 | 535.368 | 1.065 |      -Inf |           0.065

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                            4.560
    ## stream_inter_vs_per1                                                  -0.299
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         1.006
    ## scale(preceding_yr_dry_duration)                                       0.067
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.313
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.328
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.261
    ## stream_inter_vs_per1                                                     0.441
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.232
    ## scale(preceding_yr_dry_duration)                                         0.206
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.339
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.278
    ##                                                                     z value
    ## (Intercept)                                                            17.5
    ## stream_inter_vs_per1                                                   -0.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          4.3
    ## scale(preceding_yr_dry_duration)                                        0.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.9
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   1.2
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         1e-05
    ## scale(preceding_yr_dry_duration)                                         0.7
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.4
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.2
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      ***
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 812.5 (0.969) |  818.0 (0.900) | 839.5 (0.515)
    ## mod.sample_int  | glmerMod | 819.4 (0.031) |  822.4 (0.100) | 839.6 (0.485)
    ## 
    ## Name            |    RMSE | Sigma | Score_log | Score_spherical
    ## ---------------------------------------------------------------
    ## burn.debris.mod | 567.317 | 1.435 |      -Inf |           0.086
    ## mod.sample_int  | 842.685 | 1.284 |      -Inf |           0.089

![](categorical_output_v2_files/figure-gfm/collgat-6.png)<!-- -->![](categorical_output_v2_files/figure-gfm/collgat-7.png)<!-- -->![](categorical_output_v2_files/figure-gfm/collgat-8.png)<!-- -->

## evenness

- some interactions in full model
- Year 1: no interactions
- Year 2: no interactions
- Year 3: no interactions
- when you take years out of it, Q matters and burn debris sig.
- per vs int technically performs better

``` r
rm(burn.debris.mod.list)
model_params(response.var = "pielous_j", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](categorical_output_v2_files/figure-gfm/even-1.png)<!-- -->

    ## [1] "The variance/mean is 0.03"

``` r
#model
get_full_model(response.var = "pielous_j", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                           6.9e-01    3.4e-02    20.2
    ## burn_debris1                         -7.0e-02    3.8e-02    -1.8
    ## burn_debris2                          1.3e-01    1.2e-01     1.1
    ## burn_debris3                          4.3e-01    4.4e-01     1.0
    ## scale(discharge.log)                 -4.5e-06    3.4e-02     0.0
    ## scale(drying.logit)                   2.2e-02    2.9e-02     0.8
    ## scale(yrs_since_burned)              -2.7e-02    2.2e-02    -1.2
    ## burn_debris1:scale(discharge.log)    -3.4e-02    3.6e-02    -1.0
    ## burn_debris2:scale(discharge.log)    -6.5e-03    4.1e-02    -0.2
    ## burn_debris3:scale(discharge.log)    -6.1e-02    4.5e-02    -1.4
    ## burn_debris1:scale(drying.logit)     -1.1e-02    3.3e-02    -0.3
    ## burn_debris2:scale(drying.logit)     -9.4e-02    3.5e-02    -2.7
    ## burn_debris3:scale(drying.logit)     -6.4e-02    5.0e-02    -1.3
    ## burn_debris1:scale(yrs_since_burned)  3.3e-02    3.0e-02     1.1
    ## burn_debris2:scale(yrs_since_burned)  4.8e-01    1.7e-01     2.7
    ## burn_debris3:scale(yrs_since_burned)  9.4e-01    6.7e-01     1.4
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 1.557936e-42 ****
    ## 2                          burn_debris1 6.726304e-02     
    ## 3                          burn_debris2 2.686968e-01     
    ## 4                          burn_debris3 3.404764e-01     
    ## 5                  scale(discharge.log) 9.998946e-01     
    ## 6                   scale(drying.logit) 4.522907e-01     
    ## 7               scale(yrs_since_burned) 2.300167e-01     
    ## 8     burn_debris1:scale(discharge.log) 3.434909e-01     
    ## 9     burn_debris2:scale(discharge.log) 8.747641e-01     
    ## 10    burn_debris3:scale(discharge.log) 1.743116e-01     
    ## 11     burn_debris1:scale(drying.logit) 7.339540e-01     
    ## 12     burn_debris2:scale(drying.logit) 8.418696e-03   **
    ## 13     burn_debris3:scale(drying.logit) 1.996404e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 2.604514e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 6.944071e-03   **
    ## 16 burn_debris3:scale(yrs_since_burned) 1.649954e-01

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: pielous_j ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: -155.1265
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.03471 
    ##  year     (Intercept) 0.03165 
    ##  Residual             0.11086 
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                            6.899e-01                            -7.041e-02  
    ##                         burn_debris2                          burn_debris3  
    ##                            1.279e-01                             4.256e-01  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                           -4.513e-06                             2.192e-02  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                           -2.676e-02                            -3.420e-02  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                           -6.452e-03                            -6.149e-02  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                           -1.110e-02                            -9.406e-02  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                           -6.396e-02                             3.346e-02  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                            4.785e-01                             9.394e-01

``` r
get_interaction_plots(response.var = "pielous_j", dataset = 2009, family = "gaussian")
```

![](categorical_output_v2_files/figure-gfm/even-2.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "model summary for time since burned category 1"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 2.947054e-29 ****
    ## 2                       burn_debris1 7.485341e-01     
    ## 3                       burn_debris2 1.560985e-02    *
    ## 4                       burn_debris3 3.611050e-03   **
    ## 5               scale(discharge.log) 9.786085e-01     
    ## 6                scale(drying.logit) 6.037371e-01     
    ## 7  burn_debris1:scale(discharge.log) 4.918585e-01     
    ## 8  burn_debris2:scale(discharge.log) 3.821900e-01     
    ## 9  burn_debris3:scale(discharge.log) 8.257126e-03   **
    ## 10  burn_debris2:scale(drying.logit) 1.130429e-01     
    ## 11  burn_debris3:scale(drying.logit) 1.999463e-01

![](categorical_output_v2_files/figure-gfm/even-3.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "model summary for time since burned category 2"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 1.736479e-49 ****
    ## 2                       burn_debris1 3.325414e-01     
    ## 3                       burn_debris2 2.088613e-02    *
    ## 4                       burn_debris3 1.019993e-02    *
    ## 5               scale(discharge.log) 6.037151e-01     
    ## 6                scale(drying.logit) 6.085636e-01     
    ## 7  burn_debris1:scale(discharge.log) 4.342245e-01     
    ## 8  burn_debris2:scale(discharge.log) 3.350602e-01     
    ## 9  burn_debris3:scale(discharge.log) 9.459431e-01     
    ## 10  burn_debris1:scale(drying.logit) 7.938959e-01     
    ## 11  burn_debris2:scale(drying.logit) 5.041055e-02

![](categorical_output_v2_files/figure-gfm/even-4.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "model summary for time since burned category 3"
    ##                           Parameter            p  sig
    ## 1                       (Intercept) 3.361463e-35 ****
    ## 2                      burn_debris1 1.232068e-01     
    ## 3                      burn_debris2 2.785355e-01     
    ## 4              scale(discharge.log) 9.093593e-01     
    ## 5               scale(drying.logit) 5.837361e-01     
    ## 6 burn_debris1:scale(discharge.log) 5.545686e-01     
    ## 7 burn_debris2:scale(discharge.log) 4.645612e-01     
    ## 8  burn_debris1:scale(drying.logit) 5.168095e-01     
    ## 9  burn_debris2:scale(drying.logit) 2.350225e-01

![](categorical_output_v2_files/figure-gfm/even-5.png)<!-- -->

    ## $cat.mod.1
    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: pielous_j ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + (1 | code) + (1 | year)
    ##    Data: cat_df
    ## REML criterion at convergence: -48.7445
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.04453 
    ##  year     (Intercept) 0.05317 
    ##  Residual             0.10794 
    ## Number of obs: 64, groups:  code, 18; year, 12
    ## Fixed Effects:
    ##                       (Intercept)                       burn_debris1  
    ##                         0.6552444                         -0.0198579  
    ##                      burn_debris2                       burn_debris3  
    ##                        -0.1567907                         -0.2491069  
    ##              scale(discharge.log)                scale(drying.logit)  
    ##                         0.0005847                          0.0121249  
    ## burn_debris1:scale(discharge.log)  burn_debris2:scale(discharge.log)  
    ##                         0.0656530                         -0.0509169  
    ## burn_debris3:scale(discharge.log)   burn_debris2:scale(drying.logit)  
    ##                        -0.2446216                         -0.0746582  
    ##  burn_debris3:scale(drying.logit)  
    ##                         0.0920446  
    ## fit warnings:
    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
    ## 
    ## $cat.mod.2
    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: pielous_j ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + (1 | code) + (1 | year)
    ##    Data: cat_df
    ## REML criterion at convergence: -128.894
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.04387 
    ##  year     (Intercept) 0.03010 
    ##  Residual             0.09921 
    ## Number of obs: 113, groups:  code, 22; year, 13
    ## Fixed Effects:
    ##                       (Intercept)                       burn_debris1  
    ##                          0.657981                          -0.031068  
    ##                      burn_debris2                       burn_debris3  
    ##                         -0.085303                          -0.110405  
    ##              scale(discharge.log)                scale(drying.logit)  
    ##                         -0.013890                           0.011606  
    ## burn_debris1:scale(discharge.log)  burn_debris2:scale(discharge.log)  
    ##                         -0.023670                          -0.036774  
    ## burn_debris3:scale(discharge.log)   burn_debris1:scale(drying.logit)  
    ##                         -0.002241                           0.007073  
    ##  burn_debris2:scale(drying.logit)  
    ##                         -0.060446  
    ## fit warnings:
    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
    ## 
    ## $cat.mod.3
    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: pielous_j ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + (1 | code) + (1 | year)
    ##    Data: cat_df
    ## REML criterion at convergence: -81.6197
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.03414 
    ##  year     (Intercept) 0.03773 
    ##  Residual             0.09154 
    ## Number of obs: 70, groups:  code, 19; year, 13
    ## Fixed Effects:
    ##                       (Intercept)                       burn_debris1  
    ##                          0.660334                          -0.063681  
    ##                      burn_debris2               scale(discharge.log)  
    ##                         -0.062528                          -0.003908  
    ##               scale(drying.logit)  burn_debris1:scale(discharge.log)  
    ##                          0.012720                          -0.022378  
    ## burn_debris2:scale(discharge.log)   burn_debris1:scale(drying.logit)  
    ##                          0.036741                          -0.020642  
    ##  burn_debris2:scale(drying.logit)  
    ##                         -0.048345

``` r
burn.debris.mod.list <- get_model_noInteraction(response.var = "pielous_j", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)             0.650      0.023    28.3
    ## burn_debris1           -0.030      0.037    -0.8
    ## burn_debris2           -0.110      0.042    -2.6
    ## burn_debris3           -0.124      0.052    -2.4
    ## scale(discharge.log)   -0.032      0.013    -2.4
    ## scale(drying.logit)    -0.011      0.011    -1.0
    ## year_cat_numeric1      -0.072      0.041    -1.8
    ## year_cat_numeric2       0.014      0.031     0.5
    ##              Parameter            p  sig
    ## 1          (Intercept) 3.371485e-60 ****
    ## 2         burn_debris1 4.206492e-01     
    ## 3         burn_debris2 9.716399e-03   **
    ## 4         burn_debris3 1.764953e-02    *
    ## 5 scale(discharge.log) 1.620555e-02    *
    ## 6  scale(drying.logit) 3.039460e-01     
    ## 7    year_cat_numeric1 8.098504e-02     
    ## 8    year_cat_numeric2 6.483011e-01

``` r
get_model_noInteraction_int(response.var = "pielous_j", dataset = 2009, family = "gaussian", mod.print = T) #now year cat numeric is signifcant, but not per. vs. int
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)             0.627      0.022    28.1
    ## stream_inter_vs_per1    0.018      0.027     0.7
    ## scale(discharge.log)   -0.039      0.013    -2.9
    ## scale(drying.logit)    -0.017      0.011    -1.5
    ## year_cat_numeric1      -0.137      0.034    -4.0
    ## year_cat_numeric2      -0.035      0.022    -1.6
    ##              Parameter            p  sig
    ## 1          (Intercept) 2.086229e-60 ****
    ## 2 stream_inter_vs_per1 5.034815e-01     
    ## 3 scale(discharge.log) 4.088880e-03   **
    ## 4  scale(drying.logit) 1.328326e-01     
    ## 5    year_cat_numeric1 1.019991e-04  ***
    ## 6    year_cat_numeric2 1.126968e-01     
    ## [1] "AIC comparison for non-interaction model:"
    ## # Comparison of Model Performance Indices
    ## 
    ## Name                 |   Model |  AIC (weights) | AICc (weights)
    ## ----------------------------------------------------------------
    ## burn.debris.mod.list | lmerMod | -197.7 (0.965) | -195.8 (0.953)
    ## mod.full_int         | lmerMod | -191.1 (0.035) | -189.8 (0.047)
    ## 
    ## Name                 |  BIC (weights) | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## ---------------------------------------------------------------------------------------
    ## burn.debris.mod.list | -164.4 (0.572) |      0.382 |      0.256 | 0.170 | 0.105 | 0.113
    ## mod.full_int         | -163.8 (0.428) |      0.312 |      0.177 | 0.163 | 0.109 | 0.117

``` r
#plot
get_main_effect(response.var = "pielous_j", dataset = 2009, main_effect = "burn_cat")
```

    ## Joining with `by = join_by(burn_cat)`

![](categorical_output_v2_files/figure-gfm/even-6.png)<!-- -->

``` r
get_main_effect(response.var = "pielous_j", dataset = 2009, main_effect = "stream_inter_vs_per")
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

![](categorical_output_v2_files/figure-gfm/even-7.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "pielous_j", dataset = 2009) %>% filter(year_cat_numeric == 1|burn_cat == "un")) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = pielous_j, color = preceding_yr_dry_duration)) + 
  facet_grid(~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/even-8.png)<!-- -->

# Abiotic Factors

Avg % canopy cover Avg max depth Avg sed. depth Temperature (oC) DO %
Specific conductance Flow Leaf CPOM wet wt

## sediment

only burn debris3 has interaction with drying –\> look at interaction
model in year cat, seems to be more in 1st year cat than last two, but
the \#s may have cut off in year cat 1: burn debris bri \> brb \> un/bdf
& in bri, q increase sed depth; in bdf, drying decreases sed depth year
cat 2: nothing sig year cat 3: nothing sig

The int vs per stream model was better in all cases

``` r
rm(burn.debris.mod.list)
model_params(response.var = "avg_sed_depth", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_bin()`).

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_density()`).

![](categorical_output_v2_files/figure-gfm/sediment-1.png)<!-- -->

    ## [1] "The variance/mean is 0.04"

``` r
#model 
get_full_model(response.var = "avg_sed_depth", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                            0.0611     0.0153     4.0
    ## burn_debris1                           0.0172     0.0154     1.1
    ## burn_debris2                          -0.0610     0.0448    -1.4
    ## burn_debris3                          -0.1632     0.1587    -1.0
    ## scale(discharge.log)                  -0.0086     0.0131    -0.7
    ## scale(drying.logit)                   -0.0191     0.0103    -1.9
    ## scale(yrs_since_burned)               -0.0079     0.0088    -0.9
    ## burn_debris1:scale(discharge.log)      0.0096     0.0129     0.7
    ## burn_debris2:scale(discharge.log)      0.0251     0.0143     1.8
    ## burn_debris3:scale(discharge.log)      0.0195     0.0162     1.2
    ## burn_debris1:scale(drying.logit)       0.0080     0.0115     0.7
    ## burn_debris2:scale(drying.logit)       0.0087     0.0122     0.7
    ## burn_debris3:scale(drying.logit)       0.0397     0.0169     2.3
    ## burn_debris1:scale(yrs_since_burned)  -0.0061     0.0122    -0.5
    ## burn_debris2:scale(yrs_since_burned)  -0.1176     0.0650    -1.8
    ## burn_debris3:scale(yrs_since_burned)  -0.2176     0.2401    -0.9
    ##                               Parameter            p sig
    ## 1                           (Intercept) 0.0001093091 ***
    ## 2                          burn_debris1 0.2671322259    
    ## 3                          burn_debris2 0.1757495643    
    ## 4                          burn_debris3 0.3057098650    
    ## 5                  scale(discharge.log) 0.5137012574    
    ## 6                   scale(drying.logit) 0.0648233477    
    ## 7               scale(yrs_since_burned) 0.3734309245    
    ## 8     burn_debris1:scale(discharge.log) 0.4570092309    
    ## 9     burn_debris2:scale(discharge.log) 0.0816532086    
    ## 10    burn_debris3:scale(discharge.log) 0.2333644794    
    ## 11     burn_debris1:scale(drying.logit) 0.4852802685    
    ## 12     burn_debris2:scale(drying.logit) 0.4741316591    
    ## 13     burn_debris3:scale(drying.logit) 0.0207775880   *
    ## 14 burn_debris1:scale(yrs_since_burned) 0.6166857402    
    ## 15 burn_debris2:scale(yrs_since_burned) 0.0729988301    
    ## 16 burn_debris3:scale(yrs_since_burned) 0.3665675612

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: avg_sed_depth ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: -413.4069
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.02030 
    ##  year     (Intercept) 0.02613 
    ##  Residual             0.03684 
    ## Number of obs: 147, groups:  code, 23; year, 12
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                             0.061105                              0.017186  
    ##                         burn_debris2                          burn_debris3  
    ##                            -0.061017                             -0.163210  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                            -0.008610                             -0.019103  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                            -0.007894                              0.009597  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                             0.025061                              0.019452  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                             0.008048                              0.008727  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                             0.039662                             -0.006137  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                            -0.117586                             -0.217570

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "avg_sed_depth", dataset = 2009, family = "gaussian")
```

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

    ## Warning: Removed 3 rows containing missing values or values outside the scale range
    ## (`geom_text()`).

![](categorical_output_v2_files/figure-gfm/sediment-2.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
    ## boundary (singular) fit: see help('isSingular')

    ## [1] "model summary for time since burned category 1"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 1.642069e-04  ***
    ## 2                       burn_debris1 7.030462e-07 ****
    ## 3                       burn_debris2 2.614365e-02    *
    ## 4                       burn_debris3 9.486738e-02     
    ## 5               scale(discharge.log) 2.269521e-01     
    ## 6                scale(drying.logit) 2.861130e-01     
    ## 7  burn_debris1:scale(discharge.log) 2.873259e-02    *
    ## 8  burn_debris2:scale(discharge.log) 2.785432e-01     
    ## 9  burn_debris3:scale(discharge.log) 1.276849e-01     
    ## 10  burn_debris2:scale(drying.logit) 2.050760e-01     
    ## 11  burn_debris3:scale(drying.logit) 1.051047e-02    *

    ## Warning: Can't compute random effect variances. Some variance components equal
    ##   zero. Your model may suffer from singularity (see `?lme4::isSingular`
    ##   and `?performance::check_singularity`).
    ##   Decrease the `tolerance` level to force the calculation of random effect
    ##   variances, or impose priors on your random effects parameters (using
    ##   packages like `brms` or `glmmTMB`).

    ## Warning: Can't compute random effect variances. Some variance components equal
    ##   zero. Your model may suffer from singularity (see `?lme4::isSingular`
    ##   and `?performance::check_singularity`).
    ##   Decrease the `tolerance` level to force the calculation of random effect
    ##   variances, or impose priors on your random effects parameters (using
    ##   packages like `brms` or `glmmTMB`).

![](categorical_output_v2_files/figure-gfm/sediment-3.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "model summary for time since burned category 2"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 2.030990e-07 ****
    ## 2                       burn_debris1 2.170843e-01     
    ## 3                       burn_debris2 3.147744e-01     
    ## 4                       burn_debris3 1.660335e-01     
    ## 5               scale(discharge.log) 5.604239e-01     
    ## 6                scale(drying.logit) 7.798011e-02     
    ## 7  burn_debris1:scale(discharge.log) 9.274096e-01     
    ## 8  burn_debris2:scale(discharge.log) 3.140985e-01     
    ## 9  burn_debris3:scale(discharge.log) 5.509270e-01     
    ## 10  burn_debris1:scale(drying.logit) 7.088964e-01     
    ## 11  burn_debris2:scale(drying.logit) 7.216922e-01

![](categorical_output_v2_files/figure-gfm/sediment-4.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "model summary for time since burned category 3"
    ##                           Parameter            p sig
    ## 1                       (Intercept) 0.0002456913 ***
    ## 2                      burn_debris1 0.0784003941    
    ## 3                      burn_debris2 0.7536608792    
    ## 4              scale(discharge.log) 0.8218654644    
    ## 5               scale(drying.logit) 0.2842553032    
    ## 6 burn_debris1:scale(discharge.log) 0.7518223240    
    ## 7 burn_debris2:scale(discharge.log) 0.4174244333    
    ## 8  burn_debris1:scale(drying.logit) 0.7811345139    
    ## 9  burn_debris2:scale(drying.logit) 0.8842584767

![](categorical_output_v2_files/figure-gfm/sediment-5.png)<!-- -->

``` r
#get_model_noInteraction(response.var = "avg_sed_depth", dataset = 2009, family = "gaussian")
get_interaction_model_int(response.var = "avg_sed_depth", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                           0.1050
    ## stream_inter_vs_per1                                                 -0.0495
    ## scale(avg_daily_discharge_for_water_year_m3_s)                        0.0585
    ## scale(preceding_yr_dry_duration)                                      0.0043
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.0542
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.0155
    ## stream_inter_vs_per1                                                    0.0228
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0206
    ## scale(preceding_yr_dry_duration)                                        0.0086
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0205
    ##                                                                     t value
    ## (Intercept)                                                             6.8
    ## stream_inter_vs_per1                                                   -2.2
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.8
    ## scale(preceding_yr_dry_duration)                                        0.5
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -2.7
    ## Random effect variances not available. Returned R2 does not account for random effects.

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -178.9 (>.999) | -169.1 (0.999) | -150.0 (0.984)
    ## mod.sample_int  | lmerMod | -158.3 (<.001) | -155.3 (0.001) | -141.8 (0.016)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |  RMSE | Sigma |   ICC
    ## -----------------------------------------------------------------
    ## burn.debris.mod |            |      0.652 | 0.030 | 0.037 |      
    ## mod.sample_int  |      0.451 |      0.181 | 0.042 | 0.048 | 0.329

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                           0.0636
    ## stream_inter_vs_per1                                                 -0.0141
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       -0.0090
    ## scale(preceding_yr_dry_duration)                                     -0.0097
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   0.0098
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 0.0028
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.0092
    ## stream_inter_vs_per1                                                    0.0123
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0073
    ## scale(preceding_yr_dry_duration)                                        0.0076
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0070
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.0084
    ##                                                                     t value
    ## (Intercept)                                                             6.9
    ## stream_inter_vs_per1                                                   -1.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.2
    ## scale(preceding_yr_dry_duration)                                       -1.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     1.4
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.3

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -390.5 (0.030) | -386.1 (0.008) | -352.9 (<.001)
    ## mod.sample_int  | lmerMod | -397.5 (0.970) | -395.6 (0.992) | -373.2 (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## -----------------------------------------------------------------
    ## burn.debris.mod |      0.478 |      0.110 | 0.413 | 0.027 | 0.032
    ## mod.sample_int  |      0.503 |      0.096 | 0.451 | 0.027 | 0.031

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                          0.07311
    ## stream_inter_vs_per1                                                -0.04083
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       0.00550
    ## scale(preceding_yr_dry_duration)                                    -0.00450
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) -0.00083
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                0.00138
    ##                                                                     Std. Error
    ## (Intercept)                                                            0.00971
    ## stream_inter_vs_per1                                                   0.01537
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.00645
    ## scale(preceding_yr_dry_duration)                                       0.00800
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.01043
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.01028
    ##                                                                     t value
    ## (Intercept)                                                             7.5
    ## stream_inter_vs_per1                                                   -2.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.9
    ## scale(preceding_yr_dry_duration)                                       -0.6
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -216.7 (0.015) | -210.8 (0.004) | -190.5 (<.001)
    ## mod.sample_int  | lmerMod | -225.2 (0.985) | -221.9 (0.996) | -205.5 (0.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## -----------------------------------------------------------------
    ## burn.debris.mod |      0.578 |      0.120 | 0.521 | 0.026 | 0.033
    ## mod.sample_int  |      0.507 |      0.187 | 0.394 | 0.028 | 0.033

``` r
#plots
get_main_effect(response.var = "avg_sed_depth", main_effect = "burn_cat", dataset = 2009)
```

    ## Joining with `by = join_by(burn_cat)`

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](categorical_output_v2_files/figure-gfm/sediment-6.png)<!-- -->

``` r
get_main_effect(response.var = "avg_sed_depth", main_effect = "stream_inter_vs_per", dataset = 2009)
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

    ## Warning: Removed 6 rows containing non-finite outside the scale range
    ## (`stat_boxplot()`).

![](categorical_output_v2_files/figure-gfm/sediment-7.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "avg_sed_depth", dataset = 2009) %>%
         filter(year_cat_numeric == 2|burn_cat == "un")) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = avg_sed_depth, color = preceding_yr_dry_duration)) + 
  facet_grid(~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

    ## Warning: Removed 4 rows containing missing values or values outside the scale range
    ## (`geom_point()`).

![](categorical_output_v2_files/figure-gfm/sediment-8.png)<!-- --> \##
Avg % canopy cover full model had sig interactions –\> interaction
model, but not yrs since burned in year 1: burn debris significat; when
the preceeding yr was dry, even lower % canopy in bdf in year 2: burn
debris significat in year 3: only brb different from un; and there was
an interaction with water, but hard to tell what it is especially in brb
In all cases the int. vs. per. model was better with AIC

``` r
rm(burn.debris.mod.list)
model_params(response.var = "avg_percent_canopy_cover", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](categorical_output_v2_files/figure-gfm/canopy%20cover-1.png)<!-- -->

    ## [1] "The variance/mean is 8"

``` r
#model 
get_full_model(response.var = "avg_percent_canopy_cover", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                             83.87       3.62    23.1
    ## burn_debris1                             3.05       4.19     0.7
    ## burn_debris2                             3.02      10.28     0.3
    ## burn_debris3                            20.97      33.35     0.6
    ## scale(discharge.log)                    -6.70       2.66    -2.5
    ## scale(drying.logit)                     -2.08       2.31    -0.9
    ## scale(yrs_since_burned)                  3.38       2.35     1.4
    ## burn_debris1:scale(discharge.log)        2.97       2.77     1.1
    ## burn_debris2:scale(discharge.log)        5.26       3.12     1.7
    ## burn_debris3:scale(discharge.log)        1.45       3.45     0.4
    ## burn_debris1:scale(drying.logit)         1.64       2.59     0.6
    ## burn_debris2:scale(drying.logit)         0.37       2.73     0.1
    ## burn_debris3:scale(drying.logit)         5.95       3.77     1.6
    ## burn_debris1:scale(yrs_since_burned)    -0.85       3.64    -0.2
    ## burn_debris2:scale(yrs_since_burned)    46.81      14.00     3.3
    ## burn_debris3:scale(yrs_since_burned)   106.91      50.79     2.1
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 1.189928e-48 ****
    ## 2                          burn_debris1 4.686659e-01     
    ## 3                          burn_debris2 7.690458e-01     
    ## 4                          burn_debris3 5.305572e-01     
    ## 5                  scale(discharge.log) 1.302637e-02    *
    ## 6                   scale(drying.logit) 3.686589e-01     
    ## 7               scale(yrs_since_burned) 1.522924e-01     
    ## 8     burn_debris1:scale(discharge.log) 2.860162e-01     
    ## 9     burn_debris2:scale(discharge.log) 9.354642e-02     
    ## 10    burn_debris3:scale(discharge.log) 6.760809e-01     
    ## 11     burn_debris1:scale(drying.logit) 5.283967e-01     
    ## 12     burn_debris2:scale(drying.logit) 8.910879e-01     
    ## 13     burn_debris3:scale(drying.logit) 1.169754e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 8.165657e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 1.069791e-03   **
    ## 16 burn_debris3:scale(yrs_since_burned) 3.714935e-02    *

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: avg_percent_canopy_cover ~ burn_debris * scale(discharge.log) +  
    ##     burn_debris * scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 1049.794
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 8.077   
    ##  year     (Intercept) 2.499   
    ##  Residual             8.175   
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                              83.8707                                3.0474  
    ##                         burn_debris2                          burn_debris3  
    ##                               3.0249                               20.9680  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                              -6.7012                               -2.0801  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                               3.3822                                2.9715  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                               5.2646                                1.4460  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                               1.6388                                0.3743  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                               5.9483                               -0.8462  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                              46.8093                              106.9076

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "avg_percent_canopy_cover", dataset = 2009, family = "Gamma")
```

![](categorical_output_v2_files/figure-gfm/canopy%20cover-2.png)<!-- -->

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
    ## boundary (singular) fit: see help('isSingular')

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                  0.01452    0.00235
    ## burn_debris1                                                 0.00039    0.00097
    ## burn_debris2                                                 0.00627    0.00168
    ## burn_debris3                                                 0.02779    0.00241
    ## scale(avg_daily_discharge_for_water_year_m3_s)               0.00033    0.00021
    ## scale(preceding_yr_dry_duration)                             0.00019    0.00026
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) -0.00219    0.00324
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  0.00231    0.00179
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) -0.00772    0.00444
    ## burn_debris2:scale(preceding_yr_dry_duration)               -0.00045    0.00136
    ## burn_debris3:scale(preceding_yr_dry_duration)                0.00749    0.00334
    ##                                                             t value Pr(>|z|)
    ## (Intercept)                                                     6.2    7e-10
    ## burn_debris1                                                    0.4     0.69
    ## burn_debris2                                                    3.7    2e-04
    ## burn_debris3                                                   11.5   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.6     0.12
    ## scale(preceding_yr_dry_duration)                                0.7     0.46
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.7     0.50
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.3     0.20
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -1.7     0.08
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.3     0.74
    ## burn_debris3:scale(preceding_yr_dry_duration)                   2.2     0.02
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)               *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Warning: Can't compute random effect variances. Some variance components equal
    ##   zero. Your model may suffer from singularity (see `?lme4::isSingular`
    ##   and `?performance::check_singularity`).
    ##   Decrease the `tolerance` level to force the calculation of random effect
    ##   variances, or impose priors on your random effects parameters (using
    ##   packages like `brms` or `glmmTMB`).

    ## Warning: Can't compute random effect variances. Some variance components equal
    ##   zero. Your model may suffer from singularity (see `?lme4::isSingular`
    ##   and `?performance::check_singularity`).
    ##   Decrease the `tolerance` level to force the calculation of random effect
    ##   variances, or impose priors on your random effects parameters (using
    ##   packages like `brms` or `glmmTMB`).

![](categorical_output_v2_files/figure-gfm/canopy%20cover-3.png)<!-- -->

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, :
    ## Model failed to converge with max|grad| = 0.00754266 (tol = 0.002, component 1)

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model is nearly unidentifiable: very large eigenvalue
    ##  - Rescale variables?

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                  1.2e-02    5.7e-04
    ## burn_debris1                                                -3.8e-05    8.7e-04
    ## burn_debris2                                                 7.1e-03    1.2e-03
    ## burn_debris3                                                 2.1e-02    2.1e-03
    ## scale(avg_daily_discharge_for_water_year_m3_s)               8.9e-04    7.4e-04
    ## scale(preceding_yr_dry_duration)                             1.9e-04    5.2e-04
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  1.2e-04    7.8e-04
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  2.2e-03    1.3e-03
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  3.1e-03    1.7e-03
    ## burn_debris1:scale(preceding_yr_dry_duration)                1.6e-04    6.2e-04
    ## burn_debris2:scale(preceding_yr_dry_duration)                2.1e-03    1.1e-03
    ##                                                             t value Pr(>|z|)
    ## (Intercept)                                                    20.3   <2e-16
    ## burn_debris1                                                    0.0     0.97
    ## burn_debris2                                                    6.1    1e-09
    ## burn_debris3                                                   10.4   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  1.2     0.23
    ## scale(preceding_yr_dry_duration)                                0.4     0.72
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     0.2     0.88
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.7     0.09
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     1.8     0.07
    ## burn_debris1:scale(preceding_yr_dry_duration)                   0.3     0.80
    ## burn_debris2:scale(preceding_yr_dry_duration)                   1.9     0.06
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris1:scale(preceding_yr_dry_duration)                  
    ## burn_debris2:scale(preceding_yr_dry_duration)               .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/canopy%20cover-4.png)<!-- -->

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model failed to converge with max|grad| = 0.260829 (tol = 0.002, component 1)
    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model is nearly unidentifiable: very large eigenvalue
    ##  - Rescale variables?

    ## [1] "model summary for time since burned category 3"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                  0.01345    0.00750
    ## burn_debris1                                                -0.01017    0.01433
    ## burn_debris2                                                 0.04829    0.00934
    ## scale(avg_daily_discharge_for_water_year_m3_s)               0.00089    0.00030
    ## scale(preceding_yr_dry_duration)                             0.00027    0.00017
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) -0.00059    0.00031
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) -0.00131    0.00038
    ## burn_debris1:scale(preceding_yr_dry_duration)               -0.00043    0.00022
    ## burn_debris2:scale(preceding_yr_dry_duration)               -0.00040    0.00027
    ##                                                             t value Pr(>|z|)
    ## (Intercept)                                                     1.8    0.073
    ## burn_debris1                                                   -0.7    0.478
    ## burn_debris2                                                    5.2    2e-07
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  2.9    0.003
    ## scale(preceding_yr_dry_duration)                                1.6    0.107
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.9    0.053
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    -3.4    6e-04
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -1.9    0.054
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -1.5    0.135
    ##                                                                
    ## (Intercept)                                                 .  
    ## burn_debris1                                                   
    ## burn_debris2                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ** 
    ## scale(preceding_yr_dry_duration)                               
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               .  
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/canopy%20cover-5.png)<!-- -->

``` r
#get_full_model_int(response.var = "avg_percent_canopy_cover", dataset = 2009, family = "Gamma") #the inter vs per model was better 
get_interaction_model_int(response.var = "avg_percent_canopy_cover", dataset = 2009, family = "Gamma")
```

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model is nearly unidentifiable: very large eigenvalue
    ##  - Rescale variables?

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                           0.0126
    ## stream_inter_vs_per1                                                  0.0051
    ## scale(avg_daily_discharge_for_water_year_m3_s)                        0.0017
    ## scale(preceding_yr_dry_duration)                                      0.0013
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)  -0.0002
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.0019
    ## stream_inter_vs_per1                                                    0.0032
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0020
    ## scale(preceding_yr_dry_duration)                                        0.0008
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0018
    ##                                                                     t value
    ## (Intercept)                                                             6.4
    ## stream_inter_vs_per1                                                    1.6
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.8
    ## scale(preceding_yr_dry_duration)                                        1.7
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                            1e-10
    ## stream_inter_vs_per1                                                     0.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.4
    ## scale(preceding_yr_dry_duration)                                         0.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.9
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                    .  
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## Random effect variances not available. Returned R2 does not account for random effects.

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 500.6 (>.999) |  509.1 (>.999) | 530.8 (>.999)
    ## mod.sample_int  | glmerMod | 611.9 (<.001) |  614.6 (<.001) | 629.2 (<.001)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   RMSE | Sigma
    ## ----------------------------------------------------------
    ## burn.debris.mod |            |      0.006 |  4.587 | 0.122
    ## mod.sample_int  |            |  2.257e-04 | 14.153 | 0.279

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model is nearly unidentifiable: very large eigenvalue
    ##  - Rescale variables?

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                          0.01547
    ## stream_inter_vs_per1                                                 0.00260
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       0.00305
    ## scale(preceding_yr_dry_duration)                                     0.00011
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) -0.00076
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                0.00014
    ##                                                                     Std. Error
    ## (Intercept)                                                            0.00201
    ## stream_inter_vs_per1                                                   0.00154
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.00149
    ## scale(preceding_yr_dry_duration)                                       0.00083
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.00120
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.00096
    ##                                                                     t value
    ## (Intercept)                                                             7.7
    ## stream_inter_vs_per1                                                    1.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.0
    ## scale(preceding_yr_dry_duration)                                        0.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.6
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                            1e-14
    ## stream_inter_vs_per1                                                    0.09
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.04
    ## scale(preceding_yr_dry_duration)                                        0.90
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.52
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.88
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                .  
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      *  
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## Random effect variances not available. Returned R2 does not account for random effects.

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## -----------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod |  949.0 (>.999) |  953.2 (>.999) |  987.1 (>.999)
    ## mod.sample_int  | glmerMod | 1049.8 (<.001) | 1051.6 (<.001) | 1074.4 (<.001)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   RMSE | Sigma
    ## ----------------------------------------------------------
    ## burn.debris.mod |            |      0.002 |  8.264 | 0.181
    ## mod.sample_int  |            |  1.346e-04 | 13.333 | 0.269

    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model failed to converge with max|grad| = 0.00412058 (tol = 0.002, component 1)
    ## Warning in checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv, : Model is nearly unidentifiable: very large eigenvalue
    ##  - Rescale variables?

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                          7.9e-03
    ## stream_inter_vs_per1                                                 4.8e-02
    ## scale(avg_daily_discharge_for_water_year_m3_s)                       3.6e-04
    ## scale(preceding_yr_dry_duration)                                    -8.7e-05
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) -4.2e-04
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                5.2e-05
    ##                                                                     Std. Error
    ## (Intercept)                                                            1.1e-02
    ## stream_inter_vs_per1                                                   1.3e-02
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         1.5e-04
    ## scale(preceding_yr_dry_duration)                                       1.6e-04
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    2.0e-04
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  1.9e-04
    ##                                                                     t value
    ## (Intercept)                                                             0.7
    ## stream_inter_vs_per1                                                    3.7
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.4
    ## scale(preceding_yr_dry_duration)                                       -0.6
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -2.2
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.3
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                             0.46
    ## stream_inter_vs_per1                                                   2e-04
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.02
    ## scale(preceding_yr_dry_duration)                                        0.58
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.03
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.78
    ##                                                                        
    ## (Intercept)                                                            
    ## stream_inter_vs_per1                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      *  
    ## scale(preceding_yr_dry_duration)                                       
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) *  
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## Random effect variances not available. Returned R2 does not account for random effects.
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod | 506.7 (0.999) |  512.2 (0.996) | 533.7 (0.969)
    ## mod.sample_int  | glmerMod | 520.4 (0.001) |  523.4 (0.004) | 540.6 (0.031)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |  RMSE | Sigma
    ## ---------------------------------------------------------
    ## burn.debris.mod |            |      0.015 | 3.471 | 0.135
    ## mod.sample_int  |            |      0.017 | 3.692 | 0.173

``` r
get_main_effect(response.var = "avg_percent_canopy_cover", main_effect = "burn_cat", dataset = 2009)
```

    ## Joining with `by = join_by(burn_cat)`

![](categorical_output_v2_files/figure-gfm/canopy%20cover-6.png)<!-- -->

``` r
get_main_effect(response.var = "avg_percent_canopy_cover", main_effect = "stream_inter_vs_per", dataset = 2009)
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

![](categorical_output_v2_files/figure-gfm/canopy%20cover-7.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "avg_percent_canopy_cover", dataset = 2013)) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = avg_percent_canopy_cover, color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/canopy%20cover-8.png)<!-- -->

## Avg max depth

bri & bdf diff from un; yrs since burned sig; bdf has interaction with
yrs since burned in year 1: bdf different in year 2: bdf max depth
increases with increasing prior year q in year 3: nothing but there is
strong association with int. vs. per.

``` r
rm(burn.debris.mod.list)
model_params(response.var = "avg_max_depth", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](categorical_output_v2_files/figure-gfm/max%20depth-1.png)<!-- -->

    ## [1] "The variance/mean is 0.06"

``` r
get_full_model(response.var = "avg_max_depth", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                           6.1e-01    5.4e-02    11.5
    ## burn_debris1                         -1.2e-01    5.8e-02    -2.1
    ## burn_debris2                         -2.0e-01    1.3e-01    -1.6
    ## burn_debris3                          1.1e+00    3.9e-01     2.7
    ## scale(discharge.log)                  3.7e-02    3.4e-02     1.1
    ## scale(drying.logit)                   1.3e-02    2.6e-02     0.5
    ## scale(yrs_since_burned)              -8.3e-02    3.0e-02    -2.8
    ## burn_debris1:scale(discharge.log)    -1.1e-02    3.2e-02    -0.3
    ## burn_debris2:scale(discharge.log)    -3.8e-05    3.5e-02     0.0
    ## burn_debris3:scale(discharge.log)     2.8e-02    4.0e-02     0.7
    ## burn_debris1:scale(drying.logit)     -3.8e-02    2.9e-02    -1.3
    ## burn_debris2:scale(drying.logit)     -1.6e-02    3.0e-02    -0.5
    ## burn_debris3:scale(drying.logit)      1.3e-02    4.2e-02     0.3
    ## burn_debris1:scale(yrs_since_burned)  4.7e-02    5.3e-02     0.9
    ## burn_debris2:scale(yrs_since_burned) -6.6e-02    1.6e-01    -0.4
    ## burn_debris3:scale(yrs_since_burned)  2.1e+00    6.0e-01     3.5
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 1.261688e-21 ****
    ## 2                          burn_debris1 4.227572e-02    *
    ## 3                          burn_debris2 1.163285e-01     
    ## 4                          burn_debris3 8.072983e-03   **
    ## 5                  scale(discharge.log) 2.761098e-01     
    ## 6                   scale(drying.logit) 6.080720e-01     
    ## 7               scale(yrs_since_burned) 5.657539e-03   **
    ## 8     burn_debris1:scale(discharge.log) 7.379884e-01     
    ## 9     burn_debris2:scale(discharge.log) 9.991445e-01     
    ## 10    burn_debris3:scale(discharge.log) 4.889923e-01     
    ## 11     burn_debris1:scale(drying.logit) 2.015981e-01     
    ## 12     burn_debris2:scale(drying.logit) 6.026179e-01     
    ## 13     burn_debris3:scale(drying.logit) 7.587697e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 3.771114e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 6.866677e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 7.152294e-04  ***

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: avg_max_depth ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: -157.2941
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.13933 
    ##  year     (Intercept) 0.07375 
    ##  Residual             0.08908 
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                            0.6135474                            -0.1179772  
    ##                         burn_debris2                          burn_debris3  
    ##                           -0.2044437                             1.0608934  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                            0.0367094                             0.0134116  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                           -0.0833007                            -0.0107275  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                           -0.0000377                             0.0279367  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                           -0.0376499                            -0.0159117  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                            0.0129239                             0.0468303  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                           -0.0660348                             2.0751808

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "avg_max_depth", dataset = 2009, family = "gaussian")
```

![](categorical_output_v2_files/figure-gfm/max%20depth-2.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "model summary for time since burned category 1"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 4.844257e-14 ****
    ## 2                       burn_debris1 1.204450e-01     
    ## 3                       burn_debris2 2.793169e-01     
    ## 4                       burn_debris3 4.962882e-02    *
    ## 5               scale(discharge.log) 1.179945e-01     
    ## 6                scale(drying.logit) 8.244517e-01     
    ## 7  burn_debris1:scale(discharge.log) 8.356158e-01     
    ## 8  burn_debris2:scale(discharge.log) 5.900646e-01     
    ## 9  burn_debris3:scale(discharge.log) 2.095795e-01     
    ## 10  burn_debris2:scale(drying.logit) 3.322334e-01     
    ## 11  burn_debris3:scale(drying.logit) 4.307717e-01

![](categorical_output_v2_files/figure-gfm/max%20depth-3.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "model summary for time since burned category 2"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 8.834037e-20 ****
    ## 2                       burn_debris1 5.698690e-01     
    ## 3                       burn_debris2 8.433839e-01     
    ## 4                       burn_debris3 5.631176e-02     
    ## 5               scale(discharge.log) 1.882372e-01     
    ## 6                scale(drying.logit) 9.695192e-01     
    ## 7  burn_debris1:scale(discharge.log) 9.419563e-01     
    ## 8  burn_debris2:scale(discharge.log) 7.177257e-01     
    ## 9  burn_debris3:scale(discharge.log) 4.117522e-02    *
    ## 10  burn_debris1:scale(drying.logit) 2.869478e-01     
    ## 11  burn_debris2:scale(drying.logit) 8.091668e-01

![](categorical_output_v2_files/figure-gfm/max%20depth-4.png)<!-- -->

    ## Warning in glmer(cat.mod, cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "model summary for time since burned category 3"
    ##                           Parameter            p  sig
    ## 1                       (Intercept) 7.401009e-14 ****
    ## 2                      burn_debris1 8.488784e-01     
    ## 3                      burn_debris2 2.868409e-01     
    ## 4              scale(discharge.log) 5.237307e-02     
    ## 5               scale(drying.logit) 9.647805e-01     
    ## 6 burn_debris1:scale(discharge.log) 2.994766e-01     
    ## 7 burn_debris2:scale(discharge.log) 8.832434e-01     
    ## 8  burn_debris1:scale(drying.logit) 8.965779e-01     
    ## 9  burn_debris2:scale(drying.logit) 8.633640e-01

![](categorical_output_v2_files/figure-gfm/max%20depth-5.png)<!-- -->

``` r
#get_full_model_int(response.var = "avg_max_depth", dataset = 2009, family = "gaussian")
get_interaction_model_int(response.var = "avg_max_depth", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## fixed-effect model matrix is rank deficient so dropping 1 column / coefficient

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                           0.5702
    ## stream_inter_vs_per1                                                 -0.2197
    ## scale(avg_daily_discharge_for_water_year_m3_s)                        0.0283
    ## scale(preceding_yr_dry_duration)                                      0.0137
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   0.0028
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.0545
    ## stream_inter_vs_per1                                                    0.0866
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0429
    ## scale(preceding_yr_dry_duration)                                        0.0184
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0466
    ##                                                                     t value
    ## (Intercept)                                                            10.5
    ## stream_inter_vs_per1                                                   -2.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.7
    ## scale(preceding_yr_dry_duration)                                        0.7
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.1

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -46.1 (0.123) |  -37.5 (0.007) | -15.9 (<.001)
    ## mod.sample_int  | lmerMod | -50.0 (0.877) |  -47.4 (0.993) | -32.8 (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## -----------------------------------------------------------------
    ## burn.debris.mod |      0.782 |      0.118 | 0.753 | 0.081 | 0.105
    ## mod.sample_int  |      0.728 |      0.191 | 0.663 | 0.094 | 0.113

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                            0.586
    ## stream_inter_vs_per1                                                  -0.158
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.084
    ## scale(preceding_yr_dry_duration)                                      -0.056
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.019
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  0.056
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.042
    ## stream_inter_vs_per1                                                     0.063
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.022
    ## scale(preceding_yr_dry_duration)                                         0.026
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.022
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.028
    ##                                                                     t value
    ## (Intercept)                                                            14.0
    ## stream_inter_vs_per1                                                   -2.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          3.9
    ## scale(preceding_yr_dry_duration)                                       -2.2
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.9
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   2.0

    ## When comparing models, please note that probably not all models were fit
    ##   from same data.

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -125.1 (0.025) | -120.8 (0.007) |  -86.9 (<.001)
    ## mod.sample_int  | lmerMod | -132.4 (0.975) | -130.7 (0.993) | -107.9 (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## -----------------------------------------------------------------
    ## burn.debris.mod |      0.781 |      0.128 | 0.749 | 0.079 | 0.095
    ## mod.sample_int  |      0.756 |      0.263 | 0.669 | 0.085 | 0.098

    ## Warning in glmer(cat.mod, data = cat_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                           0.5922
    ## stream_inter_vs_per1                                                 -0.1690
    ## scale(avg_daily_discharge_for_water_year_m3_s)                        0.0300
    ## scale(preceding_yr_dry_duration)                                     -0.0055
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   0.0375
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 0.0076
    ##                                                                     Std. Error
    ## (Intercept)                                                             0.0496
    ## stream_inter_vs_per1                                                    0.0807
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.0183
    ## scale(preceding_yr_dry_duration)                                        0.0233
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.0292
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.0297
    ##                                                                     t value
    ## (Intercept)                                                            11.9
    ## stream_inter_vs_per1                                                   -2.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          1.6
    ## scale(preceding_yr_dry_duration)                                       -0.2
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     1.3
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   0.3
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | -65.6 (0.012) |  -60.1 (0.004) | -38.6 (<.001)
    ## mod.sample_int  | lmerMod | -74.4 (0.988) |  -71.4 (0.996) | -54.1 (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## -----------------------------------------------------------------
    ## burn.debris.mod |      0.818 |      0.072 | 0.804 | 0.072 | 0.092
    ## mod.sample_int  |      0.803 |      0.181 | 0.760 | 0.073 | 0.091

``` r
#plots
get_main_effect("avg_max_depth", "burn_cat", dataset = 2009)
```

    ## Joining with `by = join_by(burn_cat)`

![](categorical_output_v2_files/figure-gfm/max%20depth-6.png)<!-- -->

``` r
ggplot(data = get_model_df("avg_max_depth", dataset = 2009)) + geom_point(aes(x = avg_max_depth, y = avg_daily_discharge_for_water_year_m3_s, color = burn_cat))
```

![](categorical_output_v2_files/figure-gfm/max%20depth-7.png)<!-- -->

``` r
get_main_effect("avg_max_depth", "stream_inter_vs_per", dataset = 2009)
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

![](categorical_output_v2_files/figure-gfm/max%20depth-8.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "avg_max_depth", dataset = 2009) %>%
         filter(year_cat_numeric == 2|burn_cat == "un")) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = avg_max_depth, color = preceding_yr_dry_duration)) + 
  facet_grid(~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/max%20depth-9.png)<!-- -->

## Temperature

no sig. temperature effects init –\> ran model with no interactions &
there is difference in burn_cat, but not time since fire bdf & brb \>
bri & un & greater temperatures in 1 (int) vs 0 (per) streams

int vs per performs better

``` r
#invert_clean$temperature_o_c
rm(burn.debris.mod.list)
model_params(response.var = "temperature_o_c", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](categorical_output_v2_files/figure-gfm/temperature-1.png)<!-- -->

    ## [1] "The variance/mean is 0.25"

``` r
#models
get_full_model(response.var = "temperature_o_c", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                            16.597      0.589    28.2
    ## burn_debris1                            0.530      0.641     0.8
    ## burn_debris2                            0.186      1.784     0.1
    ## burn_debris3                           -3.641      6.344    -0.6
    ## scale(discharge.log)                   -0.106      0.512    -0.2
    ## scale(drying.logit)                    -0.331      0.415    -0.8
    ## scale(yrs_since_burned)                 0.181      0.365     0.5
    ## burn_debris1:scale(discharge.log)       0.239      0.515     0.5
    ## burn_debris2:scale(discharge.log)      -0.427      0.574    -0.7
    ## burn_debris3:scale(discharge.log)      -0.338      0.649    -0.5
    ## burn_debris1:scale(drying.logit)        0.398      0.466     0.9
    ## burn_debris2:scale(drying.logit)        0.601      0.493     1.2
    ## burn_debris3:scale(drying.logit)        0.087      0.688     0.1
    ## burn_debris1:scale(yrs_since_burned)    0.018      0.514     0.0
    ## burn_debris2:scale(yrs_since_burned)   -3.367      2.541    -1.3
    ## burn_debris3:scale(yrs_since_burned)  -10.715      9.612    -1.1
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 3.979243e-58 ****
    ## 2                          burn_debris1 4.100160e-01     
    ## 3                          burn_debris2 9.169540e-01     
    ## 4                          burn_debris3 5.670418e-01     
    ## 5                  scale(discharge.log) 8.370220e-01     
    ## 6                   scale(drying.logit) 4.268115e-01     
    ## 7               scale(yrs_since_burned) 6.197198e-01     
    ## 8     burn_debris1:scale(discharge.log) 6.439414e-01     
    ## 9     burn_debris2:scale(discharge.log) 4.583379e-01     
    ## 10    burn_debris3:scale(discharge.log) 6.035171e-01     
    ## 11     burn_debris1:scale(drying.logit) 3.945601e-01     
    ## 12     burn_debris2:scale(drying.logit) 2.245013e-01     
    ## 13     burn_debris3:scale(drying.logit) 8.992879e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 9.717737e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 1.873543e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 2.669294e-01

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: temperature_o_c ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 578.6008
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 0.9043  
    ##  year     (Intercept) 0.7947  
    ##  Residual             1.4995  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                             16.59706                               0.52962  
    ##                         burn_debris2                          burn_debris3  
    ##                              0.18639                              -3.64068  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                             -0.10562                              -0.33052  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                              0.18149                               0.23861  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                             -0.42666                              -0.33765  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                              0.39777                               0.60137  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                              0.08728                               0.01824  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                             -3.36726                             -10.71524

``` r
burn.debris.mod.list <- get_model_noInteraction(response.var = "temperature_o_c", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)            16.783      0.415    40.5
    ## burn_debris1            0.363      0.622     0.6
    ## burn_debris2            1.849      0.716     2.6
    ## burn_debris3            2.725      0.820     3.3
    ## scale(discharge.log)   -0.103      0.220    -0.5
    ## scale(drying.logit)    -0.015      0.150    -0.1
    ## year_cat_numeric1       0.769      0.595     1.3
    ## year_cat_numeric2      -0.091      0.469    -0.2
    ##              Parameter            p  sig
    ## 1          (Intercept) 7.503932e-80 ****
    ## 2         burn_debris1 5.602370e-01     
    ## 3         burn_debris2 1.083640e-02    *
    ## 4         burn_debris3 1.135336e-03   **
    ## 5 scale(discharge.log) 6.395449e-01     
    ## 6  scale(drying.logit) 9.196806e-01     
    ## 7    year_cat_numeric1 1.981058e-01     
    ## 8    year_cat_numeric2 8.458068e-01

``` r
#get_full_model_int(response.var = "temperature_o_c", dataset = 2009, family = "gaussian")
get_model_noInteraction_int(response.var = "temperature_o_c", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "AIC comparison for non-interaction model:"
    ## # Comparison of Model Performance Indices
    ## 
    ## Name                 |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## -------------------------------------------------------------------------------
    ## burn.debris.mod.list | lmerMod | 616.6 (0.997) |  618.5 (0.997) | 650.0 (0.950)
    ## mod.full_int         | lmerMod | 628.6 (0.003) |  629.8 (0.003) | 655.9 (0.050)
    ## 
    ## Name                 | R2 (cond.) | R2 (marg.) |   ICC |  RMSE | Sigma
    ## ----------------------------------------------------------------------
    ## burn.debris.mod.list |      0.531 |      0.224 | 0.396 | 1.350 | 1.501
    ## mod.full_int         |      0.495 |      0.129 | 0.420 | 1.408 | 1.560

``` r
#plot
get_main_effect("temperature_o_c", "burn_cat", dataset = 2009)
```

    ## Joining with `by = join_by(burn_cat)`

![](categorical_output_v2_files/figure-gfm/temperature-2.png)<!-- -->

``` r
get_main_effect("temperature_o_c", "stream_inter_vs_per", dataset = 2009)
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

![](categorical_output_v2_files/figure-gfm/temperature-3.png)<!-- -->

## DO%

unsure what the distribution is here? - full model nothing sig; only
difference in bdf overall; no time difference - stream int vs per model
performed better, despite no difference in do (%)

``` r
## what to do with bimodel 
#invert_clean$do_percent
rm(burn.debris.mod.list)
model_params(response.var = "do_percent", dataset = 2009)
```

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](categorical_output_v2_files/figure-gfm/do-1.png)<!-- -->

    ## [1] "The variance/mean is 11.36"

``` r
get_full_model(response.var = "do_percent", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                              77.7        8.3     9.4
    ## burn_debris1                             -6.1        6.8    -0.9
    ## burn_debris2                            -18.6       20.4    -0.9
    ## burn_debris3                           -116.3       77.8    -1.5
    ## scale(discharge.log)                      6.2        6.5     1.0
    ## scale(drying.logit)                       4.8        4.8     1.0
    ## scale(yrs_since_burned)                  -1.6        3.9    -0.4
    ## burn_debris1:scale(discharge.log)        -1.9        6.2    -0.3
    ## burn_debris2:scale(discharge.log)         6.3        6.8     0.9
    ## burn_debris3:scale(discharge.log)        -3.4        7.8    -0.4
    ## burn_debris1:scale(drying.logit)         -5.9        5.4    -1.1
    ## burn_debris2:scale(drying.logit)        -10.3        5.8    -1.8
    ## burn_debris3:scale(drying.logit)         -8.4        8.1    -1.0
    ## burn_debris1:scale(yrs_since_burned)      1.3        5.3     0.2
    ## burn_debris2:scale(yrs_since_burned)    -25.0       29.8    -0.8
    ## burn_debris3:scale(yrs_since_burned)   -197.6      117.6    -1.7
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 2.423062e-16 ****
    ## 2                          burn_debris1 3.733202e-01     
    ## 3                          burn_debris2 3.650246e-01     
    ## 4                          burn_debris3 1.372086e-01     
    ## 5                  scale(discharge.log) 3.406570e-01     
    ## 6                   scale(drying.logit) 3.282189e-01     
    ## 7               scale(yrs_since_burned) 6.891537e-01     
    ## 8     burn_debris1:scale(discharge.log) 7.637398e-01     
    ## 9     burn_debris2:scale(discharge.log) 3.542448e-01     
    ## 10    burn_debris3:scale(discharge.log) 6.606365e-01     
    ## 11     burn_debris1:scale(drying.logit) 2.808578e-01     
    ## 12     burn_debris2:scale(drying.logit) 7.864127e-02     
    ## 13     burn_debris3:scale(drying.logit) 3.014787e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 8.124832e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 4.032874e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 9.517261e-02

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: do_percent ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 1264.646
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept)  7.492  
    ##  year     (Intercept) 20.966  
    ##  Residual             17.800  
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                               77.733                                -6.111  
    ##                         burn_debris2                          burn_debris3  
    ##                              -18.578                              -116.266  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                                6.211                                 4.756  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                               -1.562                                -1.859  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                                6.344                                -3.447  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                               -5.883                               -10.275  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                               -8.447                                 1.258  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                              -25.003                              -197.564

``` r
burn.debris.mod.list <- get_model_noInteraction(response.var = "do_percent", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                      Estimate Std. Error t value
    ## (Intercept)              73.0        7.1    10.3
    ## burn_debris1              1.6        6.6     0.2
    ## burn_debris2              2.8        7.6     0.4
    ## burn_debris3             22.3        9.9     2.3
    ## scale(discharge.log)      2.1        3.2     0.6
    ## scale(drying.logit)      -1.5        1.7    -0.8
    ## year_cat_numeric1         8.3        6.9     1.2
    ## year_cat_numeric2        -6.3        5.6    -1.1
    ##              Parameter            p  sig
    ## 1          (Intercept) 7.006827e-19 ****
    ## 2         burn_debris1 8.061131e-01     
    ## 3         burn_debris2 7.108676e-01     
    ## 4         burn_debris3 2.587198e-02    *
    ## 5 scale(discharge.log) 5.238424e-01     
    ## 6  scale(drying.logit) 3.998304e-01     
    ## 7    year_cat_numeric1 2.349150e-01     
    ## 8    year_cat_numeric2 2.564307e-01

``` r
get_model_noInteraction_int(response.var = "do_percent", dataset = 2009, family = "gaussian")
```

    ## Warning in glmer(formula.mod, model_df, family = family): calling glmer() with
    ## family=gaussian (identity link) as a shortcut to lmer() is deprecated; please
    ## call lmer() directly

    ## [1] "gaussian model chosen"
    ## [1] "AIC comparison for non-interaction model:"
    ## # Comparison of Model Performance Indices
    ## 
    ## Name                 |   Model |  AIC (weights) | AICc (weights)
    ## ----------------------------------------------------------------
    ## burn.debris.mod.list | lmerMod | 1380.1 (0.861) | 1381.9 (0.820)
    ## mod.full_int         | lmerMod | 1383.7 (0.139) | 1385.0 (0.180)
    ## 
    ## Name                 |  BIC (weights) | R2 (cond.) | R2 (marg.) |   ICC
    ## -----------------------------------------------------------------------
    ## burn.debris.mod.list | 1413.4 (0.230) |      0.663 |      0.077 | 0.634
    ## mod.full_int         | 1411.0 (0.770) |      0.634 |      0.044 | 0.617
    ## 
    ## Name                 |   RMSE |  Sigma
    ## --------------------------------------
    ## burn.debris.mod.list | 15.992 | 17.697
    ## mod.full_int         | 16.656 | 18.223

``` r
#plots
get_main_effect("do_percent", "burn_cat", dataset = 2009)
```

    ## Joining with `by = join_by(burn_cat)`

![](categorical_output_v2_files/figure-gfm/do-2.png)<!-- -->

``` r
get_main_effect("do_percent", "stream_inter_vs_per", dataset = 2009)
```

    ## Joining with `by = join_by(stream_inter_vs_per)`

![](categorical_output_v2_files/figure-gfm/do-3.png)<!-- -->

## Specific Conductance

- everything is sig in full model –\> interaction model
- but no difference overall in time since fire
- year 1: burn debris different; and as q increases cond also incr;
  effect is more strong in bdf/bri when prior year is wet
- year 2: bur debris different; q incr cond. in un/bri but decreases
  cond in brb/bdf; this is stronger in wet prior years
- year 3: burn debris no longer different; but q still increases cond in
  un/bri but no brb; stronger in wet years

stream intermittency model wins out, despite there being no differences
in int. vs. per.

``` r
#invert_clean$specific_conductance
rm(burn.debris.mod.list)
model_params(response.var = "specific_conductance", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/specCond-1.png)<!-- -->

    ## [1] "The variance/mean is 225.78"

``` r
#model
get_full_model(response.var = "specific_conductance", dataset = 2009, family = "gaussian")
```

    ## [1] "full model: burn cat different?"

    ## [1] "gaussian model chosen"
    ## [1] "full model"
    ##                                      Estimate Std. Error t value
    ## (Intercept)                            1025.6      149.9     6.8
    ## burn_debris1                             94.4      162.0     0.6
    ## burn_debris2                            690.8      406.0     1.7
    ## burn_debris3                            368.0     1322.2     0.3
    ## scale(discharge.log)                    -14.8      110.5    -0.1
    ## scale(drying.logit)                     -78.2       87.2    -0.9
    ## scale(yrs_since_burned)                   2.5       89.1     0.0
    ## burn_debris1:scale(discharge.log)       -19.3      107.5    -0.2
    ## burn_debris2:scale(discharge.log)      -247.0      118.5    -2.1
    ## burn_debris3:scale(discharge.log)       -13.1      135.3    -0.1
    ## burn_debris1:scale(drying.logit)         98.0       98.0     1.0
    ## burn_debris2:scale(drying.logit)         97.4      102.5     1.0
    ## burn_debris3:scale(drying.logit)         65.8      141.8     0.5
    ## burn_debris1:scale(yrs_since_burned)    -21.4      138.7    -0.2
    ## burn_debris2:scale(yrs_since_burned)    708.0      540.7     1.3
    ## burn_debris3:scale(yrs_since_burned)    624.9     2006.2     0.3
    ##                               Parameter            p  sig
    ## 1                           (Intercept) 2.551414e-10 ****
    ## 2                          burn_debris1 5.612557e-01     
    ## 3                          burn_debris2 9.115727e-02     
    ## 4                          burn_debris3 7.811683e-01     
    ## 5                  scale(discharge.log) 8.936821e-01     
    ## 6                   scale(drying.logit) 3.716161e-01     
    ## 7               scale(yrs_since_burned) 9.776850e-01     
    ## 8     burn_debris1:scale(discharge.log) 8.578342e-01     
    ## 9     burn_debris2:scale(discharge.log) 3.904900e-02    *
    ## 10    burn_debris3:scale(discharge.log) 9.231414e-01     
    ## 11     burn_debris1:scale(drying.logit) 3.192345e-01     
    ## 12     burn_debris2:scale(drying.logit) 3.436208e-01     
    ## 13     burn_debris3:scale(drying.logit) 6.436904e-01     
    ## 14 burn_debris1:scale(yrs_since_burned) 8.776663e-01     
    ## 15 burn_debris2:scale(yrs_since_burned) 1.926987e-01     
    ## 16 burn_debris3:scale(yrs_since_burned) 7.559098e-01

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: 
    ## specific_conductance ~ burn_debris * scale(discharge.log) + burn_debris *  
    ##     scale(drying.logit) + burn_debris * scale(yrs_since_burned) +  
    ##     (1 | code) + (1 | year)
    ##    Data: model_df
    ## REML criterion at convergence: 2053.722
    ## Random effects:
    ##  Groups   Name        Std.Dev.
    ##  code     (Intercept) 310.6   
    ##  year     (Intercept) 214.0   
    ##  Residual             303.7   
    ## Number of obs: 153, groups:  code, 23; year, 13
    ## Fixed Effects:
    ##                          (Intercept)                          burn_debris1  
    ##                             1025.554                                94.355  
    ##                         burn_debris2                          burn_debris3  
    ##                              690.849                               368.040  
    ##                 scale(discharge.log)                   scale(drying.logit)  
    ##                              -14.793                               -78.178  
    ##              scale(yrs_since_burned)     burn_debris1:scale(discharge.log)  
    ##                                2.498                               -19.288  
    ##    burn_debris2:scale(discharge.log)     burn_debris3:scale(discharge.log)  
    ##                             -246.998                               -13.082  
    ##     burn_debris1:scale(drying.logit)      burn_debris2:scale(drying.logit)  
    ##                               97.992                                97.393  
    ##     burn_debris3:scale(drying.logit)  burn_debris1:scale(yrs_since_burned)  
    ##                               65.753                               -21.394  
    ## burn_debris2:scale(yrs_since_burned)  burn_debris3:scale(yrs_since_burned)  
    ##                              707.951                               624.916

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "specific_conductance", dataset = 2009, family = "gaussian")
```

![](categorical_output_v2_files/figure-gfm/specCond-2.png)<!-- -->

    ## [1] "model summary for time since burned category 1"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 1.597157e-15 ****
    ## 2                       burn_debris1 8.821654e-03   **
    ## 3                       burn_debris2 8.997959e-03   **
    ## 4                       burn_debris3 2.141799e-02    *
    ## 5               scale(discharge.log) 5.578948e-01     
    ## 6                scale(drying.logit) 1.381847e-01     
    ## 7  burn_debris1:scale(discharge.log) 1.103916e-03   **
    ## 8  burn_debris2:scale(discharge.log) 1.299630e-01     
    ## 9  burn_debris3:scale(discharge.log) 1.354137e-01     
    ## 10  burn_debris2:scale(drying.logit) 9.954076e-01     
    ## 11  burn_debris3:scale(drying.logit) 6.533057e-01

![](categorical_output_v2_files/figure-gfm/specCond-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                            Parameter            p  sig
    ## 1                        (Intercept) 3.174415e-13 ****
    ## 2                       burn_debris1 4.910745e-01     
    ## 3                       burn_debris2 6.984349e-02     
    ## 4                       burn_debris3 6.233867e-01     
    ## 5               scale(discharge.log) 8.196201e-01     
    ## 6                scale(drying.logit) 3.478629e-01     
    ## 7  burn_debris1:scale(discharge.log) 9.114831e-01     
    ## 8  burn_debris2:scale(discharge.log) 1.048347e-01     
    ## 9  burn_debris3:scale(discharge.log) 8.974965e-01     
    ## 10  burn_debris1:scale(drying.logit) 2.413865e-01     
    ## 11  burn_debris2:scale(drying.logit) 1.692554e-01

![](categorical_output_v2_files/figure-gfm/specCond-4.png)<!-- -->

    ## [1] "model summary for time since burned category 3"
    ##                           Parameter            p  sig
    ## 1                       (Intercept) 4.149958e-19 ****
    ## 2                      burn_debris1 7.100334e-01     
    ## 3                      burn_debris2 4.470101e-04  ***
    ## 4              scale(discharge.log) 6.801499e-01     
    ## 5               scale(drying.logit) 7.873676e-02     
    ## 6 burn_debris1:scale(discharge.log) 5.937701e-01     
    ## 7 burn_debris2:scale(discharge.log) 1.025244e-02    *
    ## 8  burn_debris1:scale(drying.logit) 4.178292e-01     
    ## 9  burn_debris2:scale(drying.logit) 4.759063e-02    *

![](categorical_output_v2_files/figure-gfm/specCond-5.png)<!-- -->

``` r
#get_full_model_int(response.var = "specific_conductance", dataset = 2009, family = "gaussian") #int. vs per. barely winds out 
get_interaction_model_int(response.var = "specific_conductance", dataset = 2009, family = "gaussian")
```

    ## [1] "comparision of burn_debris with int/per for time bin: 1"
    ##                                                                     Estimate
    ## (Intercept)                                                             1078
    ## stream_inter_vs_per1                                                    -154
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          -158
    ## scale(preceding_yr_dry_duration)                                         -29
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      161
    ##                                                                     Std. Error
    ## (Intercept)                                                                109
    ## stream_inter_vs_per1                                                       166
    ## scale(avg_daily_discharge_for_water_year_m3_s)                              76
    ## scale(preceding_yr_dry_duration)                                            25
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)         70
    ##                                                                     t value
    ## (Intercept)                                                             9.9
    ## stream_inter_vs_per1                                                   -0.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -2.1
    ## scale(preceding_yr_dry_duration)                                       -1.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     2.3

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 879.1 (0.916) |  887.6 (0.357) | 909.3 (0.017)
    ## mod.sample_int  | lmerMod | 883.9 (0.084) |  886.5 (0.643) | 901.1 (0.983)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |   RMSE |   Sigma
    ## --------------------------------------------------------------------
    ## burn.debris.mod |      0.879 |      0.279 | 0.832 | 87.566 | 124.263
    ## mod.sample_int  |      0.887 |      0.113 | 0.873 | 98.715 | 130.310

    ## [1] "comparision of burn_debris with int/per for time bin: 2"
    ##                                                                     Estimate
    ## (Intercept)                                                           1070.1
    ## stream_inter_vs_per1                                                   160.8
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -48.0
    ## scale(preceding_yr_dry_duration)                                       105.0
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     -5.8
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 -126.6
    ##                                                                     Std. Error
    ## (Intercept)                                                              130.5
    ## stream_inter_vs_per1                                                     179.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            83.8
    ## scale(preceding_yr_dry_duration)                                          82.6
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       73.6
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     90.5
    ##                                                                     t value
    ## (Intercept)                                                             8.2
    ## stream_inter_vs_per1                                                    0.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -0.6
    ## scale(preceding_yr_dry_duration)                                        1.3
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.1
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -1.4

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model |  AIC (weights) | AICc (weights) |  BIC (weights)
    ## ----------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 1698.8 (0.160) | 1703.0 (0.051) | 1736.9 (<.001)
    ## mod.sample_int  | lmerMod | 1695.4 (0.840) | 1697.2 (0.949) | 1720.0 (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE |   Sigma
    ## ---------------------------------------------------------------------
    ## burn.debris.mod |      0.618 |      0.080 | 0.584 | 271.510 | 324.849
    ## mod.sample_int  |      0.664 |      0.037 | 0.651 | 269.216 | 316.291

    ## [1] "comparision of burn_debris with int/per for time bin: 3"
    ##                                                                     Estimate
    ## (Intercept)                                                           1008.7
    ## stream_inter_vs_per1                                                   119.0
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           4.6
    ## scale(preceding_yr_dry_duration)                                       -22.4
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -59.5
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                   -3.6
    ##                                                                     Std. Error
    ## (Intercept)                                                               92.3
    ## stream_inter_vs_per1                                                     134.5
    ## scale(avg_daily_discharge_for_water_year_m3_s)                            40.5
    ## scale(preceding_yr_dry_duration)                                          43.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)       50.4
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                     51.1
    ##                                                                     t value
    ## (Intercept)                                                            10.9
    ## stream_inter_vs_per1                                                    0.9
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          0.1
    ## scale(preceding_yr_dry_duration)                                       -0.5
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.2
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -0.1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |   Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## --------------------------------------------------------------------------
    ## burn.debris.mod | lmerMod | 956.2 (>.999) |  961.7 (>.999) | 983.2 (>.999)
    ## mod.sample_int  | lmerMod | 979.3 (<.001) |  982.3 (<.001) | 999.6 (<.001)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) |   ICC |    RMSE |   Sigma
    ## ---------------------------------------------------------------------
    ## burn.debris.mod |      0.831 |      0.339 | 0.744 | 100.659 | 134.085
    ## mod.sample_int  |      0.806 |      0.031 | 0.800 | 115.788 | 152.658

``` r
#plots
get_main_effect("specific_conductance", "burn_cat", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/specCond-6.png)<!-- -->

``` r
get_main_effect("specific_conductance", "stream_inter_vs_per", dataset = 2009)
```

![](categorical_output_v2_files/figure-gfm/specCond-7.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "specific_conductance", dataset = 2009)) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = specific_conductance, color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/specCond-8.png)<!-- -->

## Algae

- everything very significant
- year 1: burn debris diff; and as q incr so does alage, strongest in
  dry prior years
- year 2: burn derbis diff; and as q incr so does algae - no int w prior
  dry year
- year 3: no longer diff, but in bri, q incr algae in brb; stronger in
  dry prior years in brb/bri
- int vs. per slightly wins out

``` r
#invert_clean$algae_cpom_wet_wt

#only enough data to do time-step 1 and 2 

rm(burn.debris.mod.list)
model_params(response.var = "algae_cpom_wet_wt", dataset = 2013)
```

![](categorical_output_v2_files/figure-gfm/algae-1.png)<!-- -->

    ## [1] "The variance/mean is 5096.38"

``` r
#models
get_full_model(response.var = "algae_cpom_wet_wt", dataset = 2013, family = "poisson") #using possion here because negative binomial did not converge 
```

    ## [1] "full model: burn cat different?"

    ## [1] "non-linear poisson model chosen"
    ## [1] "full model"

    ##                                                             Estimate Std. Error
    ## (Intercept)                                                   -0.196      0.421
    ## burn_debris1                                                   0.797      0.231
    ## burn_debris2                                                  12.302      0.398
    ## burn_debris3                                                 -10.625      0.530
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -2.297      0.109
    ## scale(preceding_yr_dry_duration)                               0.260      0.043
    ## scale(yrs_since_burned)                                        0.733      0.066
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    2.862      0.109
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    1.753      0.102
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    2.599      0.106
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.541      0.054
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.523      0.042
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -1.307      0.042
    ## burn_debris1:scale(yrs_since_burned)                          -1.916      0.296
    ## burn_debris2:scale(yrs_since_burned)                          12.862      0.498
    ## burn_debris3:scale(yrs_since_burned)                         -26.605      0.627
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    -0.5      0.6
    ## burn_debris1                                                    3.5    6e-04
    ## burn_debris2                                                   30.9   <2e-16
    ## burn_debris3                                                  -20.0   <2e-16
    ## scale(avg_daily_discharge_for_water_year_m3_s)                -21.1   <2e-16
    ## scale(preceding_yr_dry_duration)                                6.1    9e-10
    ## scale(yrs_since_burned)                                        11.1   <2e-16
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    26.1   <2e-16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    17.1   <2e-16
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    24.5   <2e-16
    ## burn_debris1:scale(preceding_yr_dry_duration)                  10.0   <2e-16
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -12.5   <2e-16
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -30.8   <2e-16
    ## burn_debris1:scale(yrs_since_burned)                           -6.5    9e-11
    ## burn_debris2:scale(yrs_since_burned)                           25.8   <2e-16
    ## burn_debris3:scale(yrs_since_burned)                          -42.5   <2e-16
    ##                                                                
    ## (Intercept)                                                    
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            ***
    ## scale(yrs_since_burned)                                     ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               ***
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## burn_debris3:scale(preceding_yr_dry_duration)               ***
    ## burn_debris1:scale(yrs_since_burned)                        ***
    ## burn_debris2:scale(yrs_since_burned)                        ***
    ## burn_debris3:scale(yrs_since_burned)                        ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: poisson  ( log )
    ## Formula: 
    ## algae_cpom_wet_wt ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##       Inf       Inf      -Inf       Inf        90 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 1       
    ##  year   (Intercept) 1       
    ## Number of obs: 108, groups:  code, 23; year, 9
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     -0.1961  
    ##                                                burn_debris1  
    ##                                                      0.7973  
    ##                                                burn_debris2  
    ##                                                     12.3022  
    ##                                                burn_debris3  
    ##                                                    -10.6252  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     -2.2967  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                      0.2603  
    ##                                     scale(yrs_since_burned)  
    ##                                                      0.7326  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      2.8623  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      1.7529  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                      2.5986  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                      0.5408  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                     -0.5230  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                     -1.3069  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                     -1.9161  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                     12.8618  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                    -26.6048  
    ## optimizer (Nelder_Mead) convergence code: 0 (OK) ; 2250 optimizer warnings; 1 lme4 warnings

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "algae_cpom_wet_wt", dataset = 2013, family = "nb", outliers = T)
```

    ## [1] "outliers removed"

![](categorical_output_v2_files/figure-gfm/algae-2.png)<!-- -->

    ## [1] "only showing results from time 1-2"

    ## [1] "model summary for time since burned category 1"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                     1.40       0.86
    ## burn_debris1                                                   -3.80       0.95
    ## burn_debris2                                                    4.64       1.20
    ## burn_debris3                                                    1.24       0.28
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  2.65       0.16
    ## scale(preceding_yr_dry_duration)                                0.95       0.12
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.21       1.16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -22.74       0.90
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     3.06       0.36
    ## burn_debris2:scale(preceding_yr_dry_duration)                  23.73       1.07
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -1.78       0.65
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                     1.6    0.103
    ## burn_debris1                                                   -4.0    6e-05
    ## burn_debris2                                                    3.9    1e-04
    ## burn_debris3                                                    4.4    1e-05
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 16.3   <2e-16
    ## scale(preceding_yr_dry_duration)                                7.9    3e-15
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -0.2    0.858
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -25.1   <2e-16
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     8.6   <2e-16
    ## burn_debris2:scale(preceding_yr_dry_duration)                  22.1   <2e-16
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -2.7    0.006
    ##                                                                
    ## (Intercept)                                                    
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## burn_debris3:scale(preceding_yr_dry_duration)               ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/algae-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"
    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    3.016      1.193
    ## burn_debris1                                                   0.378      0.823
    ## burn_debris2                                                   0.036      0.986
    ## burn_debris3                                                   3.257      1.389
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 4.280      1.567
    ## scale(preceding_yr_dry_duration)                               1.055      0.539
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -2.768      1.589
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    3.293      1.933
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -3.660      1.549
    ## burn_debris1:scale(preceding_yr_dry_duration)                 -0.979      0.611
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -1.694      0.826
    ##                                                             z value Pr(>|z|)   
    ## (Intercept)                                                     2.5    0.011 * 
    ## burn_debris1                                                    0.5    0.645   
    ## burn_debris2                                                    0.0    0.971   
    ## burn_debris3                                                    2.3    0.019 * 
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  2.7    0.006 **
    ## scale(preceding_yr_dry_duration)                                2.0    0.050 . 
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.7    0.082 . 
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.7    0.088 . 
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -2.4    0.018 * 
    ## burn_debris1:scale(preceding_yr_dry_duration)                  -1.6    0.109   
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -2.1    0.040 * 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/algae-4.png)<!-- -->

``` r
#get_full_model_int(response.var = "algae_cpom_wet_wt", dataset = 2013, family = "gaussian")
#get_interaction_model_int(response.var = "algae_cpom_wet_wt", dataset = 2013, family = "nb")


get_main_effect("algae_cpom_wet_wt", "burn_cat", dataset = 2013)
```

![](categorical_output_v2_files/figure-gfm/algae-5.png)<!-- -->

``` r
get_main_effect("algae_cpom_wet_wt", "stream_inter_vs_per", dataset = 2013)
```

![](categorical_output_v2_files/figure-gfm/algae-6.png)<!-- -->

``` r
ggplot(data = get_model_df(response.var = "algae_cpom_wet_wt", dataset = 2013)) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = algae_cpom_wet_wt, color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/algae-7.png)<!-- -->

## Leaf CPOM

- full model has many interactions, and yrs since burned is significant
- y1: bdf different, main effect of Q and dry sig; bdf \* q = dry (can’t
  tell from plots), Q decrease?
- y2: burn debris; bri q +dry; brb dry; bdf q (Q incr, more extreme when
  dry), Q incr on interactin plots, but not from data
- y3: bri/brb q = Dry (q incr, more extrme when dry)

``` r
rm(burn.debris.mod.list)
model_params(response.var = "leaf_cpom_wet_wt", dataset = 2013)
```

![](categorical_output_v2_files/figure-gfm/leaf-1.png)<!-- -->

    ## [1] "The variance/mean is 99.41"

``` r
#models
get_full_model(response.var = "leaf_cpom_wet_wt", dataset = 2013, family = "poisson")
```

    ## [1] "full model: burn cat different?"

    ## [1] "non-linear poisson model chosen"
    ## [1] "full model"

    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    3.639      0.414
    ## burn_debris1                                                   0.619      0.231
    ## burn_debris2                                                   3.896      0.465
    ## burn_debris3                                                  -5.738      0.854
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 1.036      0.134
    ## scale(preceding_yr_dry_duration)                              -0.034      0.063
    ## scale(yrs_since_burned)                                        0.205      0.061
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.931      0.130
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -1.549      0.139
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -1.078      0.149
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.190      0.069
    ## burn_debris2:scale(preceding_yr_dry_duration)                  0.029      0.075
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -0.011      0.103
    ## burn_debris1:scale(yrs_since_burned)                           0.286      0.255
    ## burn_debris2:scale(yrs_since_burned)                           6.922      0.604
    ## burn_debris3:scale(yrs_since_burned)                          -7.448      1.193
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                     8.8   <2e-16
    ## burn_debris1                                                    2.7    0.007
    ## burn_debris2                                                    8.4   <2e-16
    ## burn_debris3                                                   -6.7    2e-11
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  7.7    1e-14
    ## scale(preceding_yr_dry_duration)                               -0.5    0.584
    ## scale(yrs_since_burned)                                         3.3    8e-04
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -7.2    7e-13
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)   -11.2   <2e-16
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    -7.3    4e-13
    ## burn_debris1:scale(preceding_yr_dry_duration)                   2.8    0.006
    ## burn_debris2:scale(preceding_yr_dry_duration)                   0.4    0.696
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -0.1    0.914
    ## burn_debris1:scale(yrs_since_burned)                            1.1    0.262
    ## burn_debris2:scale(yrs_since_burned)                           11.5   <2e-16
    ## burn_debris3:scale(yrs_since_burned)                           -6.2    4e-10
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ** 
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                               
    ## scale(yrs_since_burned)                                     ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               ** 
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)                  
    ## burn_debris1:scale(yrs_since_burned)                           
    ## burn_debris2:scale(yrs_since_burned)                        ***
    ## burn_debris3:scale(yrs_since_burned)                        ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## Generalized linear mixed model fit by maximum likelihood (Laplace
    ##   Approximation) [glmerMod]
    ##  Family: poisson  ( log )
    ## Formula: 
    ## leaf_cpom_wet_wt ~ burn_debris * scale(avg_daily_discharge_for_water_year_m3_s) +  
    ##     burn_debris * scale(preceding_yr_dry_duration) + burn_debris *  
    ##     scale(yrs_since_burned) + (1 | code) + (1 | year)
    ##    Data: model_df
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##       Inf       Inf      -Inf       Inf        90 
    ## Random effects:
    ##  Groups Name        Std.Dev.
    ##  code   (Intercept) 1       
    ##  year   (Intercept) 1       
    ## Number of obs: 108, groups:  code, 23; year, 9
    ## Fixed Effects:
    ##                                                 (Intercept)  
    ##                                                     3.63920  
    ##                                                burn_debris1  
    ##                                                     0.61940  
    ##                                                burn_debris2  
    ##                                                     3.89613  
    ##                                                burn_debris3  
    ##                                                    -5.73798  
    ##              scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                     1.03593  
    ##                            scale(preceding_yr_dry_duration)  
    ##                                                    -0.03446  
    ##                                     scale(yrs_since_burned)  
    ##                                                     0.20474  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -0.93086  
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -1.54947  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)  
    ##                                                    -1.07788  
    ##               burn_debris1:scale(preceding_yr_dry_duration)  
    ##                                                     0.18969  
    ##               burn_debris2:scale(preceding_yr_dry_duration)  
    ##                                                     0.02924  
    ##               burn_debris3:scale(preceding_yr_dry_duration)  
    ##                                                    -0.01108  
    ##                        burn_debris1:scale(yrs_since_burned)  
    ##                                                     0.28633  
    ##                        burn_debris2:scale(yrs_since_burned)  
    ##                                                     6.92206  
    ##                        burn_debris3:scale(yrs_since_burned)  
    ##                                                    -7.44787  
    ## optimizer (Nelder_Mead) convergence code: 0 (OK) ; 3250 optimizer warnings; 1 lme4 warnings

``` r
burn.debris.mod.list <- get_interaction_plots(response.var = "leaf_cpom_wet_wt", dataset = 2013, family = "poisson")
```

![](categorical_output_v2_files/figure-gfm/leaf-2.png)<!-- -->

    ## [1] "only showing results from time 1-2"

    ## [1] "model summary for time since burned category 1"

    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.076      0.482
    ## burn_debris1                                                  -0.325      0.783
    ## burn_debris2                                                  -0.688      0.689
    ## burn_debris3                                                  -1.146      0.158
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 0.394      0.117
    ## scale(preceding_yr_dry_duration)                              -0.261      0.071
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    0.578      0.602
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    1.322      7.036
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)    1.484      0.206
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -1.572      7.430
    ## burn_debris3:scale(preceding_yr_dry_duration)                 -2.173      0.267
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                     8.5   <2e-16
    ## burn_debris1                                                   -0.4      0.7
    ## burn_debris2                                                   -1.0      0.3
    ## burn_debris3                                                   -7.2    4e-13
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  3.4    7e-04
    ## scale(preceding_yr_dry_duration)                               -3.7    2e-04
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)     1.0      0.3
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     0.2      0.9
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)     7.2    6e-13
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -0.2      0.8
    ## burn_debris3:scale(preceding_yr_dry_duration)                  -8.1    4e-16
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                   
    ## burn_debris2                                                   
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            ***
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(preceding_yr_dry_duration)                  
    ## burn_debris3:scale(preceding_yr_dry_duration)               ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/leaf-3.png)<!-- -->

    ## [1] "model summary for time since burned category 2"

    ##                                                             Estimate Std. Error
    ## (Intercept)                                                    4.582      0.420
    ## burn_debris1                                                  -1.026      0.233
    ## burn_debris2                                                  -1.263      0.265
    ## burn_debris3                                                  -1.778      0.268
    ## scale(avg_daily_discharge_for_water_year_m3_s)                 1.303      0.145
    ## scale(preceding_yr_dry_duration)                              -0.106      0.061
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.986      0.115
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)    0.450      0.257
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -1.867      0.168
    ## burn_debris1:scale(preceding_yr_dry_duration)                  0.515      0.073
    ## burn_debris2:scale(preceding_yr_dry_duration)                 -0.500      0.115
    ##                                                             z value Pr(>|z|)
    ## (Intercept)                                                    10.9   <2e-16
    ## burn_debris1                                                   -4.4    1e-05
    ## burn_debris2                                                   -4.8    2e-06
    ## burn_debris3                                                   -6.6    3e-11
    ## scale(avg_daily_discharge_for_water_year_m3_s)                  9.0   <2e-16
    ## scale(preceding_yr_dry_duration)                               -1.7     0.08
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s)    -8.6   <2e-16
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s)     1.8     0.08
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s)   -11.1   <2e-16
    ## burn_debris1:scale(preceding_yr_dry_duration)                   7.1    2e-12
    ## burn_debris2:scale(preceding_yr_dry_duration)                  -4.4    1e-05
    ##                                                                
    ## (Intercept)                                                 ***
    ## burn_debris1                                                ***
    ## burn_debris2                                                ***
    ## burn_debris3                                                ***
    ## scale(avg_daily_discharge_for_water_year_m3_s)              ***
    ## scale(preceding_yr_dry_duration)                            .  
    ## burn_debris1:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris2:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## burn_debris3:scale(avg_daily_discharge_for_water_year_m3_s) ***
    ## burn_debris1:scale(preceding_yr_dry_duration)               ***
    ## burn_debris2:scale(preceding_yr_dry_duration)               ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

![](categorical_output_v2_files/figure-gfm/leaf-4.png)<!-- -->

``` r
get_interaction_model_int(response.var = "leaf_cpom_wet_wt", dataset = 2013, family = "poisson")
```

    ## [1] "only showing results from time 1-2"

    ## [1] "comparision of burn_debris with int/per for time bin: 1"

    ##                                                                     Estimate
    ## (Intercept)                                                            3.594
    ## stream_inter_vs_per1                                                   0.101
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.249
    ## scale(preceding_yr_dry_duration)                                      -0.237
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)   -0.274
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.492
    ## stream_inter_vs_per1                                                     0.550
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.110
    ## scale(preceding_yr_dry_duration)                                         0.077
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.156
    ##                                                                     z value
    ## (Intercept)                                                             7.3
    ## stream_inter_vs_per1                                                    0.2
    ## scale(avg_daily_discharge_for_water_year_m3_s)                          2.3
    ## scale(preceding_yr_dry_duration)                                       -3.1
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    -1.8
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                            3e-13
    ## stream_inter_vs_per1                                                   0.855
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         0.024
    ## scale(preceding_yr_dry_duration)                                       0.002
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.078
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                      *  
    ## scale(preceding_yr_dry_duration)                                    ** 
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s) .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod |   Inf (>.999) |    Inf (>.999) |   Inf (>.999)
    ## mod.sample_int  | glmerMod |   Inf (>.999) |    Inf (>.999) |   Inf (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) | ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ----------------------------------------------------------------------------------------------
    ## burn.debris.mod |          1 |      0.241 |   1 | 29.614 |     1 |      -Inf |           0.042
    ## mod.sample_int  |          1 |      0.030 |   1 | 33.936 |     1 |      -Inf |           0.088

    ## [1] "comparision of burn_debris with int/per for time bin: 2"

    ##                                                                     Estimate
    ## (Intercept)                                                            3.713
    ## stream_inter_vs_per1                                                  -0.487
    ## scale(avg_daily_discharge_for_water_year_m3_s)                        -0.081
    ## scale(preceding_yr_dry_duration)                                       0.485
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    0.033
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 -0.476
    ##                                                                     Std. Error
    ## (Intercept)                                                              0.435
    ## stream_inter_vs_per1                                                     0.438
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.078
    ## scale(preceding_yr_dry_duration)                                         0.044
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.049
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                    0.052
    ##                                                                     z value
    ## (Intercept)                                                             8.5
    ## stream_inter_vs_per1                                                   -1.1
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         -1.0
    ## scale(preceding_yr_dry_duration)                                       11.0
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)     0.7
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                  -9.1
    ##                                                                     Pr(>|z|)
    ## (Intercept)                                                           <2e-16
    ## stream_inter_vs_per1                                                     0.3
    ## scale(avg_daily_discharge_for_water_year_m3_s)                           0.3
    ## scale(preceding_yr_dry_duration)                                      <2e-16
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)      0.5
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)                 <2e-16
    ##                                                                        
    ## (Intercept)                                                         ***
    ## stream_inter_vs_per1                                                   
    ## scale(avg_daily_discharge_for_water_year_m3_s)                         
    ## scale(preceding_yr_dry_duration)                                    ***
    ## stream_inter_vs_per1:scale(avg_daily_discharge_for_water_year_m3_s)    
    ## stream_inter_vs_per1:scale(preceding_yr_dry_duration)               ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## # Comparison of Model Performance Indices
    ## 
    ## Name            |    Model | AIC (weights) | AICc (weights) | BIC (weights)
    ## ---------------------------------------------------------------------------
    ## burn.debris.mod | glmerMod |   Inf (>.999) |    Inf (>.999) |   Inf (>.999)
    ## mod.sample_int  | glmerMod |   Inf (>.999) |    Inf (>.999) |   Inf (>.999)
    ## 
    ## Name            | R2 (cond.) | R2 (marg.) | ICC |   RMSE | Sigma | Score_log | Score_spherical
    ## ----------------------------------------------------------------------------------------------
    ## burn.debris.mod |          1 |      0.276 |   1 | 35.409 |     1 |      -Inf |           0.066
    ## mod.sample_int  |          1 |      0.040 |   1 | 40.060 |     1 |      -Inf |           0.058

``` r
ggplot(data = get_model_df(response.var = "leaf_cpom_wet_wt", dataset = 2013)) + geom_point(aes(x = avg_daily_discharge_for_water_year_m3_s, y = leaf_cpom_wet_wt, color = preceding_yr_dry_duration)) + 
  facet_grid(year_cat~burn_cat) + labs(x = "avg Q", color = "dry") + 
  scale_x_continuous(n.breaks = 3) + guides(x = guide_axis(angle = 45)) +
  theme_bw()
```

![](categorical_output_v2_files/figure-gfm/leaf-5.png)<!-- -->
