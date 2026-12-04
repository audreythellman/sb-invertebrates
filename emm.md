emm_comparisons
================
Audrey Thellman
2026-12-04

``` r
library(readxl)
library(tidyverse)
library(DHARMa)
library(glmmTMB)
library(emmeans)
library(lme4)
library(knitr)
library(kableExtra)
```

``` r
## view the data 
sheet_names <- gsub(" ", "_", excel_sheets("data/final fire dryad spreadsheets.xlsx"))

alldata <- lapply(1:10, function(num) {
  read_excel("data/final fire dryad spreadsheets.xlsx", sheet = num)
})

names(alldata) <- sheet_names
uni_2009 <- alldata[["Stream_variables_Uni_9-23"]]
uni_2013 <- alldata[['Stream_variables_Uni_13-23']] #cpom and algae and more inverts
uni_2013$`Yrs burn debris` <- as.numeric(uni_2013$`Yrs burn debris`)
uni_readme <- alldata['README_Stream_variablesUni_9-23']

uni_2009$dataset <- 2009
uni_2013$dataset <- 2013

## data from bart difiore 

## clean the data & add in burn categories 
invert <- full_join(uni_2009, uni_2013) %>%
  janitor::clean_names() %>% 
  mutate(burn_cat = case_when(
  burn_debris == 0 ~ "un", 
  burn_debris == 1 ~ "bri", 
  burn_debris == 2 ~ "brb", 
  burn_debris == 3 ~ "bdf"
)) 

invert.yrs <- 
  invert %>% 
  mutate(burn_cat = as.factor(burn_cat)) %>%
  mutate(year_cat = ifelse(yrs_since_burned <= 1.1, "0.1-1.1", 
                             ifelse(yrs_since_burned >1.1 & yrs_since_burned <= 8.9, "1.7-8.9", 
                                    #what happened to 1.1 to 1.7 
                                    ifelse(yrs_since_burned > 8.9, "10+", "undf"))),
         year_cat_numeric = case_when(yrs_since_burned <= 1.1 ~ 1, 
                                        yrs_since_burned > 1.1 & yrs_since_burned <= 8.9 ~ 2, 
                                        yrs_since_burned > 8.9 ~ 3), 
           year = as.factor(year), 
           code = as.factor(code)) 
```

## emmeans comparison

Emmeans comparison for total inverts, collector filterer grazer,
predator, shredder, and collector gatherer

``` r
traits <- c( "total_inverts", "collector_filterer", "grazer", "predator", "shredder", "collector_gatherer")

t.predictors <- c("code", "year","burn_debris", "avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration", "year_cat_numeric")

t.for_filter <- c( t.predictors, traits)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  mutate(across(all_of(traits), \(x) round(x, 0)), 
         across(all_of(traits), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(total_inverts:collector_gatherer) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) 

df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 

m1 <- glmer(value ~ burn_debris*category + scale(discharge) + scale(preceding_yr_dry_duration) + (1|code) + (1|year), df, family = "poisson")
# summary(m1)
# model_checks <- DHARMa::simulateResiduals(m1)
# plot(model_checks)

m2 <- glmmTMB::glmmTMB(value ~ burn_debris*category + burn_debris*scale(discharge) + burn_debris*scale(preceding_yr_dry_duration) + (1|code) + (1|year), df, family = nbinom2(link = "log"))
#summary(m2)
# model_checks <- DHARMa::simulateResiduals(m2, re.form = NULL)
# plot(model_checks)
# testResiduals(model_checks)

m3 <- glmmTMB(value ~ burn_debris*category + scale(discharge) + scale(preceding_yr_dry_duration) + (1|code) + (1|year), df, family = nbinom1(link = "log"))
# summary(m3)
# model_checks <- DHARMa::simulateResiduals(m3)
# plot(model_checks)
# testResiduals(model_checks)


#trout|category 
m.emm <- emmeans::emmeans (m2,  ~ burn_debris|category)
summary(m.emm, type = "response", infer = T)
```

    ## category = collector_filterer:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0              0.389   0.114 Inf     0.218     0.691    1  -3.215  0.0013
    ##  1              1.842   0.407 Inf     1.194     2.841    1   2.762  0.0057
    ##  2              2.938   0.808 Inf     1.714     5.036    1   3.918 <0.0001
    ##  3             26.893   8.820 Inf    14.141    51.146    1  10.037 <0.0001
    ## 
    ## category = collector_gatherer:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0            101.726  21.400 Inf    67.362   153.620    1  21.978 <0.0001
    ##  1            142.651  27.000 Inf    98.477   206.638    1  26.236 <0.0001
    ##  2            639.094 151.000 Inf   401.957  1016.131    1  27.305 <0.0001
    ##  3           1280.671 402.000 Inf   691.812  2370.758    1  22.772 <0.0001
    ## 
    ## category = grazer:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0             47.296  10.000 Inf    31.215    71.661    1  18.190 <0.0001
    ##  1            101.186  19.300 Inf    69.632   147.040    1  24.212 <0.0001
    ##  2            444.224 111.000 Inf   272.681   723.684    1  24.483 <0.0001
    ##  3            200.115  62.800 Inf   108.212   370.071    1  16.893 <0.0001
    ## 
    ## category = predator:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0            233.957  48.700 Inf   155.632   351.699    1  26.229 <0.0001
    ##  1            224.876  41.700 Inf   156.319   323.500    1  29.188 <0.0001
    ##  2            306.566  73.800 Inf   191.288   491.316    1  23.792 <0.0001
    ##  3            134.977  41.100 Inf    74.290   245.240    1  16.100 <0.0001
    ## 
    ## category = shredder:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0            125.350  26.300 Inf    83.065   189.161    1  23.011 <0.0001
    ##  1            113.404  22.200 Inf    77.300   166.371    1  24.194 <0.0001
    ##  2             58.459  14.900 Inf    35.520    96.211    1  16.005 <0.0001
    ##  3             15.010   4.870 Inf     7.951    28.338    1   8.355 <0.0001
    ## 
    ## category = total_inverts:
    ##  burn_debris response      SE  df asymp.LCL asymp.UCL null z.ratio p.value
    ##  0            524.584 109.000 Inf   348.896   788.739    1  30.097 <0.0001
    ##  1            546.179 100.000 Inf   380.921   783.131    1  34.282 <0.0001
    ##  2           1215.704 282.000 Inf   771.471  1915.738    1  30.612 <0.0001
    ##  3           1461.366 455.000 Inf   794.160  2689.119    1  23.420 <0.0001
    ## 
    ## Confidence level used: 0.95 
    ## Intervals are back-transformed from the log scale 
    ## Tests are performed on the log scale

``` r
confint(m.emm)
```

    ## category = collector_filterer:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0           -0.945 0.294 Inf    -1.522    -0.369
    ##  1            0.611 0.221 Inf     0.177     1.044
    ##  2            1.078 0.275 Inf     0.539     1.617
    ##  3            3.292 0.328 Inf     2.649     3.935
    ## 
    ## category = collector_gatherer:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0            4.622 0.210 Inf     4.210     5.034
    ##  1            4.960 0.189 Inf     4.590     5.331
    ##  2            6.460 0.237 Inf     5.996     6.924
    ##  3            7.155 0.314 Inf     6.539     7.771
    ## 
    ## category = grazer:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0            3.856 0.212 Inf     3.441     4.272
    ##  1            4.617 0.191 Inf     4.243     4.991
    ##  2            6.096 0.249 Inf     5.608     6.584
    ##  3            5.299 0.314 Inf     4.684     5.914
    ## 
    ## category = predator:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0            5.455 0.208 Inf     5.047     5.863
    ##  1            5.416 0.186 Inf     5.052     5.779
    ##  2            5.725 0.241 Inf     5.254     6.197
    ##  3            4.905 0.305 Inf     4.308     5.502
    ## 
    ## category = shredder:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0            4.831 0.210 Inf     4.420     5.243
    ##  1            4.731 0.196 Inf     4.348     5.114
    ##  2            4.068 0.254 Inf     3.570     4.567
    ##  3            2.709 0.324 Inf     2.073     3.344
    ## 
    ## category = total_inverts:
    ##  burn_debris emmean    SE  df asymp.LCL asymp.UCL
    ##  0            6.263 0.208 Inf     5.855     6.670
    ##  1            6.303 0.184 Inf     5.943     6.663
    ##  2            7.103 0.232 Inf     6.648     7.558
    ##  3            7.287 0.311 Inf     6.677     7.897
    ## 
    ## Results are given on the log (not the response) scale. 
    ## Confidence level used: 0.95

``` r
df.emm<- emmeans::contrast(m.emm, "pairwise", type = "response", infer = T, adjust = "bonferroni") %>%
  broom::tidy(conf.int = T) %>%
  mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))

options(width = 1000)
print(df.emm) 
```

    ## # A tibble: 36 × 13
    ##    category           term        contrast                    null.value  ratio std.error    df conf.low conf.high  null statistic adj.p.value p.fct      
    ##    <chr>              <chr>       <chr>                            <dbl>  <dbl>     <dbl> <dbl>    <dbl>     <dbl> <dbl>     <dbl>       <dbl> <chr>      
    ##  1 collector_filterer burn_debris burn_debris0 / burn_debris1          0 0.211    0.0743    Inf  0.0833     0.534      1     -4.42    5.99e- 5 significant
    ##  2 collector_filterer burn_debris burn_debris0 / burn_debris2          0 0.132    0.0525    Inf  0.0464     0.377      1     -5.10    2.05e- 6 significant
    ##  3 collector_filterer burn_debris burn_debris0 / burn_debris3          0 0.0144   0.00600   Inf  0.00483    0.0432     1    -10.2     1.25e-23 significant
    ##  4 collector_filterer burn_debris burn_debris1 / burn_debris2          0 0.627    0.216     Inf  0.253      1.55       1     -1.36    1   e+ 0 NS         
    ##  5 collector_filterer burn_debris burn_debris1 / burn_debris3          0 0.0685   0.0266    Inf  0.0246     0.191      1     -6.90    3.10e-11 significant
    ##  6 collector_filterer burn_debris burn_debris2 / burn_debris3          0 0.109    0.0461    Inf  0.0358     0.333      1     -5.24    9.47e- 7 significant
    ##  7 collector_gatherer burn_debris burn_debris0 / burn_debris1          0 0.713    0.192     Inf  0.351      1.45       1     -1.26    1   e+ 0 NS         
    ##  8 collector_gatherer burn_debris burn_debris0 / burn_debris2          0 0.159    0.0476    Inf  0.0723     0.350      1     -6.14    4.87e- 9 significant
    ##  9 collector_gatherer burn_debris burn_debris0 / burn_debris3          0 0.0794   0.0284    Inf  0.0309     0.204      1     -7.08    8.42e-12 significant
    ## 10 collector_gatherer burn_debris burn_debris1 / burn_debris2          0 0.223    0.0645    Inf  0.104      0.478      1     -5.19    1.25e- 6 significant
    ## # ℹ 26 more rows

``` r
# df.emm$category.1 <- stringr::word(df.emm$contrast, -1)
# df.emm$category.2 <- stringr::word(df.emm$contrast, 2)
df.emm$response.1 <- stringr::word(df.emm$contrast, 1)
df.emm$response.2 <- stringr::word(df.emm$contrast, 3) #used to be 3 
#df.emm$match <- ifelse(df.emm$category.1 == df.emm$category.2, 1, 0)

#for non-normal distributions 
emm.plot.1 <- function(r1, r2, title) {
  # r1 = "burn_debris0"
  # r2 = "burn_debris3"
  # title = "unburned / burned, debris flow"
  p1 <- ggplot(data = df.emm %>% dplyr::filter(response.1 == r1, 
                                         response.2 == r2  
                                       #  match == 1
                                         ), 
         aes(x = category, y = ratio))+ #forcats::fct_reorder(category, ratio)
  geom_linerange(aes(ymin = conf.low, ymax = conf.high))+
  geom_point(aes(fill = p.fct), pch = 21, size = 2, show.legend = F)+
  scale_fill_manual(values = c("white", "black"))+
  coord_flip()+
  geom_hline(yintercept = 1, linetype = 4)+
  labs(x = element_blank(), y = paste0("Log ratio\n(" ,title,")"))+
  theme_bw()
  return(p1)}


b1 <- emm.plot.1(r1 = "burn_debris0", r2 = "burn_debris1", "BRI / UN")
b2 <- emm.plot.1(r1 = "burn_debris0", r2 = "burn_debris2", "BRB / UN")
b3 <- emm.plot.1(r1 = "burn_debris0", r2 = "burn_debris3", "BDF / UN")
b4 <- emm.plot.1(r1 = "burn_debris1", r2 = "burn_debris2", "BRB / BRI")
b5 <- emm.plot.1(r1 = "burn_debris1", r2 = "burn_debris3", "BDF / BRI")
b6 <- emm.plot.1(r1 = "burn_debris2", r2 = "burn_debris3", "BDF / BRB")

cowplot::plot_grid(b1, b2, b3,b4, b5,b6,   nrow = 2, align = "h", labels = "AUTO")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

![](emm_files/figure-gfm/emm-1.png)<!-- -->

``` r
#ggsave("bio_glmm_contrasts_v2.png", width = 8, height = 5, units = "in", dpi = 300)
# dev.off()
```

## index

for evennes, richness, biotic index, thermal index

``` r
traits <- c("pielous_j","rarefied_richness", "biotic_index", "thermal_index")

t.predictors <- c("code", "year","burn_debris", "avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration", "year_cat_numeric")

t.for_filter <- c( t.predictors, traits)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>% #commented out bc in linear model, do not need 
  # mutate(across(all_of(traits), \(x) round(x, 0)), 
  #        across(all_of(traits), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(pielous_j:thermal_index) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) #un = ref 

df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 

m1 <- lmer(value ~ burn_debris*category + burn_debris*scale(discharge) + burn_debris*scale(preceding_yr_dry_duration) + (1|code) + (1|year), df)
```

    ## boundary (singular) fit: see help('isSingular')

``` r
# summary(m1)
# model_checks <- DHARMa::simulateResiduals(m1)
# plot(model_checks)

#trout|category 
m.emm <- emmeans::emmeans (m1,  ~ burn_debris|category)
summary(m.emm, type = "response", infer = T)
```

    ## category = biotic_index:
    ##  burn_debris emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0            5.449 0.292 210.2   4.8732     6.03  18.640 <0.0001
    ##  1            6.065 0.264 114.3   5.5419     6.59  22.971 <0.0001
    ##  2            7.593 0.340  94.6   6.9181     8.27  22.349 <0.0001
    ##  3            6.855 0.458 360.9   5.9539     7.76  14.963 <0.0001
    ## 
    ## category = pielous_j:
    ##  burn_debris emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0            0.673 0.292 210.2   0.0969     1.25   2.303  0.0223
    ##  1            0.711 0.264 114.3   0.1880     1.23   2.693  0.0081
    ##  2            0.560 0.340  94.6  -0.1147     1.23   1.648  0.1027
    ##  3            0.757 0.458 360.9  -0.1442     1.66   1.652  0.0995
    ## 
    ## category = rarefied_richness:
    ##  burn_debris emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0           13.844 0.292 210.2  13.2674    14.42  47.353 <0.0001
    ##  1           12.579 0.264 114.3  12.0563    13.10  47.645 <0.0001
    ##  2           11.539 0.340  94.6  10.8649    12.21  33.966 <0.0001
    ##  3           10.912 0.458 360.9  10.0115    11.81  23.819 <0.0001
    ## 
    ## category = thermal_index:
    ##  burn_debris emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0           16.347 0.292 210.2  15.7705    16.92  55.915 <0.0001
    ##  1           17.187 0.264 114.3  16.6641    17.71  65.098 <0.0001
    ##  2           18.717 0.340  94.6  18.0424    19.39  55.093 <0.0001
    ##  3           20.037 0.458 360.9  19.1359    20.94  43.736 <0.0001
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
confint(m.emm)
```

    ## category = biotic_index:
    ##  burn_debris emmean    SE    df lower.CL upper.CL
    ##  0            5.449 0.292 210.2   4.8732     6.03
    ##  1            6.065 0.264 114.3   5.5419     6.59
    ##  2            7.593 0.340  94.6   6.9181     8.27
    ##  3            6.855 0.458 360.9   5.9539     7.76
    ## 
    ## category = pielous_j:
    ##  burn_debris emmean    SE    df lower.CL upper.CL
    ##  0            0.673 0.292 210.2   0.0969     1.25
    ##  1            0.711 0.264 114.3   0.1880     1.23
    ##  2            0.560 0.340  94.6  -0.1147     1.23
    ##  3            0.757 0.458 360.9  -0.1442     1.66
    ## 
    ## category = rarefied_richness:
    ##  burn_debris emmean    SE    df lower.CL upper.CL
    ##  0           13.844 0.292 210.2  13.2674    14.42
    ##  1           12.579 0.264 114.3  12.0563    13.10
    ##  2           11.539 0.340  94.6  10.8649    12.21
    ##  3           10.912 0.458 360.9  10.0115    11.81
    ## 
    ## category = thermal_index:
    ##  burn_debris emmean    SE    df lower.CL upper.CL
    ##  0           16.347 0.292 210.2  15.7705    16.92
    ##  1           17.187 0.264 114.3  16.6641    17.71
    ##  2           18.717 0.340  94.6  18.0424    19.39
    ##  3           20.037 0.458 360.9  19.1359    20.94
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
#adjust = "bonferroni"
df.emm<- emmeans::contrast(m.emm, "pairwise", type = "response", infer = T, 
                           adjust = "bonferroni") %>%
  broom::tidy(conf.int = T) %>%
  mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))

options(width = 1000)
print(df.emm)  
```

    ## # A tibble: 24 × 12
    ##    category     term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>        <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 biotic_index burn_debris burn_debris0 - burn_debris1          0  -0.615      0.390  246.   -1.65     0.421    -1.58     0.694     NS         
    ##  2 biotic_index burn_debris burn_debris0 - burn_debris2          0  -2.14       0.442  191.   -3.32    -0.964    -4.84     0.0000157 significant
    ##  3 biotic_index burn_debris burn_debris0 - burn_debris3          0  -1.41       0.525  443.   -2.80    -0.0149   -2.68     0.0460    significant
    ##  4 biotic_index burn_debris burn_debris1 - burn_debris2          0  -1.53       0.429  115.   -2.68    -0.376    -3.56     0.00323   significant
    ##  5 biotic_index burn_debris burn_debris1 - burn_debris3          0  -0.790      0.522  409.   -2.18     0.595    -1.51     0.788     NS         
    ##  6 biotic_index burn_debris burn_debris2 - burn_debris3          0   0.738      0.568  277.   -0.772    2.25      1.30     1         NS         
    ##  7 pielous_j    burn_debris burn_debris0 - burn_debris1          0  -0.0378     0.390  246.   -1.07     0.999    -0.0970   1         NS         
    ##  8 pielous_j    burn_debris burn_debris0 - burn_debris2          0   0.113      0.442  191.   -1.07     1.29      0.256    1         NS         
    ##  9 pielous_j    burn_debris burn_debris0 - burn_debris3          0  -0.0836     0.525  443.   -1.47     1.31     -0.159    1         NS         
    ## 10 pielous_j    burn_debris burn_debris1 - burn_debris2          0   0.151      0.429  115.   -1.00     1.30      0.352    1         NS         
    ## # ℹ 14 more rows

``` r
df.emm$response.1 <- stringr::word(df.emm$contrast, 1)
df.emm$response.2 <- stringr::word(df.emm$contrast, 3)


#for gaussian distribution 
emm.plot.2 <- function(r1, r2, title) {
  # r1 = "burn_debris0"
  # r2 = "burn_debris3"
  # title = "unburned / burned, debris flow"
  p1 <- ggplot(data = df.emm %>% dplyr::filter(response.1 == r1, 
                                         response.2 == r2), 
         aes(x = category, y = estimate))+ #forcats::fct_reorder(category, ratio)
  geom_linerange(aes(ymin = conf.low, ymax = conf.high))+
  geom_point(aes(fill = p.fct), pch = 21, size = 2, show.legend = F)+
  scale_fill_manual(values = c("white", "black"))+
  coord_flip()+
  geom_hline(yintercept = 1, linetype = 4)+
  labs(x = element_blank(), y = paste0("Log ratio\n(" ,title,")"))+
  theme_bw()
  return(p1)}

b1 <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris1", "UN / BRI")
b2 <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris2", "UN / BRB")
b3 <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris3", "UN / BDF")
b4 <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris2", "BRI / BRB")
b5 <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris3", "BRI / BDF")
b6 <- emm.plot.2(r1 = "burn_debris2", r2 = "burn_debris3", "BRB / BDF")

cowplot::plot_grid(b1, b2, b3,b4, b5,b6,   nrow = 2, align = "h", labels = "AUTO")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

![](emm_files/figure-gfm/emm%20indicies-1.png)<!-- -->

``` r
#ggsave("index_glmm_contrasts_v2.png", width = 8, height = 5, units = "in", dpi = 300)
```

## abotic factors

for avg max depth, avg sed depth, do percent, conductivity, etc.

``` r
#need to individually scale values within their own categories 


#separated traits into three categories according to the data types and distributions 

#"conductivity", temporarily remove conductivity 
traits <- c("avg_max_depth","avg_sed_depth", "do_percent","conductivity", "temperature_o_c")

traits.2 <- c("leaf_cpom_wet_wt", "algae_cpom_wet_wt", "avg_percent_canopy_cover")



t.predictors <- c("code", "year","burn_debris", "avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration", "year_cat_numeric")

##view abiotic distributions 
lapply(1:5, function(i) {
  ggplot(invert.yrs, aes(x = eval(as.name(traits[i])))) + 
    geom_histogram(fill = "white", color = "black") + 
    geom_density(color = "blue") + 
    xlab(traits[i]) + facet_grid(~dataset) + theme_classic() + 
    labs(title = traits[i])
})
```

    ## [[1]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](emm_files/figure-gfm/emm%20abiotic-1.png)<!-- -->

    ## 
    ## [[2]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

    ## Warning: Removed 6 rows containing non-finite outside the scale range (`stat_bin()`).

    ## Warning: Removed 6 rows containing non-finite outside the scale range (`stat_density()`).

![](emm_files/figure-gfm/emm%20abiotic-2.png)<!-- -->

    ## 
    ## [[3]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](emm_files/figure-gfm/emm%20abiotic-3.png)<!-- -->

    ## 
    ## [[4]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](emm_files/figure-gfm/emm%20abiotic-4.png)<!-- -->

    ## 
    ## [[5]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](emm_files/figure-gfm/emm%20abiotic-5.png)<!-- -->

``` r
lapply(1:3, function(i) {
  ggplot(invert.yrs, aes(x = eval(as.name(traits.2[i])))) + 
    geom_histogram(fill = "white", color = "black") + 
    geom_density(color = "blue") + 
    xlab(traits.2[i]) + facet_grid(~dataset) + theme_classic() + 
    labs(title = traits.2[i])
})
```

    ## [[1]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

    ## Warning: Removed 153 rows containing non-finite outside the scale range (`stat_bin()`).

    ## Warning: Removed 153 rows containing non-finite outside the scale range (`stat_density()`).

![](emm_files/figure-gfm/emm%20abiotic-6.png)<!-- -->

    ## 
    ## [[2]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

    ## Warning: Removed 153 rows containing non-finite outside the scale range (`stat_bin()`).
    ## Removed 153 rows containing non-finite outside the scale range (`stat_density()`).

![](emm_files/figure-gfm/emm%20abiotic-7.png)<!-- -->

    ## 
    ## [[3]]

    ## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](emm_files/figure-gfm/emm%20abiotic-8.png)<!-- -->

``` r
#traits.1 first! 
################
t.for_filter <- c( t.predictors, traits)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(avg_max_depth:temperature_o_c) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) %>% #un = ref 
  group_by(category) %>%
  mutate(scale_value = as.numeric(scale(value))) %>%
  ungroup()

df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 

m1 <- lmer(scale_value ~ burn_debris*category + burn_debris*scale(discharge) + burn_debris*scale(preceding_yr_dry_duration) + (1|code) + (1|year), df)
# summary(m1)
# model_checks <- DHARMa::simulateResiduals(m1)
# plot(model_checks)

#trout|category 
m.emm <- emmeans::emmeans(m1,  ~ burn_debris|category)
summary(m.emm, type = "response", infer = T)
```

    ## category = avg_max_depth:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL t.ratio p.value
    ##  0            0.1389 0.167 213   -0.190   0.4682   0.831  0.4068
    ##  1            0.1725 0.156 124   -0.135   0.4804   1.108  0.2698
    ##  2           -0.3167 0.198 114   -0.709   0.0753  -1.601  0.1122
    ##  3           -0.2767 0.256 463   -0.779   0.2258  -1.082  0.2798
    ## 
    ## category = avg_sed_depth:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL t.ratio p.value
    ##  0           -0.2147 0.171 226   -0.553   0.1232  -1.252  0.2118
    ##  1            0.2589 0.156 124   -0.049   0.5668   1.664  0.0986
    ##  2            0.0618 0.202 123   -0.337   0.4610   0.307  0.7597
    ##  3           -0.4339 0.256 463   -0.936   0.0686  -1.697  0.0904
    ## 
    ## category = conductivity:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL t.ratio p.value
    ##  0           -0.2293 0.167 213   -0.559   0.1000  -1.372  0.1714
    ##  1           -0.1249 0.156 124   -0.433   0.1830  -0.803  0.4236
    ##  2            0.7393 0.198 114    0.347   1.1313   3.737  0.0003
    ##  3           -0.4830 0.256 463   -0.985   0.0195  -1.889  0.0595
    ## 
    ## category = do_percent:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL t.ratio p.value
    ##  0           -0.2158 0.167 213   -0.545   0.1136  -1.291  0.1980
    ##  1           -0.0672 0.156 124   -0.375   0.2407  -0.432  0.6665
    ##  2            0.0197 0.198 114   -0.372   0.4116   0.100  0.9209
    ##  3            0.8532 0.256 463    0.351   1.3556   3.337  0.0009
    ## 
    ## category = temperature_o_c:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL t.ratio p.value
    ##  0           -0.3329 0.167 213   -0.662  -0.0035  -1.992  0.0476
    ##  1           -0.2834 0.156 124   -0.591   0.0245  -1.822  0.0709
    ##  2            0.5020 0.198 114    0.110   0.8940   2.537  0.0125
    ##  3            0.8851 0.256 463    0.383   1.3875   3.461  0.0006
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
confint(m.emm)
```

    ## category = avg_max_depth:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL
    ##  0            0.1389 0.167 213   -0.190   0.4682
    ##  1            0.1725 0.156 124   -0.135   0.4804
    ##  2           -0.3167 0.198 114   -0.709   0.0753
    ##  3           -0.2767 0.256 463   -0.779   0.2258
    ## 
    ## category = avg_sed_depth:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL
    ##  0           -0.2147 0.171 226   -0.553   0.1232
    ##  1            0.2589 0.156 124   -0.049   0.5668
    ##  2            0.0618 0.202 123   -0.337   0.4610
    ##  3           -0.4339 0.256 463   -0.936   0.0686
    ## 
    ## category = conductivity:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL
    ##  0           -0.2293 0.167 213   -0.559   0.1000
    ##  1           -0.1249 0.156 124   -0.433   0.1830
    ##  2            0.7393 0.198 114    0.347   1.1313
    ##  3           -0.4830 0.256 463   -0.985   0.0195
    ## 
    ## category = do_percent:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL
    ##  0           -0.2158 0.167 213   -0.545   0.1136
    ##  1           -0.0672 0.156 124   -0.375   0.2407
    ##  2            0.0197 0.198 114   -0.372   0.4116
    ##  3            0.8532 0.256 463    0.351   1.3556
    ## 
    ## category = temperature_o_c:
    ##  burn_debris  emmean    SE  df lower.CL upper.CL
    ##  0           -0.3329 0.167 213   -0.662  -0.0035
    ##  1           -0.2834 0.156 124   -0.591   0.0245
    ##  2            0.5020 0.198 114    0.110   0.8940
    ##  3            0.8851 0.256 463    0.383   1.3875
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
#adjust = "bonferroni" no adjust becasue var are not dependent? 
df.emm<- emmeans::contrast(m.emm, "pairwise", type = "response", infer = T) %>%
  broom::tidy(conf.int = T) %>%
  mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))

options(width = 1000)
print(df.emm) 
```

    ## # A tibble: 30 × 12
    ##    category      term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct
    ##    <chr>         <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>
    ##  1 avg_max_depth burn_debris burn_debris0 - burn_debris1          0  -0.0336     0.215  312.   -0.590    0.522     -0.156       0.999 NS   
    ##  2 avg_max_depth burn_debris burn_debris0 - burn_debris2          0   0.456      0.246  249.   -0.180    1.09       1.85        0.251 NS   
    ##  3 avg_max_depth burn_debris burn_debris0 - burn_debris3          0   0.416      0.287  688.   -0.322    1.15       1.45        0.468 NS   
    ##  4 avg_max_depth burn_debris burn_debris1 - burn_debris2          0   0.489      0.243  143.   -0.141    1.12       2.02        0.187 NS   
    ##  5 avg_max_depth burn_debris burn_debris1 - burn_debris3          0   0.449      0.287  579.   -0.289    1.19       1.57        0.398 NS   
    ##  6 avg_max_depth burn_debris burn_debris2 - burn_debris3          0  -0.0400     0.314  370.   -0.851    0.771     -0.127       0.999 NS   
    ##  7 avg_sed_depth burn_debris burn_debris0 - burn_debris1          0  -0.474      0.218  324.   -1.04     0.0900    -2.17        0.134 NS   
    ##  8 avg_sed_depth burn_debris burn_debris0 - burn_debris2          0  -0.277      0.251  270.   -0.926    0.373     -1.10        0.689 NS   
    ##  9 avg_sed_depth burn_debris burn_debris0 - burn_debris3          0   0.219      0.289  691.   -0.525    0.964      0.758       0.873 NS   
    ## 10 avg_sed_depth burn_debris burn_debris1 - burn_debris2          0   0.197      0.245  150.   -0.440    0.834      0.803       0.853 NS   
    ## # ℹ 20 more rows

``` r
df.emm$response.1 <- stringr::word(df.emm$contrast, 1)
df.emm$response.2 <- stringr::word(df.emm$contrast, 3)

#make plot for gaussian distribution 
emm.plot.2 <- function(r1, r2, title) {
  # r1 = "burn_debris0"
  # r2 = "burn_debris3"
  # title = "unburned / burned, debris flow"
  p1 <- ggplot(data = df.emm %>% dplyr::filter(response.1 == r1, 
                                         response.2 == r2), 
         aes(x = category, y = estimate))+ #forcats::fct_reorder(category, ratio)
  geom_linerange(aes(ymin = conf.low, ymax = conf.high))+
  geom_point(aes(fill = p.fct), pch = 21, size = 2, show.legend = F)+
  scale_fill_manual(values = c("white", "black"))+
  coord_flip()+
  geom_hline(yintercept = 0, linetype = 4)+
  labs(x = element_blank(), y = paste0("Log ratio\n(" ,title,")"))+
  theme_bw()
  return(p1)}

b1a <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris1", "UN / BRI")
b2a <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris2", "UN / BRB")
b3a <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris3", "UN / BDF")
b4a <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris2", "BRI / BRB")
b5a <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris3", "BRI / BDF")
b6a <- emm.plot.2(r1 = "burn_debris2", r2 = "burn_debris3", "BRB / BDF")
#cowplot::plot_grid(b1a, b2a, b3a,b4a, b5a,b6a,   nrow = 2, align = "h", labels = "AUTO")


#for abotic second (not normal) - actually running a normal model for these as well 
###############################
t.for_filter <- c( t.predictors, traits.2)

df <- invert.yrs %>% 
  filter(dataset == 2013) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  mutate(across(all_of(traits.2), \(x) round(x, 0)), 
         across(all_of(traits.2), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(leaf_cpom_wet_wt:avg_percent_canopy_cover) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) %>%  #un = ref 
  group_by(category) %>%
  mutate(scale_value = scale(value)) %>%
  ungroup()

df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 

m1b <- lmer(scale_value ~ burn_debris*category + burn_debris*scale(discharge) + burn_debris*scale(preceding_yr_dry_duration) + (1|code) + (1|year), df)
# summary(m1b)
# model_checks <- DHARMa::simulateResiduals(m1b)
# plot(model_checks)


m2b <- glmmTMB::glmmTMB(value ~ burn_debris*category + burn_debris*scale(discharge) + burn_debris*scale(preceding_yr_dry_duration) + (1|code) + (1|year), df, family = nbinom2(link = "log"))
# summary(m2b)
# model_checks <- DHARMa::simulateResiduals(m2b)
# plot(model_checks)

AIC(m1b, m2b)
```

    ##     df       AIC
    ## m1b 23  840.2647
    ## m2b 23 3607.4066

``` r
#trout|category 
m.emm <- emmeans::emmeans (m1b,  ~ burn_debris|category)
summary(m.emm, type = "response", infer = T)
```

    ## category = algae_cpom_wet_wt:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0           -0.28608 0.245  86.3   -0.772   0.2001  -1.170  0.2453
    ##  1           -0.16478 0.143  71.9   -0.449   0.1199  -1.154  0.2524
    ##  2            0.09496 0.174  78.2   -0.251   0.4412   0.546  0.5866
    ##  3            0.90351 0.217 152.1    0.475   1.3317   4.169 <0.0001
    ## 
    ## category = avg_percent_canopy_cover:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0            0.76871 0.245  86.3    0.283   1.2548   3.143  0.0023
    ##  1            0.50638 0.143  71.9    0.222   0.7911   3.546  0.0007
    ##  2           -0.48245 0.174  78.2   -0.829  -0.1362  -2.774  0.0069
    ##  3           -1.72408 0.217 152.1   -2.152  -1.2959  -7.955 <0.0001
    ## 
    ## category = leaf_cpom_wet_wt:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL t.ratio p.value
    ##  0            0.00943 0.245  86.3   -0.477   0.4956   0.039  0.9693
    ##  1            0.44717 0.143  71.9    0.162   0.7319   3.131  0.0025
    ##  2           -0.35114 0.174  78.2   -0.697  -0.0049  -2.019  0.0469
    ##  3           -0.36869 0.217 152.1   -0.797   0.0595  -1.701  0.0910
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
confint(m.emm)
```

    ## category = algae_cpom_wet_wt:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL
    ##  0           -0.28608 0.245  86.3   -0.772   0.2001
    ##  1           -0.16478 0.143  71.9   -0.449   0.1199
    ##  2            0.09496 0.174  78.2   -0.251   0.4412
    ##  3            0.90351 0.217 152.1    0.475   1.3317
    ## 
    ## category = avg_percent_canopy_cover:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL
    ##  0            0.76871 0.245  86.3    0.283   1.2548
    ##  1            0.50638 0.143  71.9    0.222   0.7911
    ##  2           -0.48245 0.174  78.2   -0.829  -0.1362
    ##  3           -1.72408 0.217 152.1   -2.152  -1.2959
    ## 
    ## category = leaf_cpom_wet_wt:
    ##  burn_debris   emmean    SE    df lower.CL upper.CL
    ##  0            0.00943 0.245  86.3   -0.477   0.4956
    ##  1            0.44717 0.143  71.9    0.162   0.7319
    ##  2           -0.35114 0.174  78.2   -0.697  -0.0049
    ##  3           -0.36869 0.217 152.1   -0.797   0.0595
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

``` r
#adjust = "bonferroni"
df.emm<- emmeans::contrast(m.emm, "pairwise", type = "response", infer = T) %>%
  broom::tidy(conf.int = T) %>%
  mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))

options(width = 1000)
print(df.emm)  
```

    ## # A tibble: 18 × 12
    ##    category                 term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>                    <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 algae_cpom_wet_wt        burn_debris burn_debris0 - burn_debris1          0  -0.121      0.274 180.    -0.832     0.590   -0.442    9.71 e- 1 NS         
    ##  2 algae_cpom_wet_wt        burn_debris burn_debris0 - burn_debris2          0  -0.381      0.296 158.    -1.15      0.387   -1.29     5.72 e- 1 NS         
    ##  3 algae_cpom_wet_wt        burn_debris burn_debris0 - burn_debris3          0  -1.19       0.322 194.    -2.02     -0.355   -3.69     1.63 e- 3 significant
    ##  4 algae_cpom_wet_wt        burn_debris burn_debris1 - burn_debris2          0  -0.260      0.219  94.2   -0.833     0.314   -1.18     6.38 e- 1 NS         
    ##  5 algae_cpom_wet_wt        burn_debris burn_debris1 - burn_debris3          0  -1.07       0.254 176.    -1.73     -0.409   -4.21     2.41 e- 4 significant
    ##  6 algae_cpom_wet_wt        burn_debris burn_debris2 - burn_debris3          0  -0.809      0.272 140.    -1.52     -0.102   -2.97     1.80 e- 2 significant
    ##  7 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris1          0   0.262      0.274 180.    -0.449     0.973    0.957    7.74 e- 1 NS         
    ##  8 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris2          0   1.25       0.296 158.     0.483     2.02     4.23     2.32 e- 4 significant
    ##  9 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris3          0   2.49       0.322 194.     1.66      3.33     7.74     3.22 e-12 significant
    ## 10 avg_percent_canopy_cover burn_debris burn_debris1 - burn_debris2          0   0.989      0.219  94.2    0.415     1.56     4.51     1.09 e- 4 significant
    ## 11 avg_percent_canopy_cover burn_debris burn_debris1 - burn_debris3          0   2.23       0.254 176.     1.57      2.89     8.78     1.01 e-14 significant
    ## 12 avg_percent_canopy_cover burn_debris burn_debris2 - burn_debris3          0   1.24       0.272 140.     0.535     1.95     4.57     6.29 e- 5 significant
    ## 13 leaf_cpom_wet_wt         burn_debris burn_debris0 - burn_debris1          0  -0.438      0.274 180.    -1.15      0.273   -1.60     3.83 e- 1 NS         
    ## 14 leaf_cpom_wet_wt         burn_debris burn_debris0 - burn_debris2          0   0.361      0.296 158.    -0.408     1.13     1.22     6.16 e- 1 NS         
    ## 15 leaf_cpom_wet_wt         burn_debris burn_debris0 - burn_debris3          0   0.378      0.322 194.    -0.457     1.21     1.17     6.44 e- 1 NS         
    ## 16 leaf_cpom_wet_wt         burn_debris burn_debris1 - burn_debris2          0   0.798      0.219  94.2    0.225     1.37     3.64     2.48 e- 3 significant
    ## 17 leaf_cpom_wet_wt         burn_debris burn_debris1 - burn_debris3          0   0.816      0.254 176.     0.157     1.47     3.21     8.47 e- 3 significant
    ## 18 leaf_cpom_wet_wt         burn_debris burn_debris2 - burn_debris3          0   0.0175     0.272 140.    -0.689     0.724    0.0645   1.000e+ 0 NS

``` r
df.emm$response.1 <- stringr::word(df.emm$contrast, 1)
df.emm$response.2 <- stringr::word(df.emm$contrast, 3)

b1b <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris1", "UN / BRI")
b2b <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris2", "UN / BRB")
b3b <- emm.plot.2(r1 = "burn_debris0", r2 = "burn_debris3", "UN / BDF")
b4b <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris2", "BRI / BRB")
b5b <- emm.plot.2(r1 = "burn_debris1", r2 = "burn_debris3", "BRI / BDF")
b6b <- emm.plot.2(r1 = "burn_debris2", r2 = "burn_debris3", "BRB / BDF")
#cowplot::plot_grid(b1b, b2b, b3b,b4b, b5b,b6b,   nrow = 2, align = "h", labels = "AUTO")

a <- cowplot::plot_grid(b1a+labs(y = element_blank()), b1b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
b <- cowplot::plot_grid(b2a+labs(y = element_blank()), b2b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
c <- cowplot::plot_grid(b3a+labs(y = element_blank()), b3b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
d <- cowplot::plot_grid(b4a+labs(y = element_blank()), b4b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
e <- cowplot::plot_grid(b5a+labs(y = element_blank()), b5b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
f <- cowplot::plot_grid(b6a+labs(y = element_blank()), b6b, nrow =2, ncol = 1, align = "v")
```

    ## Warning: `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.
    ## `label` cannot be a <ggplot2::element_blank> object.

``` r
cowplot::plot_grid(a, b, c,d, e,f,   nrow = 2, align = "h", labels = "AUTO")
```

![](emm_files/figure-gfm/emm%20abiotic-9.png)<!-- -->

``` r
#ggsave("nov_docs/abiotic_glmm_contrasts_v2.png", width = 8, height = 6, units = "in", dpi = 300)
```

## Do this by year for each of the variables

Applied a negative binomial distribution for: - counts - algae and leaf
CPOM

``` r
# need to transform the x axis so that it is bdf/un 
# need to go through 

#this is for a non-normal model! 
cowplots_by_year <- function(y) {

  # m1x1 <- lmer(value ~ burn_debris*category + 
  #                            scale(discharge) + 
  #                            scale(preceding_yr_dry_duration)  + 
  #                            (1|code) + (1|year), 
  #                          df[df$year_cat_numeric == 1,])
  # 
  # summary(m1x1)
  # model_checks <- DHARMa::simulateResiduals(m1x1)
  # plot(model_checks)
  
  df.new = df[df$year_cat_numeric == y | df$burn_debris == 0,]
  
  #had to remove year as a random effect 
  m1x2 <- glmmTMB::glmmTMB(value ~ burn_debris*category + 
                             scale(discharge) + 
                             scale(preceding_yr_dry_duration)  + 
                             (1|code), data = df.new, 
                           family = nbinom2(link = "log"))
  summary(m1x2)
  # model_checks <- DHARMa::simulateResiduals(m1x2)
  # plot(model_checks)
  
  #AIC(m1x1, m1x2) #performed checks and the second model is better
  
  #trout|category 
  m.emm <- emmeans::emmeans(m1x2,  ~ burn_debris|category)
  summary(m.emm, type = "response", infer = T)
  confint(m.emm)
  #adjust = "bonferroni"
  df.emm.new<- emmeans::contrast(m.emm, "pairwise", infer = T, adjust = "bonferroni") %>% #type = "response", (to get estimate instead of response ratio)
    broom::tidy(conf.int = T) %>%
    mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))
  
options(width = 1000)
print(df.emm.new)  


  df.emm.new$response.1 <- stringr::word(df.emm.new$contrast, 1)
  df.emm.new$response.2 <- stringr::word(df.emm.new$contrast, 3)

  emm.plot.3 <- function(r1, r2, title) {
    # r1 = "burn_debris0"
    # r2 = "burn_debris3"
    #title = "unburned / burned, debris flow"

    p1 <- ggplot(data = df.emm.new %>% dplyr::filter(response.1 == r1,  
                                 response.2 == r2), 
           aes(x = category, y = -estimate))+ #forcats::fct_reorder(category, ratio)
    geom_linerange(aes(ymin = -conf.low, ymax = -conf.high))+ #removing log()
    geom_point(aes(fill = p.fct), pch = 21, size = 2, show.legend = F)+
    scale_fill_manual(values = c("white", "black"))+
    coord_flip()+
    geom_hline(yintercept = 0, linetype = 4)+
    labs(x = element_blank(), y = paste0("ratio\n(" ,title,")"))+
    theme_bw() #+ 
    
    return(p1)}
  
  y1_b1b <- emm.plot.3(r1 = "burn_debris0", r2 = "burn_debris1", "BRI /UN" )
  y1_b2b <- emm.plot.3(r1 = "burn_debris0", r2 = "burn_debris2", "BRB /UN" )
  y1_b3b <- emm.plot.3(r1 = "burn_debris0", r2 = "burn_debris3", "BDF /UN" )
  y1_b4b <- emm.plot.3(r1 = "burn_debris1", r2 = "burn_debris2", "BRB / BRI")
  y1_b5b <- emm.plot.3(r1 = "burn_debris1", r2 = "burn_debris3", "BDF / BRI")
  y1_b6b <- emm.plot.3(r1 = "burn_debris2", r2 = "burn_debris3", "BDF / BRB")
  cow <- cowplot::plot_grid(y1_b1b + labs(title = paste0("Year_cat = ",y)), 
                            y1_b2b, y1_b3b, y1_b4b, y1_b5b, y1_b6b,
                            nrow = 1, align = "hv", labels = "AUTO")
  return(cow)
}

traits <- c( "total_inverts", "collector_filterer", "grazer", "predator", "shredder", "collector_gatherer")

t.predictors <- c("code", "year","burn_debris", "avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration", "year_cat_numeric")

t.for_filter <- c( t.predictors, traits)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  mutate(across(all_of(traits), \(x) round(x, 0)), 
         across(all_of(traits), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(total_inverts:collector_gatherer) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) #un = ref 
```

``` r
y1 <- cowplots_by_year(1)
```

    ## # A tibble: 36 × 12
    ##    category           term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>              <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 collector_filterer burn_debris burn_debris0 - burn_debris1          0   -2.11      0.584   Inf    -3.65  -0.573      -3.62     1.77e- 3 significant
    ##  2 collector_filterer burn_debris burn_debris0 - burn_debris2          0   -1.83      0.519   Inf    -3.20  -0.459      -3.52     2.56e- 3 significant
    ##  3 collector_filterer burn_debris burn_debris0 - burn_debris3          0   -1.52      0.576   Inf    -3.03   0.00401    -2.63     5.10e- 2 NS         
    ##  4 collector_filterer burn_debris burn_debris1 - burn_debris2          0    0.286     0.689   Inf    -1.53   2.10        0.415    1   e+ 0 NS         
    ##  5 collector_filterer burn_debris burn_debris1 - burn_debris3          0    0.598     0.743   Inf    -1.36   2.56        0.804    1   e+ 0 NS         
    ##  6 collector_filterer burn_debris burn_debris2 - burn_debris3          0    0.312     0.686   Inf    -1.50   2.12        0.455    1   e+ 0 NS         
    ##  7 collector_gatherer burn_debris burn_debris0 - burn_debris1          0   -0.851     0.447   Inf    -2.03   0.329      -1.90     3.43e- 1 NS         
    ##  8 collector_gatherer burn_debris burn_debris0 - burn_debris2          0   -2.91      0.411   Inf    -4.00  -1.83       -7.09     8.27e-12 significant
    ##  9 collector_gatherer burn_debris burn_debris0 - burn_debris3          0   -2.64      0.446   Inf    -3.82  -1.47       -5.92     1.88e- 8 significant
    ## 10 collector_gatherer burn_debris burn_debris1 - burn_debris2          0   -2.06      0.572   Inf    -3.57  -0.551      -3.60     1.90e- 3 significant
    ## # ℹ 26 more rows

``` r
y2 <- cowplots_by_year(2)
```

    ## # A tibble: 36 × 12
    ##    category           term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>              <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 collector_filterer burn_debris burn_debris0 - burn_debris1          0   -1.37      0.375   Inf    -2.36    -0.383     -3.66    1.51e- 3 significant
    ##  2 collector_filterer burn_debris burn_debris0 - burn_debris2          0   -1.81      0.404   Inf    -2.88    -0.745     -4.48    4.39e- 5 significant
    ##  3 collector_filterer burn_debris burn_debris0 - burn_debris3          0   -4.49      0.421   Inf    -5.60    -3.38     -10.7     8.29e-26 significant
    ##  4 collector_filterer burn_debris burn_debris1 - burn_debris2          0   -0.439     0.385   Inf    -1.46     0.578     -1.14    1   e+ 0 NS         
    ##  5 collector_filterer burn_debris burn_debris1 - burn_debris3          0   -3.12      0.427   Inf    -4.24    -1.99      -7.30    1.68e-12 significant
    ##  6 collector_filterer burn_debris burn_debris2 - burn_debris3          0   -2.68      0.456   Inf    -3.88    -1.48      -5.87    2.54e- 8 significant
    ##  7 collector_gatherer burn_debris burn_debris0 - burn_debris1          0   -0.395     0.290   Inf    -1.16     0.369     -1.36    1   e+ 0 NS         
    ##  8 collector_gatherer burn_debris burn_debris0 - burn_debris2          0   -1.47      0.321   Inf    -2.31    -0.619     -4.56    3.03e- 5 significant
    ##  9 collector_gatherer burn_debris burn_debris0 - burn_debris3          0   -1.98      0.367   Inf    -2.95    -1.02      -5.40    3.91e- 7 significant
    ## 10 collector_gatherer burn_debris burn_debris1 - burn_debris2          0   -1.07      0.338   Inf    -1.96    -0.179     -3.17    9.23e- 3 significant
    ## # ℹ 26 more rows

``` r
y3 <- cowplots_by_year(3)
```

    ## # A tibble: 18 × 12
    ##    category           term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>              <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 collector_filterer burn_debris burn_debris0 - burn_debris1          0   -1.45      0.420   Inf   -2.46     -0.446    -3.46   0.00164    significant
    ##  2 collector_filterer burn_debris burn_debris0 - burn_debris2          0   -2.02      0.506   Inf   -3.23     -0.804    -3.98   0.000205   significant
    ##  3 collector_filterer burn_debris burn_debris1 - burn_debris2          0   -0.566     0.524   Inf   -1.82      0.690    -1.08   0.843      NS         
    ##  4 collector_gatherer burn_debris burn_debris0 - burn_debris1          0    0.369     0.342   Inf   -0.449     1.19      1.08   0.841      NS         
    ##  5 collector_gatherer burn_debris burn_debris0 - burn_debris2          0   -0.177     0.437   Inf   -1.22      0.869    -0.405  1          NS         
    ##  6 collector_gatherer burn_debris burn_debris1 - burn_debris2          0   -0.546     0.473   Inf   -1.68      0.588    -1.15   0.747      NS         
    ##  7 grazer             burn_debris burn_debris0 - burn_debris1          0   -0.463     0.328   Inf   -1.25      0.322    -1.41   0.474      NS         
    ##  8 grazer             burn_debris burn_debris0 - burn_debris2          0   -1.80      0.401   Inf   -2.76     -0.839    -4.49   0.0000219  significant
    ##  9 grazer             burn_debris burn_debris1 - burn_debris2          0   -1.34      0.463   Inf   -2.44     -0.230    -2.89   0.0115     significant
    ## 10 predator           burn_debris burn_debris0 - burn_debris1          0    0.354     0.316   Inf   -0.403     1.11      1.12   0.789      NS         
    ## 11 predator           burn_debris burn_debris0 - burn_debris2          0    0.183     0.402   Inf   -0.778     1.14      0.456  1          NS         
    ## 12 predator           burn_debris burn_debris1 - burn_debris2          0   -0.171     0.459   Inf   -1.27      0.928    -0.372  1          NS         
    ## 13 shredder           burn_debris burn_debris0 - burn_debris1          0    1.03      0.340   Inf    0.215     1.84      3.03   0.00737    significant
    ## 14 shredder           burn_debris burn_debris0 - burn_debris2          0    2.04      0.425   Inf    1.02      3.06      4.79   0.00000498 significant
    ## 15 shredder           burn_debris burn_debris1 - burn_debris2          0    1.01      0.488   Inf   -0.159     2.18      2.07   0.116      NS         
    ## 16 total_inverts      burn_debris burn_debris0 - burn_debris1          0    0.494     0.318   Inf   -0.267     1.26      1.55   0.361      NS         
    ## 17 total_inverts      burn_debris burn_debris0 - burn_debris2          0    0.198     0.406   Inf   -0.774     1.17      0.488  1          NS         
    ## 18 total_inverts      burn_debris burn_debris1 - burn_debris2          0   -0.296     0.458   Inf   -1.39      0.801    -0.646  1          NS

``` r
#count data 
cowplot::plot_grid(y1, y2, y3, nrow = 3, align = "hv")
```

![](emm_files/figure-gfm/by%20year%20not%20normal%20plots-1.png)<!-- -->

``` r
#ggsave("nov_docs/counts_year_glmm_contrasts_v3.png", width = 24, height = 6, units = "in", dpi = 300)
```

``` r
#algae + leaf cpom data 
traits.2 <- c("leaf_cpom_wet_wt", "algae_cpom_wet_wt")
t.for_filter <- c( t.predictors, traits.2)
df <- invert.yrs %>% 
  filter(dataset == 2013) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  mutate(across(all_of(traits.2), \(x) round(x, 0)), #be mindful of sig figs here!
         across(all_of(traits.2), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(leaf_cpom_wet_wt:algae_cpom_wet_wt) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) %>%  #un = ref 
  group_by(category) %>%
  mutate(scale_value = scale(value)) %>%
  ungroup()
df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 
```

``` r
y1 <- cowplots_by_year(1)
```

    ## # A tibble: 12 × 12
    ##    category          term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>             <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris1          0    3.02      1.06    Inf    0.225     5.82      2.85  0.0262      significant
    ##  2 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris2          0   -1.65      0.972   Inf   -4.22      0.912    -1.70  0.535       NS         
    ##  3 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris3          0   -3.69      0.767   Inf   -5.71     -1.66     -4.81  0.00000921  significant
    ##  4 algae_cpom_wet_wt burn_debris burn_debris1 - burn_debris2          0   -4.67      1.40    Inf   -8.35     -0.990    -3.35  0.00489     significant
    ##  5 algae_cpom_wet_wt burn_debris burn_debris1 - burn_debris3          0   -6.71      1.24    Inf   -9.99     -3.43     -5.40  0.000000402 significant
    ##  6 algae_cpom_wet_wt burn_debris burn_debris2 - burn_debris3          0   -2.04      1.17    Inf   -5.12      1.04     -1.74  0.486       NS         
    ##  7 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris1          0    0.415     0.965   Inf   -2.13      2.96      0.430 1           NS         
    ##  8 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris2          0    1.47      0.973   Inf   -1.10      4.04      1.51  0.784       NS         
    ##  9 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris3          0    0.127     0.772   Inf   -1.91      2.16      0.165 1           NS         
    ## 10 leaf_cpom_wet_wt  burn_debris burn_debris1 - burn_debris2          0    1.06      1.31    Inf   -2.39      4.51      0.808 1           NS         
    ## 11 leaf_cpom_wet_wt  burn_debris burn_debris1 - burn_debris3          0   -0.288     1.16    Inf   -3.36      2.78     -0.247 1           NS         
    ## 12 leaf_cpom_wet_wt  burn_debris burn_debris2 - burn_debris3          0   -1.34      1.17    Inf   -4.44      1.75     -1.15  1           NS

``` r
y2 <- cowplots_by_year(2)
```

    ## # A tibble: 12 × 12
    ##    category          term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>             <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris1          0  -0.235      0.554   Inf  -1.70      1.23     -0.424       1      NS         
    ##  2 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris2          0  -1.71       0.595   Inf  -3.28     -0.142    -2.88        0.0241 significant
    ##  3 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris3          0  -1.70       0.630   Inf  -3.36     -0.0372   -2.70        0.0419 significant
    ##  4 algae_cpom_wet_wt burn_debris burn_debris1 - burn_debris2          0  -1.48       0.619   Inf  -3.11      0.155    -2.39        0.102  NS         
    ##  5 algae_cpom_wet_wt burn_debris burn_debris1 - burn_debris3          0  -1.46       0.693   Inf  -3.29      0.366    -2.11        0.209  NS         
    ##  6 algae_cpom_wet_wt burn_debris burn_debris2 - burn_debris3          0   0.0127     0.735   Inf  -1.93      1.95      0.0173      1      NS         
    ##  7 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris1          0  -0.313      0.511   Inf  -1.66      1.04     -0.612       1      NS         
    ##  8 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris2          0   0.806      0.576   Inf  -0.714     2.33      1.40        0.971  NS         
    ##  9 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris3          0   1.76       0.632   Inf   0.0920    3.42      2.78        0.0322 significant
    ## 10 leaf_cpom_wet_wt  burn_debris burn_debris1 - burn_debris2          0   1.12       0.618   Inf  -0.511     2.75      1.81        0.421  NS         
    ## 11 leaf_cpom_wet_wt  burn_debris burn_debris1 - burn_debris3          0   2.07       0.672   Inf   0.299     3.84      3.08        0.0123 significant
    ## 12 leaf_cpom_wet_wt  burn_debris burn_debris2 - burn_debris3          0   0.952      0.721   Inf  -0.949     2.85      1.32        1      NS

``` r
y3 <- cowplots_by_year(3)
```

    ## # A tibble: 6 × 12
    ##   category          term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct
    ##   <chr>             <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>
    ## 1 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris1          0    0.351     0.650   Inf    -1.21      1.91     0.539       1     NS   
    ## 2 algae_cpom_wet_wt burn_debris burn_debris0 - burn_debris2          0   -0.573     0.860   Inf    -2.63      1.49    -0.666       1     NS   
    ## 3 algae_cpom_wet_wt burn_debris burn_debris1 - burn_debris2          0   -0.923     0.880   Inf    -3.03      1.18    -1.05        0.883 NS   
    ## 4 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris1          0   -0.259     0.581   Inf    -1.65      1.13    -0.446       1     NS   
    ## 5 leaf_cpom_wet_wt  burn_debris burn_debris0 - burn_debris2          0    0.403     0.708   Inf    -1.29      2.10     0.569       1     NS   
    ## 6 leaf_cpom_wet_wt  burn_debris burn_debris1 - burn_debris2          0    0.661     0.788   Inf    -1.22      2.55     0.840       1     NS

``` r
#algae and cpom 
cowplot::plot_grid(y1, y2, y3, nrow = 3, align = "hv")
```

![](emm_files/figure-gfm/by%20year%20not%20normal%20plots%202-1.png)<!-- -->

``` r
#ggsave("nov_docs/abiotic_2013_year_glmm_contrasts_v3.png", width = 24, height = 6, units = "in", dpi = 300)
```

Applied a gaussian distribtution for: - indices - most abiotic factors

``` r
#indices are normally distributed 
t.predictors <- c("code", "year","burn_debris", "avg_daily_discharge_for_water_year_m3_s", "preceding_yr_dry_duration", "year_cat_numeric")
traits <- c("pielous_j","rarefied_richness", "biotic_index", "thermal_index")


t.for_filter <- c( t.predictors, traits)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  # mutate(across(all_of(traits), \(x) round(x, 0)), 
  #        across(all_of(traits), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(pielous_j:thermal_index) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) %>%  #un = ref 
  group_by(category) %>%
  mutate(scale_value = scale(value)) %>%
  ungroup()

df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 
```

``` r
cowplots_by_year_2 <- function(y) {
#y = 1

  # m1x1 <- lmer(value ~ burn_debris*category + 
  #                            scale(discharge) + 
  #                            scale(preceding_yr_dry_duration)  + 
  #                            (1|code) + (1|year), 
  #                          df[df$year_cat_numeric == 1,])
  # 
  # summary(m1x1)
  # model_checks <- DHARMa::simulateResiduals(m1x1)
  # plot(model_checks)
  
  df.new = df[df$year_cat_numeric == y | df$burn_debris == 0,]
  
  #had to remove year as a random effect 
  m1x2 <- lmer(scale_value ~ burn_debris*category + 
                 scale(discharge) + 
                 scale(preceding_yr_dry_duration)  + 
                             (1|code), data = df.new)
  summary(m1x2)
  # model_checks <- DHARMa::simulateResiduals(m1x2)
  # plot(model_checks)
  
  #AIC(m1x1, m1x2) #performed checks and the second model is better
  
  #trout|category 
  m.emm <- emmeans::emmeans (m1x2,  ~ burn_debris|category)
  summary(m.emm, type = "response", infer = T)
  confint(m.emm)
  #adjust = "bonferroni"
  df.emm.new<- emmeans::contrast(m.emm, "pairwise", 
                                 type = "response", infer = T, 
                                 adjust = "bonferroni") %>%
    broom::tidy(conf.int = T) %>%
    mutate(p.fct = ifelse(adj.p.value >=0.05, "NS", "significant"))
  
  options(width = 1000)
  print(df.emm.new)  

  df.emm.new$response.1 <- stringr::word(df.emm.new$contrast, 1)
  df.emm.new$response.2 <- stringr::word(df.emm.new$contrast, 3)

  emm.plot.4 <- function(r1, r2, title) {
    # r1 = "burn_debris0"
    # r2 = "burn_debris3"
    # title = "unburned / burned, debris flow"
    
    p1 <- ggplot(data = df.emm.new %>% dplyr::filter(response.1 == r1,  
                                 response.2 == r2), 
           aes(x = category, y = -estimate))+ #forcats::fct_reorder(category, ratio)
    geom_linerange(aes(ymin = -conf.low, ymax = -conf.high))+
    geom_point(aes(fill = p.fct), pch = 21, size = 2, show.legend = F)+
    scale_fill_manual(values = c("white", "black"))+
    coord_flip()+
    geom_hline(yintercept = 0, linetype = 4)+
    labs(x = element_blank(), y = paste0("ratio\n(" ,title,")"))+
    theme_bw()
    return(p1)}
  
  y1_b1b <- emm.plot.4(r1 = "burn_debris0", r2 = "burn_debris1", "BRI / UN")
  y1_b2b <- emm.plot.4(r1 = "burn_debris0", r2 = "burn_debris2", "BRB / UN")
  y1_b3b <- emm.plot.4(r1 = "burn_debris0", r2 = "burn_debris3", "BDF / UN")
  y1_b4b <- emm.plot.4(r1 = "burn_debris1", r2 = "burn_debris2", "BRB / BRI")
  y1_b5b <- emm.plot.4(r1 = "burn_debris1", r2 = "burn_debris3", "BDF / BRI")
  y1_b6b <- emm.plot.4(r1 = "burn_debris2", r2 = "burn_debris3", "BDF / BRB")
  cow <- cowplot::plot_grid(y1_b1b + labs(title = paste0("Year_cat = ",y)), 
                            y1_b2b, y1_b3b, y1_b4b, y1_b5b, y1_b6b,   
                            nrow = 1, align = "hv", labels = "AUTO")
  return(cow)
}

#indices 
y1 <- cowplots_by_year_2(1)
```

    ## # A tibble: 24 × 12
    ##    category     term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>        <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 biotic_index burn_debris burn_debris0 - burn_debris1          0   -0.630     0.426  235.   -1.76      0.503    -1.48     0.842    NS         
    ##  2 biotic_index burn_debris burn_debris0 - burn_debris2          0   -1.20      0.381  176.   -2.22     -0.181    -3.14     0.0117   significant
    ##  3 biotic_index burn_debris burn_debris0 - burn_debris3          0   -1.36      0.427  235.   -2.49     -0.219    -3.17     0.0103   significant
    ##  4 biotic_index burn_debris burn_debris1 - burn_debris2          0   -0.569     0.538  218.   -2.00      0.864    -1.06     1        NS         
    ##  5 biotic_index burn_debris burn_debris1 - burn_debris3          0   -0.726     0.577  238.   -2.26      0.810    -1.26     1        NS         
    ##  6 biotic_index burn_debris burn_debris2 - burn_debris3          0   -0.157     0.534  227.   -1.58      1.26     -0.295    1        NS         
    ##  7 pielous_j    burn_debris burn_debris0 - burn_debris1          0    0.260     0.426  235.   -0.873     1.39      0.611    1        NS         
    ##  8 pielous_j    burn_debris burn_debris0 - burn_debris2          0    1.51      0.381  176.    0.490     2.52      3.95     0.000671 significant
    ##  9 pielous_j    burn_debris burn_debris0 - burn_debris3          0    1.49      0.427  235.    0.348     2.62      3.48     0.00363  significant
    ## 10 pielous_j    burn_debris burn_debris1 - burn_debris2          0    1.25      0.538  218.   -0.186     2.68      2.32     0.129    NS         
    ## # ℹ 14 more rows

``` r
y2 <- cowplots_by_year_2(2)
```

    ## # A tibble: 24 × 12
    ##    category     term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>        <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 biotic_index burn_debris burn_debris0 - burn_debris1          0  -0.272      0.216  178. -0.847       0.303    -1.26    1         NS         
    ##  2 biotic_index burn_debris burn_debris0 - burn_debris2          0  -1.17       0.256  183. -1.86       -0.490    -4.58    0.0000517 significant
    ##  3 biotic_index burn_debris burn_debris0 - burn_debris3          0  -0.618      0.272  431. -1.34        0.103    -2.27    0.142     NS         
    ##  4 biotic_index burn_debris burn_debris1 - burn_debris2          0  -0.902      0.279  125. -1.65       -0.155    -3.24    0.00929   significant
    ##  5 biotic_index burn_debris burn_debris1 - burn_debris3          0  -0.346      0.294  404. -1.13        0.434    -1.18    1         NS         
    ##  6 biotic_index burn_debris burn_debris2 - burn_debris3          0   0.556      0.337  293. -0.340       1.45      1.65    0.601     NS         
    ##  7 pielous_j    burn_debris burn_debris0 - burn_debris1          0   0.0987     0.216  178. -0.477       0.674     0.458   1         NS         
    ##  8 pielous_j    burn_debris burn_debris0 - burn_debris2          0   0.674      0.256  183. -0.00966     1.36      2.63    0.0557    NS         
    ##  9 pielous_j    burn_debris burn_debris0 - burn_debris3          0   0.613      0.272  431. -0.108       1.33      2.25    0.149     NS         
    ## 10 pielous_j    burn_debris burn_debris1 - burn_debris2          0   0.575      0.279  125. -0.172       1.32      2.07    0.246     NS         
    ## # ℹ 14 more rows

``` r
y3 <- cowplots_by_year_2(3)
```

    ## # A tibble: 12 × 12
    ##    category          term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>             <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 biotic_index      burn_debris burn_debris0 - burn_debris1          0  -0.483      0.260  94.6  -1.12       0.151   -1.86      0.200    NS         
    ##  2 biotic_index      burn_debris burn_debris0 - burn_debris2          0  -1.22       0.331 136.   -2.03      -0.423   -3.70      0.000921 significant
    ##  3 biotic_index      burn_debris burn_debris1 - burn_debris2          0  -0.742      0.373 119.   -1.65       0.165   -1.99      0.148    NS         
    ##  4 pielous_j         burn_debris burn_debris0 - burn_debris1          0   0.525      0.260  94.6  -0.109      1.16     2.02      0.140    NS         
    ##  5 pielous_j         burn_debris burn_debris0 - burn_debris2          0   0.510      0.331 136.   -0.291      1.31     1.54      0.375    NS         
    ##  6 pielous_j         burn_debris burn_debris1 - burn_debris2          0  -0.0145     0.373 119.   -0.921      0.892   -0.0389    1        NS         
    ##  7 rarefied_richness burn_debris burn_debris0 - burn_debris1          0   0.535      0.260  94.6  -0.0995     1.17     2.05      0.128    NS         
    ##  8 rarefied_richness burn_debris burn_debris0 - burn_debris2          0   0.931      0.331 136.    0.129      1.73     2.82      0.0168   significant
    ##  9 rarefied_richness burn_debris burn_debris1 - burn_debris2          0   0.396      0.373 119.   -0.511      1.30     1.06      0.874    NS         
    ## 10 thermal_index     burn_debris burn_debris0 - burn_debris1          0  -0.508      0.260  94.6  -1.14       0.126   -1.95      0.161    NS         
    ## 11 thermal_index     burn_debris burn_debris0 - burn_debris2          0  -1.01       0.331 136.   -1.81      -0.206   -3.05      0.00831  significant
    ## 12 thermal_index     burn_debris burn_debris1 - burn_debris2          0  -0.499      0.373 119.   -1.41       0.408   -1.34      0.551    NS

``` r
#index
cowplot::plot_grid(y1, y2, y3, nrow = 3, align = "hv")
```

![](emm_files/figure-gfm/by%20year%20normal%20plots%201-1.png)<!-- -->

``` r
#ggsave("nov_docs/index_year_glmm_contrasts_v3.png", width = 24, height = 6, units = "in", dpi = 300)
```

``` r
#now do abiotic 
traits.1 <- c("avg_max_depth","avg_sed_depth", "do_percent", "conductivity", "temperature_o_c", "avg_percent_canopy_cover")

# invert.yrs$avg_max_depth #3 sig figs
# invert.yrs$do_percent #2 sig figs 
# invert.yrs$conductivity # 2 sig figs
# invert.yrs$temperature_o_c #2 sig figs 

t.for_filter <- c( t.predictors, traits.1)

df <- invert.yrs %>% 
  filter(dataset == 2009) %>%
  as_tibble() %>%
  select(all_of(t.for_filter)) %>%
  # mutate(across(all_of(traits.1), \(x) round(x*100, 0)), #be mindful of sig figs here! 
  #        across(all_of(traits.1), \(x) as.integer(x))) %>%
  rename(discharge = avg_daily_discharge_for_water_year_m3_s) %>%
  mutate(log.discharge = log(discharge), 
         year = as.factor(year)) %>%
  pivot_longer(avg_max_depth:avg_percent_canopy_cover) %>%
  mutate(category = as.factor(name), 
         burn_debris = as.factor(burn_debris)) %>%  #un = ref 
  group_by(category) %>%
  mutate(scale_value = scale(value)) %>%
  ungroup()
df$year_cat_numeric <- relevel(as.factor(df$year_cat_numeric), ref = 3) #8+ years is reference 
```

``` r
y1 <- cowplots_by_year_2(1)
```

    ## # A tibble: 36 × 12
    ##    category                 term        contrast                    null.value estimate std.error    df conf.low conf.high statistic   adj.p.value p.fct      
    ##    <chr>                    <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>         <dbl> <chr>      
    ##  1 avg_max_depth            burn_debris burn_debris0 - burn_debris1          0   0.480      0.408  341.  -0.603       1.56    1.18   1             NS         
    ##  2 avg_max_depth            burn_debris burn_debris0 - burn_debris2          0   1.06       0.375  246.   0.0595      2.06    2.82   0.0313        significant
    ##  3 avg_max_depth            burn_debris burn_debris0 - burn_debris3          0   1.02       0.400  347.  -0.0416      2.08    2.55   0.0673        NS         
    ##  4 avg_max_depth            burn_debris burn_debris1 - burn_debris2          0   0.578      0.522  300.  -0.809       1.96    1.11   1             NS         
    ##  5 avg_max_depth            burn_debris burn_debris1 - burn_debris3          0   0.541      0.547  350.  -0.910       1.99    0.989  1             NS         
    ##  6 avg_max_depth            burn_debris burn_debris2 - burn_debris3          0  -0.0367     0.515  326.  -1.40        1.33   -0.0713 1             NS         
    ##  7 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris1          0  -0.0521     0.408  341.  -1.13        1.03   -0.128  1             NS         
    ##  8 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris2          0   1.64       0.375  246.   0.645       2.64    4.38   0.000106      significant
    ##  9 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris3          0   2.60       0.400  347.   1.54        3.67    6.50   0.00000000164 significant
    ## 10 avg_percent_canopy_cover burn_debris burn_debris1 - burn_debris2          0   1.69       0.522  300.   0.308       3.08    3.25   0.00784       significant
    ## # ℹ 26 more rows

``` r
y2 <- cowplots_by_year_2(2)
```

    ## # A tibble: 36 × 12
    ##    category                 term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>                    <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 avg_max_depth            burn_debris burn_debris0 - burn_debris1          0  -0.0956     0.214  288.   -0.665     0.473    -0.446    1   e+ 0 NS         
    ##  2 avg_max_depth            burn_debris burn_debris0 - burn_debris2          0   0.401      0.255  291.   -0.277     1.08      1.57     7.04e- 1 NS         
    ##  3 avg_max_depth            burn_debris burn_debris0 - burn_debris3          0   0.178      0.291  647.   -0.594     0.949     0.610    1   e+ 0 NS         
    ##  4 avg_max_depth            burn_debris burn_debris1 - burn_debris2          0   0.496      0.273  210.   -0.230     1.22      1.82     4.21e- 1 NS         
    ##  5 avg_max_depth            burn_debris burn_debris1 - burn_debris3          0   0.273      0.308  608.   -0.543     1.09      0.886    1   e+ 0 NS         
    ##  6 avg_max_depth            burn_debris burn_debris2 - burn_debris3          0  -0.223      0.345  463.   -1.14      0.692    -0.646    1   e+ 0 NS         
    ##  7 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris1          0   0.0652     0.214  288.   -0.504     0.634     0.304    1   e+ 0 NS         
    ##  8 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris2          0   1.34       0.255  291.    0.660     2.02      5.24     1.81e- 6 significant
    ##  9 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris3          0   2.41       0.291  647.    1.64      3.18      8.26     5.00e-15 significant
    ## 10 avg_percent_canopy_cover burn_debris burn_debris1 - burn_debris2          0   1.27       0.273  210.    0.547     2.00      4.67     3.23e- 5 significant
    ## # ℹ 26 more rows

``` r
y3 <- cowplots_by_year_2(3)
```

    ## # A tibble: 18 × 12
    ##    category                 term        contrast                    null.value estimate std.error    df conf.low conf.high statistic adj.p.value p.fct      
    ##    <chr>                    <chr>       <chr>                            <dbl>    <dbl>     <dbl> <dbl>    <dbl>     <dbl>     <dbl>       <dbl> <chr>      
    ##  1 avg_max_depth            burn_debris burn_debris0 - burn_debris1          0   0.0656     0.298  73.3   -0.664    0.795     0.220       1      NS         
    ##  2 avg_max_depth            burn_debris burn_debris0 - burn_debris2          0   0.234      0.369 104.    -0.663    1.13      0.636       1      NS         
    ##  3 avg_max_depth            burn_debris burn_debris1 - burn_debris2          0   0.169      0.423  92.1   -0.862    1.20      0.399       1      NS         
    ##  4 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris1          0  -0.0229     0.298  73.3   -0.752    0.707    -0.0769      1      NS         
    ##  5 avg_percent_canopy_cover burn_debris burn_debris0 - burn_debris2          0   0.764      0.369 104.    -0.133    1.66      2.07        0.122  NS         
    ##  6 avg_percent_canopy_cover burn_debris burn_debris1 - burn_debris2          0   0.787      0.423  92.1   -0.244    1.82      1.86        0.197  NS         
    ##  7 avg_sed_depth            burn_debris burn_debris0 - burn_debris1          0  -0.325      0.300  75.1   -1.06     0.408    -1.09        0.843  NS         
    ##  8 avg_sed_depth            burn_debris burn_debris0 - burn_debris2          0   0.172      0.370 106.    -0.728    1.07      0.465       1      NS         
    ##  9 avg_sed_depth            burn_debris burn_debris1 - burn_debris2          0   0.498      0.423  92.1   -0.533    1.53      1.18        0.726  NS         
    ## 10 conductivity             burn_debris burn_debris0 - burn_debris1          0   0.0265     0.298  73.3   -0.703    0.756     0.0891      1      NS         
    ## 11 conductivity             burn_debris burn_debris0 - burn_debris2          0  -1.05       0.369 104.    -1.95    -0.155    -2.85        0.0157 significant
    ## 12 conductivity             burn_debris burn_debris1 - burn_debris2          0  -1.08       0.423  92.1   -2.11    -0.0475   -2.55        0.0372 significant
    ## 13 do_percent               burn_debris burn_debris0 - burn_debris1          0  -0.379      0.298  73.3   -1.11     0.350    -1.27        0.620  NS         
    ## 14 do_percent               burn_debris burn_debris0 - burn_debris2          0  -0.465      0.369 104.    -1.36     0.432    -1.26        0.630  NS         
    ## 15 do_percent               burn_debris burn_debris1 - burn_debris2          0  -0.0858     0.423  92.1   -1.12     0.945    -0.203       1      NS         
    ## 16 temperature_o_c          burn_debris burn_debris0 - burn_debris1          0  -0.102      0.298  73.3   -0.831    0.628    -0.342       1      NS         
    ## 17 temperature_o_c          burn_debris burn_debris0 - burn_debris2          0  -0.568      0.369 104.    -1.47     0.329    -1.54        0.378  NS         
    ## 18 temperature_o_c          burn_debris burn_debris1 - burn_debris2          0  -0.467      0.423  92.1   -1.50     0.564    -1.10        0.817  NS

``` r
#abiotic 2009 
cowplot::plot_grid(y1, y2, y3, nrow = 3, align = "hv")
```

![](emm_files/figure-gfm/by%20year%20normal%20plots%20abiotic-1.png)<!-- -->

``` r
#ggsave("nov_docs/abiotic_2009_year_glmm_contrasts_v3.png", width = 24, height = 6, units = "in", dpi = 300)
```
