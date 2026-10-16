# Growth Potential, Interaction Strength, and Stability Along the Slow-Fast Continuum
This repository contains both Julia and R scripts to run theoretical models and empirical analyses of the manuscript "Growth Potential, Interaction Strength, and Stability Along the Slow-Fast Continuum".

Data for the empirical analyses were pulled from a variety of sources listed below:

Population Abundance Time Series
  - Living Planet Index (LPI) - https://www.livingplanetindex.org

Body Size
  - Myrvhold et al 2015 - https://esajournals.onlinelibrary.wiley.com/doi/10.1890/15-0846R.1
  
Allometric Scaling
  - Hatton et al 2019 - https://www.pnas.org/doi/abs/10.1073/pnas.1900492116

Mammal Life History Trait Space
  - Beccari et al 2024 - https://onlinelibrary.wiley.com/doi/full/10.1111/ele.14445

Mammal Phylogeny 
  - Upham et al 2019 - https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3000494

Functional Response Database (FoRAGE Database)
  - Uiterwaal et al 2022 - https://esajournals.onlinelibrary.wiley.com/doi/full/10.1002/ecy.3706
  - Coblentz et al 2025 - https://onlinelibrary.wiley.com/doi/full/10.1111/ele.70126


Throughout scripts, figures are saved via file path. For proper functionality ensure file paths are changed...

# Julia (v 1.12.5)
Julia script is for a deterministic and stochastic Rozensweig-MacArthur CR model to reproduce theoretical results in Box 1 of manuscript.

# R (v 4.6.1)
R scripts are numbered 1-8 in the order that they should be run. All data files are in .zip form (to minimize file size for upload) and should be opened to enable proper use.

(0) Functions used

(1) Script used to filter LPI data, identify appropriate time series, and de-trend time series. Produces .csv used in script (2).

(2) Check taxonomic names, fix where necessary, and get GBIF IDS. .csv's used in (3) and (4)

(3) Calculate CV from LPI data for various time windows. Prodcue .csv used in (5)

(4) From Myrvhold & Hatton data, calculate a mean body size to be used for main CV script. Produces .csv used in (5)

(5) Main analysis of Stability (CV2) against body size, life history traits (PC1), and residual basal metabolic rate using brms

(6) Functional Response Supplementary Analysis following Coblentz et al. 2025 assumptions

(7) Plotting theoretical results of Julia C-R simulations

(8) Recreate PCA Life History Space from Beccari et al. 2024

sessionInfo()
R version 4.6.1 (2026-06-24)
Platform: aarch64-apple-darwin23
Running under: macOS Tahoe 26.6.2

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: Europe/Berlin
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] emmeans_2.0.4      loo_2.10.1         bayesplot_1.15.0   tidybayes_3.0.7    brms_2.23.0       
 [6] Rcpp_1.1.2         phylolm_2.6.5      caper_1.0.4        mvtnorm_1.4-2      ape_5.8-1         
[11] MuMIn_1.48.19      visreg_3.0.0       extrafont_0.20     ggpubr_1.0.0       cowplot_1.2.0     
[16] Hmisc_5.2-6        taxize_0.10.1      trend_1.1.7        wql_1.0.3          urca_1.3-4        
[21] tseries_0.10-63    reshape2_1.4.5     see_0.14.1         report_0.6.4       parameters_0.29.2 
[26] performance_0.17.1 modelbased_0.16.0  insight_1.5.2      effectsize_1.0.3   datawizard_1.3.1  
[31] correlation_0.8.8  bayestestR_0.18.1  easystats_0.7.6    RcppRoll_0.3.2     zoo_1.9-0         
[36] beepr_2.0          RColorBrewer_1.1-3 NSM3_1.20          survival_3.8-9     partitions_1.10-9 
[41] MASS_7.3-66        combinat_0.0-8     lubridate_1.9.5    forcats_1.0.1      stringr_1.6.0     
[46] dplyr_1.2.1        purrr_1.2.2        readr_2.2.0        tidyr_1.3.2        tibble_3.3.1      
[51] ggplot2_4.0.3      tidyverse_2.0.0   

loaded via a namespace (and not attached):
  [1] svUnit_1.0.8         cubature_2.1.4-1     splines_4.6.1        xts_0.14.2          
  [5] rpart_4.1.27         lifecycle_1.0.5      Rdpack_2.6.6         rstatix_1.1.0       
  [9] globals_0.19.1       lattice_0.23-1       ggdist_3.3.3         backports_1.5.1     
 [13] magrittr_2.0.5       metafor_5.0-1        rmarkdown_2.31       agricolae_1.3-7     
 [17] otel_0.2.0           multcomp_1.4-31      abind_1.4-8          audio_0.1-12        
 [21] quadprog_1.5-8       nnet_7.3-21          TH.data_1.1-5        tensorA_0.36.2.1    
 [25] sandwich_3.1-3       listenv_1.0.0        crul_1.6.0           nortest_1.0-4       
 [29] BSDA_1.2.2           MatrixModels_0.5-4   parallelly_1.48.0    bridgesampling_1.2-1
 [33] codetools_0.2-20     coin_1.4-5           xml2_1.6.0           tidyselect_1.2.1    
 [37] SuppDists_1.1-9.9    httpcode_0.3.0       farver_2.1.2         gmp_0.7-5.1         
 [41] ash_1.0-15           matrixStats_1.5.0    stats4_4.6.1         base64enc_0.1-6     
 [45] mathjaxr_2.0-0       jsonlite_2.0.0       e1071_1.7-17         Formula_1.2-6       
 [49] tools_4.6.1          binom_1.1-2          glue_1.8.1           Rttf2pt1_1.3.14     
 [53] gridExtra_2.3.1      xfun_0.60            TTR_0.24.4           distributional_0.8.1
 [57] withr_3.0.3          numDeriv_2016.8-1.1  fastmap_1.2.0        boot_1.3-32         
 [61] SparseM_1.84-2       AlgDesign_1.2.1.2    digest_0.6.39        timechange_0.4.0    
 [65] R6_2.6.1             estimability_2.0.0   colorspace_2.1-3     Rfit_0.27.0         
 [69] gtools_3.9.5         waveslim_1.8.5       generics_0.1.4       data.table_1.18.4   
 [73] class_7.3-24         htmlwidgets_1.6.4    pkgconfig_2.0.3      gtable_0.3.6        
 [77] modeltools_0.2-24    S7_0.2.2             htmltools_0.5.9      carData_3.0-6       
 [81] np_0.70-5            scales_1.4.0         posterior_1.7.0      fANCOVA_0.6-1       
 [85] knitr_1.51           km.ci_0.5-6          rstudioapi_0.19.0    tzdb_0.5.0          
 [89] coda_0.19-4.1        checkmate_2.3.4      nlme_3.1-170         curl_7.1.0          
 [93] proxy_0.4-29         parallel_4.6.1       metadat_1.6-0        libcoin_1.0-13      
 [97] foreign_0.8-91       pillar_1.11.1        grid_4.6.1           vctrs_0.7.3         
[101] car_3.1-5            arrayhelpers_1.1-2   xtable_1.8-8         cluster_2.1.8.3     
[105] extrafontdb_1.1      htmlTable_2.5.0      evaluate_1.0.5       cli_3.6.6           
[109] compiler_4.6.1       rlang_1.3.0          crayon_1.5.3         future.apply_1.20.2 
[113] rstantools_2.7.0     ggsignif_0.6.4       multitaper_1.0-17    plyr_1.8.9          
[117] stringi_1.8.9        Brobdingnag_1.2-9    quantreg_6.1         Matrix_1.7-6        
[121] hms_1.1.4            future_1.75.0        extraDistr_1.10.0.5  rbibutils_2.4.1     
[125] broom_1.0.13         RcppParallel_6.2.0   quantmod_0.4.29      polynom_1.4-1     
The folders labelled "Figures" contain the raw figures as they are generated by the Julia and R scripts and may not have axes labelled the same as how they appear in the manuscript.
