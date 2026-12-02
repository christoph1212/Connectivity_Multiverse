## Test-Retest Correlation
# This script is part of the study "Reliability and Robustness of Resting-State 
# EEG Graph-Theoretical Correlates of Fluid Intelligence: A Preregistered 
# Multiverse Analysis". It calculates test-retest correlations for graph-
# theoretical measures across resting-state measurement time points and 
# conditions.
#
# Written by: Christoph Fruehlinger
# Last edit: November 2026

# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------

# Load packages 
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, cowplot, psych)

options(scipen = 999)
rm(list = ls())
set.seed(42)

# Plotting options
plot_all   <- TRUE # Plot all combinations or main path only
plot_title <- TRUE # Add title on graph

# Create output folder
savepath = "Results/EpochCutOff/"

# Load data
datapath <- "Data/Connectivity/Graph_data.csv"
data     <- read.csv(datapath)
data     <- data %>% 
  mutate(SetCond = paste(Run, Condition, sep = "_"))

# Load Logs for Epochs Count
logpath <- "Data/Log/Preproc/All_Logs.csv"
logs <- read.csv(logpath)
logs$Total_Epochs <- rowSums(logs[, c("oAEC_Epochs", "Phase_Epochs")])

data_epochs <- left_join(data, logs, by = c("ID", "Run", "Condition"))

# Define connectivity measures and thresholding methods
if (plot_all) {
  conn_measures <- c("imcoh", "wpli", "pli", "pcoh", "oaec")
  threshs       <- c("dens", "mcc", "omst", "eco")
} else {
  conn_measures <- "imcoh"
  threshs       <- "dens"
}

# Set conditions to compare
main_cond  <- "first_eyes_closed"
otherconds <- c("first_eyes_open", "second_eyes_closed", "third_eyes_closed")
condnames  <- c("Run 1 EO", "Run 2 EC", "Run 3 EC")

bands        <- c("delta", "theta", "alpha1", "alpha2", "beta")
feat_vars    <- c("cc", "pathl", "eglob", "eloc", "smallworld")
featurenames <- c("Clustering Coefficient", "Characteristic Path Length",
                  "Global Efficiency", "Local Efficiency", "Small-Worldness")

data_epochs <- data_epochs %>%
  filter(Phase_Epochs >= 10 & oAEC_Epochs >= 20)

# ------------------------------------------------------------------------------
# Correlation Analysis
# ------------------------------------------------------------------------------

all_correlations <- list()

for (conn in conn_measures) {
  
  for (thresh in threshs) {
    
    # Select columns
    pattern   <- paste('[a-z0-9]+', conn, '[a-z0-9]+', thresh, sep = '_')
    curr_cols <- grep(pattern, colnames(data_epochs), value = TRUE)
    curr_data <- data_epochs[, c('ID', 'SetCond', curr_cols, 'Total_Epochs')]
    
    # Collect correlations
    p_vals       <- list()
    plot_list    <- list()
    correlations <- tibble()
    
    # loop over conditions and sets
    for (cond2 in otherconds) {
      
      for (band in bands) {
        
        # filter
        T1 <- curr_data %>%
          filter(SetCond == main_cond) %>%
          dplyr::select(ID, contains(band), Total_Epochs)
        
        
        T2 <- curr_data %>%
          filter(SetCond == cond2) %>%
          dplyr::select(ID, contains(band), Total_Epochs)
        
        
        # sort IDs
        common_ids <- intersect(T1$ID, T2$ID)
        
        # top_ids <- inner_join(
        #   T1 %>% dplyr::select(ID, ep1 = Total_Epochs),
        #   T2 %>% dplyr::select(ID, ep2 = Total_Epochs),
        #   by = "ID"
        # ) %>%
        #   mutate(min_epochs = pmin(ep1, ep2)) %>%
        #   slice_max(min_epochs, n = 100, with_ties = FALSE) %>%
        #   pull(ID)
        
        T1 <- T1 %>%
          filter(ID %in% common_ids) %>%       # change back to common_ids
          arrange(ID)
        T2 <- T2 %>%
          filter(ID %in% common_ids) %>%       # change back to common_ids
          arrange(ID)
        
        if (nrow(T1) == 0 || nrow(T2) == 0) next
        
        stopifnot(identical(T1$ID, T2$ID))
        
        # calculate correlations
        rho_vec <- numeric(length(feat_vars))
        p_vec <- numeric(length(feat_vars))
        
        for (i in seq_along(feat_vars)) {
          col_name <- paste(feat_vars[i], conn, band, thresh, sep = "_")
          x <- T1[[col_name]]
          y <- T2[[col_name]]
          
          test       <- cor.test(x, y, method = "spearman", exact = FALSE)
          rho_vec[i] <- test$estimate
          p_vec[i]   <- test$p.value
        }
        
        p_vals[[paste(cond2, band, sep = "_")]] <- p_vec
        
        # save results
        corr_tbl <- tibble(
          Measure     = conn,
          Threshold   = thresh, 
          Band        = band,
          Condition1  = main_cond,
          Condition2  = cond2,
          Feature     = feat_vars,
          SpearmanRho = rho_vec,
          pValue      = p_vec,
          Comparison  = paste(cond2, band, sep = "_")
        )
        
        correlations <- bind_rows(correlations, corr_tbl)
        
        correlations <- correlations %>%
          mutate(pValue_adj = p.adjust(pValue, method = "holm"))
        
      }
    }
    
    list_key <- paste(conn, thresh, sep = "_")
    all_correlations[[list_key]] <- correlations
    
    # --------------------------------------------------------------------------
    # Plotting
    # --------------------------------------------------------------------------
    
    correlations$Band       <- as.factor(correlations$Band)
    correlations$Band       <- factor(correlations$Band, 
                                      levels = c("delta", "theta", "alpha1", 
                                                 "alpha2", "beta"))
    correlations$Condition1 <- as.factor(correlations$Condition1)
    correlations$Condition2 <- as.factor(correlations$Condition2)
    correlations$Feature    <- as.factor(correlations$Feature)
    correlations$Feature    <- factor(correlations$Feature,
                                      levels = c("cc", "pathl", "eglob", "eloc", 
                                                 "smallworld"))
    
    heatmap_plot_list <- list()
    
    for (cond2 in otherconds) {
      
      heatmap_data <- correlations %>%
        filter(Condition1 == main_cond,
               Condition2 == cond2) %>%
        mutate(Feature = recode(Feature,
                                cc         = 'Clustering Coefficient',
                                pathl      = 'Characteristic Path Length',
                                eglob      =  'Global Efficiency',
                                eloc       = 'Local Efficiency',
                                smallworld = "Small-Worldness"),
               Band = recode(Band,
                             delta  = 'Delta',
                             theta  = 'Theta',
                             alpha1 = 'Alpha-1',
                             alpha2 = 'Alpha-2',
                             beta   = 'Beta'))
      
      limits = c(0, .9)
      
      heatmap_data$SpearmanRho = abs(heatmap_data$SpearmanRho)
      
      heatmap_plot_list[[cond2]] <- ggplot(heatmap_data, aes(x = Feature, 
                                                             y = Band, 
                                                             fill = SpearmanRho)
                                           ) +
        geom_tile(color = "white") +
        geom_text(aes(label = round(SpearmanRho, 2)), 
                  color = "black", size = 4) +
        labs(title = condnames[match(cond2, otherconds)]) +
        theme_minimal(base_size = 14) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              axis.title = element_blank(),
              panel.grid = element_blank(),
              plot.title = element_text(hjust = 0.5, face = "bold"),
              plot.background = element_rect(fill = "white", color = NA)) +
        scale_fill_distiller(palette   = "Spectral", direction = -1, 
                             name = "Correlation", limits = limits)
      
    }
    
    retest_grid <- plot_grid(plotlist = heatmap_plot_list[1:3], 
                             labels = c("A", "B", "C"), ncol = 3)
    
    if (plot_title) {
      title <- ggdraw() + 
        draw_label(
          paste(conn, "•", thresh), fontface = 'bold', x = 0.5, y = 0.5, 
          hjust = 0, vjust = 0, size = 18) +
        theme(plot.margin = margin(0, 0, 0, 7))
      
      retest_grid <- plot_grid(title, retest_grid, ncol = 1, 
                               rel_heights = c(0.1, 1))
    }
    
    retest_filename <- paste0(savepath, 'CutOff_1020_', conn, '_', thresh, '_', 
                              'retest_correlations.png')
    
    ggsave(filename = retest_filename, plot = retest_grid, width = 16, 
           height = 4, dpi = 300, bg = "white")
  }
}

all_correlations_df <- bind_rows(all_correlations)

write.csv(all_correlations_df, "Results/EpochCutOff/all_retest_correlations.csv",
          row.names = FALSE)

trtc_mp <- all_correlations_df %>% 
  filter(Measure == "imcoh" & Threshold == "dens")

trtc_mp %>%
  group_by(Condition2, Feature) %>%
  summarise(
    mean_rho = round(mean(SpearmanRho, na.rm = TRUE), 2),
    sd_rho = round(sd(SpearmanRho, na.rm = TRUE), 2),
    min_rho = round(min(SpearmanRho), 2),
    max_rho = round(max(SpearmanRho), 2),
  ) %>% 
  print(n = 15)

trtc_mp %>%
  group_by(Feature) %>%
  summarise(
    mean_rho = round(mean(SpearmanRho, na.rm = TRUE), 2),
    sd_rho = round(sd(SpearmanRho, na.rm = TRUE), 2),
    min_rho = round(min(SpearmanRho), 2),
    max_rho = round(max(SpearmanRho),  2),
  ) %>%
  arrange(desc(mean_rho)) %>% 
  print(n = 5)

# ------------------------------------------------------------------------------
# Exploratory ICC Analysis for Main Path and EC Conditions
# ------------------------------------------------------------------------------

ec_conds <- c("first_eyes_closed", "second_eyes_closed", "third_eyes_closed")

# Select Main Path
main_path_conn   <- "imcoh"
main_path_thresh <- "dens"

pattern        <- paste('[a-z0-9]+', main_path_conn, '[a-z0-9]+', 
                        main_path_thresh, sep = '_')
main_path_cols <- grep(pattern, colnames(data_epochs), value = TRUE)
main_path_data <- data_epochs[, c('ID', 'SetCond', main_path_cols)]

icc_results <- tibble()

for (measure in feat_vars) {
  for (band in bands) {
    
    col_name <- paste(measure, main_path_conn, band, 
                      main_path_thresh, sep = "_")
    
    if (!col_name %in% colnames(main_path_data)) {
      next
    }
    
    wide_data <- main_path_data %>%
      filter(SetCond %in% ec_conds) %>%
      dplyr::select(ID, SetCond, all_of(col_name)) %>%
      pivot_wider(names_from  = SetCond,
                  values_from = all_of(col_name)) %>%
      dplyr::select(-ID) %>%
      na.omit()
    
    icc_fit <- psych::ICC(wide_data)
    
    # ICC3 = Two-Way Mixed, Consistency (Single Measures)
    icc_val  <- icc_fit$results["Single_fixed_raters", "ICC"]
    icc_low  <- icc_fit$results["Single_fixed_raters", "lower bound"]
    icc_high <- icc_fit$results["Single_fixed_raters", "upper bound"]
    icc_p    <- icc_fit$results["Single_fixed_raters", "p"]
    
    icc_results <- bind_rows(icc_results,
                             tibble(
                               measure  = measure,
                               band     = band,
                               icc      = round(icc_val,  3),
                               ci_lower = round(icc_low,  3),
                               ci_upper = round(icc_high, 3),
                               p        = round(icc_p,    4),
                               n        = nrow(wide_data)
                             )
    )
  }
}

icc_results <- icc_results %>%
  mutate(
    measure = factor(measure, levels = feat_vars),
    band    = factor(band,    levels = bands)
  ) %>%
  arrange(measure, band)

print(icc_results, n = 25)

icc_results %>% 
  dplyr::group_by(measure) %>% 
  summarise(
    meanICC = round(mean(icc),2), 
    sdICC = round(sd(icc),2), 
    minICC = round(min(icc),2), 
    maxICC = round(max(icc),2)
    )

write.csv(icc_results, "Results/EpochCutOff/ICC.csv", row.names = FALSE)

