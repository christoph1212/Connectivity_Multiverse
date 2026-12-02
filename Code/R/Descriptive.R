## Descriptive Analysis
# This script is part of the study "Reliability and Robustness of Resting-State 
# EEG Graph-Theoretical Correlates of Fluid Intelligence: A Preregistered 
# Multiverse Analysis". It performs descriptive analyses
#
# Written by: Christoph Fruehlinger
# Last edit: November 2026

# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------

## Load relevant packages for further analysis
if (!require("pacman")) install.packages("pacman")
pacman::p_load(psych, tidyverse, psychometric, ggh4x)

options(scipen=999)
rm(list = ls())
set.seed(42)

data <- read.csv("Data/Connectivity/Graph_data.csv", header = TRUE)
main_path_conn   <- "imcoh"
main_path_thresh <- "dens"
data <- data %>%
  mutate(SetCond = paste(Run, Condition, sep = "_"))

# Load Logs for Epochs Count
logpath <- "Data/Log/Preproc/All_Logs.csv"
logs <- read.csv(logpath)

data <- left_join(data, logs, by = c("ID", "Run", "Condition"))

# Select main path columns
pattern        <- paste('[a-z0-9]+', main_path_conn, '[a-z0-9]+', 
                        main_path_thresh, sep = '_')
main_path_cols <- grep(pattern, colnames(data), value = TRUE)
main_path_data <- data[, c('ID', 'SetCond', main_path_cols,
                           "Phase_Epochs", "oAEC_Epochs")]

subs <- main_path_data %>% 
  filter(SetCond == "first_eyes_closed" 
         & Phase_Epochs >= 10 
         & oAEC_Epochs >= 20) %>% 
  pull("ID") %>% 
  unique() %>%
  sort()

# ------------------------------------------------------------------------------
# Descriptive Analysis
# ------------------------------------------------------------------------------

# Add Sociodemographic Data
socio_table = read.csv("Data/SocioDemographics.txt", header = T, 
                       na.strings = c("", "NA"))

## Convert columns to factors and rename levels
socio_table$Gender <- as.factor(socio_table$Gender)
socio_table$HormonalContraceptives <- as.factor(socio_table$HormonalContraceptives)
socio_table$Ethnicity <- as.factor(socio_table$Ethnicity)
socio_table$MaritalStatus <- as.factor(socio_table$MaritalStatus)
socio_table$Occupancy <- as.factor(socio_table$Occupancy)
socio_table$HighestDegree <- as.factor(socio_table$HighestDegree)
socio_table$monthlyBruttoIncome <- as.factor(socio_table$monthlyBruttoIncome)

levels(socio_table$Gender)[levels(socio_table$Gender) == 1] <- "Female"
levels(socio_table$Gender)[levels(socio_table$Gender) == 2] <- "Male"
levels(socio_table$HormonalContraceptives)[levels(socio_table$HormonalContraceptives) == 1] <- "Yes"
levels(socio_table$HormonalContraceptives)[levels(socio_table$HormonalContraceptives) == 2] <- "No"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 1] <- "European"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 2] <- "Arabic"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 3] <- "African"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 4] <- "Asian"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 5] <- "Hisp"
levels(socio_table$Ethnicity)[levels(socio_table$Ethnicity) == 6] <- "other"
levels(socio_table$MaritalStatus)[levels(socio_table$MaritalStatus) == 1] <- "Single"
levels(socio_table$MaritalStatus)[levels(socio_table$MaritalStatus) == 2] <- "Relationship"
levels(socio_table$MaritalStatus)[levels(socio_table$MaritalStatus) == 3] <- "legal Partnership"
levels(socio_table$MaritalStatus)[levels(socio_table$MaritalStatus) == 4] <- "Divorced"
levels(socio_table$MaritalStatus)[levels(socio_table$MaritalStatus) == 5] <- "Widowed"
levels(socio_table$Occupancy)[levels(socio_table$Occupancy) == 1] <- "Working"
levels(socio_table$Occupancy)[levels(socio_table$Occupancy) == 2] <- "Student"
levels(socio_table$Occupancy)[levels(socio_table$Occupancy) == 3] <- "unemployed"
levels(socio_table$HighestDegree)[levels(socio_table$HighestDegree) == 1] <- "Hauptschule"
levels(socio_table$HighestDegree)[levels(socio_table$HighestDegree) == 2] <- "Realschule"
levels(socio_table$HighestDegree)[levels(socio_table$HighestDegree) == 3] <- "Abitur"
levels(socio_table$HighestDegree)[levels(socio_table$HighestDegree) == 4] <- "Hochschulabschluss"
levels(socio_table$HighestDegree)[levels(socio_table$HighestDegree) == 5] <- "Promotion"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 1] <- "<500"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 2] <- "500-1000"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 3] <- "1000-2000"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 4] <- "2000-3000"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 5] <- ">3000"
levels(socio_table$monthlyBruttoIncome)[levels(socio_table$monthlyBruttoIncome) == 6] <- "no info"

# Filter included participants
socio_fullSample <- socio_table %>% 
  filter(ID %in% subs)

# Calculate descriptive statistics of the sample demographics
# absolute Values
table(socio_fullSample$HighestDegree, useNA = "always")
table(socio_fullSample$Occupancy, useNA = "always")
table(socio_fullSample$Ethnicity, useNA = "always")
table(socio_fullSample$Gender, useNA = "always")

# relative Values
prop.table(table(socio_fullSample$HighestDegree, useNA = "always"))
prop.table(table(socio_fullSample$Occupancy, useNA = "always"))
prop.table(table(socio_fullSample$Ethnicity, useNA = "always"))
prop.table(table(socio_fullSample$Gender, useNA = "always"))

# Percolation thresholds
percols <- data %>% dplyr::select(starts_with("Percol_Thresh"))
describe(percols)

# Load intelligence scores
IST_full <- read.csv("Data/IST_fulltable.csv", sep = ",", header = T)

IST_full$fluid <- rowSums(IST_full[,2:21])

IST_full$cryst <- rowSums(IST_full[,22:105])

IST_filtered <- IST_full %>%
  filter(ID %in% subs)

# Descriptive analysis of intelligence scores
describe(IST_filtered[,(ncol(IST_filtered)-1):ncol(IST_filtered)])

gf_omega <- omega(IST_filtered[,2:21], plot = F)

gc_omega <- omega(IST_filtered[,22:105], plot = F)

message(paste0("\n", "Fluid and Crystallized Intelligence McDonald's Omega:", "\n",
           "gf: ", round(gf_omega$omega.tot, 3), "\n",
           "gc: ", round(gc_omega$omega.tot, 3)))

# Load BFI data
BFI_coding <- read.csv("Data/Personality_Items_coding.csv", sep = ';')
new_names <- c("ID", BFI_coding$Subskala2)
BFI_scores <- read.csv("Data/Personality_Items.csv", col.names = new_names)
BFI_scores <- BFI_scores %>% 
  filter(ID %in% subs)

## Calculate Facet- and Trait-Means
# Agreeableness
BFI_scores$Agreeableness <- BFI_scores %>% 
  dplyr::select(contains(c("Compassion",
                           "Respectfulness",
                           "Trust"))) %>%
  rowMeans()

BFI_scores$Compassion <- BFI_scores %>% 
  dplyr::select(contains("Compassion")) %>% 
  rowMeans()

BFI_scores$Respectfulness <- BFI_scores %>% 
  dplyr::select(contains("Respectfulness")) %>% 
  rowMeans()

BFI_scores$Trust <- BFI_scores %>% 
  dplyr::select(contains("Trust")) %>% 
  rowMeans()

# Conscientiousness
BFI_scores$Conscientiousness <- BFI_scores %>% 
  dplyr::select(contains(c("Organization",
                           "Productiveness",
                           "Responsibility"))) %>%
  rowMeans()

BFI_scores$Organization <- BFI_scores %>% 
  dplyr::select(contains("Organization")) %>% 
  rowMeans()

BFI_scores$Productiveness <- BFI_scores %>% 
  dplyr::select(contains("Productiveness")) %>% 
  rowMeans()

BFI_scores$Responsibility <- BFI_scores %>% 
  dplyr::select(contains("Responsibility")) %>% 
  rowMeans()

# Extraversion
BFI_scores$Extraversion <- BFI_scores %>% 
  dplyr::select(contains(c("Sociability",
                           "Assertiveness",
                           "EnergyLevel"))) %>%
  rowMeans()

BFI_scores$Sociability <- BFI_scores %>% 
  dplyr::select(contains("Sociability")) %>% 
  rowMeans()

BFI_scores$Assertiveness <- BFI_scores %>% 
  dplyr::select(contains("Assertiveness")) %>% 
  rowMeans()

BFI_scores$EnergyLevel <- BFI_scores %>% 
  dplyr::select(contains("EnergyLevel")) %>% 
  rowMeans()

# Neuroticism
BFI_scores$Neuroticism <- BFI_scores %>% 
  dplyr::select(contains(c("Anxiety",
                           "Depression",
                           "EmotionalVolatility"))) %>%
  rowMeans()

BFI_scores$Anxiety <- BFI_scores %>% 
  dplyr::select(contains("Anxiety")) %>% 
  rowMeans()

BFI_scores$Depression <- BFI_scores %>% 
  dplyr::select(contains("Depression")) %>% 
  rowMeans()

BFI_scores$EmotionalVolatility <- BFI_scores %>% 
  dplyr::select(contains("EmotionalVolatility")) %>% 
  rowMeans()

# Openness
BFI_scores$Openness <- BFI_scores %>% 
  dplyr::select(contains(c("AestheticSensitivity",
                           "IntellectualCuriosity",
                           "CreativeImagination"))) %>%
  rowMeans()

BFI_scores$AestheticSensitivity <- BFI_scores %>% 
  dplyr::select(contains("AestheticSensitivity")) %>% 
  rowMeans()

BFI_scores$IntellectualCuriosity <- BFI_scores %>% 
  dplyr::select(contains("IntellectualCuriosity")) %>% 
  rowMeans()

BFI_scores$CreativeImagination <- BFI_scores %>% 
  dplyr::select(contains("CreativeImagination")) %>% 
  rowMeans()

# Descriptive analysis of personality scores
describe(BFI_scores[,62:81])

agreeableness_omega <- BFI_scores %>% 
  dplyr::select(contains(c("Compassion",
                           "Respectfulness",
                           "Trust"))) %>%
  omega(plot = F)

conscientiousness_omega <- BFI_scores %>% 
  dplyr::select(contains(c("Organization",
                           "Productiveness",
                           "Responsibility"))) %>%
  omega(plot = F)

extraversion_omega <- BFI_scores %>% 
  dplyr::select(contains(c("Sociability",
                           "Assertiveness",
                           "EnergyLevel"))) %>%
  omega(plot = F)

neuroticism_omega <- BFI_scores %>% 
  dplyr::select(contains(c("Anxiety",
                           "Depression",
                           "EmotionalVolatility"))) %>%
  omega(plot = F)

openness_omega <- BFI_scores %>% 
  dplyr::select(contains(c("AestheticSensitivity",
                           "IntellectualCuriosity",
                           "CreativeImagination"))) %>%
  omega(plot = F)

message(paste0("\n", "Personality Traits McDonald's Omega:", "\n",
               "Agreeableness:     ", round(agreeableness_omega$omega.tot, 3), "\n",
               "Conscientiousness: ", round(conscientiousness_omega$omega.tot, 3), "\n",
               "Extraversion:      ", round(extraversion_omega$omega.tot, 3), "\n",
               "Neuroticism:       ", round(neuroticism_omega$omega.tot, 3), "\n",
               "Openness:          ", round(openness_omega$omega.tot, 3)))

# Bivariate Correlations, Scatter Plots & Histograms
bind_cols(
  IST_filtered %>% 
    dplyr::select(fluid, cryst),
  BFI_scores %>% 
    dplyr::select(Agreeableness, Conscientiousness, Extraversion, Neuroticism,
      Openness)
) %>%
  psych::pairs.panels()

# ------------------------------------------------------------------------------
# Log File Analysis
# ------------------------------------------------------------------------------
logs <- logs %>%
  mutate(SetCond = paste(Run, Condition, sep = "_"))

logs <- logs %>% 
  filter(SetCond == "first_eyes_closed" & ID %in% subs)

describe(logs)

logs_long <- logs %>%
  pivot_longer(
    cols = c(oAEC_Epochs, Removed_oAEC_Epochs,
             Phase_Epochs, Removed_Phase_Epochs,
             ICs_removed, Interpolated_Channels),
    names_to = "Measure",
    values_to = "Count"
  ) %>%
  mutate(
    Category = case_when(
      Measure %in% c("oAEC_Epochs", "Removed_oAEC_Epochs",
                     "Phase_Epochs", "Removed_Phase_Epochs") ~ "Epochs",
      Measure %in% c("ICs_removed", "Interpolated_Channels") ~ "Artifacts"
    )
  )

ggplot(logs_long, aes(x = Measure, y = Count)) +
  geom_boxplot() +
  facet_wrap(~Category, scales = "free_x") +
  theme_bw()

# ------------------------------------------------------------------------------
# Adjacency File Analysis
# ------------------------------------------------------------------------------
adj_info <- read.csv("Data/Log/Connectivity/Checks.csv", header = TRUE)
adj_info <- adj_info %>%
  mutate(SetCond = paste(Run, Condition, sep = "_"))
adj_info_l <- pivot_longer(adj_info, cols = imcoh_delta_omst:Percol_Thresh_oaec_beta, 
                           names_to = "Spec", values_to = "Value") %>% 
  dplyr::select(-c(Run, Condition)) %>%
  dplyr::filter(SetCond == "first_eyes_closed") %>%
  mutate(
    Spec = if_else(
      grepl("^Percol_Thresh_", Spec),
      sub("^Percol_Thresh_(.*)_(delta|theta|alpha1|alpha2|beta)$", "\\1_\\2_Percol", Spec),
      Spec
    )
  ) %>%
  separate(
    Spec,
    into = c("Measure", "Band", "Thresh"),
    sep = "_"
  ) %>%
  mutate(Thresh = recode_factor(Thresh,
                            Percol = 'Percolation Threshold',
                            omst   = 'OMST',
                            mcc    =  'MCC',
                            eco    = 'ECO'),
         Band = recode_factor(Band,
                         delta  = 'Delta',
                         theta  = 'Theta',
                         alpha1 = 'Alpha-1',
                         alpha2 = 'Alpha-2',
                         beta   = 'Beta'),
         Measure = recode_factor(Measure,
                          imcoh = 'ImCoh',
                          pli   = 'PLI',
                          wpli  = 'wPLI',
                          pcoh  = 'PCoh',
                          oaec  = 'oAEC'))

summary_df <- adj_info_l %>%
  group_by(Measure, Thresh, Band) %>%
  summarise(
    mean = mean(Value, na.rm = T),
    lower = quantile(Value, 0.025, na.rm = T),
    upper = quantile(Value, 0.975, na.rm = T),
    .groups = "drop"
  )

edge_prop <- ggplot(adj_info_l, aes(x = Band, y = Value, fill = Band)) +
  geom_violin(scale = "count") +
  geom_errorbar(data = summary_df, aes(y = mean, ymin = lower, ymax = upper),
                  colour = "black", width = 0.1) +
  geom_point(data = summary_df, aes(y = mean)) + 
  facet_grid2(Thresh ~ Measure, scales = "free_y") +
  scale_fill_viridis_d() + 
  theme_bw() + 
  ylab("Edge Density") +
  theme(axis.text = element_text(size=20),
        strip.text = element_text(size=26, face="bold"),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 24),
        legend.position = "none"
  )

ggsave("Results/Edge_Proportion.png", plot = edge_prop, width = 28, height = 18,
       dpi = 300, bg = "white")
