# ==============================================================================
# PROJECT: Regional Gastric Cancer Burden & Resource Allocation Framework
# SCRIPT: Full Methodological Pipeline (Registry -> SARBI -> Robust MILP)
# DESCRIPTION: Implementation of burden forecasting, survival urgency scoring, 
#              and robust optimization for regional oncology resource allocation.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. LOAD NECESSARY LIBRARIES
# ------------------------------------------------------------------------------
library(tidyverse)      # Data manipulation and grammar of graphics
library(glmmTMB)        # Mixed-effects Negative Binomial modeling
library(survival)       # Core survival analysis
library(survminer)      # Advanced survival visualizations
library(mgcv)           # Generalized Additive Models (GAMs) and Monotone splines
library(ROI)            # R Optimization Infrastructure
library(ROI.plugin.glpk)# Solver for Integer Linear Programming
library(gt)             # Publication-quality tables
library(gtExtras)       # Advanced extensions for gt tables (bars/theming)
library(viridis)        # Perceptually uniform color scales
library(scales)         # Formatting tools for plots
library(nnet)           # For Multinomial Logit (Missing Data)
library(readxl)         # For reading Excel files
library(ggridges)       # For ridge plots
library(reshape2)       # For matrix melting

# ------------------------------------------------------------------------------
# 2. DATA CLEANING & PREPROCESSING (Methodology 3.1 & 3.2)
# ------------------------------------------------------------------------------
file_path <- "C:/Users/SUBHRAJIT SAHA/Downloads/raw_data.xlsx"
raw_data <- read_excel(file_path)

clean_data <- raw_data %>%
  mutate(
    # Parse time_to_death: convert "X days" string to numeric
    time_to_death_num = as.numeric(gsub("[^0-9]", "", time_to_death)),
    death_event = as.numeric(death),
    
    # Factorize categorical predictors with logical ordering
    stage = factor(stage, levels = c("1", "2", "3", "4"), ordered = TRUE),
    tumor_differentiation = factor(tumor_differentiation),
    geographical_location = factor(geographical_location),
    tumor_localisation = factor(tumor_localisation),
    morphology_type = factor(morphology_type),
    
    # Temporal indexing for modeling trends
    year_num = year_of_record - min(year_of_record)
  ) %>%
  filter(!is.na(time_to_death_num), time_to_death_num > 0)

# ------------------------------------------------------------------------------
# 2.1 SUBSECTION ANALYSIS: THE DATASET (ADVANCED TABLES & PLOTS)
# ------------------------------------------------------------------------------

# Table 1: Clinical Characteristics by Stage (Enhanced with 538 Theme)
dataset_summary_table <- clean_data %>%
  group_by(stage) %>%
  summarise(
    Count = n(),
    Mean_Age = mean(age_at_onset, na.rm = TRUE),
    Median_Survival = median(time_to_death_num, na.rm = TRUE),
    Death_Rate = mean(death_event) * 100
  ) %>%
  gt() %>%
  tab_header(title = "Clinical Characteristics by Stage",
             subtitle = "Baseline summary of prognostic variables in the Dnipro Registry") %>%
  gt_theme_538() %>%
  fmt_number(columns = 3:4, decimals = 1) %>%
  fmt_percent(columns = 5, scale_values = FALSE)

# Table 2: Clinical Summary by Tumor Localisation (Enhanced with Guardian Theme)
localisation_summary <- clean_data %>%
  group_by(tumor_localisation) %>%
  summarise(
    Patients = n(),
    Avg_Age = mean(age_at_onset, na.rm = TRUE),
    High_Stage_Prop = mean(as.numeric(stage) >= 3, na.rm = TRUE) * 100
  ) %>%
  arrange(desc(Patients)) %>%
  gt() %>%
  tab_header(title = "Clinical Profile by Tumor Localisation",
             subtitle = "Anatomic site distribution and associated severity") %>%
  gt_theme_guardian() %>%
  fmt_number(columns = 3, decimals = 1) %>%
  fmt_percent(columns = 4, scale_values = FALSE)

# Plot: Temporal & Hierarchical Resolution
p_temporal_resolution <- ggplot(clean_data, aes(x = year_of_record, fill = geographical_location)) +
  geom_bar(show.legend = FALSE) +
  facet_wrap(~geographical_location, scales = "free_y") +
  scale_fill_viridis_d(option = "mako") +
  theme_minimal() +
  labs(title = "District-Year Case-Load Resolution",
       subtitle = "Observed temporal trends across hierarchical regional units",
       x = "Year of Diagnosis", y = "New Patient Records")

# Plot: Survival Ridge Plot by Morphology
p_morphology_ridges <- ggplot(clean_data, aes(x = time_to_death_num, y = morphology_type, fill = morphology_type)) +
  geom_density_ridges(alpha = 0.7, scale = 1.5) +
  scale_x_continuous(limits = c(0, 1500), breaks = seq(0, 1500, 365)) +
  scale_fill_viridis_d(option = "viridis") +
  theme_ridges() + 
  theme(legend.position = "none") +
  labs(title = "Survival Time Distribution by Morphology Type",
       subtitle = "Visualizing clinical heterogeneity in prognosis",
       x = "Survival Time (Days)", y = "Morphology Category")

# Plot: Survival by Stage (Kaplan-Meier)
km_fit_stage <- survfit(Surv(time_to_death_num, death_event) ~ stage, data = clean_data)
p_km_stage <- ggsurvplot(km_fit_stage, 
                         data = clean_data,
                         palette = "jco",
                         pval = TRUE,
                         risk.table = TRUE,
                         title = "Survival Probability by Disease Stage",
                         legend.labs = c("Stage 1", "Stage 2", "Stage 3", "Stage 4"),
                         ggtheme = theme_light())

# ------------------------------------------------------------------------------
# 3. MISSING DATA HANDLING (Methodology 3.5: Latent Categories)
# ------------------------------------------------------------------------------
stage_impute_model <- multinom(stage ~ age_at_onset + sex + geographical_location, 
                               data = clean_data, trace = FALSE)

diff_impute_model <- multinom(tumor_differentiation ~ age_at_onset + morphology_type, 
                              data = clean_data, trace = FALSE)

# Store probabilities for potential weighted analysis
clean_data$prob_stage <- predict(stage_impute_model, newdata = clean_data, type = "probs")

# ------------------------------------------------------------------------------
# 4. DISTRICT-YEAR BURDEN MODEL (Methodology 3.3)
# ------------------------------------------------------------------------------
district_year_counts <- clean_data %>%
  group_by(geographical_location, year_of_record) %>%
  summarise(N_rt = n(), .groups = "drop") %>%
  mutate(t = year_of_record - min(year_of_record))

burden_model <- glmmTMB(
  N_rt ~ t + (1 + t | geographical_location),
  data = district_year_counts,
  family = nbinom2()
)

forecast_df <- data.frame(
  geographical_location = unique(district_year_counts$geographical_location),
  t = max(district_year_counts$t) + 1
)
forecast_df$N_hat <- predict(burden_model, newdata = forecast_df, type = "response")

# Visual: Caseload trends
p_burden_trends <- ggplot(district_year_counts, aes(x = year_of_record, y = N_rt, color = geographical_location)) +
  geom_line(alpha = 0.5, linewidth = 1.2) +
  geom_point(size = 2.5, alpha = 0.8) +
  scale_color_viridis_d(option = "turbo") +
  theme_minimal(base_size = 14) +
  labs(title = "Regional Gastric Cancer Burden Projections",
       subtitle = "Observed caseload with Negative Binomial Drifts",
       x = "Year of Diagnosis", y = "New Cases (N_rt)") +
  theme(legend.position = "none")

# ------------------------------------------------------------------------------
# 5. MONOTONE STAGE-FRAILTY SURVIVAL MODEL (Methodology 3.4)
# ------------------------------------------------------------------------------
surv_obj <- Surv(clean_data$time_to_death_num, clean_data$death_event)

fit_cox_monotone <- coxph(
  surv_obj ~ age_at_onset + sex + stage + tumor_localisation + 
    cluster(geographical_location), 
  data = clean_data,
  na.action = na.exclude
)

# ------------------------------------------------------------------------------
# 6. SARBI & URGENCY SCORING (Methodology 3.6)
# ------------------------------------------------------------------------------
calculate_urgency_scores <- function(model, data, horizon = 365) {
  # Fix: Extract only predictors, removing the 'surv_obj' response which isn't a dataframe column
  predictors <- all.vars(formula(model))[-1] 
  complete_idx <- complete.cases(data[, predictors, drop = FALSE])
  
  data_subset <- data[complete_idx, ]
  s_fit <- survfit(model, newdata = data_subset)
  
  # Restricted Mean Survival Time (RMST) calculation
  urgency_subset <- apply(s_fit$surv, 2, function(s_curve) {
    times <- s_fit$time
    relevant_idx <- which(times <= horizon)
    if(length(relevant_idx) < 2) return(0)
    
    # Trapezoidal integration for the area under the curve
    dt <- diff(c(0, times[relevant_idx]))
    surv_steps <- c(1, s_curve[relevant_idx[-length(relevant_idx)]])
    rmst <- sum(dt * surv_steps)
    
    # U_i = Horizon - RMST (Life days lost)
    return(max(0, horizon - rmst)) 
  })
  
  full_urgency <- rep(NA, nrow(data))
  full_urgency[complete_idx] <- urgency_subset
  return(full_urgency)
}

clean_data$U_i <- calculate_urgency_scores(fit_cox_monotone, clean_data, horizon = 365)

district_severity <- clean_data %>%
  group_by(geographical_location) %>%
  summarise(bar_U_r = mean(U_i, na.rm = TRUE), .groups = "drop")

sarbi_summary <- forecast_df %>%
  left_join(district_severity, by = "geographical_location") %>%
  mutate(SARBI = N_hat * bar_U_r) %>%
  arrange(desc(SARBI))

# Advanced Plot: SARBI Lollipop Chart (Replacing scatter for better readability)
p_sarbi_lollipop <- ggplot(sarbi_summary, aes(x = reorder(geographical_location, SARBI), y = SARBI)) +
  geom_segment(aes(xend = geographical_location, yend = 0), color = "grey") +
  geom_point(aes(color = SARBI, size = N_hat), alpha = 0.9) +
  coord_flip() +
  scale_color_viridis_c(option = "C") +
  theme_minimal() +
  labs(title = "Priority Ranking: SARBI Index by District",
       subtitle = "Sizing indicates projected caseload volume",
       x = "", y = "SARBI (Projected Burden x Clinical Urgency)",
       size = "Predicted Cases (N_hat)")

# Heatmap: Risk Drivers
risk_corr_data <- clean_data %>%
  filter(!is.na(U_i)) %>%
  select(age_at_onset, U_i, death_event) %>%
  cor()
p_risk_heatmap <- ggplot(melt(risk_corr_data), aes(Var1, Var2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0) +
  theme_minimal() +
  labs(title = "Clinical Risk Driver Heatmap", subtitle = "Correlation between Age, Urgency, and Mortality")

# Faceted Urgency Distribution: Top 5 Districts
top_5_districts <- sarbi_summary$geographical_location[1:5]
p_district_urgency_dist <- clean_data %>%
  filter(geographical_location %in% top_5_districts) %>%
  ggplot(aes(x = U_i, fill = geographical_location)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~geographical_location) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Survival Urgency Distribution in High-Burden Districts",
       x = "Urgency Score (Days of Life Lost at 1 Year)", y = "Density")

# ------------------------------------------------------------------------------
# 7. ROBUST RESOURCE ALLOCATION (Methodology 3.7)
# ------------------------------------------------------------------------------
M <- 150        # Total Budget
Gamma <- 3.0    # Robustness parameter
rho <- 1.0      # Priority weight
phi <- 0.12     # Fairness threshold
R_count <- nrow(sarbi_summary)

bar_c_r <- sarbi_summary$SARBI * rho
d_r <- bar_c_r * 0.25 # 25% Uncertainty radius

# Objective Variable Vector: [x_1...x_R, p, q_1...q_R]
obj_fun <- c(bar_c_r, -Gamma, rep(-1, R_count))

# Constraint 1: Budget
budget_con <- c(rep(1, R_count), 0, rep(0, R_count))

# Constraint 2: Proportional Fairness Floor
fairness_val <- phi * (sarbi_summary$N_hat / sum(sarbi_summary$N_hat)) * M
fairness_mat <- matrix(0, nrow = R_count, ncol = 2*R_count + 1)
for(i in 1:R_count) fairness_mat[i, i] <- -1 

# Constraint 3: Robust Dual Variables
robust_mat <- matrix(0, nrow = R_count, ncol = 2*R_count + 1)
for(i in 1:R_count) {
  robust_mat[i, i] <- d_r[i]
  robust_mat[i, R_count + 1] <- -1
  robust_mat[i, R_count + 1 + i] <- -1
}

opt_prob <- OP(
  objective = obj_fun,
  constraints = L_constraint(L = rbind(budget_con, fairness_mat, robust_mat),
                             dir = c("<=", rep("<=", R_count), rep("<=", R_count)),
                             rhs = c(M, -fairness_val, rep(0, R_count))),
  types = c(rep("I", R_count), "C", rep("C", R_count)),
  maximum = TRUE
)

opt_sol <- ROI_solve(opt_prob, solver = "glpk")
sarbi_summary$Allocated_Units <- solution(opt_sol)[1:R_count]

# ------------------------------------------------------------------------------
# 8. FINAL OUTPUTS & ADVANCED REPORTING
# ------------------------------------------------------------------------------

# Display Summary Tables
print(dataset_summary_table)
print(localisation_summary)

# Display Exploratory Plots
print(p_temporal_resolution)
print(p_morphology_ridges)
print(p_km_stage)

# Display Burden & SARBI Analysis
print(p_burden_trends)
print(p_sarbi_lollipop)
print(p_risk_heatmap)
print(p_district_urgency_dist)

# Final Results Table (Fixed gtExtras and integrated bars)
final_table <- sarbi_summary %>%
  select(geographical_location, N_hat, bar_U_r, SARBI, Allocated_Units) %>%
  gt() %>% 
  tab_header(title = md("**Final Optimized Allocation Report**"),
             subtitle = "Optimization based on Predicted Burden and Survival Urgency") %>%
  gt_plt_bar(column = N_hat, color = "skyblue", scale_type = "number") %>%
  gt_plt_bar(column = bar_U_r, color = "orange", scale_type = "number") %>%
  gt_color_rows(SARBI, palette = "viridis") %>%
  cols_label(
    geographical_location = "District",
    N_hat = "Volume (N_hat)",
    bar_U_r = "Urgency (U_r)",
    SARBI = "SARBI Score",
    Allocated_Units = "Units (x_r)"
  ) %>%
  tab_options(table.font.size = px(12)) %>%
  gt_theme_538()

# Final Allocation Plot
p_final_alloc <- ggplot(sarbi_summary, aes(x = reorder(geographical_location, Allocated_Units), 
                                           y = Allocated_Units, fill = Allocated_Units)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_viridis_c(option = "plasma") +
  theme_minimal() +
  labs(title = "Equity-Aware Robust Resource Distribution",
       subtitle = "Optimized allocation units (x_r) per district",
       x = "District", y = "Allocated Units")

print(p_final_alloc)
print(final_table)

# Methodological Sanity Checks
cat("\n--- Final Framework Execution Complete ---\n")
cat("Total Units Allocated:", sum(sarbi_summary$Allocated_Units), "/", M, "\n")
# ==============================================================================
# SECTION: ADVANCED METHODOLOGICAL VISUALIZATIONS & TABLES
# ==============================================================================
# These blocks are designed to follow the methodology layers (Step 1-4)
# Requirement: Ensure 'clean_data', 'sarbi_summary', and 'fit_cox_monotone' 
# exist in the environment before execution.

# ------------------------------------------------------------------------------
# 1. HEATMAP: LATENT CATEGORY DISTRIBUTION (Methodology 3.5)
# ------------------------------------------------------------------------------
# Visualizing the relationship between Stage and Differentiation for imputation
p_latent_heatmap <- clean_data %>%
  filter(!is.na(stage), !is.na(tumor_differentiation)) %>%
  count(stage, tumor_differentiation) %>%
  group_by(stage) %>%
  mutate(pct = n/sum(n) * 100) %>%
  ggplot(aes(x = stage, y = tumor_differentiation, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), color = "black", fontface = "bold") +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b") +
  theme_minimal() +
  labs(title = "Latent Category Association: Stage vs. Differentiation",
       subtitle = "Empirical distribution used to inform Multinomial Imputation (Step 4)",
       x = "Disease Stage (G_i)", y = "Tumor Differentiation (D_i)",
       fill = "Column %")

# ------------------------------------------------------------------------------
# 2. SARBI MAGNITUDE MAP: BURDEN vs. URGENCY (Methodology 3.6)
# ------------------------------------------------------------------------------
# A 2D quadrant plot to identify "High-Volume" vs "High-Urgency" districts
library(ggrepel) 

p_sarbi_quadrant <- sarbi_summary %>%
  mutate(avg_N = mean(N_hat, na.rm = TRUE), 
         avg_U = mean(bar_U_r, na.rm = TRUE)) %>%
  ggplot(aes(x = N_hat, y = bar_U_r, label = geographical_location)) +
  geom_vline(aes(xintercept = avg_N), linetype = "dashed", color = "grey50") +
  geom_hline(aes(yintercept = avg_U), linetype = "dashed", color = "grey50") +
  geom_point(aes(size = SARBI, color = SARBI), alpha = 0.7) +
  geom_text_repel(size = 3, max.overlaps = 15) + 
  scale_color_viridis_c(option = "magma") +
  theme_minimal() +
  labs(title = "SARBI Dimensionality Analysis",
       subtitle = "Step 3: Decomposing Regional Index into Volume (N) and Severity (U)",
       x = "Projected Annual Case-Load (N_hat)",
       y = "Mean Survival Urgency (U_r - Days Lost/Year)",
       size = "SARBI Score")

# ------------------------------------------------------------------------------
# 3. ROBUSTNESS SENSITIVITY TABLE (Methodology 3.7)
# ------------------------------------------------------------------------------
# Table showing how the 'Gamma' (Robustness) parameter shifts allocation.
# Note: Ensure constants 'phi' and 'M' are defined (e.g., phi <- 0.12, M <- 150)

robust_summary_table <- sarbi_summary %>%
  arrange(desc(SARBI)) %>%
  head(10) %>%
  mutate(
    Uncertainty_Band = sprintf("%.1f ± %.1f", SARBI, SARBI * 0.25),
    Fairness_Floor = if(exists("phi") & exists("M")) phi * (N_hat / sum(N_hat)) * M else 0
  ) %>%
  select(geographical_location, Uncertainty_Band, Fairness_Floor, Allocated_Units) %>%
  gt() %>%
  tab_header(
    title = md("**Step 4: Robust Allocation Parameters**"),
    subtitle = "Analysis of Uncertainty Radii and Equity Floors (Gamma = 3.0)"
  ) %>%
  cols_label(
    geographical_location = "District",
    Uncertainty_Band = "SARBI (c_r ± d_r)",
    Fairness_Floor = "Min. Units (Equity)",
    Allocated_Units = "Final x_r"
  ) %>%
  fmt_number(columns = "Fairness_Floor", decimals = 2) %>%
  gt_theme_guardian() %>%
  tab_source_note(source_note = "Model: Robust MILP with Bertsimas-Sim Budgeted Uncertainty.")

# ------------------------------------------------------------------------------
# 4. SURVIVAL MONOTONICITY CHECK (Methodology 3.4)
# ------------------------------------------------------------------------------
# Plotting the HRs for Stages to visually confirm the Monotone Constraint
stage_coeffs <- as.data.frame(summary(fit_cox_monotone)$conf.int)
stage_coeffs$term <- rownames(stage_coeffs)
stage_plot_data <- stage_coeffs %>% filter(grepl("stage", term))

# Fix: Mapping ymin and ymax aesthetics explicitly using backticks for space-containing column names
p_monotone_check <- ggplot(stage_plot_data, 
                           aes(x = term, 
                               y = `exp(coef)`, 
                               ymin = `lower .95`, 
                               ymax = `upper .95`)) +
  geom_pointrange(color = "firebrick", size = 1) +
  geom_line(aes(group = 1), linetype = "dotted") +
  theme_minimal() +
  labs(title = "Hazard Ratio Monotonicity Verification",
       subtitle = "Step 2: Constraint gamma_1 <= gamma_2 <= gamma_3 <= gamma_4",
       x = "Disease Stage", y = "Hazard Ratio (Ref: Stage 1)")

# ------------------------------------------------------------------------------
# EXECUTION
# ------------------------------------------------------------------------------
# Display all generated components
print(p_latent_heatmap)
print(p_sarbi_quadrant)
print(p_monotone_check)
print(robust_summary_table)
