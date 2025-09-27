# Meta analysis for Chiari I
#install.packages("forestplot")
#install.packages("metafor")
library(metafor)
library(mice) 
library(pROC)
library(googlesheets4)
library(dplyr)
library(finalfit)
library(ggplot2)
library(data.table)

chiari_df <- read_sheet("https://docs.google.com/spreadsheets/d/18pJWqXaxackQhD7c2-jg8Ei9tanaQcwXXYhvt8A7fFY/edit?usp=sharing", sheet = "wes_df")

# CSF leak data
# Events and total sample size

# Apply continuity correction
chiari_df$csf_leak_plus_pseudo_corrected <- chiari_df$csf_leak_plus_pseudo
chiari_df$csf_leak_plus_pseudo_corrected[chiari_df$csf_leak_plus_pseudo == 0] <- 0.5

# Compute log odds ratio and variance for each study
# Prepare the logOR and its variance for meta-analysis
chiari_df <- chiari_df %>%
  mutate(
    # Calculate log odds ratio (logOR)
    logOR = log((csf_leak_plus_pseudo_corrected / (sample_size - csf_leak_plus_pseudo_corrected)) / 
                  (1 - (csf_leak_plus_pseudo_corrected / sample_size))),
    
    # Calculate the variance of logOR
    var_logOR = 1 / csf_leak_plus_pseudo_corrected + 1 / (sample_size - csf_leak_plus_pseudo_corrected)
  )

# Treat male_prop as a number
chiari_df$male_prop <- as.numeric(unlist(chiari_df$male_prop))

# Perform the meta-regression (autograft_group + fat_graft + sealant)
meta_regression <- rma(yi = logOR, vi = var_logOR, mods = ~ duraplasty + fat_graft + sealant + age + male_prop, data = chiari_df)

# Perform the meta-regression (incision)
meta_regression <- rma(yi = logOR, vi = var_logOR, mods = ~ incision, data = chiari_df)

# View the summary of the meta-regression results
summary(meta_regression)

# Extract coefficients, standard errors, z-values, and p-values from the meta-regression
coefficients <- meta_regression$beta
std_errors <- meta_regression$se
z_values <- meta_regression$zval
p_values <- meta_regression$pval

# Extract correct variable names (including intercept and moderators)
variable_names <- c("(Intercept)", names(meta_regression$beta)[-1])  # '-1' removes the intercept

# Create a data frame for meta-regression results
meta_regression_table <- data.frame(
  Variables = variable_names,
  Coefficients = coefficients,
  Std_Error = std_errors,
  Z_Value = z_values,
  P_Values = p_values,
  CI_Lower = meta_regression$ci.lb,
  CI_Upper = meta_regression$ci.ub
)

# Export to Google Sheets
write_sheet(meta_regression_table, ss = 
              "https://docs.google.com/spreadsheets/d/18pJWqXaxackQhD7c2-jg8Ei9tanaQcwXXYhvt8A7fFY/edit?usp=sharing", 
            sheet = "meta_regression_report")

# Subset the data to include only studies where duraplasty is Biological
biological_df <- subset(chiari_df, duraplasty == "Biological")

# Perform the meta-regression using biological_subtype as the modifier
meta_regression_biological <- rma(yi = logOR, 
                                  vi = var_logOR, 
                                  mods = ~ biological_subgroup + fat_graft + sealant, 
                                  data = biological_df)

# View the summary of the meta-regression results
summary(meta_regression_biological)

# Extract coefficients, standard errors, z-values, and p-values from the meta-regression
coefficients_biological <- meta_regression_biological$beta
std_errors_biological <- meta_regression_biological$se
z_values_biological <- meta_regression_biological$zval
p_values_biological <- meta_regression_biological$pval

# Get variable names (including intercept)
variable_names_biological <- names(meta_regression_biological$beta)

# Create a data frame for the meta-regression results
meta_regression_biological_table <- data.frame(
  Variables = variable_names_biological,
  Coefficients = coefficients_biological,
  Std_Error = std_errors_biological,
  Z_Value = z_values_biological,
  P_Values = p_values_biological,
  CI_Lower = meta_regression_biological$ci.lb,
  CI_Upper = meta_regression_biological$ci.ub
)

  
# Export to Google Sheets
write_sheet(meta_regression_biological_table, ss = 
                "https://docs.google.com/spreadsheets/d/18pJWqXaxackQhD7c2-jg8Ei9tanaQcwXXYhvt8A7fFY/edit?usp=sharing", 
              sheet = "meta_regression_biological_report")
  

# In response to patti's feedback about mortality (thus leading to loss of data
# about whether or not construct failure was signficant)

# Create contingency table
data <- matrix(c(6, 35, 19, 51), nrow = 2, byrow = TRUE)
colnames(data) <- c("Mortality", "No Mortality")
rownames(data) <- c("Construct Failure", "No Construct Failure")

# Perform chi-square test
chisq.test(data)

# no difference there - what about YES vs. NO reop for construct failure vs. # mortalities

data <- matrix(c(2, 10, 23, 79), nrow = 2, byrow = TRUE)
colnames(data) <- c("Mortality", "No Mortality")
rownames(data) <- c("Reoperation", "No Reoperation")

# Perform chi-square test
chisq.test(data)

# Just in the cohort of construct failure

# Data setup for chi-square test
observed <- matrix(c(2, 9, 4, 26), nrow = 2)

# Perform Chi-Square test
result <- chisq.test(observed)
result$statistic
result$p.value

# Data setup for Fisher's Exact Test
observed <- matrix(c(2, 9, 4, 26), nrow = 2)

# Perform Fisher's Exact Test
result <- fisher.test(observed)
result$p.value



# Forest plots?
library(ggplot2)
library(dplyr)

# Create a dataframe manually from your results
library(ggplot2)
library(dplyr)

# Format results from the three models
plibrary(ggplot2)
library(dplyr)

0