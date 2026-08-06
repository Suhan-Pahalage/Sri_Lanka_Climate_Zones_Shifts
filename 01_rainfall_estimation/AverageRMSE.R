# =====================================================================
# SPATIAL KRIGING: MULTI-YEAR SEASONAL CROSS-VALIDATION (RMSE & MAE)
# =====================================================================

suppressPackageStartupMessages(library(sp))
suppressPackageStartupMessages(library(gstat))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(Metrics))

# 1. Setup Data Paths and Time Period Variables
base_folder <- "C:/Users/suhan pahalage/Desktop/UniResearch/CHIRP Analysis/corrected/"
start_year <- 1991
end_year <- 2020

# Initialize an empty dataframe to collect results across all years
all_results <- data.frame(
  Year = integer(),
  Month = character(),
  Selected_Model = character(),
  RMSE_mm = numeric(),
  MAE_mm = numeric(),
  stringsAsFactors = FALSE
)

cat(paste("Starting Multi-Year Cross-Validation for Period:", start_year, "-", end_year, "\n\n"))

# 2. Loop Through All Years and Months
for (year in start_year:end_year) {
  cat(paste("=========================================\n"))
  cat(paste("Processing Year:", year, "\n"))
  cat(paste("=========================================\n"))
  
  for (month in 1:12) {
    
    month_str <- sprintf("%02d", month)
    file_name <- paste0(base_folder, year, month_str, ".csv")
    
    # Check if file exists, skip if missing
    if (!file.exists(file_name)) {
      cat("File missing for", year, "-", month_str, "- Skipping...\n")
      next
    }
    
    # Read and clean data
    df <- read.csv(file_name)
    df_clean <- df %>%
      filter(!is.na(RF)) %>%
      mutate(RF_log = log1p(RF)) %>%
      select(LONGITUDE, LATITUDE, RF, RF_log)
    
    coordinates(df_clean) <- ~LONGITUDE+LATITUDE
    proj4string(df_clean) <- CRS("+proj=longlat +datum=WGS84")
    
    models_to_test <- c("Sph", "Exp", "Gau", "Lin")
    best_month_rmse <- Inf
    best_month_mae <- 0
    best_month_model <- ""
    
    # Test Variogram Models
    for (model_type in models_to_test) {
      empirical_vgm <- variogram(RF_log ~ 1, data = df_clean)
      fitted_vgm <- tryCatch({
        fit.variogram(empirical_vgm, vgm(psill = 0.4, model = model_type, range = 0.5, nugget = 0.05))
      }, error = function(e) return(NULL))
      
      if (is.null(fitted_vgm)) next
      
      cv_results <- krige.cv(RF_log ~ 1, locations = df_clean, model = fitted_vgm, nfold = nrow(df_clean), verbose = FALSE)
      
      predicted_mm <- expm1(cv_results$var1.pred)
      actual_mm <- df_clean$RF
      
      current_rmse <- rmse(actual_mm, predicted_mm)
      current_mae <- mae(actual_mm, predicted_mm)
      
      # Determine best model based on RMSE
      if (current_rmse < best_month_rmse) {
        best_month_rmse <- current_rmse
        best_month_mae <- current_mae
        best_month_model <- model_type
      }
    }
    
    # 3. Store Results for the current Year and Month
    # Check to make sure a model was successfully fitted
    if (best_month_rmse < Inf) {
      all_results <- rbind(all_results, data.frame(
        Year = year,
        Month = month_str,
        Selected_Model = best_month_model,
        RMSE_mm = round(best_month_rmse, 2),
        MAE_mm = round(best_month_mae, 2)
      ))
      
      cat(sprintf("  Month: %s | Model: %3s | RMSE: %6.2f | MAE: %6.2f\n", 
                  month_str, best_month_model, best_month_rmse, best_month_mae))
    } else {
      cat(sprintf("  Month: %s | Failed to fit any variogram model.\n", month_str))
    }
  }
}

# =====================================================================
# 4. CALCULATE MONTHLY AVERAGES ACROSS THE TIME PERIOD
# =====================================================================

monthly_averages <- all_results %>%
  group_by(Month) %>%
  summarize(
    Avg_RMSE_mm = round(mean(RMSE_mm, na.rm = TRUE), 2),
    Avg_MAE_mm = round(mean(MAE_mm, na.rm = TRUE), 2),
    Years_Count = n() # Keeps track of how many years contributed to the average
  ) %>%
  arrange(Month)

cat("\n=========================================\n")
cat("MULTI-YEAR MONTHLY ERROR AVERAGES (", start_year, "-", end_year, ")\n", sep="")
cat("=========================================\n")
print(monthly_averages, row.names = FALSE)
cat("=========================================\n")

# =====================================================================
# 5. EXPORT RESULTS TO CSV
# =====================================================================

# Define save paths
raw_results_path <- paste0(base_folder, "Pure_Kriging_Errors_", start_year, "_", end_year, ".csv")
avg_results_path <- paste0(base_folder, "Pure_Kriging_Monthly_Averages_", start_year, "_", end_year, ".csv")

# Write to CSV
write.csv(all_results, file = raw_results_path, row.names = FALSE)
write.csv(monthly_averages, file = avg_results_path, row.names = FALSE)

cat(paste("\n-> Success! Full raw results saved to:\n   ", raw_results_path))
cat(paste("\n-> Success! Monthly averages saved to:\n   ", avg_results_path, "\n"))

