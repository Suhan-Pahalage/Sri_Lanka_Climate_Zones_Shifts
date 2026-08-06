# --- Step 0: Load Required Libraries ---
library(GET)
library(hetGP)   # Replaces GPfit to handle spatially varying noise
library(mvtnorm) # Required to simulate from the GP predictive distribution
library(dplyr)
library(ggplot2)

# --- Step 1: Configuration ---
base_path <- "C:/Users/suhan pahalage/Desktop/finale/Data/csv_Average/"
# We focus on the longitudes where the blue zone exists (approx 79.7 to 80.7)
# Restrict the spatial domain to ONLY the Northern Front
x_grid_raw <- seq(79.80, 81.38, length.out = 100)
#x_grid_raw <- seq(79.7, 80.7, length.out = 50) 
n_simulations <- 2500 # PDF recommends larger ensemble for stability

# --- Step 2: Boundary Extraction Function ---
# Instead of fitting a GP here, we just extract the raw boundary points.
# The heteroskedastic GP will smooth them all together later.
get_wet_boundary_pts <- function(year) {
  file_name <- paste0(base_path, "rainfall_30yr_", year, ".csv")
  if(!file.exists(file_name)) return(NULL)
  
  data <- read.csv(file_name)
  
  names(data) <- tolower(names(data)) # Standardize column names
  
  # Filter Wet Zone and extract NORTHERN boundary (top edge)
  boundary_pts <- data %>% 
    filter(grepl("Intermediate", zone, ignore.case = TRUE)) %>%
    filter(longitude >= 79.80 & longitude <= 81.38) %>%
    group_by(longitude) %>%
    summarize(lat_val = max(latitude), .groups = 'drop')
  
  if(nrow(boundary_pts) < 5) return(NULL)
  
  # Return raw points (x and y)
  return(boundary_pts)
}

# --- Step 3: Build Reference Model (1991-2020) ---
cat("Extracting 30-year reference data...\n")
years_available <- 1991:2020
ref_data_list <- list()

for(yr in years_available) {
  pts <- get_wet_boundary_pts(yr)
  if(!is.null(pts)) ref_data_list[[as.character(yr)]] <- pts
}

df_ref <- bind_rows(ref_data_list)

cat("Fitting Heteroskedastic GP to the 1991-2020 Baseline...\n")

# This replaces the individual GP_fit calls
model_ref <- mleHetGP(X = as.matrix(df_ref$longitude), 
                      Z = df_ref$lat_val,
                      lower = 0.01, upper = 10)

# --- Step 4: Prepare the Target Year (2021) and Test Statistic ---
cat("Loading pre-extracted 2021 target boundary...\n")

# 1. Load your specific 2021 CSV directly
target_2021_file <- "C:/Users/suhan pahalage/Desktop/boundary change/baseline_dry_northern_front.csv"
df_2021 <- read.csv(target_2021_file)

# 2. Interpolate 2021 to the common grid (x_grid_raw)
y_obs_2021 <- approx(x = df_2021$Longitude, 
                     y = df_2021$Latitude, 
                     xout = x_grid_raw, 
                     rule = 2)$y

# 3. Get Reference Mean Prediction and Variances from hetGP
preds <- predict(x = as.matrix(x_grid_raw), obj = model_ref)
y_mean_ref <- preds$mean

# hetGP outputs 'sd2' (variance of the mean) and 'nugs' (spatial noise variance)
# Total spatial variance at each longitude:
point_var <- preds$sd2 + preds$nugs

# 4. Calculate observed shift (T_obs = Reference Mean - Observed Year)
t_obs <- y_mean_ref - y_obs_2021
# Old code: t_obs <- y_mean_ref - y_obs_2021

# NEW CODE (Flipped):
#t_obs <- y_obs_2021 - y_mean_ref


# --- Step 5: Simulate Null Ensemble & Run Test ---
cat("Starting simulations from GP predictive distribution...\n")
set.seed(123)

# T_i(x) = f_i(x) - f_j(x). Therefore, the variance of the difference is 2 * point_var
# We simulate 2500 differences using the heteroskedastic standard deviation
null_diffs <- matrix(0, nrow = length(x_grid_raw), ncol = n_simulations)

for(i in 1:n_simulations) {
  # rnorm samples the natural variability independently based on the local GP variance
  null_diffs[, i] <- rnorm(length(x_grid_raw), mean = 0, sd = sqrt(2 * point_var))
}

# Create curve set and run GET
my_curve_set <- create_curve_set(list(r = x_grid_raw, 
                                      obs = as.vector(t_obs), 
                                      sim_m = null_diffs))

# Run the Extreme Rank Length test
results <- global_envelope_test(my_curve_set, type = "st")




# --- Step 6: Plotting (ggplot2) ---


plot(results) + 
  ylab("Boundary Shift (Latitude)") + 
  xlab("Longitude (°E)") +
  # Force the plot to zoom in on your specific longitudes
  coord_cartesian(xlim = c(79.87, 80.30)) + 
  ggtitle("Zoomed In: Northern Wet Zone Shift (2021 vs Baseline)") +
  theme_bw()



plot_data <- data.frame(r = results$r, 
                        obs = results$obs, 
                        lo = results$lo, 
                        hi = results$hi, 
                        central = results$central)

# Define the breaks based on your x_grid_raw domain (79.80 to 81.38)
x_breaks <- seq(79.8, 81.4, by = 0.1)

ggplot(plot_data, aes(x = r)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "lightblue", alpha = 0.5) +
  geom_line(aes(y = central), color = "black", linetype = "dashed") +
  geom_line(aes(y = obs), color = "red", linewidth = 1) +
  # Add scale_x_continuous to force 0.1 intervals
  scale_x_continuous(breaks = x_breaks) +
  xlab("Longitude (°E)") + 
  ylab("Boundary Shift (Latitude)") +
  ggtitle("Dry Zone Northern Boundary Shift (2021 vs 1991-2020 Baseline)") +
  theme_bw()

# Output Results
cat("\n--- FINAL TEST RESULTS ---\n")
print(results)
cat("P-value:", results$p, "\n")
