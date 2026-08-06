# --- Step 0: Load Required Libraries ---
library(GET)
library(hetGP)   
library(mvtnorm) 
library(dplyr)
library(ggplot2)

# --- Step 1: Configuration ---
base_path <- "C:/Users/suhan pahalage/Desktop/finale/Data/csv_Average/"

# NEW: We now create a grid of LATITUDES (The independent variable, Y-axis)
# ---> IMPORTANT: Update these limits to match your vertical bounding box!
lat_grid_raw <- seq(6.07, 6.58, length.out = 100) # Example: 6.00 to 6.80
n_simulations <- 2500 

# --- Step 2: Boundary Extraction Function (VERTICAL) ---
get_wet_vertical_pts <- function(year) {
  file_name <- paste0(base_path, "rainfall_30yr_", year, ".csv")
  if(!file.exists(file_name)) return(NULL)
  
  data <- read.csv(file_name)
  names(data) <- tolower(names(data)) 
  
  # Filter Wet Zone and extract VERTICAL boundary
  boundary_pts <- data %>% 
    filter(grepl("Intermediate", zone, ignore.case = TRUE)) %>%
    # ---> IMPORTANT: Set your latitude bounding box here!
    filter(latitude >= 6.07 & latitude <= 6.58) %>% 
    mutate(lat_round = round(latitude, 2)) %>%
    group_by(lat_round) %>%
    # Use max(longitude) for the Eastern Front, or min(longitude) for the Western Front
    summarize(lon_val = max(longitude), .groups = 'drop')
  
  if(nrow(boundary_pts) < 5) return(NULL)
  
  return(boundary_pts)
}

# --- Step 3: Build Reference Model (1991-2020) ---
cat("Extracting 30-year reference data...\n")
years_available <- 1991:2020
ref_data_list <- list()

for(yr in years_available) {
  pts <- get_wet_vertical_pts(yr)
  if(!is.null(pts)) ref_data_list[[as.character(yr)]] <- pts
}
df_ref <- bind_rows(ref_data_list)

cat("Fitting Heteroskedastic GP to the 1991-2020 Baseline...\n")

# NEW: The axes are swapped! X is now the Latitude grid, Z is the extracted Longitude
model_ref <- mleHetGP(X = as.matrix(df_ref$lat_round), 
                      Z = df_ref$lon_val,
                      lower = 0.01, upper = 10)

# --- Step 4: Prepare the Target Year (2021) and Test Statistic ---
cat("Loading pre-extracted 2021 target boundary...\n")

# ---> IMPORTANT: Update this to your 2021 CSV path!
target_2021_file <- "C:/Users/suhan pahalage/Desktop/boundary change/baseline_dry_vertical1.csv"
df_2021 <- read.csv(target_2021_file)

# NEW: Interpolate Longitudes over the new Latitude grid
x_obs_2021 <- approx(x = df_2021$Latitude,  # Independent variable is now Latitude
                     y = df_2021$Longitude, # Dependent variable is now Longitude
                     xout = lat_grid_raw,   # The 100-point latitude grid
                     rule = 2)$y

# Get Reference Mean Prediction and Variances from hetGP
preds <- predict(x = as.matrix(lat_grid_raw), obj = model_ref)
x_mean_ref <- preds$mean

# Total spatial variance at each latitude:
point_var <- pmax(preds$sd2 + preds$nugs, 1e-6) # Added the safety net we discussed earlier!

# Calculate observed shift in Longitude
# (Positive = Shift East, Negative = Shift West)
t_obs <- x_mean_ref - x_obs_2021 

# Bridge any NA gaps in 2021 data just in case
t_obs <- zoo::na.approx(t_obs, na.rm = FALSE) 

# --- Step 5: Simulate Null Ensemble & Run Test ---
cat("Starting simulations from GP predictive distribution...\n")
set.seed(123)

# The matrix now matches the length of the latitude grid
null_diffs <- matrix(0, nrow = length(lat_grid_raw), ncol = n_simulations)

for(i in 1:n_simulations) {
  null_diffs[, i] <- rnorm(length(lat_grid_raw), mean = 0, sd = sqrt(2 * point_var))
}

# Create curve set and run GET
my_curve_set <- create_curve_set(list(r = lat_grid_raw, # The axis of evaluation is now latitude
                                      obs = as.vector(t_obs), 
                                      sim_m = null_diffs))

# Run the Extreme Rank Length test
results <- global_envelope_test(my_curve_set, type = "st")

# --- Step 6: Plotting (ggplot2) ---

# Reformat the results dataframe
plot_data <- data.frame(r = results$r, 
                        obs = results$obs, 
                        lo = results$lo, 
                        hi = results$hi, 
                        central = results$central)

# NEW: The plot labels are swapped!
p <-ggplot(plot_data, aes(x = r)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "lightblue", alpha = 0.5) +
  geom_line(aes(y = central), color = "black", linetype = "dashed") +
  geom_line(aes(y = obs), color = "red", linewidth = 1) +
  xlab("Latitude (°N)") +  # X-axis of the plot is now Latitude
  ylab("Boundary Shift (Longitude)") + # Y-axis shows the East/West movement
  ggtitle("Dry Zone VerticalDown Boundary Shift (2021 vs 1991-2020 Baseline)") +
  
  # NEW: Controls the visual Y-axis (Latitude). 
  # Spaced by 0.1 (e.g., 6.8, 6.9, 7.0)
  scale_x_continuous(breaks = seq(6.0, 6.6, by = 0.1)) +
  
  # NEW: Controls the visual X-axis (Boundary Shift). 
  # Spaced by 0.1 (e.g., -0.2, -0.1, 0.0, 0.1, 0.2). 
  # Adjust the -2 and 2 if your shift is larger!
  scale_y_continuous(breaks = seq(-0.9, 0.9, by = 0.1)) +
  # Force a clean coordinate view
  coord_flip() + # Optional: Flips the plot sideways so it looks like a real map!
  theme_bw() +
  
  # NEW: Increase font sizes for readability
  theme(
    plot.title = element_text(size = 18,  hjust = 0.5), # Main Title
    axis.title = element_text(size = 15),              # X and Y axis labels
    axis.text  = element_text(size = 15)                              # The numbers on the axes
  )

# Output Results
cat("\n--- FINAL TEST RESULTS ---\n")
print(results)
cat("P-value:", results$p, "\n")
print(p)

model_ref$beta0


# 3. Save the plot as a high-resolution 300 DPI PNG
output_image_path <- "C:/Users/suhan pahalage/Desktop/boundary change/DryZoneDownvertical_boundary_shift.png"

ggsave(filename = output_image_path, 
       plot = p, 
       width = 8,      # Width in inches (adjust if you want it wider/narrower)
       height = 10,    # Height in inches (made taller because it's a vertical map)
       dpi = 300,      # High resolution for publications/reports
       bg = "white")   # Ensures the background is solid white, not transparent

cat(paste("\nPlot successfully saved to:", output_image_path, "\n"))
