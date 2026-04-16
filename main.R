# Fiti_model_3_2_2026.R
# Supplementary script for paper: data preparation, regression, spatial diagnostics,
# geographically weighted regression, and multiscale geographically weighted SAR.

 library(GISTools)
library(raster)
library(spdep)
library(GWmodel)
library(tidyverse)
library(repmis)
library(car)
library(broom)
library(gridExtra)
library(nlme)
library(skimr)
library(mgwrsar)
library(spgwr)
library(spatialreg)
library(sf)
library(sp)

data_dir <- "data"

final <- final[,-48]
final <- final %>%
  rename(
    Discount_Percentage = discount_percentage,
    Total_Available_Rooms = total_available_rooms,
    Number_of_Images = number_of_images,
    Average_Rating = Rating_Value,
    Number_of_Ratings = Rating_Count,
    Number_of_Amenities = num_amenities,
    Distance_to_City_Center = city_center_km,
    Distance_to_Metro = metro_km,
    Distance_to_Railway_Station = railway_km,
    Distance_to_Bus_Stop = bus_km,
    Distance_to_Airport = air_km,
    Distance_to_Tourist_Attraction = attr_km,
    Built_Area = built,
    Nightlight_Intensity = mean,
    NDVI = NDVI_500
  )

 final <- final %>%
  filter(
    longitude >= 76.6,
    longitude <= 78.0,
    latitude >= 28.1,
    latitude <= 28.9
  )

final$ratings_checkin[final$ratings_checkin < 0] <- NA
final <- final %>% distinct(id, .keep_all = TRUE)
final <- final %>% filter(final_price < 5000)

glimpse(final)

 vars_to_normalize <- c(
  "Discount_Percentage",
  "Total_Available_Rooms",
  "Number_of_Images",
  "Average_Rating",
  "Number_of_Ratings",
  "Number_of_Amenities",
  "Distance_to_City_Center",
  "Distance_to_Metro",
  "Distance_to_Railway_Station",
  "Distance_to_Bus_Stop",
  "Distance_to_Airport",
  "Distance_to_Tourist_Attraction",
  "Built_Area",
  "Nightlight_Intensity",
  "NDVI"
)

min_max_scaler <- function(x) {
  (x - min(x, na.rm = TRUE)) /
    (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

df_normalized_minmax <- final %>%
  select(
    final_price,
    longitude,
    latitude,
    Discount_Percentage,
    Total_Available_Rooms,
    Number_of_Images,
    Average_Rating,
    Number_of_Ratings,
    Number_of_Amenities,
    Distance_to_City_Center,
    Distance_to_Metro,
    Distance_to_Railway_Station,
    Distance_to_Bus_Stop,
    Distance_to_Airport,
    Distance_to_Tourist_Attraction,
    Built_Area,
    Nightlight_Intensity,
    NDVI
  ) %>%
  mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))

# Scale predictors using min-max scaling ------------------------------------
df_normalized_minmax[, vars_to_normalize] <-
  lapply(df_normalized_minmax[, vars_to_normalize], min_max_scaler)

formula <- log(final_price) ~
  Discount_Percentage +
  Total_Available_Rooms +
  Number_of_Images +
  Average_Rating +
  Number_of_Ratings +
  Number_of_Amenities +
  Distance_to_City_Center +
  Distance_to_Metro +
  Distance_to_Railway_Station +
  Distance_to_Bus_Stop +
  Distance_to_Airport +
  Distance_to_Tourist_Attraction +
  Built_Area +
  Nightlight_Intensity +
  NDVI

final %>%
  select(
    final_price,
    Discount_Percentage,
    Total_Available_Rooms,
    Number_of_Images,
    Average_Rating,
    Number_of_Ratings,
    Number_of_Amenities,
    Distance_to_City_Center,
    Distance_to_Metro,
    Distance_to_Railway_Station,
    Distance_to_Bus_Stop,
    Distance_to_Airport,
    Distance_to_Tourist_Attraction,
    Built_Area,
    Nightlight_Intensity,
    NDVI
  ) %>%
  summary()

colSums(is.na(final))

# Fit ordinary least squares model ------------------------------------------
lm_mod <- lm(formula, data = df_normalized_minmax, na.action = na.omit)
summary(lm_mod)
print(data.frame(vif(lm_mod)))

# Spatial diagnostics --------------------------------------------------------
residuals <- residuals(lm_mod)
df_normalized_minmax_sf <- st_as_sf(
  df_normalized_minmax,
  coords = c("longitude", "latitude"),
  crs = 4326
)
coords <- st_coordinates(df_normalized_minmax_sf)
knn <- knearneigh(coords, k = 4)
nb <- knn2nb(knn)
listw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_test <- moran.test(residuals, listw, zero.policy = TRUE)
print(moran_test)

vars <- all.vars(formula)[-1]
moran_results <- lapply(vars, function(v) {
  x <- df_normalized_minmax[[v]]
  moran <- moran.test(x, listw, zero.policy = TRUE)
  data.frame(
    Variable = v,
    Moran_I = moran$estimate["Moran I statistic"],
    Expected_I = moran$estimate["Expectation"],
    SD = moran$estimate["Standard deviate"],
    p_value = moran$p.value
  )
})

moran_table <- do.call(rbind, moran_results)
print(moran_table)

colSums(is.na(df_normalized_minmax))

# Spatial autoregressive models ---------------------------------------------
sar_mod <- lagsarlm(formula(lm_mod), data = df_normalized_minmax, listw = listw)
summary(sar_mod)

sem_mod <- errorsarlm(formula(lm_mod), data = df_normalized_minmax, listw = listw)
summary(sem_mod)

coordinates(df_normalized_minmax) <- ~longitude + latitude
proj4string(df_normalized_minmax) <- CRS("+proj=longlat +datum=WGS84")

bw <- gwr.sel(formula, data = df_normalized_minmax, adapt = TRUE)

gwr_mod <- gwr(
  formula,
  data = df_normalized_minmax,
  adapt = bw,
  hatmatrix = TRUE,
  se.fit = TRUE
)
summary(gwr_mod)
gwr_n <- as.data.frame(gwr_mod$SDF)

res.mont1 <- gwr.montecarlo(
  formula = formula,
  data = df_normalized_minmax,
  kernel = "gaussian",
  adaptive = FALSE,
  bw = bw
)

mgwr_mod <- gwr.multiscale(
  formula = formula,
  data = df_normalized_minmax,
  adaptive = TRUE,
  hatmatrix = TRUE,
  verbose = TRUE,
  criterion = "dCVR",
  max.iterations = 2000,
  threshold = 1e-05
)
print(mgwr_mod)

# Prepare model data for MGWRSAR -------------------------------------------
model_data <- as.data.frame(df_normalized_minmax)
model_data$log_price <- log(model_data$final_price)
formula2 <- log_price ~
  Discount_Percentage +
  Total_Available_Rooms +
  Number_of_Images +
  Average_Rating +
  Number_of_Ratings +
  Number_of_Amenities +
  Distance_to_City_Center +
  Distance_to_Metro +
  Distance_to_Railway_Station +
  Distance_to_Bus_Stop +
  Distance_to_Airport +
  Distance_to_Tourist_Attraction +
  Built_Area +
  Nightlight_Intensity +
  NDVI

model_sf <- st_as_sf(model_data, coords = c("longitude", "latitude"), crs = 4326)
coords <- st_coordinates(model_sf)
W <- kernel_matW(
  H = 4,
  kernels = 'rectangle',
  coords = coords,
  NN = 4,
  adaptive = TRUE,
  diagnull = TRUE
)

mgwrsar_0_0_kv <- MGWRSAR(
  formula = formula2,
  data = model_data,
  coords = coords,
  fixed_vars = NULL,
  kernels = c('gauss'),
  H = 20,
  Model = 'MGWRSAR_0_0_kv',
  control = list(SE = FALSE, adaptive = TRUE, W = W)
)
summary(mgwrsar_0_0_kv)

mgwrsar <- cbind(
  as.data.frame(mgwrsar_0_0_kv@coords),
  as.data.frame(mgwrsar_0_0_kv@Betav)
)
mgwrsar <- st_as_sf(mgwrsar, coords = c("x", "y"), crs = 4326)

plot(mgwrsar_0_0_kv, type = 'Betav', var = 'Average_Rating', radius = 1500, myzoom = 10)

mgwrsar_1_0_kv <- MGWRSAR(
  formula = formula2,
  data = model_data,
  coords = coords,
  fixed_vars = NULL,
  kernels = c('gauss'),
  H = 20,
  Model = 'MGWRSAR_1_0_kv',
  control = list(SE = FALSE, adaptive = TRUE, W = W)
)
summary(mgwrsar_1_0_kv)

fixed_vars <- c(
  "Number_of_Amenities",
  "Distance_to_City_Center",
  "Distance_to_Metro",
  "Distance_to_Railway_Station",
  "Distance_to_Bus_Stop",
  "Distance_to_Airport",
  "Nightlight_Intensity"
)

mgwrsar_0_kc_kv <- MGWRSAR(
  formula = formula2,
  data = model_data,
  coords = coords,
  fixed_vars = fixed_vars,
  kernels = c('gauss'),
  H = 20,
  Model = 'MGWRSAR_0_kc_kv',
  control = list(SE = FALSE, adaptive = TRUE, W = W)
)
summary(mgwrsar_0_kc_kv)

mgwrsar_1_kc_kv <- MGWRSAR(
  formula = formula2,
  data = model_data,
  coords = coords,
  fixed_vars = fixed_vars,
  kernels = c('gauss'),
  H = 20,
  Model = 'MGWRSAR_1_kc_kv',
  control = list(SE = FALSE, adaptive = TRUE, W = W)
)
summary(mgwrsar_1_kc_kv)

# Save objects needed by the mapping script ----------------------------------
# Save model objects in a neutral relative path.
output_dir <- file.path("data")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}
save(
  final,
  df_normalized_minmax,
  lm_mod,
  gwr_mod,
  mgwr_mod,
  mgwrsar_0_0_kv,
  mgwrsar_1_0_kv,
  file = file.path(output_dir, "Hotel_complete_mgwrsar.RData")
)
