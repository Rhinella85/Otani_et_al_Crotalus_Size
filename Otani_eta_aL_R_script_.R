# Load necessary packages
library(tidyverse)
library(raster)
library(sf)
library(lme4)
library(performance)
library(FactoMineR)
library(factoextra)

# 1. Load the morphological measurements data
data <- read.table("/Users/diegosantana/Downloads/Analysis Crotalus/measurements.txt", header = TRUE, sep = "\t")

# Check the data
head(data)

# 2. Perform PCA on morphological measurements (SVL, TL, HL, HW)
pca_morphological <- PCA(data[, c("SVL", "TL", "HL", "HW")], scale.unit = TRUE, ncp = 2, graph = FALSE)


# Ver a variância explicada por cada eixo
pca_morphological$eig


# Visualize the variance explained by each component
fviz_eig(pca_morphological)

# Extract the scores of the first principal component (PC1)
data$PC1_morphological <- pca_morphological$ind$coord[, 1]

# Check the data with the morphological PC1
head(data)

# 3. Extract climate variable values
# Load the climate files (all 19 variables)
climatic_files <- list.files("/Users/diegosantana/Downloads/Analysis Crotalus/Climatic Variables", pattern = ".tif$", full.names = TRUE)
climatic_stack <- stack(climatic_files)  # Load all climate variables into a stack

# Convert coordinates to a spatial object
coords <- st_as_sf(data, coords = c("Long", "Lat"), crs = 4326)

# Extract climate values for each location
climatic_values <- extract(climatic_stack, coords)

# Add the climate values to the original dataframe
data <- cbind(data, climatic_values)

# Check the data with climate variables
head(data)

# 4. Perform PCA on the 19 climate variables
# Select only the columns with climate variables
climatic_data <- data[, 8:ncol(data)]

# Perform PCA
pca_climatic <- PCA(climatic_data, scale.unit = TRUE, ncp = 5, graph = FALSE)

# Visualize the variance explained by each component
fviz_eig(pca_climatic)

# Extract the scores of the first climatic principal component (PC1)
data$Dim.1 <- pca_climatic$ind$coord[, 1]

# Check the data with the climatic PC1
head(data)

# 5. Add geographic variables
# Calculate geographic distance (Euclidean distance from origin) and convert to kilometers
data$Distance <- sqrt(data$Lat^2 + data$Long^2) * 111  # Convert degrees to kilometers (1 degree ≈ 111 km)

# 6. Subset data for males and females
data_males <- data %>% filter(Sex == "M")
data_females <- data %>% filter(Sex == "F")

# 7. Modeling for males
# Fit a fixed-effects model with climatic PC1, latitude, and distance
model_males <- lm(PC1_morphological ~ Dim.1 + Lat + Distance, data = data_males)

# Model summary for males
summary(model_males)

# Evaluate model quality for males
performance::check_model(model_males)

# Check for multicollinearity for males
performance::check_collinearity(model_males)

# 8. Modeling for females
# Fit a fixed-effects model with climatic PC1, latitude, and distance
model_females <- lm(PC1_morphological ~ Dim.1 + Lat + Distance, data = data_females)

# Model summary for females
summary(model_females)

# Evaluate model quality for females
performance::check_model(model_females)

# Check for multicollinearity for females
performance::check_collinearity(model_females)

# 9. Interpretation of climatic PC1
# Check the contribution of original climate variables to PC1
fviz_contrib(pca_climatic, choice = "var", axes = 1, top = 10)  # Contribution to PC1

# 10. Visualize significant relationships with ggplot2
# Function to create ggplot with updated theme (no titles and increased font size)

custom_plot <- function(data, x, y, smooth_color, smooth_fill, x_label, y_label) {
  ggplot(data, aes_string(x = x, y = y)) +
    geom_point(color = smooth_color, size = 3, alpha = 0.6) +  # cor igual à linha
    geom_smooth(method = "lm", color = smooth_color, se = TRUE, fill = smooth_fill) +
    labs(x = x_label, y = y_label) +
    theme_minimal() +
    theme(
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    )
}

# Plot for males (Climatic PC1)
custom_plot(data_males, "Dim.1", "PC1_morphological", "darkgreen", "green",
            "Climatic PC1 (Dim.1)", "Morphological PC1 (Body Size)")

# Plot for females (Climatic PC1)
custom_plot(data_females, "Dim.1", "PC1_morphological", "darkorange3", "orange",
            "Climatic PC1 (Dim.1)", "Morphological PC1 (Body Size)")

# Plot for males (Latitude)
custom_plot(data_males, "Lat", "PC1_morphological", "darkgreen", "green",
            "Latitude", "Morphological PC1 (Body Size)")

# Plot for females (Latitude)
custom_plot(data_females, "Lat", "PC1_morphological", "darkorange3", "orange",
            "Latitude", "Morphological PC1 (Body Size)")

# Plot for males (Geographic Distance)
custom_plot(data_males, "Distance", "PC1_morphological", "darkgreen", "green",
            "Geographic Distance (km)", "Morphological PC1 (Body Size)")

# Plot for females (Geographic Distance)
custom_plot(data_females, "Distance", "PC1_morphological", "darkorange3", "orange",
            "Geographic Distance (km)", "Morphological PC1 (Body Size)")







#Teste MANOVA para diferenças morfométricas entre machos e fêmeas

# Subset apenas as variáveis morfométricas e sexo
manova_data <- data %>%
  dplyr::select(Sex, SVL, TL, HL, HW) %>%
  filter(Sex %in% c("M", "F"))  # caso haja outros rótulos


# Ajusta o modelo MANOVA
manova_model <- manova(cbind(SVL, TL, HL, HW) ~ Sex, data = manova_data)

# Sumário do modelo MANOVA (teste de Wilks)
summary(manova_model, test = "Wilks")

# ANOVAs univariadas para cada variável morfométrica
summary.aov(manova_model)


# 12. Visualização do PCA morfológico com distinção por sexo

# Cria um novo dataframe com os dois primeiros componentes principais e o sexo
pca_plot_data <- data.frame(
  PC1 = pca_morphological$ind$coord[, 1],
  PC2 = pca_morphological$ind$coord[, 2],
  Sex = data$Sex
)

# Gera o gráfico com ggplot
ggplot(pca_plot_data, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(size = 4, alpha = 0.6) +
  stat_ellipse(aes(fill = Sex), geom = "polygon", alpha = 0.2, color = NA) +  # elipses de confiança
  scale_color_manual(values = c("M" = "darkgreen", "F" = "darkorange3")) +
  scale_fill_manual(values = c("M" = "darkgreen", "F" = "darkorange3")) +
  labs(
    x = "PCA Morphological - PC1",
    y = "PCA Morphological - PC2",
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12)
  )

