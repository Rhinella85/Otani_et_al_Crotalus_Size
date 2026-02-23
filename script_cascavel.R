# ============================================================
# Crotalus – Morphology, Climate and Spatial Structure
# Full script – spatially controlled version (FINAL)
# Saves all figures as PDF (and key PNGs)
# ============================================================

# -------------------------------
# 0. Packages
# -------------------------------
library(tidyverse)
library(raster)
library(sf)
library(lme4)
library(performance)
library(FactoMineR)
library(factoextra)
library(spdep)

# -------------------------------
# 1. Load data
# -------------------------------
data <- read.table("measurements 19-02.txt", header = TRUE, sep = "\t")
head(data)

# -------------------------------
# 2. PCA – Morphological variables
# -------------------------------
pca_morphological <- PCA(
  data[, c("SVL", "TL", "HL", "HW")],
  scale.unit = TRUE,
  ncp = 2,
  graph = FALSE
)

# Variance explained (console)
print(pca_morphological$eig)

# Scree plot (save)
pca_morph_eig_plot <- fviz_eig(pca_morphological) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank())

ggsave("PCA_Morphology_Eigenvalues.pdf", pca_morph_eig_plot, width = 7, height = 5)

# Add PC1 scores
data$PC1_morphological <- pca_morphological$ind$coord[, 1]

# -------------------------------
# 3. Moran’s I – helper function (kNN)
# -------------------------------
run_moran_knn <- function(df,
                          value_col = "PC1_morphological",
                          lon_col = "Long",
                          lat_col = "Lat",
                          k = 6,
                          utm_epsg = 31983,
                          nsim = 9999,
                          seed = 123) {
  
  pts_sf <- st_as_sf(df, coords = c(lon_col, lat_col), crs = 4326, remove = FALSE)
  pts_utm <- st_transform(pts_sf, utm_epsg)
  coords_utm <- st_coordinates(pts_utm)
  
  knn_obj <- knearneigh(coords_utm, k = k)
  nb_obj  <- knn2nb(knn_obj)
  lw_obj  <- nb2listw(nb_obj, style = "W", zero.policy = TRUE)
  
  moran_classic <- moran.test(df[[value_col]], lw_obj, zero.policy = TRUE)
  
  set.seed(seed)
  moran_perm <- moran.mc(df[[value_col]], lw_obj, nsim = nsim, zero.policy = TRUE)
  
  lag_val <- lag.listw(lw_obj, df[[value_col]], zero.policy = TRUE)
  
  moran_df <- data.frame(
    value = df[[value_col]],
    lag_value = lag_val
  )
  
  moran_plot <- ggplot(moran_df, aes(x = value, y = lag_value)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    geom_point(size = 3, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.9) +
    labs(
      x = "Morphological PC1",
      y = "Spatial lag of PC1"
    ) +
    theme_minimal(base_size = 14) +
    theme(panel.grid.minor = element_blank())
  
  return(list(
    moran_classic = moran_classic,
    moran_perm = moran_perm,
    lw = lw_obj,
    moran_plot = moran_plot
  ))
}

# -------------------------------
# 4. Moran – Overall and by sex (PC1)
# -------------------------------
# Overall
moran_all <- run_moran_knn(data, k = 6, utm_epsg = 31983, nsim = 9999)
print(moran_all$moran_classic)
print(moran_all$moran_perm)
ggsave("Moran_PC1_ALL.pdf", moran_all$moran_plot, width = 7, height = 5)

# Males
data_males <- data %>% filter(Sex == "M")
moran_males <- run_moran_knn(data_males, k = 6, utm_epsg = 31983, nsim = 9999)
print(moran_males$moran_classic)
print(moran_males$moran_perm)
ggsave("Moran_PC1_MALES.pdf", moran_males$moran_plot, width = 7, height = 5)

# Females
data_females <- data %>% filter(Sex == "F")
moran_females <- run_moran_knn(data_females, k = 6, utm_epsg = 31983, nsim = 9999)
print(moran_females$moran_classic)
print(moran_females$moran_perm)
ggsave("Moran_PC1_FEMALES.pdf", moran_females$moran_plot, width = 7, height = 5)

# -------------------------------
# 5. Extract climate variables (19 BIOs)
# -------------------------------
climatic_files <- list.files(
  "Climatic Variables",
  pattern = "\\.tif$",
  full.names = TRUE
)

if (length(climatic_files) == 0) {
  stop("No .tif files found in 'Climatic Variables'. Check folder name and working directory.")
}

climatic_stack <- stack(climatic_files)

coords_sf <- st_as_sf(data, coords = c("Long", "Lat"), crs = 4326)
climatic_values <- extract(climatic_stack, coords_sf)

data <- cbind(data, climatic_values)

# -------------------------------
# 6. PCA – Climatic variables
# -------------------------------
# Select only the raster layers by name (safer than column positions)
clim_names <- names(climatic_stack)
climatic_data <- data %>% dplyr::select(all_of(clim_names))

pca_climatic <- PCA(climatic_data, scale.unit = TRUE, ncp = 5, graph = FALSE)

# Variance explained (console)
print(pca_climatic$eig)

# Scree plot (save)
pca_clim_eig_plot <- fviz_eig(pca_climatic) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank())

ggsave("PCA_Climate_Eigenvalues.pdf", pca_clim_eig_plot, width = 7, height = 5)

# Store Dim.1 (climatic PC1)
data$Dim.1 <- pca_climatic$ind$coord[, 1]

# -------------------------------
# 6.1 Contributions/loadings to Climatic PCA Dim.1 (NEW SM5)
# -------------------------------
pca_clim_dim1_contrib <- fviz_contrib(
  pca_climatic,
  choice = "var",
  axes = 1,
  top = 10
) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank())

ggsave("PCA_Climate_Dim1_Contrib_SM5.pdf", pca_clim_dim1_contrib, width = 7, height = 5)

# Optional: PNG high-res
ggsave("PCA_Climate_Dim1_Contrib_SM5.png", pca_clim_dim1_contrib, width = 7, height = 5, dpi = 600)

# Numeric ranking (useful for rebuttal/manuscript)
dim1_contrib_table <- sort(pca_climatic$var$contrib[, 1], decreasing = TRUE)

write.table(
  dim1_contrib_table,
  file = "PCA_Climate_Dim1_Contrib_Ranking.txt",
  quote = FALSE,
  col.names = FALSE
)

print(dim1_contrib_table[1:10])

# -------------------------------
# 7. Explicit spatial terms (trend surface)
# -------------------------------
data$Lat2 <- data$Lat^2
data$Long2 <- data$Long^2
data$LatLong <- data$Lat * data$Long

# Update subsets after climate merge
data_males <- data %>% filter(Sex == "M")
data_females <- data %>% filter(Sex == "F")

# -------------------------------
# 8. Spatially controlled models
# -------------------------------
model_males_spatial <- lm(
  PC1_morphological ~ Dim.1 + Lat + Long + Lat2 + Long2 + LatLong,
  data = data_males
)
print(summary(model_males_spatial))

model_females_spatial <- lm(
  PC1_morphological ~ Dim.1 + Lat + Long + Lat2 + Long2 + LatLong,
  data = data_females
)
print(summary(model_females_spatial))

# -------------------------------
# 9. Moran on residuals (CRITICAL STEP)
# -------------------------------
# Males residuals
res_males <- residuals(model_males_spatial)

moran_res_males <- run_moran_knn(
  data.frame(
    PC1_morphological = res_males,
    Long = data_males$Long,
    Lat = data_males$Lat
  ),
  value_col = "PC1_morphological"
)

print(moran_res_males$moran_classic)
print(moran_res_males$moran_perm)
ggsave("Moran_Residuals_PC1_MALES.pdf", moran_res_males$moran_plot, width = 7, height = 5)

# Females residuals
res_females <- residuals(model_females_spatial)

moran_res_females <- run_moran_knn(
  data.frame(
    PC1_morphological = res_females,
    Long = data_females$Long,
    Lat = data_females$Lat
  ),
  value_col = "PC1_morphological"
)

print(moran_res_females$moran_classic)
print(moran_res_females$moran_perm)
ggsave("Moran_Residuals_PC1_FEMALES.pdf", moran_res_females$moran_plot, width = 7, height = 5)

# -------------------------------
# 10. MANOVA – Sexual dimorphism
# -------------------------------
manova_data <- data %>%
  dplyr::select(Sex, SVL, TL, HL, HW) %>%
  filter(Sex %in% c("M", "F"))

manova_model <- manova(cbind(SVL, TL, HL, HW) ~ Sex, data = manova_data)
print(summary(manova_model, test = "Wilks"))
print(summary.aov(manova_model))

# -------------------------------
# 11. PCA plot by sex (Morphology)
# -------------------------------
pca_plot_data <- data.frame(
  PC1 = pca_morphological$ind$coord[, 1],
  PC2 = pca_morphological$ind$coord[, 2],
  Sex = data$Sex
)

pca_morph_by_sex_plot <- ggplot(pca_plot_data, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(size = 3.5, alpha = 0.7) +
  stat_ellipse(aes(fill = Sex), geom = "polygon", level = 0.95, alpha = 0.2, color = NA) +
  scale_color_manual(values = c("M" = "darkgreen", "F" = "darkorange3")) +
  scale_fill_manual(values = c("M" = "darkgreen", "F" = "darkorange3")) +
  labs(
    x = "Morphological PCA - PC1",
    y = "Morphological PCA - PC2"
  ) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank())

ggsave("PCA_Morphology_By_Sex.pdf", pca_morph_by_sex_plot, width = 7, height = 5)

