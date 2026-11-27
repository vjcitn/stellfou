library(jpeg)
library(stars)
library(sf)
library(EBImage)
library(devtools)

# Load package
devtools::load_all("/Users/vincentcarey/Documents/TestAntigravity/stellfou")

# Load images
img_labeled <- readJPEG("labeledXen.jpg")
img_orig <- readJPEG("orig.jpg")

# 1. Detect red crosses in labeledXen.jpg to get centroids
red_mask <- (img_labeled[,,1] > 0.7) & (img_labeled[,,2] < 0.3) & (img_labeled[,,3] < 0.3)
labeled_red <- bwlabel(Image(red_mask))
red_sizes <- table(labeled_red)
valid_red_ids <- names(red_sizes)[red_sizes >= 5 & names(red_sizes) != "0"]

red_centroids <- t(sapply(valid_red_ids, function(id) {
  coords <- which(labeled_red == as.numeric(id), arr.ind = TRUE)
  c(row = mean(coords[, 1]), col = mean(coords[, 2]))
}))

# Exact shifts
row_shift <- 12
col_shift <- 1016
r_orig_start <- 111; r_orig_end <- 645
c_orig_start <- 1086; c_orig_end <- 1636

# Map absolute labeled to absolute orig
mapped_centroids_cropped <- matrix(0, nrow = nrow(red_centroids), ncol = 2)
colnames(mapped_centroids_cropped) <- c("row", "col")
rownames(mapped_centroids_cropped) <- rownames(red_centroids)

for (i in 1:nrow(red_centroids)) {
  r_orig <- red_centroids[i, "row"] + row_shift
  c_orig <- red_centroids[i, "col"] + col_shift
  mapped_centroids_cropped[i, "row"] <- r_orig - r_orig_start + 1
  mapped_centroids_cropped[i, "col"] <- c_orig - c_orig_start + 1
}

# 2. Extract binary mask from orig.jpg right panel
cropped_orig <- img_orig[r_orig_start:r_orig_end, c_orig_start:c_orig_end, ]
white_mask_orig <- (cropped_orig[,,1] > 0.8) & (cropped_orig[,,2] > 0.8) & (cropped_orig[,,3] > 0.8)

# Label original components and get raw matrix
labeled_orig <- bwlabel(Image(white_mask_orig))
orig_mat <- labeled_orig@.Data

# Dilate the mask to fuse close structures (brush size 9)
dilated <- EBImage::dilate(Image(white_mask_orig), makeBrush(9, shape='disc'))
labeled_dilated <- bwlabel(dilated)
dil_mat <- labeled_dilated@.Data

# 3. For each red cross, find the matched dilated component, and union the original components inside it
fused_boundaries <- list()
fused_polygons <- list()

for (i in 1:nrow(mapped_centroids_cropped)) {
  r_c <- mapped_centroids_cropped[i, "row"]
  c_c <- mapped_centroids_cropped[i, "col"]
  
  # Find closest dilated component in matrix
  val <- 0
  r_round <- round(r_c)
  c_round <- round(c_c)
  if (r_round >= 1 && r_round <= nrow(dil_mat) &&
      c_round >= 1 && c_round <= ncol(dil_mat)) {
    val <- dil_mat[r_round, c_round]
  }
  
  if (val == 0) {
    # Search nearest dilated component pixel
    dilated_indices <- which(dil_mat != 0, arr.ind = TRUE)
    dists <- (dilated_indices[, 1] - r_c)^2 + (dilated_indices[, 2] - c_c)^2
    min_idx <- which.min(dists)
    val <- dil_mat[dilated_indices[min_idx, 1], dilated_indices[min_idx, 2]]
  }
  
  # Find all pixels belonging to this dilated component
  dil_pixels <- which(dil_mat == val, arr.ind = TRUE)
  
  # Find which original components overlap with this dilated component
  orig_ids <- unique(orig_mat[dil_pixels])
  orig_ids <- orig_ids[orig_ids != 0] # exclude background
  
  # Create a combined mask of these original components (preserve dimensions!)
  fused_mask_vec <- orig_mat %in% orig_ids
  fused_mask <- matrix(fused_mask_vec, nrow = nrow(orig_mat), ncol = ncol(orig_mat))
  
  # Fill holes in the fused mask to get a solid shape
  fused_mask_filled <- fillHull(Image(fused_mask))
  
  # Convert to sf polygon to get the clean exterior ring
  mask_matrix <- t(as.matrix(fused_mask_filled))
  mask_matrix <- matrix(as.integer(mask_matrix), nrow=nrow(mask_matrix), ncol=ncol(mask_matrix))
  st_mask <- st_as_stars(mask_matrix)
  sf_shapes <- st_as_sf(st_mask, merge = TRUE)
  sf_shapes <- sf_shapes[sf_shapes$A1 == 1, ]
  
  # Extract the exterior ring of the largest polygon in sf_shapes
  if (nrow(sf_shapes) > 0) {
    areas <- as.numeric(st_area(sf_shapes))
    largest_idx <- which.max(areas)
    poly <- sf_shapes[largest_idx, ]
    
    geom <- st_geometry(poly)[[1]]
    if (inherits(geom, "MULTIPOLYGON")) {
      polys <- lapply(geom, function(p) sf::st_polygon(list(p[[1]])))
      p_areas <- vapply(polys, function(p) as.numeric(sf::st_area(p)), numeric(1))
      geom <- geom[[which.max(p_areas)]]
    }
    
    coords <- as.matrix(geom[[1]])
    
    # Store clean sf polygon for IoU calculations
    fused_polygons[[paste0("region_", i)]] <- st_polygon(list(coords))
    
    # Remove duplicate closing point for EFA
    if (nrow(coords) > 2 && all(coords[1, ] == coords[nrow(coords), ])) {
      coords <- coords[-nrow(coords), , drop = FALSE]
    }
    fused_boundaries[[paste0("region_", i)]] <- coords
  }
}

cat("Successfully extracted ", length(fused_boundaries), " fused boundaries.\n")

# 4. Resample boundaries to 200 points
resampled_boundaries <- lapply(fused_boundaries, function(coords) {
  resample_contour(coords, n = 200)
})

# 5. Run 12-harmonic EFA
cat("Computing EFA (12 harmonics) on fused boundaries...\n")
efa_result <- compute_efa(resampled_boundaries, n_harmonics = 12, normalize = TRUE)

# 6. Compute goodness-of-fit
cat("Computing goodness of fit...\n")
gof_df <- efa_goodness_of_fit(resampled_boundaries, efa_result)
print(summary(gof_df))

# 7. Compute Lack-of-Fit (1 - IoU) for each region
lof_scores <- numeric(length(resampled_boundaries))
names(lof_scores) <- names(resampled_boundaries)

for (name in names(resampled_boundaries)) {
  recon_orig <- reconstruct_cell(efa_result, name, n_harmonics_use = 12)
  recon_poly <- st_polygon(list(rbind(recon_orig, recon_orig[1, ])))
  
  orig_poly <- fused_polygons[[name]]
  
  iou <- tryCatch({
    inter_area <- st_area(st_intersection(orig_poly, recon_poly))
    union_area <- st_area(st_union(orig_poly, recon_poly))
    if (length(inter_area) == 0) inter_area <- 0
    if (length(union_area) == 0 || union_area == 0) union_area <- 1
    as.numeric(inter_area / union_area)
  }, error = function(e) {
    NA_real_
  })
  
  lof_scores[name] <- 1 - iou
}

cat("\nMedian Lack of Fit (1 - IoU): ", median(lof_scores, na.rm = TRUE), "\n")

# 8. PCA on EFA coefficients
coefs <- efa_result$coefficients
# Remove constant columns (a1, b1, c1 in normalized EFA)
if ("a1" %in% colnames(coefs) && all(coefs[, "a1"] == 1)) {
  coefs <- coefs[, -match(c("a1", "b1", "c1"), colnames(coefs))]
}
pca_res <- prcomp(coefs, center = TRUE, scale. = TRUE)
cat("\nPCA Summary on Fused Shape Space:\n")
print(summary(pca_res))

# 9. Plot results and save to file
# A. Progressive EFA Reconstruction
png("efa_reconstruction.png", width = 800, height = 600)
plot_efa_reconstruction(resampled_boundaries, efa_result,
                        cell_ids = names(resampled_boundaries)[1:4],
                        n_harmonics_seq = c(1, 3, 6, 12))
dev.off()

# B. PCA shape space
png("shape_pca.png", width = 800, height = 600)
plot(pca_res$x[, 1], pca_res$x[, 2], xlab = "PC1", ylab = "PC2",
     main = "Shape Space PCA (Fused Shape Coefficients)",
     pch = 19, col = "royalblue", cex = 1.5)
text(pca_res$x[, 1], pca_res$x[, 2], labels = seq_len(nrow(pca_res$x)),
     pos = 3, col = "darkred", cex = 0.8)
dev.off()

# C. Lack of Fit bar plot
png("lof_scores.png", width = 800, height = 400)
barplot(lof_scores, main = "Lack of Fit (1 - IoU) by Labeled Region",
        names.arg = seq_along(lof_scores),
        ylab = "Lack of Fit (1 - IoU)", col = "firebrick", las = 1, cex.names = 0.8)
dev.off()

# D. Fused overlay image
reconstructed_labeled <- list()
for (name in names(resampled_boundaries)) {
  recon_orig <- reconstruct_cell(efa_result, name, n_harmonics_use = 12)
  
  r_orig <- recon_orig[, 2] + r_orig_start - 1
  c_orig <- recon_orig[, 1] + c_orig_start - 1
  
  row_labeled <- r_orig - row_shift
  col_labeled <- c_orig - col_shift
  
  reconstructed_labeled[[name]] <- cbind(col_labeled, row_labeled)
}

png("labeledXen_overlay_fused.png", width = ncol(img_labeled), height = nrow(img_labeled))
par(mar = c(0, 0, 0, 0))
plot(1, type = "n", xlim = c(1, ncol(img_labeled)), ylim = c(nrow(img_labeled), 1), asp = 1, axes = FALSE, xlab = "", ylab = "")
rasterImage(img_labeled, 1, nrow(img_labeled), ncol(img_labeled), 1)

# Draw cyan lines
for (name in names(reconstructed_labeled)) {
  pts <- reconstructed_labeled[[name]]
  lines(rbind(pts, pts[1, ]), col = "#00FFFF", lwd = 2.5)
}
dev.off()

cat("\nAnalysis complete! Created output files:\n")
cat("- efa_reconstruction.png\n")
cat("- shape_pca.png\n")
cat("- lof_scores.png\n")
cat("- labeledXen_overlay_fused.png\n")
