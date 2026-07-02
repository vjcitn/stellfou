#' Power spectrum descriptors for rotation/reflection-invariant
#' shape analysis -- code created in dialogue with claude.ai
#' Opus 4.6, June 14 2026
#'
#' Standard EFA normalization (efourier_norm) aligns each cell's
#' coefficients to the major axis of its first harmonic ellipse,
#' but this does not fully remove orientation: reflection ambiguity
#' and phase instability near circularity cause cells with
#' identical intrinsic shape but different orientations to receive
#' different normalized coefficients.
#'
#' The harmonic power spectrum discards phase entirely, retaining
#' only the energy in each harmonic: Power_k = (a_k^2 + b_k^2 +
#' c_k^2 + d_k^2) / 2.  This is fully invariant to rotation,
#' reflection, and starting-point, at the cost of losing the
#' ability to distinguish shapes that differ only in angular
#' placement of features.


#' Compute rotation/reflection-invariant EFA power spectrum
#'
#' For each cell, computes the fraction of total harmonic power
#' contributed by each harmonic.  The result is a (n_cells x
#' n_harmonics) matrix suitable for PCA, clustering, or spatial
#' autocorrelation analysis without orientation artifacts.
#'
#' @param efa_result Output of \code{\link{compute_efa}}, which
#'   must contain a \code{coefficients} matrix with columns named
#'   a1..aN, b1..bN, c1..cN, d1..dN.
#' @param normalize_power Logical; if TRUE (default), each row is
#'   divided by its total power, yielding unit-sum proportions.
#'   If FALSE, raw power values are returned (retaining size
#'   information when EFA was computed without normalization).
#' @return A matrix with one row per cell and one column per
#'   harmonic (\code{power_H1}, \code{power_H2}, ...).  Cells
#'   with NA coefficients produce NA rows.
#' @examples
#' # After running the EFA pipeline:
#' # boundaries <- extract_cell_boundaries(sfe)
#' # efa_result <- compute_efa(boundaries, n_harmonics = 12)
#' # ps <- efa_power_spectrum(efa_result)
#' # head(ps)
#' @export
efa_power_spectrum <- function(efa_result, normalize_power = TRUE) {
  n_h <- efa_result$n_harmonics
  coefs <- efa_result$coefficients

  power_mat <- matrix(NA_real_, nrow = nrow(coefs), ncol = n_h)
  for (k in seq_len(n_h)) {
    ak <- coefs[, paste0("a", k)]
    bk <- coefs[, paste0("b", k)]
    ck <- coefs[, paste0("c", k)]
    dk <- coefs[, paste0("d", k)]
    power_mat[, k] <- (ak^2 + bk^2 + ck^2 + dk^2) / 2
  }
  colnames(power_mat) <- paste0("power_H", seq_len(n_h))
  rownames(power_mat) <- rownames(coefs)

  if (normalize_power) {
    total <- rowSums(power_mat, na.rm = TRUE)
    power_mat <- power_mat / total
    power_mat[total == 0, ] <- NA
  }

  power_mat
}


#' PCA on orientation-invariant power spectrum
#'
#' Computes PCA on the harmonic power spectrum and stores the
#' result in the SFE object's \code{reducedDims}.  This provides
#' a shape space free of orientation artifacts, complementing
#' the standard EFA PCA which uses normalized coefficients.
#'
#' @param sfe SpatialFeatureExperiment object
#' @param efa_result Output of \code{\link{compute_efa}}
#' @param n_pcs Number of principal components to retain
#' @param store_spectrum_name Name for the power spectrum
#'   reducedDim (NULL to skip storing)
#' @param store_pca_name Name for the PCA reducedDim
#'   (NULL to skip storing)
#' @return A list with components:
#'   \describe{
#'     \item{sfe}{Modified SFE object}
#'     \item{pca}{prcomp result}
#'     \item{power_spectrum}{The (n_cells x n_harmonics) matrix}
#'   }
#' @examples
#' # sfe <- run_efa_pipeline(sfe, n_harmonics = 12)
#' # boundaries <- extract_cell_boundaries(sfe)
#' # efa_result <- compute_efa(boundaries, n_harmonics = 12)
#' # out <- efa_power_pca(sfe, efa_result)
#' # sfe <- out$sfe
#' # # Now "EFA_power" and "EFA_power_PCA" are in reducedDims
#' @export
efa_power_pca <- function(sfe,
                          efa_result,
                          n_pcs = 10,
                          store_spectrum_name = "EFA_power",
                          store_pca_name = "EFA_power_PCA") {
  ps <- efa_power_spectrum(efa_result, normalize_power = TRUE)

  if (!is.null(store_spectrum_name)) {
    SingleCellExperiment::reducedDim(sfe, store_spectrum_name) <- ps
  }

  # PCA on complete cases
  complete <- complete.cases(ps)
  if (sum(complete) < 3) {
    warning("Fewer than 3 cells with valid power spectra; skipping PCA.")
    return(list(sfe = sfe, pca = NULL, power_spectrum = ps))
  }

  pca_res <- stats::prcomp(ps[complete, ], center = TRUE, scale. = TRUE)

  if (!is.null(store_pca_name)) {
    n_pcs <- min(n_pcs, ncol(pca_res$x))
    # Map back to full cell set (NAs for incomplete cases)
    scores <- matrix(NA_real_, nrow = nrow(ps), ncol = n_pcs)
    rownames(scores) <- rownames(ps)
    colnames(scores) <- paste0("PC", seq_len(n_pcs))
    scores[complete, ] <- pca_res$x[, seq_len(n_pcs)]
    SingleCellExperiment::reducedDim(sfe, store_pca_name) <- scores
  }

  message("Power spectrum PCA stored as '", store_pca_name, "'.")
  message("  Variance explained by first ", n_pcs, " PCs: ",
          round(100 * sum(pca_res$sdev[1:n_pcs]^2) /
                  sum(pca_res$sdev^2), 1), "%")

  list(sfe = sfe, pca = pca_res, power_spectrum = ps)
}


#' Compare orientation-sensitive and orientation-invariant shape spaces
#'
#' Produces a diagnostic showing how much of the standard EFA PCA
#' is driven by orientation rather than intrinsic shape.  Computes
#' the correlation between PCs from the normalized-coefficient PCA
#' (orientation-sensitive) and the power-spectrum PCA (invariant).
#' Strong correlations indicate shape-dominated PCs; weak
#' correlations indicate orientation-dominated PCs.
#'
#' @param sfe SFE object with both "EFA_PCA" and "EFA_power_PCA"
#'   in reducedDims
#' @param n_pcs Number of PCs to compare
#' @param coef_pca_name Name of the coefficient-based PCA
#' @param power_pca_name Name of the power-spectrum PCA
#' @return A matrix of absolute Pearson correlations between
#'   coefficient PCs (rows) and power PCs (columns)
#' @examples
#' # After running both PCA variants:
#' # cor_mat <- compare_shape_spaces(sfe, n_pcs = 5)
#' # # High diagonal = coefficient PCs capture intrinsic shape
#' # # Low diagonal = coefficient PCs driven by orientation
#' @export
compare_shape_spaces <- function(sfe,
                                  n_pcs = 5,
                                  coef_pca_name = "EFA_PCA",
                                  power_pca_name = "EFA_power_PCA") {
  coef_scores <- SingleCellExperiment::reducedDim(sfe, coef_pca_name)
  power_scores <- SingleCellExperiment::reducedDim(sfe, power_pca_name)

  n_pcs <- min(n_pcs, ncol(coef_scores), ncol(power_scores))
  coef_scores <- coef_scores[, seq_len(n_pcs)]
  power_scores <- power_scores[, seq_len(n_pcs)]

  # Use only cells valid in both
  valid <- complete.cases(coef_scores) & complete.cases(power_scores)
  coef_sub <- coef_scores[valid, ]
  power_sub <- power_scores[valid, ]

  cor_mat <- abs(cor(coef_sub, power_sub))
  rownames(cor_mat) <- paste0("coef_PC", seq_len(n_pcs))
  colnames(cor_mat) <- paste0("power_PC", seq_len(n_pcs))

  message("Absolute correlations between coefficient PCs and ",
          "power-spectrum PCs:")
  print(round(cor_mat, 3))
  message("\nPCs with low max correlation across rows are ",
          "orientation-dominated.")

  invisible(cor_mat)
}
