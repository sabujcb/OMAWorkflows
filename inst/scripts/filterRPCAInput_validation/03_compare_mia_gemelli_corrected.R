#!/usr/bin/env Rscript

# Compare mia and Gemelli filtering, rCLR, and Joint-RPCA outputs.

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
project_dir <- Sys.getenv("MIA_GEMELLI_PROJECT", unset = "")
if (!nzchar(project_dir)) project_dir <- if (length(args)) args[[1L]] else getwd()
project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)

config <- read.delim(file.path(project_dir, "config.tsv"), check.names = FALSE)
if (nrow(config) != 1L) stop("config.tsv must contain one row.", call. = FALSE)
run_label <- as.character(config$run_label[[1L]])
mia_dir <- file.path(project_dir, "results", run_label, "mia")
gemelli_dir <- file.path(project_dir, "results", run_label, "gemelli")
output_dir <- file.path(project_dir, "results", run_label, "comparison")
figure_dir <- file.path(output_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

read_matrix <- function(path, id_name) {
    x <- read.delim(path, check.names = FALSE, na.strings = c("NA", "NaN", ""))
    if (!id_name %in% names(x)) stop("Missing ", id_name, " in ", path, call. = FALSE)
    ids <- as.character(x[[id_name]])
    x[[id_name]] <- NULL
    x <- as.matrix(x)
    storage.mode(x) <- "double"
    rownames(x) <- ids
    x
}
read_ids <- function(path, id_name) {
    as.character(read.delim(path, check.names = FALSE)[[id_name]])
}
write_result <- function(x, name) {
    write.table(
        x, file.path(output_dir, name), sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}
cor_safe <- function(x, y, method = "spearman") {
    suppressWarnings(stats::cor(x, y, method = method, use = "pairwise.complete.obs"))
}
cor_label <- function(x, y) {
    keep <- is.finite(x) & is.finite(y)
    if (sum(keep) < 3L) return("Spearman rho=NA, p=NA")
    test <- suppressWarnings(stats::cor.test(
        x[keep], y[keep], method = "spearman", exact = FALSE
    ))
    paste0(
        "Spearman rho=", formatC(unname(test$estimate), digits = 4L),
        ", p=", format.pval(test$p.value, digits = 3L, eps = 1e-16)
    )
}
align_rows <- function(x, y) {
    ids <- sort(intersect(rownames(x), rownames(y)))
    if (!length(ids)) stop("Compared matrices have no common IDs.", call. = FALSE)
    list(x = x[ids, , drop = FALSE], y = y[ids, , drop = FALSE])
}

# Match components using the sample scores. Sign changes and permutations are
# mathematically equivalent ordination representations, so they are corrected
# before any component-wise comparison.
permutations <- function(x) {
    if (length(x) == 1L) return(matrix(x, nrow = 1L))
    do.call(rbind, lapply(seq_along(x), function(i) {
        cbind(x[[i]], permutations(x[-i]))
    }))
}
align_components <- function(reference, candidate) {
    k <- ncol(reference)
    if (k != ncol(candidate) || k > 8L) {
        stop("Component counts must match and be at most 8.", call. = FALSE)
    }
    correlations <- abs(stats::cor(reference, candidate, use = "pairwise.complete.obs"))
    correlations[!is.finite(correlations)] <- -Inf
    orders <- permutations(seq_len(k))
    score <- apply(orders, 1L, function(order) {
        sum(correlations[cbind(seq_len(k), order)])
    })
    if (!any(is.finite(score))) stop("Components could not be aligned.", call. = FALSE)

    order <- orders[which.max(score), ]
    candidate_names <- colnames(candidate)[order]
    candidate <- candidate[, order, drop = FALSE]
    signs <- vapply(seq_len(k), function(j) {
        value <- cor_safe(reference[, j], candidate[, j], "pearson")
        if (!is.finite(value) || value == 0) 1 else sign(value)
    }, numeric(1L))
    aligned <- sweep(candidate, 2L, signs, "*")
    scale <- vapply(seq_len(k), function(j) {
        denominator <- sum(aligned[, j]^2)
        if (!is.finite(denominator) || denominator == 0) 1 else
            sum(reference[, j] * aligned[, j]) / denominator
    }, numeric(1L))
    scaled <- sweep(aligned, 2L, scale, "*")
    colnames(aligned) <- colnames(scaled) <- colnames(reference)
    list(
        aligned = aligned, scaled = scaled, order = order, signs = signs,
        scale = scale, mia_names = colnames(reference),
        gemelli_names = candidate_names
    )
}

# Configuration and filtering ------------------------------------------

mia_config <- read.delim(file.path(mia_dir, "mia_config_used.tsv"), check.names = FALSE)
gemelli_config <- read.delim(
    file.path(gemelli_dir, "gemelli_config_used.tsv"), check.names = FALSE
)
fields <- union(names(mia_config), names(gemelli_config))
get_config <- function(x, field) {
    if (field %in% names(x)) as.character(x[[field]][[1L]]) else NA_character_
}
config_comparison <- do.call(rbind, lapply(fields, function(field) {
    mia_value <- get_config(mia_config, field)
    gemelli_value <- get_config(gemelli_config, field)
    data.frame(
        field = field, mia_value = mia_value, gemelli_value = gemelli_value,
        identical = identical(mia_value, gemelli_value)
    )
}))
write_result(config_comparison, "config_comparison.tsv")

modalities <- c("MGX", "MTX")
jaccard <- function(x, y) length(intersect(x, y)) / length(union(x, y))
filter_id_comparison <- do.call(rbind, lapply(modalities, function(modality) {
    mia_features <- read_ids(
        file.path(mia_dir, paste0("mia_retained_features_", modality, ".tsv")),
        "feature_id"
    )
    gemelli_features <- read_ids(
        file.path(gemelli_dir, paste0("gemelli_retained_features_", modality, ".tsv")),
        "feature_id"
    )
    mia_samples <- read_ids(
        file.path(mia_dir, paste0("mia_retained_samples_", modality, ".tsv")),
        "sample_id"
    )
    gemelli_samples <- read_ids(
        file.path(gemelli_dir, paste0("gemelli_retained_samples_", modality, ".tsv")),
        "sample_id"
    )
    data.frame(
        modality = modality,
        mia_features = length(mia_features),
        gemelli_features = length(gemelli_features),
        feature_sets_identical = setequal(mia_features, gemelli_features),
        feature_order_identical = identical(mia_features, gemelli_features),
        feature_jaccard = jaccard(mia_features, gemelli_features),
        mia_samples = length(mia_samples),
        gemelli_samples = length(gemelli_samples),
        sample_sets_identical = setequal(mia_samples, gemelli_samples),
        sample_order_identical = identical(mia_samples, gemelli_samples),
        sample_jaccard = jaccard(mia_samples, gemelli_samples)
    )
}))
write_result(filter_id_comparison, "filter_id_comparison.tsv")

# rCLR ------------------------------------------------------------------

rclr_comparison <- do.call(rbind, lapply(modalities, function(modality) {
    pair <- align_rows(
        read_matrix(file.path(mia_dir, paste0("mia_rclr_", modality, ".tsv")), "feature_id"),
        read_matrix(file.path(gemelli_dir, paste0("gemelli_rclr_", modality, ".tsv")), "feature_id")
    )
    samples <- sort(intersect(colnames(pair$x), colnames(pair$y)))
    x <- pair$x[, samples, drop = FALSE]
    y <- pair$y[, samples, drop = FALSE]
    finite <- is.finite(x) & is.finite(y)
    difference <- abs(x[finite] - y[finite])
    data.frame(
        modality = modality,
        common_features = nrow(x),
        common_samples = ncol(x),
        missingness_agreement = mean(is.na(x) == is.na(y)),
        max_absolute_difference = if (length(difference)) max(difference) else NA_real_,
        mean_absolute_difference = if (length(difference)) mean(difference) else NA_real_
    )
}))
write_result(rclr_comparison, "rclr_comparison.tsv")

# Sample scores and subspace --------------------------------------------

score_pair <- align_rows(
    read_matrix(file.path(mia_dir, "mia_sample_scores.tsv"), "sample_id"),
    read_matrix(file.path(gemelli_dir, "gemelli_sample_scores.tsv"), "sample_id")
)
mia_scores <- score_pair$x
gemelli_scores <- score_pair$y
alignment <- align_components(mia_scores, gemelli_scores)
gemelli_scores_aligned <- alignment$aligned
gemelli_scores_scaled <- alignment$scaled

component_alignment <- data.frame(
    mia_component = alignment$mia_names,
    gemelli_component = alignment$gemelli_names,
    sign = alignment$signs,
    sample_score_scale_factor = alignment$scale
)
write_result(component_alignment, "component_alignment.tsv")

sample_score_correlations <- do.call(rbind, lapply(seq_len(ncol(mia_scores)), function(j) {
    data.frame(
        mia_component = alignment$mia_names[[j]],
        gemelli_component = alignment$gemelli_names[[j]],
        sign = alignment$signs[[j]],
        scale_factor = alignment$scale[[j]],
        spearman = cor_safe(mia_scores[, j], gemelli_scores_aligned[, j]),
        pearson = cor_safe(mia_scores[, j], gemelli_scores_aligned[, j], "pearson")
    )
}))
write_result(sample_score_correlations, "sample_score_correlations.tsv")

aligned_sample_scores <- cbind(
    data.frame(sample_id = rownames(mia_scores), check.names = FALSE),
    setNames(as.data.frame(mia_scores), paste0("mia_", colnames(mia_scores))),
    setNames(
        as.data.frame(gemelli_scores_scaled),
        paste0("gemelli_aligned_scaled_", colnames(gemelli_scores_scaled))
    )
)
write_result(aligned_sample_scores, "aligned_sample_scores.tsv")

mia_centered <- scale(mia_scores, center = TRUE, scale = FALSE)
gemelli_centered <- scale(gemelli_scores, center = TRUE, scale = FALSE)
decomposition <- svd(t(gemelli_centered) %*% mia_centered)
rotation <- decomposition$u %*% t(decomposition$v)
gemelli_procrustes <- gemelli_centered %*% rotation
procrustes_summary <- data.frame(
    common_samples = nrow(mia_centered),
    components = ncol(mia_centered),
    relative_frobenius_error = norm(mia_centered - gemelli_procrustes, "F") /
        norm(mia_centered, "F"),
    procrustes_correlation = cor_safe(
        as.numeric(mia_centered), as.numeric(gemelli_procrustes), "pearson"
    )
)
write_result(procrustes_summary, "procrustes_summary.tsv")

# Feature loadings ------------------------------------------------------

loading_pair <- align_rows(
    read_matrix(file.path(mia_dir, "mia_feature_loadings.tsv"), "feature_id"),
    read_matrix(file.path(gemelli_dir, "gemelli_feature_loadings.tsv"), "feature_id")
)
mia_loadings <- loading_pair$x
gemelli_loadings <- loading_pair$y[, alignment$order, drop = FALSE]
gemelli_loadings_aligned <- sweep(gemelli_loadings, 2L, alignment$signs, "*")
colnames(gemelli_loadings_aligned) <- colnames(mia_loadings)

feature_loading_correlations <- do.call(rbind, lapply(modalities, function(modality) {
    keep <- startsWith(rownames(mia_loadings), paste0(modality, "::"))
    do.call(rbind, lapply(seq_len(ncol(mia_loadings)), function(j) {
        data.frame(
            modality = modality,
            component = colnames(mia_loadings)[[j]],
            features = sum(keep),
            spearman = cor_safe(mia_loadings[keep, j], gemelli_loadings_aligned[keep, j]),
            pearson = cor_safe(
                mia_loadings[keep, j], gemelli_loadings_aligned[keep, j], "pearson"
            )
        )
    }))
}))
write_result(feature_loading_correlations, "feature_loading_correlations.tsv")

aligned_feature_loadings <- cbind(
    data.frame(feature_id = rownames(mia_loadings), check.names = FALSE),
    setNames(as.data.frame(mia_loadings), paste0("mia_", colnames(mia_loadings))),
    setNames(
        as.data.frame(gemelli_loadings_aligned),
        paste0("gemelli_aligned_", colnames(gemelli_loadings_aligned))
    )
)
write_result(aligned_feature_loadings, "aligned_feature_loadings.tsv")

# Scalars, distances, and CV --------------------------------------------

align_component_table <- function(mia_name, gemelli_name, value_name) {
    mia <- read.delim(file.path(mia_dir, mia_name), check.names = FALSE)
    gemelli <- read.delim(file.path(gemelli_dir, gemelli_name), check.names = FALSE)
    mia <- mia[match(alignment$mia_names, mia$component), , drop = FALSE]
    gemelli <- gemelli[match(alignment$gemelli_names, gemelli$component), , drop = FALSE]
    if (anyNA(mia$component) || anyNA(gemelli$component)) {
        stop("A scalar output is missing an aligned component.", call. = FALSE)
    }
    list(mia = mia[[value_name]], gemelli = gemelli[[value_name]])
}

singular <- align_component_table(
    "mia_singular_values.tsv", "gemelli_singular_values.tsv", "value"
)
singular_value_comparison <- data.frame(
    component = alignment$mia_names,
    gemelli_component = alignment$gemelli_names,
    mia_value = singular$mia,
    gemelli_value = singular$gemelli,
    absolute_difference = abs(singular$mia - singular$gemelli),
    relative_difference = abs(singular$mia - singular$gemelli) /
        pmax(abs(singular$mia), .Machine$double.eps)
)
write_result(singular_value_comparison, "singular_value_comparison.tsv")

variance <- align_component_table(
    "mia_percent_variance.tsv", "gemelli_percent_variance.tsv", "percent"
)
variance_comparison <- data.frame(
    component = alignment$mia_names,
    gemelli_component = alignment$gemelli_names,
    mia_percent = variance$mia,
    gemelli_percent = variance$gemelli,
    absolute_difference = abs(variance$mia - variance$gemelli)
)
write_result(variance_comparison, "variance_comparison.tsv")

distance_pair <- align_rows(
    read_matrix(file.path(mia_dir, "mia_distance_all_samples.tsv"), "sample_id"),
    read_matrix(file.path(gemelli_dir, "gemelli_distance_all_samples.tsv"), "sample_id")
)
distance_ids <- rownames(distance_pair$x)
mia_distance <- distance_pair$x[, distance_ids, drop = FALSE]
gemelli_distance <- distance_pair$y[, distance_ids, drop = FALSE]
upper <- upper.tri(mia_distance)
indices <- which(upper, arr.ind = TRUE)
distance_pairwise_values <- data.frame(
    sample_1 = rownames(mia_distance)[indices[, "row"]],
    sample_2 = colnames(mia_distance)[indices[, "col"]],
    mia = mia_distance[upper],
    gemelli = gemelli_distance[upper]
)
write_result(distance_pairwise_values, "distance_pairwise_values.tsv")
distance_comparison <- data.frame(
    common_samples = length(distance_ids),
    spearman = cor_safe(mia_distance[upper], gemelli_distance[upper]),
    pearson = cor_safe(mia_distance[upper], gemelli_distance[upper], "pearson"),
    mean_absolute_difference = mean(abs(mia_distance[upper] - gemelli_distance[upper])),
    max_absolute_difference = max(abs(mia_distance[upper] - gemelli_distance[upper]))
)
write_result(distance_comparison, "distance_comparison.tsv")

mia_cv <- read.delim(file.path(mia_dir, "mia_cv_error.tsv"), check.names = FALSE)
gemelli_cv <- read.delim(file.path(gemelli_dir, "gemelli_cv_error.tsv"), check.names = FALSE)
iterations <- intersect(mia_cv$iteration, gemelli_cv$iteration)
mia_cv <- mia_cv[match(iterations, mia_cv$iteration), , drop = FALSE]
gemelli_cv <- gemelli_cv[match(iterations, gemelli_cv$iteration), , drop = FALSE]
cv_iteration_values <- data.frame(
    iteration = iterations,
    gemelli_mean_CV = gemelli_cv$mean_CV,
    mia_mean_CV = mia_cv$mean_CV,
    mean_CV_difference = mia_cv$mean_CV - gemelli_cv$mean_CV,
    gemelli_std_CV = gemelli_cv$std_CV,
    mia_std_CV = mia_cv$std_CV,
    std_CV_difference = mia_cv$std_CV - gemelli_cv$std_CV
)
write_result(cv_iteration_values, "cv_iteration_values.tsv")

cv_comparison <- do.call(rbind, lapply(c("mean_CV", "std_CV"), function(metric) {
    difference <- mia_cv[[metric]] - gemelli_cv[[metric]]
    data.frame(
        metric = metric, iterations = length(iterations),
        spearman = cor_safe(mia_cv[[metric]], gemelli_cv[[metric]]),
        pearson = cor_safe(mia_cv[[metric]], gemelli_cv[[metric]], "pearson"),
        root_mean_squared_error = sqrt(mean(difference^2))
    )
}))
write_result(cv_comparison, "cv_comparison.tsv")

# Summary ---------------------------------------------------------------

configuration_exact <- isTRUE(all(config_comparison$identical))
filtering_exact <- isTRUE(all(
    filter_id_comparison$feature_sets_identical &
        filter_id_comparison$sample_sets_identical &
        filter_id_comparison$feature_jaccard == 1 &
        filter_id_comparison$sample_jaccard == 1
))
rclr_exact <- isTRUE(all(
    rclr_comparison$missingness_agreement == 1 &
        rclr_comparison$max_absolute_difference <= 1e-10
))

comparison_summary <- data.frame(
    stage = c(
        "Configuration", "Filtering", "rclr preprocessing", "Sample scores",
        "Sample subspace", "Feature loadings", "Singular values",
        "Percent variance", "Sample distances", "CV trajectory"
    ),
    status = c(
        if (configuration_exact) "PASS" else "CHECK",
        if (filtering_exact) "PASS" else "CHECK",
        if (rclr_exact) "PASS" else "CHECK",
        rep("DESCRIPTIVE", 7L)
    ),
    primary_result = c(
        sprintf("identical fields = %s/%s", sum(config_comparison$identical), nrow(config_comparison)),
        sprintf(
            "exact retained ID sets = %s; minimum Jaccard = %s",
            filtering_exact,
            signif(min(filter_id_comparison$feature_jaccard, filter_id_comparison$sample_jaccard), 5L)
        ),
        sprintf(
            "minimum missingness agreement = %s; maximum absolute difference = %s",
            signif(min(rclr_comparison$missingness_agreement), 5L),
            signif(max(rclr_comparison$max_absolute_difference), 5L)
        ),
        paste("minimum aligned Spearman correlation =", signif(min(sample_score_correlations$spearman), 5L)),
        sprintf(
            "Procrustes correlation = %s; relative error = %s",
            signif(procrustes_summary$procrustes_correlation, 5L),
            signif(procrustes_summary$relative_frobenius_error, 5L)
        ),
        paste("minimum aligned Spearman correlation =", signif(min(feature_loading_correlations$spearman), 5L)),
        paste("maximum relative difference =", signif(max(singular_value_comparison$relative_difference), 5L)),
        paste("maximum absolute percentage-point difference =", signif(max(variance_comparison$absolute_difference), 5L)),
        sprintf(
            "Spearman correlation = %s; Pearson correlation = %s",
            signif(distance_comparison$spearman, 5L), signif(distance_comparison$pearson, 5L)
        ),
        paste("maximum RMSE across mean/std trajectories =", signif(max(cv_comparison$root_mean_squared_error), 5L))
    ),
    interpretation = c(
        "All shared filtering, rank, iteration, split-size, and seed settings must match.",
        "This must match exactly before interpreting the ordination.",
        "Missingness should match exactly and numeric differences should be at floating-point scale.",
        "Higher aligned correlations indicate similar component-wise sample placement.",
        "High correlation and low relative error indicate similar global sample geometry.",
        "Higher aligned correlations indicate similar modality-specific feature patterns.",
        "Compare corresponding components after applying only the sample-derived sign correction.",
        "Gemelli proportions were converted to percent before comparison.",
        "High correlations indicate similar pairwise sample geometry.",
        "This is diagnostic and may vary with package and linear-algebra versions."
    )
)
write_result(comparison_summary, "comparison_summary.tsv")

# Four report figures ---------------------------------------------------

axis_limits <- function(x, y) {
    values <- c(x, y)
    values <- values[is.finite(values)]
    if (!length(values)) stop("A plot has no finite values.", call. = FALSE)
    limits <- range(values)
    if (diff(limits) == 0) {
        padding <- max(abs(limits[[1L]]) * 0.05, 1e-8)
        limits <- limits + c(-padding, padding)
    }
    limits
}
scatter <- function(
    x, y, xlab, ylab, colour = "#2878B5", cex = 1,
    title_prefix = ""
) {
    limits <- axis_limits(x, y)
    plot(
        x, y, xlab = xlab, ylab = ylab,
        main = paste0(title_prefix, cor_label(x, y)),
        pch = 19, col = colour, cex = cex, xlim = limits, ylim = limits
    )
    abline(0, 1, col = "#CC3311", lwd = 1.5, lty = 2)
}
draw_subjects <- function() {
    k <- ncol(mia_scores)
    par(mfrow = c(ceiling(k / min(3L, k)), min(3L, k)),
        mar = c(4.5, 4.5, 3.5, 1), oma = c(0, 0, 3, 0), pty = "s")
    for (j in seq_len(k)) scatter(
        gemelli_scores_scaled[, j], mia_scores[, j],
        paste("Gemelli / Python aligned and scaled", colnames(mia_scores)[[j]]),
        paste("Mia / R", colnames(mia_scores)[[j]])
    )
    mtext("Subject/sample loadings: Gemelli (Python) versus current Mia (R)",
          side = 3, outer = TRUE, font = 2, cex = 1.2)
}
draw_features <- function() {
    k <- ncol(mia_loadings)
    par(mfrow = c(length(modalities), k), mar = c(4.2, 4.2, 3.5, 1),
        oma = c(0, 0, 3, 0), pty = "s")
    for (modality in modalities) {
        keep <- startsWith(rownames(mia_loadings), paste0(modality, "::"))
        for (j in seq_len(k)) scatter(
            gemelli_loadings_aligned[keep, j], mia_loadings[keep, j],
            paste("Gemelli / Python", colnames(mia_loadings)[[j]]),
            paste("Mia / R", colnames(mia_loadings)[[j]]),
            if (modality == "MGX") "#AA3377" else "#EE7733", 0.55,
            paste0(modality, ": ")
        )
    }
    mtext("Feature loadings by modality: Gemelli (Python) versus current Mia (R)",
          side = 3, outer = TRUE, font = 2, cex = 1.2)
}
draw_variance <- function() {
    par(mfrow = c(1, 1), mar = c(5, 5, 4, 1), oma = c(0, 0, 0, 0), pty = "m")
    maximum <- max(variance_comparison[c("gemelli_percent", "mia_percent")], na.rm = TRUE)
    barplot(
        rbind(variance_comparison$gemelli_percent, variance_comparison$mia_percent),
        beside = TRUE, names.arg = variance_comparison$component,
        col = c("#EE7733", "#3366AA"), xlab = "Principal component",
        ylab = "Percent variance explained",
        main = "Proportion explained: Gemelli (Python) versus Mia (R)",
        ylim = c(0, maximum * 1.15)
    )
    legend("topright", c("Gemelli / Python", "Mia / R"),
           fill = c("#EE7733", "#3366AA"), bty = "n")
}
draw_cv <- function() {
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1),
        oma = c(0, 0, 3, 0), pty = "s")
    for (metric in c("mean_CV", "std_CV")) scatter(
        gemelli_cv[[metric]], mia_cv[[metric]],
        paste("Gemelli / Python", metric), paste("Mia / R", metric)
    )
    mtext("Cross-validation metrics by iteration", side = 3,
          outer = TRUE, font = 2, cex = 1.2)
}
save_png <- function(name, width, height, draw) {
    png(file.path(figure_dir, name), width = width, height = height, res = 160)
    tryCatch(draw(), finally = dev.off())
}
save_png("subject_loadings_python_vs_r.png", 1900, 700, draw_subjects)
save_png("feature_loadings_python_vs_r.png", 1900, 1250, draw_features)
save_png("proportion_explained_python_vs_r.png", 1100, 800, draw_variance)
save_png("cv_metrics_python_vs_r.png", 1500, 700, draw_cv)

comparison_pdf <- file.path(output_dir, "mia_gemelli_comparison_plots.pdf")
pdf(comparison_pdf, width = 11, height = 8.5, onefile = TRUE)
tryCatch({
    draw_subjects()
    draw_features()
    draw_variance()
    draw_cv()
}, finally = dev.off())

cat("\nComparison completed successfully.\n")
print(comparison_summary, row.names = FALSE)
cat("\nFour-plot comparison PDF:", comparison_pdf, "\n")
cat("Outputs:", output_dir, "\n")
