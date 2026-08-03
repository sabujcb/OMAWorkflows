#!/usr/bin/env Rscript

# Run the pinned mia filterRPCAInput + Joint-RPCA validation and export the
# exact inputs later consumed by Gemelli.

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
project_dir <- Sys.getenv("MIA_GEMELLI_PROJECT", unset = "")
if (!nzchar(project_dir)) project_dir <- if (length(args)) args[[1L]] else getwd()
project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)

mia_repo <- Sys.getenv("MIA_REPO", unset = "")
if (!nzchar(mia_repo)) {
    stop("Set MIA_REPO to the clean, pinned mia checkout.", call. = FALSE)
}
mia_repo <- normalizePath(mia_repo, winslash = "/", mustWork = TRUE)

check <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
}
write_tsv <- function(x, path) {
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_matrix <- function(x, path, id_name) {
    x <- as.matrix(x)
    out <- data.frame(id = rownames(x), x, check.names = FALSE)
    names(out)[[1L]] <- id_name
    write_tsv(out, path)
}
write_ids <- function(x, path, id_name) {
    out <- data.frame(id = x, check.names = FALSE)
    names(out) <- id_name
    write_tsv(out, path)
}

# Configuration ---------------------------------------------------------

config <- read.delim(file.path(project_dir, "config.tsv"), check.names = FALSE)
required <- c(
    "run_label", "data_variant", "min_sample_count", "min_feature_count",
    "min_feature_frequency", "n_components", "max_iterations",
    "n_test_samples", "seed", "expected_mia_version", "expected_mia_commit"
)
check(nrow(config) == 1L, "config.tsv must contain exactly one row.")
check(!length(setdiff(required, names(config))), "config.tsv is missing columns.")

value <- function(name, type = c("character", "numeric", "integer")) {
    switch(match.arg(type),
        character = as.character(config[[name]][[1L]]),
        numeric = as.numeric(config[[name]][[1L]]),
        integer = as.integer(config[[name]][[1L]])
    )
}
run_label <- value("run_label")
data_variant <- value("data_variant")
min_sample_count <- value("min_sample_count", "numeric")
min_feature_count <- value("min_feature_count", "numeric")
min_feature_frequency <- value("min_feature_frequency", "numeric")
n_components <- value("n_components", "integer")
max_iterations <- value("max_iterations", "integer")
n_test_samples <- value("n_test_samples", "integer")
seed <- value("seed", "integer")
expected_mia_version <- value("expected_mia_version")
expected_mia_commit <- tolower(value("expected_mia_commit"))

whole_nonnegative <- function(x) {
    length(x) == 1L && is.finite(x) && x >= 0 && x == floor(x)
}
check(nzchar(run_label), "run_label must not be empty.")
check(data_variant %in% c("main", "legacy_original_mgx"), "Unknown data_variant.")
check(whole_nonnegative(min_sample_count), "min_sample_count must be a non-negative integer.")
check(whole_nonnegative(min_feature_count), "min_feature_count must be a non-negative integer.")
check(
    length(min_feature_frequency) == 1L && is.finite(min_feature_frequency) &&
        min_feature_frequency >= 0 && min_feature_frequency <= 1,
    "min_feature_frequency must be between 0 and 1."
)
check(!is.na(n_components) && n_components >= 2L, "n_components must be at least 2.")
check(!is.na(max_iterations) && max_iterations %in% 1:100, "max_iterations must be 1--100.")
check(!is.na(n_test_samples) && n_test_samples >= 1L, "n_test_samples must be positive.")
check(!is.na(seed), "seed must be an integer.")
check(grepl("^[0-9a-f]{40}$", expected_mia_commit), "expected_mia_commit must be a full SHA.")

input_dir <- file.path(project_dir, "input", run_label)
result_dir <- file.path(project_dir, "results", run_label, "mia")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# Pinned mia checkout ----------------------------------------------------

packages <- c(
    "devtools", "digest", "MultiAssayExperiment", "SingleCellExperiment",
    "SummarizedExperiment"
)
missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
check(!length(missing), paste("Install required R packages:", paste(missing, collapse = ", ")))

git <- function(...) {
    output <- suppressWarnings(system2(
        "git", c("-C", shQuote(mia_repo), ...), stdout = TRUE, stderr = TRUE
    ))
    check(is.null(attr(output, "status")) || attr(output, "status") == 0L,
          paste(output, collapse = "\n"))
    trimws(paste(output, collapse = "\n"))
}
actual_mia_commit <- tolower(git("rev-parse", "HEAD"))
check(identical(actual_mia_commit, expected_mia_commit), paste(
    "mia commit mismatch. Expected", expected_mia_commit, "but found", actual_mia_commit
))
check(!nzchar(git("status", "--porcelain", "--untracked-files=no")),
      "The pinned mia checkout has tracked changes.")
devtools::load_all(mia_repo, quiet = TRUE)
actual_mia_version <- as.character(utils::packageVersion("mia"))
check(identical(actual_mia_version, expected_mia_version), paste(
    "mia version mismatch. Expected", expected_mia_version, "but found", actual_mia_version
))
check(all(vapply(
    c("filterRPCAInput", "transformAssay", "getJointRPCA"),
    exists, logical(1L), envir = asNamespace("mia"), inherits = FALSE
)), "The pinned mia checkout is missing a required function.")

# Data and common export ------------------------------------------------

data_env <- new.env(parent = emptyenv())
data_path <- file.path(mia_repo, "data", "ibdmdb.rda")
check(file.exists(data_path), paste("Dataset not found:", data_path))
load(data_path, envir = data_env)
check(exists("ibdmdb", data_env, inherits = FALSE), "Could not load ibdmdb.")
ibdmdb_current <- get("ibdmdb", data_env, inherits = FALSE)
check(methods::is(ibdmdb_current, "MultiAssayExperiment"), "ibdmdb has the wrong class.")
check(all(c("MGX", "MTX") %in% names(ibdmdb_current)), "ibdmdb needs MGX and MTX.")

mgx <- ibdmdb_current[["MGX"]]
if (data_variant == "legacy_original_mgx") {
    check("original" %in% SingleCellExperiment::altExpNames(mgx),
          "MGX has no 'original' alternative experiment.")
    mgx <- SingleCellExperiment::altExp(mgx, "original")
}
experiments <- list(MGX = mgx, MTX = ibdmdb_current[["MTX"]])
assay_types <- c(MGX = "mgx", MTX = "mtx")
for (name in names(experiments)) {
    check(assay_types[[name]] %in% SummarizedExperiment::assayNames(experiments[[name]]),
          paste("Missing", assay_types[[name]], "assay in", name))
}

shared_samples <- sort(Reduce(intersect, lapply(experiments, colnames)))
check(length(shared_samples) > n_test_samples, "Too few shared samples for the test split.")

feature_maps <- Map(function(se, modality) {
    se <- se[, shared_samples, drop = FALSE]
    original <- rownames(se)
    exported <- paste0(modality, "::", make.unique(as.character(original), sep = "_dup"))
    rownames(se) <- exported
    list(
        experiment = se,
        map = data.frame(
            modality = modality, original_feature_id = original,
            exported_feature_id = exported
        )
    )
}, experiments, names(experiments))
experiments <- setNames(lapply(feature_maps, `[[`, "experiment"), names(experiments))
feature_id_map <- do.call(rbind, lapply(feature_maps, `[[`, "map"))
check(!anyDuplicated(feature_id_map$exported_feature_id), "Exported feature IDs are not unique.")
write_tsv(feature_id_map, file.path(input_dir, "feature_id_map.tsv"))

dataset_structure <- do.call(rbind, lapply(names(experiments), function(name) {
    source <- ibdmdb_current[[name]]
    data.frame(
        modality = name,
        selected_variant = if (name == "MGX") data_variant else "main",
        selected_assay = assay_types[[name]],
        main_features = nrow(source),
        selected_features = nrow(experiments[[name]]),
        shared_samples = ncol(experiments[[name]]),
        alternative_experiments = paste(SingleCellExperiment::altExpNames(source), collapse = ";")
    )
}))
write_tsv(dataset_structure, file.path(input_dir, "dataset_structure.tsv"))

input_matrices <- setNames(Map(function(se, assay) {
    SummarizedExperiment::assay(se, assay)
}, experiments, assay_types[names(experiments)]), names(experiments))

data_summary <- do.call(rbind, lapply(names(input_matrices), function(name) {
    x <- as.matrix(input_matrices[[name]])
    check(all(is.finite(x)) && all(x >= 0), paste(name, "contains invalid values."))
    non_integer <- abs(x - round(x)) > 1e-8
    data.frame(
        modality = name, features = nrow(x), samples = ncol(x),
        zero_fraction = mean(x == 0), non_integer_fraction = mean(non_integer),
        detected_scale = if (any(non_integer)) "non_integer_abundance" else "integer_like"
    )
}))
check(
    !any(data_summary$non_integer_fraction > 0) ||
        (min_sample_count == 0 && min_feature_count == 0),
    "IBDMDB is non-integer: use zero count thresholds and a prevalence filter."
)
write_tsv(data_summary, file.path(input_dir, "input_data_summary.tsv"))

input_paths <- setNames(
    file.path(input_dir, paste0("input_", names(input_matrices), ".tsv")),
    names(input_matrices)
)
for (name in names(input_matrices)) {
    write_matrix(input_matrices[[name]], input_paths[[name]], "feature_id")
}

# Filtering -------------------------------------------------------------

filter_one <- function(se, assay) {
    se <- mia::filterRPCAInput(
        se, assay.type = assay, min.sample.count = NULL,
        min.feature.count = min_feature_count,
        min.feature.frequency = min_feature_frequency
    )
    mia::filterRPCAInput(
        se, assay.type = assay, min.sample.count = min_sample_count,
        min.feature.count = NULL, min.feature.frequency = NULL
    )
}
filter_all <- function(x) {
    setNames(Map(filter_one, x, assay_types[names(x)]), names(x))
}
keep_shared <- function(x, stage) {
    shared <- sort(Reduce(intersect, lapply(x, colnames)))
    check(length(shared) > 0L, paste("No shared samples remain after", stage, "filtering."))
    lapply(x, function(se) se[, shared, drop = FALSE])
}

first_pass <- keep_shared(filter_all(experiments), "first-pass")
filtered <- keep_shared(filter_all(first_pass), "second-pass")
shared_filtered <- colnames(filtered[[1L]])

filter_summary <- do.call(rbind, lapply(names(experiments), function(name) {
    data.frame(
        modality = name,
        features_before = nrow(experiments[[name]]),
        features_after_first_pass = nrow(first_pass[[name]]),
        features_after = nrow(filtered[[name]]),
        samples_before = ncol(experiments[[name]]),
        samples_after_first_pass = ncol(first_pass[[name]]),
        samples_after = ncol(filtered[[name]])
    )
}))
write_tsv(filter_summary, file.path(result_dir, "mia_filter_summary.tsv"))
for (name in names(filtered)) {
    write_ids(rownames(filtered[[name]]),
              file.path(result_dir, paste0("mia_retained_features_", name, ".tsv")),
              "feature_id")
    write_ids(colnames(filtered[[name]]),
              file.path(result_dir, paste0("mia_retained_samples_", name, ".tsv")),
              "sample_id")
}

# Shared split and checksums --------------------------------------------

set.seed(seed)
test_samples <- sort(sample(shared_filtered, n_test_samples))
split <- data.frame(
    sample_id = shared_samples,
    train_test = ifelse(shared_samples %in% test_samples, "test", "train")
)
split_path <- file.path(input_dir, "sample_metadata.tsv")
write_tsv(split, split_path)

manifest_paths <- c(
    unname(input_paths), split_path,
    file.path(input_dir, c(
        "feature_id_map.tsv", "dataset_structure.tsv", "input_data_summary.tsv"
    ))
)
manifest <- data.frame(
    file = basename(manifest_paths),
    sha256 = vapply(manifest_paths, function(path) {
        digest::digest(file = path, algo = "sha256", serialize = FALSE)
    }, character(1L))
)
write_tsv(manifest, file.path(input_dir, "input_manifest.tsv"))
write_tsv(config, file.path(result_dir, "mia_config_used.tsv"))

# rCLR and Joint-RPCA ---------------------------------------------------

analysis <- filtered
for (name in names(analysis)) {
    analysis[[name]] <- mia::transformAssay(
        analysis[[name]], assay.type = assay_types[[name]],
        method = "rclr", impute = FALSE, name = "rclr"
    )
    write_matrix(
        SummarizedExperiment::assay(analysis[[name]], "rclr"),
        file.path(result_dir, paste0("mia_rclr_", name, ".tsv")),
        "feature_id"
    )
}

set.seed(seed)
result <- mia::getJointRPCA(
    MultiAssayExperiment::MultiAssayExperiment(experiments = analysis),
    experiments = names(analysis),
    assay.types = rep("rclr", length(analysis)),
    ncomponents = n_components,
    max.iterations = max_iterations,
    test.set = test_samples
)

write_matrix(result, file.path(result_dir, "mia_sample_scores.tsv"), "sample_id")
write_matrix(attr(result, "rotation"),
             file.path(result_dir, "mia_feature_loadings.tsv"), "feature_id")

write_named_vector <- function(x, path, value_name) {
    check(!is.null(x), paste("Joint-RPCA result is missing", value_name))
    components <- names(x)
    if (is.null(components)) components <- paste0("PC", seq_along(x))
    out <- data.frame(component = components, value = as.numeric(x))
    names(out)[[2L]] <- value_name
    write_tsv(out, path)
}
write_named_vector(attr(result, "percentVar"),
                   file.path(result_dir, "mia_percent_variance.tsv"), "percent")
write_named_vector(attr(result, "varExplained"),
                   file.path(result_dir, "mia_singular_values.tsv"), "value")

cv <- as.data.frame(attr(result, "cv_error"))
check(nrow(cv) > 0L, "Joint-RPCA result has no CV trajectory.")
cv$iteration <- seq_len(nrow(cv))
write_tsv(cv, file.path(result_dir, "mia_cv_error.tsv"))
write_matrix(as.matrix(stats::dist(result)),
             file.path(result_dir, "mia_distance_all_samples.tsv"), "sample_id")

reconstruction <- attr(result, "reconstruct_error")
if (!is.null(reconstruction)) {
    write_tsv(data.frame(modality = names(analysis), error = as.numeric(reconstruction)),
              file.path(result_dir, "mia_reconstruction_error.tsv"))
}

# Provenance ------------------------------------------------------------

provenance <- data.frame(
    item = c(
        "mia_version", "mia_commit", "expected_mia_version",
        "expected_mia_commit", "data_variant", "frequency_unit",
        "r_version", "platform"
    ),
    value = c(
        actual_mia_version, actual_mia_commit, expected_mia_version,
        expected_mia_commit, data_variant, "proportion_0_to_1",
        R.version.string, R.version$platform
    )
)
write_tsv(provenance, file.path(result_dir, "mia_provenance.tsv"))
saveRDS(list(
    config = config, provenance = provenance, data_summary = data_summary,
    dataset_structure = dataset_structure, filter_summary = filter_summary,
    test_samples = test_samples,
    filtered_mae = MultiAssayExperiment::MultiAssayExperiment(experiments = filtered),
    result = result
), file.path(result_dir, "mia_result.rds"))
capture.output(sessionInfo(), file = file.path(result_dir, "mia_session_info.txt"))

cat("\nmia run completed successfully.\n")
cat("Run label:", run_label, "\nPinned mia commit:", actual_mia_commit, "\n")
print(filter_summary, row.names = FALSE)
cat("Test samples:", paste(test_samples, collapse = ", "), "\n")
cat("Results:", result_dir, "\n")
