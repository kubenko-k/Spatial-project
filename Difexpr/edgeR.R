# Test age-group differences in layer profiles, adjusting for donor baselines.
# Usage: Rscript Difexpr/edgeR.R expr.csv annot.csv results/edger
# See Difexpr/README.md for the input schema and interpretation.

read_inputs <- function(counts_file, annotation_file) {
  counts_df <- read.csv(counts_file, row.names = 1, check.names = FALSE)
  annotation <- read.csv(annotation_file, row.names = 1, check.names = FALSE,
                         colClasses = "character")
  if (!nrow(counts_df) || !ncol(counts_df) ||
      !all(vapply(counts_df, is.numeric, logical(1)))) {
    stop("Counts must be a non-empty numeric matrix: genes in rows, pseudobulks in columns.")
  }
  counts <- as.matrix(counts_df)
  if (anyDuplicated(colnames(counts)) || any(!nzchar(colnames(counts))) ||
      any(!nzchar(rownames(counts)))) {
    stop("Gene and pseudobulk IDs must be non-empty; pseudobulk IDs must be unique.")
  }
  if (!setequal(colnames(counts), rownames(annotation))) {
    stop("Count column IDs and annotation row IDs must match exactly.")
  }
  annotation <- annotation[colnames(counts), , drop = FALSE]
  if (any(!is.finite(counts)) || any(counts < 0) ||
      any(abs(counts - round(counts)) > 1e-8)) {
    stop("Supply raw summed spot counts, not means, log-expression or centred values.")
  }
  if (any(colSums(counts) == 0)) stop("A pseudobulk has zero total counts.")

  required <- c("donor_id", "condition", "layer")
  if (!all(required %in% names(annotation))) {
    stop("Annotation requires donor_id, condition and layer; donor_id must identify people, not sections.")
  }
  if (anyDuplicated(names(annotation))) stop("Annotation column names must be unique.")
  for (field in required) {
    annotation[[field]] <- trimws(annotation[[field]])
    if (anyNA(annotation[[field]]) || any(!nzchar(annotation[[field]]))) {
      stop(paste("Missing annotation values in", field))
    }
  }
  # Retain the original ordered encoding, including WM as position 7.
  # This is an ordinal profile model, not a physical-distance model.
  layer_map <- c(L1 = 1, L2 = 2, L3 = 3, L4 = 4, L5 = 5, L6 = 6, WM = 7)
  layer_value <- annotation$layer
  named_layers <- layer_value %in% names(layer_map)
  layer_value[named_layers] <- as.character(layer_map[layer_value[named_layers]])
  if (!all(layer_value %in% as.character(1:7))) {
    stop("Layers must be L1-L6/WM or integers 1-7. Resolve L6a/L6b upstream.")
  }
  annotation$layer <- as.integer(layer_value)
  groups <- sort(unique(annotation$condition))
  if (length(groups) != 2L) stop("Exactly two age groups are required.")
  donor_conditions <- split(annotation$condition, annotation$donor_id)
  if (any(vapply(donor_conditions, function(x) length(unique(x)), integer(1)) != 1L)) {
    stop("Each donor must belong to exactly one age group; use globally unique donor IDs.")
  }
  donor_group <- unique(annotation[c("donor_id", "condition")])
  if (any(table(donor_group$condition) < 2L)) {
    stop("At least two independent donors per age group are required.")
  }
  list(counts = counts, annotation = annotation)
}

pool_donor_layers <- function(counts, annotation) {
  # Multiple sections from the same donor/layer are not independent donors.
  # Sum their raw counts into one library before fitting the model.
  key <- as.character(interaction(annotation$donor_id, annotation$layer,
                                  drop = TRUE, lex.order = TRUE, sep = "::"))
  keys <- unique(key)
  first <- match(keys, key)
  pooled_annotation <- annotation[first, c("donor_id", "condition", "layer"), drop = FALSE]
  pooled_ids <- sprintf("pb_%03d", seq_along(keys))
  group <- match(key, keys)
  pooled <- t(rowsum(t(counts), group = group, reorder = FALSE))
  colnames(pooled) <- pooled_ids
  rownames(pooled_annotation) <- pooled_ids
  mapping <- data.frame(input_id = colnames(counts), pooled_id = pooled_ids[group],
                        donor_id = annotation$donor_id, layer = annotation$layer)
  list(counts = pooled, annotation = pooled_annotation, mapping = mapping)
}

build_design <- function(annotation, spline_df = 3L) {
  groups <- sort(unique(annotation$condition))
  if (any(vapply(split(annotation$layer, annotation$condition),
                 function(x) length(unique(x)), integer(1)) < spline_df + 1L)) {
    stop("Each age group needs at least four distinct layer positions for the 3-df spline.")
  }
  if (any(vapply(split(annotation$layer, annotation$donor_id),
                 function(x) length(unique(x)), integer(1)) < 2L)) {
    stop("Each donor needs observations at two or more layer positions.")
  }
  annotation$donor_id <- factor(annotation$donor_id)
  donor_design <- model.matrix(~ 0 + donor_id, data = annotation)
  basis <- splines::ns(annotation$layer, df = spline_df)
  colnames(basis) <- paste0("layer_spline_", seq_len(spline_df))
  interaction_basis <- basis * as.numeric(annotation$condition == groups[2])
  colnames(interaction_basis) <- paste0("age_profile_", seq_len(spline_df))
  # The age main effect is absorbed by the donor intercepts because donors
  # are nested within age group. Adding it would make the model rank deficient.
  design <- cbind(donor_design, basis, interaction_basis)
  rownames(design) <- rownames(annotation)
  if (qr(design)$rank < ncol(design)) {
    stop("Design is rank deficient. Check donor/layer coverage and age-group overlap.")
  }
  if (nrow(design) <= ncol(design)) stop("No residual degrees of freedom in the design.")
  list(design = design, test_columns = colnames(interaction_basis),
       reference = groups[1], comparison = groups[2], basis = basis)
}

run_analysis <- function(counts_file, annotation_file, output_dir) {
  if (!requireNamespace("edgeR", quietly = TRUE) ||
      !requireNamespace("statmod", quietly = TRUE)) {
    stop("Install edgeR and statmod first; see Difexpr/README.md.")
  }
  if (utils::packageVersion("edgeR") < "4.0.0") stop("edgeR >= 4.0.0 is required.")
  input <- read_inputs(counts_file, annotation_file)
  pooled <- pool_donor_layers(input$counts, input$annotation)
  model <- build_design(pooled$annotation)
  design <- model$design

  y <- edgeR::DGEList(counts = pooled$counts, samples = pooled$annotation,
                      genes = data.frame(gene = rownames(pooled$counts)))
  keep <- edgeR::filterByExpr(y, design = design)
  if (sum(keep) < 2L) stop("Fewer than two genes pass expression filtering.")
  y <- y[keep, , keep.lib.sizes = FALSE]
  if (any(colSums(y$counts) == 0)) stop("A library is empty after gene filtering.")
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE, legacy = FALSE)
  qlf <- edgeR::glmQLFTest(fit, coef = match(model$test_columns, colnames(design)))
  results <- data.frame(gene = rownames(qlf$table), qlf$table,
                        FDR = p.adjust(qlf$table$PValue, method = "BH"),
                        row.names = NULL, check.names = FALSE)
  results <- results[order(results$PValue), , drop = FALSE]

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output <- function(name) file.path(output_dir, name)
  write.csv(results, output("edgeR_age_sampleid.csv"), row.names = FALSE)
  write.csv(results[results$FDR < 0.05, , drop = FALSE],
            output("sig_edger.csv"), row.names = FALSE)
  write.csv(data.frame(gene = rownames(pooled$counts), retained = keep),
            output("gene_filter.csv"), row.names = FALSE)
  write.csv(data.frame(pseudobulk_id = rownames(design), design, check.names = FALSE),
            output("design_matrix.csv"), row.names = FALSE)
  write.csv(data.frame(pseudobulk_id = rownames(y$samples), y$samples),
            output("samples_used.csv"), row.names = FALSE)
  write.csv(pooled$mapping, output("pseudobulk_mapping.csv"), row.names = FALSE)
  saveRDS(list(y = y, fit = fit, test = qlf, model = model), output("model.rds"))

  grDevices::pdf(output("diagnostics.pdf"))
  tryCatch({
    limma::plotMDS(y, col = as.integer(factor(y$samples$condition)),
                   pch = y$samples$layer + 14L)
    legend("topright", legend = sort(unique(y$samples$condition)), col = 1:2, pch = 16)
    legend("bottomright", legend = paste0("Layer ", sort(unique(y$samples$layer))),
           pch = sort(unique(y$samples$layer)) + 14L)
    edgeR::plotBCV(y)
    edgeR::plotQLDisp(fit)
  }, finally = grDevices::dev.off())
  writeLines(c(
    "Test: joint age-group-by-layer-profile interaction, adjusted for donor intercepts.",
    paste("Reference group:", model$reference),
    paste("Comparison group:", model$comparison),
    paste("Tested coefficients:", paste(model$test_columns, collapse = ", ")),
    "Layer encoding: L1-L6 = 1-6; WM = 7. Natural spline, df = 3.",
    "Repeated sections pooled by donor and layer; donors nested within age groups.",
    "Filter: filterByExpr with full design and default count thresholds; TMM normalization.",
    paste("Genes retained:", sum(keep), "of", length(keep)),
    paste("Genes with BH FDR < 0.05:", sum(results$FDR < 0.05)),
    "This test does not estimate an overall age effect or a single up/down direction.",
    "Donor adjustment does not resolve age-confounded study/protocol-by-layer effects.",
    capture.output(sessionInfo())
  ), output("analysis_info.txt"))
  message("Results saved to ", normalizePath(output_dir))
  invisible(results)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Usage: Rscript Difexpr/edgeR.R expr.csv annot.csv output_directory")
  }
  run_analysis(args[1], args[2], args[3])
}
