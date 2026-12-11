# Run from the repository root: Rscript tests/test_edger.R
source("Difexpr/edgeR.R")

expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  if (is.null(error) || !grepl(pattern, conditionMessage(error), fixed = TRUE)) {
    stop("Expected error containing: ", pattern)
  }
}

tmp <- tempfile("edger_regression_")
dir.create(tmp)
counts_file <- file.path(tmp, "counts.csv")
annotation_file <- file.path(tmp, "annotation.csv")
annotation <- expand.grid(layer = 1:7, donor_id = paste0("donor_", 1:6),
                           stringsAsFactors = FALSE)
annotation$condition <- rep(c("adult", "neonatal"), each = 21)
rownames(annotation) <- paste0("sample_", seq_len(nrow(annotation)))
set.seed(20261211)
ngenes <- 600L
mu <- matrix(200, ngenes, nrow(annotation))
# Strong age-specific profile changes in a small subset of genes.
mu[1:30, ] <- 200 * rep(2^((annotation$layer - 4) *
                          (annotation$condition == "adult")), each = 30)
# Large baseline differences for individual donors, without profile interactions.
for (i in seq_len(nrow(annotation))) {
  mu[31:60, i] <- 200 * 2^(match(annotation$donor_id[i], unique(annotation$donor_id)) - 3)
}
counts <- matrix(rnbinom(length(mu), mu = as.vector(mu), size = 40), nrow = ngenes,
                  dimnames = list(paste0("gene_", seq_len(ngenes)), rownames(annotation)))
write.csv(counts, counts_file)
# Deliberately shuffled metadata must be aligned by ID, never by position.
write.csv(annotation[rev(seq_len(nrow(annotation))), ], annotation_file)
input <- read_inputs(counts_file, annotation_file)
stopifnot(identical(rownames(input$annotation), colnames(input$counts)),
          identical(input$annotation$donor_id, annotation$donor_id))

bad <- annotation
bad$donor_id <- NULL
write.csv(bad, annotation_file)
expect_error(read_inputs(counts_file, annotation_file), "Annotation requires")
bad <- annotation
bad$donor_id[22] <- "donor_1"
write.csv(bad, annotation_file)
expect_error(read_inputs(counts_file, annotation_file), "exactly one age group")
bad <- annotation
rownames(bad)[1] <- "wrong_id"
write.csv(bad, annotation_file)
expect_error(read_inputs(counts_file, annotation_file), "must match exactly")
write.csv(annotation, annotation_file)
invalid_counts <- counts
invalid_counts[1, 1] <- 0.5
write.csv(invalid_counts, counts_file)
expect_error(read_inputs(counts_file, annotation_file), "raw summed spot counts")
write.csv(counts, counts_file)

# Splitting a library into two sections must leave pooled counts unchanged.
first_half <- floor(counts[, 1] / 2)
split_counts <- cbind(counts, extra_section = counts[, 1] - first_half)
split_counts[, 1] <- first_half
split_annotation <- rbind(annotation, annotation[1, ])
rownames(split_annotation) <- colnames(split_counts)
pooled <- pool_donor_layers(counts, annotation)
pooled_split <- pool_donor_layers(split_counts, split_annotation)
stopifnot(identical(pooled$counts, pooled_split$counts),
          identical(pooled$annotation, pooled_split$annotation))

model <- build_design(pooled$annotation)
design <- model$design
null <- design[, !colnames(design) %in% model$test_columns, drop = FALSE]
# Any donor-only offset belongs to the null space, including age-group offsets.
donor_effect <- rep(c(0, 3, -2, 1, -3, 5), each = 7)
stopifnot(max(abs(qr.resid(qr(null), donor_effect))) < 1e-8)
# A profile interaction requires the full model.
profile <- design[, model$test_columns[1]]
stopifnot(sum(qr.resid(qr(null), profile)^2) > 1e-4,
          max(abs(qr.resid(qr(design), profile))) < 1e-8)
# Swapping age labels must preserve the tested hypothesis's full and null spaces.
reversed <- pooled$annotation
reversed$condition <- ifelse(reversed$condition == "adult", "neonatal", "adult")
reverse_model <- build_design(reversed)
reverse_null <- reverse_model$design[, !colnames(reverse_model$design) %in%
                                      reverse_model$test_columns, drop = FALSE]
stopifnot(max(abs(qr.resid(qr(reverse_model$design), design))) < 1e-8,
          max(abs(qr.resid(qr(reverse_null), null))) < 1e-8)
bad <- pooled$annotation
bad$layer <- rep(1:3, length.out = nrow(bad))
expect_error(build_design(bad), "at least four")

# End-to-end test: fit counts, check detection and the saved interface.
results <- run_analysis(counts_file, annotation_file, file.path(tmp, "results"))
stopifnot(nrow(results) == ngenes, all(is.finite(results$PValue)),
          all(results$FDR >= 0 & results$FDR <= 1),
          sum(results$gene %in% paste0("gene_", 1:30) & results$FDR < 0.05) >= 25)
saved <- read.csv(file.path(tmp, "results", "edgeR_age_sampleid.csv"))
significant <- read.csv(file.path(tmp, "results", "sig_edger.csv"))
stopifnot(identical(saved$gene, results$gene), all(significant$FDR < 0.05),
          isTRUE(all.equal(results$FDR, p.adjust(results$PValue, "BH"))))
# End-to-end invariance to metadata row order.
write.csv(annotation[rev(seq_len(nrow(annotation))), ], annotation_file)
shuffled <- run_analysis(counts_file, annotation_file, file.path(tmp, "shuffled"))
stopifnot(isTRUE(all.equal(results, shuffled)))
cat("All donor-profile regression checks passed.\n")
cat("Test environment:", as.character(getRversion()), "edgeR",
    as.character(packageVersion("edgeR")), "statmod",
    as.character(packageVersion("statmod")), "\n")
unlink(tmp, recursive = TRUE)
