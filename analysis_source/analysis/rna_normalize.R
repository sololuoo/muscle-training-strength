suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
root <- args[1]
scenario <- args[2]
stopifnot(scenario %in% c("existing_QC", "design_filter", "feature_union"))
write_table <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
for (study in c("GSE137832", "GSE184951", "GSE208639", "GSE167186")) {
  input <- file.path(root, "inputs", study)
  output <- file.path(root, "expression", scenario, study)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  raw <- read.delim(gzfile(file.path(input, "counts.tsv.gz")), check.names = FALSE)
  features <- read.delim(file.path(input, "features.tsv"), check.names = FALSE)
  if (length(args)>2 && args[3]=="crosswalk-only" && study!="GSE167186") {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
    full_annotation <- file.path(dirname(dirname(normalizePath(script))), "config", paste0(study,"_annotation.tsv.gz"))
    annotated <- read.delim(gzfile(full_annotation), check.names=FALSE)
    stopifnot(identical(as.character(features$feature_id),as.character(annotated$feature_id)))
    features <- annotated
  }
  if (study == "GSE167186" && !"source_gene_id" %in% names(features)) {
    features <- data.frame(feature_id=features$feature_id, gene_id=NA_character_, symbol=features$symbol,
                           source_gene_id=features$feature_id, mapping_admissible=features$mapping_admissible)
  }
  samples <- read.delim(file.path(input, "samples.tsv"), check.names = FALSE)
  stopifnot(identical(as.character(raw[[1]]), as.character(features$feature_id)))
  x <- as.matrix(raw[, samples$sample_id, drop = FALSE])
  rownames(x) <- as.character(features$feature_id)
  storage.mode(x) <- "double"
  d <- DGEList(x)
  if (study == "GSE167186") {
    design <- model.matrix(~1, data = samples)
    minimum <- ceiling(nrow(samples)/2)
  } else {
    design <- model.matrix(~factor(donor_id) + I(timepoint == "post"), data = samples)
    minimum <- length(unique(samples$donor_id))
  }
  existing <- rowSums(cpm(d) >= 1) >= minimum
  design_filter <- filterByExpr(d, design = design)
  keep <- switch(scenario, existing_QC = existing, design_filter = design_filter,
                 feature_union = existing | design_filter)
  y <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE], method = "TMM")
  expression <- cpm(y, log = TRUE, prior.count = 2)
  measured <- features[keep, , drop = FALSE]
  admissible <- tolower(as.character(measured$mapping_admissible))
  stopifnot(all(admissible %in% c("true", "false")))
  valid <- (admissible == "true") & !is.na(measured$symbol) & nzchar(measured$symbol)
  ord <- order(-rowMeans(expression), measured$feature_id)
  selected <- ord[valid[ord]]
  selected <- selected[!duplicated(measured$symbol[selected])]
  ledger <- features
  ledger$existing_CPM_keep <- existing
  ledger$design_filter_keep <- design_filter
  ledger$design_filterByExpr <- design_filter
  ledger$union_keep <- existing | design_filter
  ledger$filter_transition <- ifelse(existing & design_filter,"both",ifelse(design_filter,"newly_retained",ifelse(existing,"only_existing","neither")))
  measured$mean_logCPM <- rowMeans(expression)
  measured$mapping_ok <- valid
  measured$selected_symbol <- seq_len(nrow(measured)) %in% selected
  if (study != "GSE137832") {
    ledger$mapping_admissible <- NULL
    measured$mapping_admissible <- NULL
  }
  write_table(ledger, file.path(output, "feature_filter_ledger.tsv"))
  write_table(measured, file.path(output, "symbol_mapping.tsv"))
  write_table(data.frame(feature_id=features$feature_id,symbol=features$symbol,CPM1_samples=rowSums(cpm(d)>=1),
                         min_samples=minimum,tested=existing),file.path(output, "filter_ledger.tsv"))
  if (length(args) > 2 && args[3] == "crosswalk-only") next
  write_table(samples, file.path(output, "samples_NO_FORCE.tsv"))
  write_table(data.frame(symbol = measured$symbol[selected], expression[selected,,drop=FALSE], check.names = FALSE),
              gzfile(file.path(output, "unique_symbol_logCPM.tsv.gz")))
  if (scenario != "existing_QC") {
    write_table(data.frame(feature_id = rownames(expression), expression, check.names = FALSE),
                gzfile(file.path(output, "all_feature_logCPM.tsv.gz")))
  }
  write_table(data.frame(feature_id = features$feature_id, existing, design_filter, used = keep),
              gzfile(file.path(output, "filter_ledger.tsv.gz")))
}
capture.output(sessionInfo(), file = file.path(root, "expression", scenario, "sessionInfo.txt"))

