#!/usr/bin/env Rscript
# Aggregate circRNA results across multiple samples
# Usage: Rscript aggregate_dataset.R <input_dir> <output_dir> [sample_list]

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript aggregate_dataset.R <input_dir> <output_dir> [sample_list]")
}

InDir <- args[1]
OutDir <- args[2]
AllSampleList <- if (length(args) >= 3) args[3] else NULL

stopifnot(dir.exists(InDir))
if (!dir.exists(OutDir)) dir.create(OutDir, recursive = TRUE)

message("Scanning result files...")
fileList <- list.files(InDir, pattern = "aggr\\.txt$", full.names = TRUE)
fileList <- fileList[file.info(fileList)$size > 0]
if (length(fileList) == 0) stop("No aggregation files found")

sample_ids <- gsub("\\.aggr\\.txt$", "", basename(fileList))
message("Samples: ", length(sample_ids))

all_samples <- character(0)
if (!is.null(AllSampleList) && nchar(AllSampleList) > 0) {
    # {config.samples_list} is injected by oxo-flow as a comma-separated
    # string (a single sample has no comma); also accept a sample-list file
    # path for backwards compatibility.
    if (grepl(",", AllSampleList, fixed = TRUE)) {
        all_samples <- trimws(strsplit(AllSampleList, ",", fixed = TRUE)[[1]])
    } else if (file.exists(AllSampleList) && !dir.exists(AllSampleList)) {
        all_samples <- trimws(fread(AllSampleList, header = FALSE, sep = "\t")[[1]])
    } else {
        all_samples <- trimws(AllSampleList)
    }
    all_samples <- unique(all_samples[nzchar(all_samples)])
    missing_from_files <- setdiff(all_samples, sample_ids)
    if (length(missing_from_files) > 0) {
        message("No aggregation calls for samples: ", paste(missing_from_files, collapse = ", "))
    }
}

write_zero_matrix <- function(empty, out_path) {
    # data.table's compressed fwrite early-returned without a gzip trailer
    # for nrow == 0 on newer data.table/R builds (e.g. data.table 1.17.0 /
    # R 4.5.2). Write the header-only TSV through gzfile() instead.
    con <- gzfile(out_path, open = "w")
    on.exit(close(con), add = TRUE)
    writeLines(paste(names(empty), collapse = "\t"), con)
}

message("Merging results...")
read_one <- function(f) {
    d <- tryCatch(
        fread(f, sep = "\t"),
        error = function(e) stop("Failed to read aggregation file ", f,
                                 ": ", conditionMessage(e))
    )
    if (nrow(d) == 0) {
        # header-only zero-call aggregate — nothing to merge
        return(data.table(gene = character(0), strand = character(0),
                          chr = character(0), start = integer(0),
                          end = integer(0), count = numeric(0),
                          sample = character(0)))
    }
    required <- c("gene", "strand", "chr", "start", "end",
                  "count", "sample")
    if (!all(required %in% names(d))) {
        stop("Aggregation file has unexpected columns: ", f)
    }
    d
}
AllData <- rbindlist(lapply(fileList, read_one), use.names = TRUE, fill = TRUE)

out_path <- file.path(OutDir, paste0(basename(InDir), "_circRNA.tsv.gz"))
if (nrow(AllData) == 0) {
    # Zero calls across all samples: keep the schema stable by retaining the
    # listed/discovered samples as zero-filled matrix columns.
    message("No circRNAs in any sample — writing an empty matrix")
    empty <- data.table(id = character(0), gene = character(0),
                        strand = character(0), chrom = character(0),
                        startUpBSE = integer(0), endDownBSE = integer(0),
                        tool = character(0))
    matrix_samples <- unique(c(all_samples, sample_ids))
    matrix_samples <- matrix_samples[nzchar(matrix_samples)]
    if (length(matrix_samples) > 0) {
        message("Keeping samples as zero-filled columns: ",
                paste(matrix_samples, collapse = ", "))
        for (s in matrix_samples) empty[[s]] <- numeric(0)
    }
    write_zero_matrix(empty, out_path)
    message("Output: ", out_path)
    message("Total circRNAs: 0")
    quit(save = "no", status = 0)
}

AllData[, id := paste(gene, strand, chr, start, end, sep = ":")]
AllData[, tool := "four_methods"]
AllData <- dcast(AllData, id + gene + strand + chr + start + end + tool ~ sample, value.var = "count", fill = 0)
colnames(AllData)[1:7] <- c("id", "gene", "strand", "chrom", "startUpBSE", "endDownBSE", "tool")

# Zero-fill samples that contributed no consensus circles (including
# zero-circRNA samples whose .aggr.txt is header-only or absent) so they
# remain matrix columns rather than vanishing from the dataset.
if (length(all_samples) > 0) {
    zero_cols <- setdiff(all_samples, names(AllData))
    if (length(zero_cols) > 0) {
        message("Filling missing samples with 0: ", paste(zero_cols, collapse = ", "))
        AllData[, (zero_cols) := 0]
    }
    base_cols <- names(AllData)[1:7]
    sample_cols <- names(AllData)[-(1:7)]
    sample_cols <- c(intersect(all_samples, sample_cols),
                     setdiff(sample_cols, all_samples))
    setcolorder(AllData, c(base_cols, sample_cols))
}

out_path <- file.path(OutDir, paste0(basename(InDir), "_circRNA.tsv.gz"))
fwrite(AllData, file = out_path, sep = "\t")
message("Output: ", out_path)
message("Total circRNAs: ", nrow(AllData))
