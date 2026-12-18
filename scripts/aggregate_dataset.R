#!/usr/bin/env Rscript
# Aggregate circRNA results across multiple samples
# Usage: Rscript aggregate_dataset.R <input_dir> <output_dir> [sample_list]
#
# The output matrix preserves the ACTUAL caller support list for each locus
# (the `tool` column is the sorted union of distinct caller methods that
# supported the locus in any sample), never a fixed placeholder label.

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

out_path <- file.path(OutDir, paste0(basename(InDir), "_circRNA.tsv.gz"))
# Remove stale output up front so a failed rerun cannot leave an old matrix.
unlink(out_path)
tmp_out <- paste0(out_path, ".tmp.", Sys.getpid(), ".gz")
on.exit(unlink(tmp_out), add = TRUE)

required <- c("gene", "strand", "chr", "start", "end",
              "tool", "count", "sample")

write_zero_matrix <- function(empty, path) {
    # data.table's compressed fwrite early-returned without a gzip trailer
    # for nrow == 0 on newer data.table/R builds (e.g. data.table 1.17.0 /
    # R 4.5.2). Write the header-only TSV through gzfile() instead.
    con <- gzfile(path, open = "w")
    on.exit(close(con), add = TRUE)
    writeLines(paste(names(empty), collapse = "\t"), con)
}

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
        message("No aggregation calls for samples: ",
                paste(missing_from_files, collapse = ", "))
    }
}

message("Merging results...")
read_one <- function(f) {
    d <- tryCatch(
        fread(f, sep = "\t"),
        error = function(e) stop("Failed to read aggregation file ", f,
                                 ": ", conditionMessage(e))
    )
    if (!all(required %in% names(d))) {
        stop("Aggregation file has unexpected columns: ", f)
    }
    if (nrow(d) == 0) {
        # header-only zero-call aggregate — nothing to merge
        return(data.table(gene = character(0), strand = character(0),
                          chr = character(0), start = integer(0),
                          end = integer(0), tool = character(0),
                          count = numeric(0), sample = character(0)))
    }
    if (any(is.na(d$tool) | !nzchar(trimws(as.character(d$tool))))) {
        stop("Aggregation file has records without tool support: ", f)
    }
    d
}
AllData <- rbindlist(lapply(fileList, read_one), use.names = TRUE, fill = TRUE)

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
    write_zero_matrix(empty, tmp_out)
    message("Total circRNAs: 0")
} else {
    AllData[, id := paste(gene, strand, chr, start, end, sep = ":")]
    tool_by_locus <- AllData[, .(
        tool = {
            methods <- trimws(unlist(strsplit(as.character(tool), ",",
                                               fixed = TRUE)))
            methods <- sort(unique(methods[nzchar(methods)]), method = "radix")
            if (length(methods) == 0) {
                stop("Locus ", id[1L], " has no tool support")
            }
            paste(methods, collapse = ",")
        }
    ), by = .(id)]
    if (anyDuplicated(tool_by_locus$id)) {
        stop("Internal error: duplicate locus tool mapping")
    }

    counts <- dcast(AllData, id + gene + strand + chr + start + end ~ sample,
                    value.var = "count", fill = 0)
    counts[, tool := tool_by_locus$tool[match(id, tool_by_locus$id)]]
    if (anyNA(counts$tool)) {
        stop("Internal error: missing caller support for a locus")
    }
    setnames(counts, c("chr", "start", "end"),
             c("chrom", "startUpBSE", "endDownBSE"))
    base_cols <- c("id", "gene", "strand", "chrom", "startUpBSE",
                   "endDownBSE", "tool")

    # Zero-fill samples that contributed no consensus circles (including
    # zero-circRNA samples whose .aggr.txt is header-only or absent) so they
    # remain matrix columns rather than vanishing from the dataset.
    present_samples <- setdiff(names(counts), base_cols)
    if (length(all_samples) > 0) {
        zero_cols <- setdiff(all_samples, present_samples)
        if (length(zero_cols) > 0) {
            message("Filling missing samples with 0: ",
                    paste(zero_cols, collapse = ", "))
            counts[, (zero_cols) := 0]
        }
        present_samples <- setdiff(names(counts), base_cols)
        ordered_samples <- c(intersect(all_samples, present_samples),
                             sort(setdiff(present_samples, all_samples)))
    } else {
        ordered_samples <- sort(present_samples)
    }
    setcolorder(counts, c(base_cols, ordered_samples))
    setorder(counts, id)
    fwrite(counts, file = tmp_out, sep = "\t")
    message("Total circRNAs: ", nrow(counts))
}

if (!file.exists(tmp_out) || file.info(tmp_out)$size == 0) {
    unlink(tmp_out)
    stop("aggregate_dataset.R produced no output: ", out_path)
}
if (!file.rename(tmp_out, out_path)) {
    unlink(tmp_out)
    stop("Failed to move dataset output into place: ", out_path)
}
message("Output: ", out_path)
