#!/usr/bin/env Rscript
# Aggregate circRNA detection results from multiple methods
# Usage: Rscript aggregate_beds.R <input_dir> <output_dir> [gtf_file] [common_py] [sample]
# If sample is provided, only process that sample; otherwise process all samples
#
# Ensemble rule (documented in README): a locus is reported when it is
# supported by at least two DISTINCT caller methods (CIRI, CIRCexplorer2,
# find_circ, circRNA_finder). Multiple records from the same caller count
# once, and no per-caller read-count threshold is applied: two methods with
# count 1 each are a valid consensus.

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript aggregate_beds.R <input_dir> <output_dir> [gtf_file] [common_py] [sample]")
}

InDir <- args[1]
OutDir <- args[2]
GTF <- if (length(args) >= 3 && args[3] != "") args[3] else NULL
commonPy <- if (length(args) >= 4 && args[4] != "") args[4] else file.path(dirname(OutDir), "scripts", "common.py")
target_sample <- if (length(args) >= 5 && args[5] != "") args[5] else NULL

stopifnot(dir.exists(InDir))
if (!dir.exists(OutDir)) dir.create(OutDir, recursive = TRUE)
if (is.null(GTF) || !file.exists(GTF)) stop("GTF file required")
if (!file.exists(commonPy)) stop(paste("common.py not found:", commonPy))

message("Reading GTF annotation...")
gtf_data <- fread(GTF, header = FALSE, sep = "\t", na.strings = c(".", "NA"))
gtf_data <- gtf_data[V3 == "gene"]
gtf_data[, c("gene_id", "gene") := {
    attrs <- tstrsplit(V9, "; ")
    gene_id <- gsub('"', '', attrs[grep("^gene_id", attrs)])
    gene <- gsub('"', '', attrs[grep("^gene_name", attrs)])
    list(gene_id = gene_id, gene = gene)
}, by = 1:nrow(gtf_data)]
gtf_data <- unique(gtf_data[, list(chr = V1, start = V4, end = V5,
    gene_id = substr(trimws(gsub(";.*$", "", sub("gene_id ", "", gene_id))), 1, 15),
    gene = trimws(gsub(";.*$", "", sub("gene_name ", "", gene))))])

methods <- c("circexplorer2", "circRNA_finder", "CIRI", "find_circ")

# Determine which samples to process
if (!is.null(target_sample)) {
    sample_ids <- target_sample
    message("Processing single sample: ", target_sample)
} else {
    fileList <- list.files(InDir, pattern = "\\.bed$", full.names = TRUE)
    sample_ids <- unique(gsub("\\.bed$", "", basename(fileList)))
    for (suffix in methods) sample_ids <- gsub(paste0("\\.", suffix, "$"), "", sample_ids)
    sample_ids <- unique(sample_ids)
    message("Processing ", length(sample_ids), " samples")
}

overlaps <- function(x, y) {
    x <- as.data.table(x); y <- as.data.table(y)
    colnames(x)[1:3] <- colnames(y)[1:3] <- c("chr", "start", "end")
    setkey(y, chr, start, end)
    foverlaps(x, y)[!is.na(start)]
}

empty_aggr <- function(sample) {
    data.table(chr = character(0), start = integer(0), end = integer(0),
               strand = character(0), gene = character(0),
               tool = character(0), count = numeric(0),
               sample = character(0))
}

write_aggr <- function(dt, sample) {
    out_file <- file.path(OutDir, paste0(sample, ".aggr.txt"))
    fwrite(dt, file = out_file, sep = "\t")
    message("    Written ", nrow(dt), " circRNAs for ", sample)
}

write_empty_aggr <- function(sample, reason) {
    message("    ", reason, " for ", sample, " — writing an explicit zero-call aggregate")
    write_aggr(empty_aggr(sample), sample)
}

read_method_bed <- function(m, f) {
    size <- file.info(f)$size
    if (is.na(size)) stop("Cannot stat BED file: ", f)
    # An empty caller BED is a legitimate completed zero-call result.
    if (size == 0) return(NULL)
    cols <- if (m == "CIRI") c(1:4, 7) else 1:5
    d <- tryCatch(
        fread(f, select = cols, header = FALSE, sep = "\t"),
        error = function(e) stop("Failed to read BED for method ", m,
                                 " (", f, "): ", conditionMessage(e))
    )
    if (nrow(d) == 0) return(NULL)
    if (ncol(d) < 5) {
        stop("BED for method ", m, " has fewer than 5 usable columns: ", f)
    }
    d$tool <- m
    d
}

aggr_circRNA_beds <- function(sample, methods) {
    out_file <- file.path(OutDir, paste0(sample, ".aggr.txt"))
    # Remove any stale aggregate so a crashed run cannot leave an old result.
    unlink(out_file)

    bed_files <- file.path(InDir, paste0(sample, ".", methods, ".bed"))
    names(bed_files) <- methods
    available <- file.exists(bed_files)

    if (sum(available) < 2) {
        stop("Sample ", sample, ": only ", sum(available),
             " caller BED file(s) available; at least 2 are required"
             , if (any(!available)) paste0(" (missing: ",
                                           paste(methods[!available], collapse = ", "), ")") else "")
    }

    message("  Processing ", sample, "...")
    labels <- methods[available]
    specs <- paste0(labels, "=", bed_files[available])
    common_file <- file.path(OutDir, paste0(sample, ".common.txt"))
    unlink(common_file)

    rc <- system2(commonPy, args = c(shQuote(specs), "-t", "2", "-d", "0"),
                  stdout = common_file)
    if (length(rc) != 1 || is.na(rc) || rc != 0) {
        stop("common.py failed for sample ", sample, " (exit status ",
             paste(rc, collapse = ","), ")")
    }
    if (!file.exists(common_file)) {
        stop("common.py did not create expected output for sample ",
             sample, ": ", common_file)
    }

    if (file.info(common_file)$size == 0) {
        unlink(common_file)
        write_empty_aggr(sample, "No common circRNAs")
        return(invisible(NULL))
    }

    bed_common <- tryCatch(
        fread(common_file, header = FALSE, sep = "\t"),
        error = function(e) stop("Failed to parse common.py output for sample ",
                                 sample, ": ", conditionMessage(e))
    )
    unlink(common_file)

    if (nrow(bed_common) == 0) {
        write_empty_aggr(sample, "No common circRNAs")
        return(invisible(NULL))
    }
    if (ncol(bed_common) < 3) {
        stop("common.py output has fewer than 3 columns for sample ", sample)
    }
    colnames(bed_common)[1:3] <- c("chr", "start", "end")
    bed_common <- bed_common[chr %in% paste0("chr", c(1:22, "X", "Y"))]
    if (nrow(bed_common) == 0) {
        write_empty_aggr(sample, "No valid chromosomes")
        return(invisible(NULL))
    }

    bed_list <- lapply(labels, function(m) read_method_bed(m, bed_files[[m]]))
    bed_list <- Filter(Negate(is.null), bed_list)
    if (length(bed_list) == 0) {
        write_empty_aggr(sample, "No caller BED data")
        return(invisible(NULL))
    }
    bed_dt <- rbindlist(bed_list, use.names = FALSE)
    if (nrow(bed_dt) == 0) {
        write_empty_aggr(sample, "No caller BED data")
        return(invisible(NULL))
    }

    colnames(bed_dt) <- c("chr", "start", "end", "strand", "count", "tool")
    bed_dt <- bed_dt[!is.na(count)]
    if (nrow(bed_dt) == 0) {
        write_empty_aggr(sample, "No caller BED data")
        return(invisible(NULL))
    }

    bed_dt[, id := paste(chr, start, end, sep = "-")]
    bed_common[, id := paste(chr, start, end, sep = "-")]

    annot <- unique(overlaps(bed_common, gtf_data)[, .(id, gene_id, gene, ovp_len = fcase(
        i.start <= start, i.end - start + 1,
        i.end >= end, end - i.start + 1,
        i.start > start, i.end - i.start + 1))])
    annot <- annot[, list(gene = gene[which.max(ovp_len)]), by = .(id)]

    bed_dt2 <- merge(bed_dt, annot, by = "id", all.x = FALSE, all.y = TRUE)

    # Consensus support is counted by DISTINCT caller ID per locus. Duplicate
    # records from one caller never satisfy the >=2-method rule, and there is
    # no undocumented read-count filter.
    solid_ids <- bed_dt2[, .(n_methods = uniqueN(tool)), by = .(id)][n_methods >= 2]$id
    if (length(solid_ids) == 0) {
        write_empty_aggr(sample, "No high-confidence circRNAs")
        return(invisible(NULL))
    }

    bed_dt2 <- bed_dt2[id %in% solid_ids]
    per_method <- bed_dt2[, .(count = mean(as.numeric(count), na.rm = TRUE)),
                          by = .(chr, start, end, strand, gene, tool)]
    rv <- per_method[, .(tool = paste(sort(unique(tool)), collapse = ","),
                         count = mean(count, na.rm = TRUE)),
                     by = .(chr, start, end, strand, gene)]
    rv$sample <- sample
    setcolorder(rv, c("chr", "start", "end", "strand", "gene",
                      "tool", "count", "sample"))
    write_aggr(rv, sample)
}

for (sample in sample_ids) aggr_circRNA_beds(sample, methods)
message("Done. Output: ", OutDir)
