#!/usr/bin/env Rscript
# Aggregate circRNA detection results from multiple methods
# Usage: Rscript aggregate_beds.R <input_dir> <output_dir> [gtf_file] [common_py] [sample] [chrom_filter]
# If sample is provided, only process that sample; otherwise process all samples
#
# Ensemble rule (documented in README): a locus is keyed by chromosome,
# start, end AND strand and is reported when it is supported by at least two
# DISTINCT caller methods (CIRI, CIRCexplorer2, find_circ, circRNA_finder) on
# that same strand. Multiple records from the same caller count once, and no
# per-caller read-count threshold is applied: two methods with count 1 each
# are a valid consensus. Opposite-strand calls at identical coordinates are
# distinct loci and never form a consensus together. Loci without a GTF gene
# overlap are retained and annotated with gene "." (not dropped).
#
# chrom_filter (optional; empty/unset by default) is a comma-separated
# chromosome allowlist. When unset, all contigs present in the caller BEDs
# (including chrM, alt and scaffold contigs) are retained. It may also be
# supplied via the CIRRNA_CHROMS environment variable; the CLI argument wins.

library(data.table)

# Shared helpers (normalize_strand, assert_consensus_support) live in a
# separate file so the offline tests can execute them directly.
script_dir <- local({
    ca <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", ca, value = TRUE)
    if (length(file_arg) > 0L) {
        dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]),
                              mustWork = FALSE))
    } else {
        "scripts"
    }
})
helpers_file <- file.path(script_dir, "aggregate_helpers.R")
if (!file.exists(helpers_file)) {
    stop("aggregate_helpers.R not found next to aggregate_beds.R: ",
         helpers_file)
}
source(helpers_file)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript aggregate_beds.R <input_dir> <output_dir> [gtf_file] [common_py] [sample]")
}

InDir <- args[1]
OutDir <- args[2]
GTF <- if (length(args) >= 3 && args[3] != "") args[3] else NULL
commonPy <- if (length(args) >= 4 && args[4] != "") args[4] else file.path(dirname(OutDir), "scripts", "common.py")
target_sample <- if (length(args) >= 5 && args[5] != "") args[5] else NULL

chrom_filter <- NULL
chrom_filter_arg <- if (length(args) >= 6) trimws(args[6]) else ""
chrom_filter_env <- trimws(Sys.getenv("CIRRNA_CHROMS", ""))
if (nzchar(chrom_filter_arg)) {
    chrom_filter <- trimws(strsplit(chrom_filter_arg, ",", fixed = TRUE)[[1]])
} else if (nzchar(chrom_filter_env)) {
    chrom_filter <- trimws(strsplit(chrom_filter_env, ",", fixed = TRUE)[[1]])
}
if (!is.null(chrom_filter)) {
    chrom_filter <- chrom_filter[nzchar(chrom_filter)]
    if (length(chrom_filter) == 0) chrom_filter <- NULL
}

stopifnot(dir.exists(InDir))
if (!dir.exists(OutDir)) dir.create(OutDir, recursive = TRUE)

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

# Remove stale per-sample aggregates before any validation/processing so a
# failed rerun cannot leave an old result behind.
for (sample in sample_ids) {
    unlink(file.path(OutDir, paste0(sample, ".aggr.txt")))
}

if (is.null(GTF) || !file.exists(GTF)) stop("GTF file required")
if (!file.exists(commonPy)) stop(paste("common.py not found:", commonPy))

message("Reading GTF annotation...")
gtf_raw <- fread(GTF, header = FALSE, sep = "\t", na.strings = c(".", "NA"))
if (nrow(gtf_raw) > 0 && ncol(gtf_raw) < 9) {
    # data.table::fread skips leading '#' comment lines only when data follows;
    # a comment-only GTF surfaces as a one-column table of comment lines.
    if (all(startsWith(as.character(gtf_raw[[1L]]), "#"))) {
        gtf_raw <- gtf_raw[0]
    } else {
        stop("GTF file has fewer than 9 columns: ", GTF)
    }
}
if (nrow(gtf_raw) == 0) {
    gtf_data <- data.table(chr = character(0), start = integer(0),
                           end = integer(0), gene_id = character(0),
                           gene = character(0))
} else {
    gtf_data <- gtf_raw[V3 == "gene"]
    if (nrow(gtf_data) > 0) {
        attrs <- strsplit(as.character(gtf_data$V9), ";", fixed = TRUE)
        get_attr <- function(parts, key) {
            parts <- trimws(parts)
            parts <- parts[!is.na(parts)]
            hit <- parts[startsWith(parts, paste0(key, " ")) |
                         startsWith(parts, paste0(key, "="))]
            if (length(hit) == 0) return(NA_character_)
            trimws(gsub('"', "", sub(paste0("^", key, "[ =]+"), "", hit[1L])))
        }
        gtf_data[, gene_id := vapply(attrs, get_attr, character(1), key = "gene_id")]
        gtf_data[, gene := vapply(attrs, get_attr, character(1), key = "gene_name")]
        gtf_data <- unique(gtf_data[, list(chr = V1, start = V4, end = V5,
            gene_id = substr(gene_id, 1, 15), gene = gene)])
    } else {
        gtf_data <- data.table(chr = character(0), start = integer(0),
                               end = integer(0), gene_id = character(0),
                               gene = character(0))
    }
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
    tmp_file <- paste0(out_file, ".tmp.", Sys.getpid())
    on.exit(unlink(tmp_file), add = TRUE)
    fwrite(dt, file = tmp_file, sep = "\t")
    if (!file.exists(tmp_file) || file.info(tmp_file)$size == 0) {
        stop("Failed to write aggregate output: ", out_file)
    }
    if (!file.rename(tmp_file, out_file)) {
        stop("Failed to move aggregate output into place: ", out_file)
    }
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
    # Validate/read every available caller BED up front so a malformed BED
    # fails closed even when the consensus set is empty (e.g. opposite-strand
    # calls or a short BED missing its strand/count columns).
    bed_list <- lapply(labels, function(m) read_method_bed(m, bed_files[[m]]))
    bed_list <- Filter(Negate(is.null), bed_list)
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
    if (ncol(bed_common) < 4) {
        stop("common.py output has fewer than 4 columns for sample ", sample)
    }
    colnames(bed_common)[1:4] <- c("chr", "start", "end", "strand")
    bed_common[, strand := normalize_strand(strand)]
    if (!is.null(chrom_filter)) {
        bed_common <- bed_common[chr %in% chrom_filter]
        if (nrow(bed_common) == 0) {
            write_empty_aggr(sample, "No chromosomes matched the configured chrom_filter")
            return(invisible(NULL))
        }
    }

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
    bed_dt[, strand := normalize_strand(strand)]
    bed_dt <- bed_dt[!is.na(count)]
    if (!is.null(chrom_filter)) {
        bed_dt <- bed_dt[chr %in% chrom_filter]
    }
    if (nrow(bed_dt) == 0) {
        write_empty_aggr(sample, "No caller BED data")
        return(invisible(NULL))
    }

    # Locus identity includes strand: opposite-strand calls at identical
    # coordinates are different loci and must never be merged into a
    # cross-strand "consensus".
    bed_dt[, id := paste(chr, start, end, strand, sep = ":")]
    bed_common[, id := paste(chr, start, end, strand, sep = ":")]

    # Annotate each consensus locus with the GTF gene sharing the largest
    # base-pair intersection. Coordinate systems differ: BED columns 2-3 are
    # 0-based half-open [start, end), i.e. 1-based bases start+1 .. end, while
    # GTF columns 4-5 are 1-based inclusive. Convert BED to 1-based inclusive
    # before foverlaps so both intervals use the same coordinate system and
    # the clamped intersection length is exact at boundaries (a BED starting
    # at 200 does not overlap a GTF gene ending at 200).
    annot <- data.table(id = character(0), gene = character(0))
    if (nrow(gtf_data) > 0) {
        bed_1based <- copy(bed_common)
        bed_1based[, start := start + 1L]
        ov <- overlaps(bed_1based, gtf_data)
        if (nrow(ov) > 0) {
            ov[, ovp_len := pmin(end, i.end) - pmax(start, i.start) + 1L]
            ov <- ov[ovp_len > 0L]
            annot <- unique(ov[, .(id, gene, ovp_len)])
            annot[is.na(gene) | !nzchar(gene), gene := "."]
            setorder(annot, id, -ovp_len, gene)
            annot <- annot[, .(gene = gene[1L]), by = .(id)]
        }
    }

    # Left join: every caller record (and therefore every consensus locus,
    # including intergenic loci and contigs absent from the GTF) survives.
    # Missing annotation is recorded truthfully as gene ".".
    bed_dt2 <- merge(bed_dt, annot, by = "id", all.x = TRUE, all.y = FALSE,
                     sort = FALSE)
    bed_dt2[is.na(gene) | !nzchar(gene), gene := "."]

    # Consensus support is counted by DISTINCT caller ID per locus. Duplicate
    # records from one caller never satisfy the >=2-method rule, and there is
    # no undocumented read-count filter.
    solid_ids <- bed_dt2[, .(n_methods = uniqueN(tool)), by = .(id)][n_methods >= 2]$id
    if (length(solid_ids) == 0) {
        write_empty_aggr(sample, "No high-confidence circRNAs")
        return(invisible(NULL))
    }

    bed_dt2 <- bed_dt2[id %in% solid_ids]
    # Consensus count metric (documented in README): average duplicate records
    # within a caller first, then average the per-method means across callers,
    # weighting each distinct method equally.
    per_method <- bed_dt2[, .(count = mean(as.numeric(count), na.rm = TRUE)),
                          by = .(chr, start, end, strand, gene, tool)]
    rv <- per_method[, .(tool = paste(sort(unique(tool), method = "radix"),
                                       collapse = ","),
                         count = mean(count, na.rm = TRUE)),
                     by = .(chr, start, end, strand, gene)]
    # Fail-closed invariant: every emitted consensus row must be supported by
    # at least two DISTINCT methods on its own strand.
    assert_consensus_support(rv)
    rv$sample <- sample
    setorder(rv, chr, start, end, strand, gene)
    setcolorder(rv, c("chr", "start", "end", "strand", "gene",
                      "tool", "count", "sample"))
    write_aggr(rv, sample)
}

for (sample in sample_ids) aggr_circRNA_beds(sample, methods)
message("Done. Output: ", OutDir)
