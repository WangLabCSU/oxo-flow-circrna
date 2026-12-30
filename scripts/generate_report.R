#!/usr/bin/env Rscript
# Generate HTML report for circRNA analysis
# Usage: Rscript generate_report.R <input_dir> <output_file> [sample_list]
#
# sample_list optionally names the complete sample set (comma-separated or a
# one-column TSV path, matching aggregate_dataset.R); samples with no calls
# are zero-filled in the report averages. Samples are always also discovered
# from the <sample>.aggr.txt filenames, including header-only zero-call files.
#
# Reproducibility: no wall-clock timestamp is embedded by default (set
# CIRRNA_REPORT_TIMESTAMP to include one). All text fields are HTML-escaped.

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript generate_report.R <input_dir> <output_file> [sample_list]")
}

InDir <- args[1]
OutFile <- args[2]
SampleListArg <- if (length(args) >= 3) args[3] else ""

aggr_files <- list.files(InDir, pattern = "aggr\\.txt$", full.names = TRUE)
if (length(aggr_files) == 0) stop("No aggregation files found")
file_samples <- sub("\\.aggr\\.txt$", "", basename(aggr_files))
if (any(!nzchar(file_samples))) {
    stop("Cannot derive a sample name from aggregation filename(s)")
}

parse_sample_list <- function(x) {
    x <- trimws(as.character(x))
    if (!nzchar(x)) return(character(0))
    out <- if (grepl(",", x, fixed = TRUE)) {
        trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    } else if (file.exists(x) && !dir.exists(x)) {
        trimws(as.character(fread(x, header = FALSE, sep = "\t")[[1]]))
    } else {
        x
    }
    out <- out[!is.na(out) & nzchar(out)]
    unique(out)
}
configured_samples <- parse_sample_list(SampleListArg)

# A stale report must not survive a failed rerun.
unlink(OutFile)

html_escape <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x <- gsub('"', "&quot;", x, fixed = TRUE)
    x <- gsub("'", "&#39;", x, fixed = TRUE)
    x
}

split_tools <- function(x) {
    out <- trimws(unlist(strsplit(as.character(x), ",", fixed = TRUE)))
    out[!is.na(out) & nzchar(out)]
}

required <- c("chr", "start", "end", "strand", "gene",
              "tool", "count", "sample")

# A legitimate zero-consensus sample has a header-only aggregate file
# (written by aggregate_beds.R). Treat that as empty; fail on missing or
# malformed files rather than silently rendering them as zero circRNAs.
read_aggr <- function(f, sample_id) {
    d <- tryCatch(
        fread(f, sep = "\t"),
        error = function(e) stop("Failed to read aggregation file ", f,
                                 ": ", conditionMessage(e))
    )
    if (!all(required %in% names(d))) {
        stop("Aggregation file has unexpected columns: ", f)
    }
    if (nrow(d) == 0) {
        return(data.table(tool = character(0), count = numeric(0),
                          chr = character(0), start = integer(0),
                          end = integer(0), strand = character(0),
                          gene = character(0), sample = character(0)))
    }
    if (any(is.na(d$tool) | !nzchar(trimws(as.character(d$tool))))) {
        stop("Aggregation file has records without tool support: ", f)
    }
    row_samples <- trimws(as.character(d$sample))
    if (any(is.na(row_samples) | row_samples != sample_id)) {
        stop("Aggregation file ", f, " sample column does not match filename ",
             "sample '", sample_id, "'")
    }
    counts <- suppressWarnings(as.numeric(d$count))
    if (any(is.na(counts))) {
        stop("Aggregation file has non-numeric count values: ", f)
    }
    d[, count := counts]
    d
}
data <- rbindlist(Map(read_aggr, aggr_files, file_samples),
                  use.names = TRUE, fill = TRUE)
# Every aggregate file represents a sample, including header-only zero-call
# files, and configured samples may add zero-call columns even if their file
# is absent. Count/denominators use this full sample universe.
samples <- unique(c(configured_samples, file_samples))
n_samples <- length(samples)
if (n_samples == 0) stop("No samples found in aggregation inputs")

if (nrow(data) > 0) {
    data[, id := paste(gene, strand, chr, start, end, sep = ":")]
    n_circrna <- uniqueN(data$id)
    # One row per stable locus key, matching aggregate_dataset.R. Counts are
    # averaged across ALL samples (absent loci and zero-call samples count as
    # zero), and caller support is the sorted union across samples.
    top <- data[, .(
        sum_count = sum(as.numeric(count), na.rm = FALSE),
        tool = paste(sort(unique(unlist(lapply(tool, split_tools))),
                          method = "radix"), collapse = ",")
    ), by = .(id, gene, chr, start, end, strand)]
    top[, avg := sum_count / n_samples]
    ord <- order(-top$avg, top$gene, top$chr, top$start, top$end,
                 top$strand, top$id, na.last = TRUE, method = "radix")
    top <- top[ord]
    top <- top[seq_len(min(20, nrow(top)))]
} else {
    n_circrna <- 0L
    top <- NULL
}
methods_used <- unique(unlist(lapply(data$tool, split_tools)))
methods_used <- if (length(methods_used) > 0) {
    sort(methods_used, method = "radix")
} else {
    character(0)
}
genes <- trimws(as.character(data$gene))
n_genes <- length(unique(genes[!is.na(genes) & nzchar(genes) & genes != "."]))

report_ts <- trimws(Sys.getenv("CIRRNA_REPORT_TIMESTAMP", ""))
generated_line <- if (nzchar(report_ts)) {
    paste0("<p>Report generated: ", html_escape(report_ts), "</p>\n")
} else {
    ""
}

html <- paste0('<!DOCTYPE html>
<html>
<head>
<meta charset="UTF-8">
<title>circRNA Analysis Report</title>
<style>
body { font-family: Arial, sans-serif; margin: 40px; background: #f5f5f5; }
.container { max-width: 1200px; margin: 0 auto; background: white; padding: 30px; border-radius: 10px; box-shadow: 0 2px 10px rgba(0,0,0,0.1); }
h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }
h2 { color: #34495e; margin-top: 30px; }
.stats { display: flex; flex-wrap: wrap; gap: 20px; margin: 20px 0; }
.stat-box { background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 20px; border-radius: 10px; min-width: 150px; text-align: center; }
.stat-box h3 { margin: 0; font-size: 2em; }
.stat-box p { margin: 5px 0 0; opacity: 0.9; }
table { width: 100%; border-collapse: collapse; margin: 20px 0; }
th, td { padding: 12px; text-align: left; border-bottom: 1px solid #ddd; }
th { background: #3498db; color: white; }
tr:hover { background: #f8f9fa; }
</style>
</head>
<body>
<div class="container">
<h1>circRNA Analysis Report</h1>
<div class="stats">
<div class="stat-box"><h3>', n_samples, '</h3><p>Samples</p></div>
<div class="stat-box"><h3>', n_circrna, '</h3><p>Total circRNAs</p></div>
<div class="stat-box"><h3>', n_genes, '</h3><p>Unique Genes</p></div>
<div class="stat-box"><h3>', length(methods_used), '</h3><p>Methods</p></div>
</div>
<h2>Methods</h2>
<p>Detection methods: ', html_escape(paste(methods_used, collapse = ", ")), '</p>
<h2>Top circRNAs</h2>
<table>
<tr><th>Gene</th><th>Chr</th><th>Start</th><th>End</th><th>Strand</th><th>Avg Count</th><th>Methods</th></tr>
')

if (!is.null(top) && nrow(top) > 0) {
  for (i in seq_len(nrow(top))) {
    html <- paste0(html, "<tr><td>", html_escape(top$gene[i]), "</td><td>",
                   html_escape(top$chr[i]), "</td><td>",
                   html_escape(top$start[i]), "</td><td>",
                   html_escape(top$end[i]), "</td><td>",
                   html_escape(top$strand[i]), "</td><td>",
                   sprintf("%.1f", top$avg[i]), "</td><td>",
                   html_escape(top$tool[i]), "</td></tr>")
  }
}

html <- paste0(html, "</table>
<h2>Provenance</h2>
", generated_line, "<p>Pipeline: oxo-flow-circrna v1.0.0</p>
</div>
</body>
</html>")

tmp_file <- paste0(OutFile, ".tmp.", Sys.getpid())
writeLines(html, tmp_file)
if (!file.exists(tmp_file) || file.info(tmp_file)$size == 0) {
    unlink(tmp_file)
    stop("Failed to write report: ", OutFile)
}
if (!file.rename(tmp_file, OutFile)) {
    unlink(tmp_file)
    stop("Failed to move report into place: ", OutFile)
}
message("Report saved to: ", OutFile)
