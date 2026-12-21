# Shared helpers for scripts/aggregate_beds.R (sourced at runtime).
# Kept in a separate file so both helpers can be executed directly by the
# offline tests (unit + mutation tests) without running aggregate_beds.R's
# main loop.

normalize_strand <- function(x) {
    x <- trimws(as.character(x))
    x[is.na(x) | !(x %in% c("+", "-", "."))] <- "."
    x
}

# Fail-closed invariant: every emitted consensus row must be supported by at
# least two DISTINCT methods on its own strand.
assert_consensus_support <- function(rv) {
    if (is.null(rv) || nrow(rv) == 0L) {
        return(invisible(TRUE))
    }
    if (!("tool" %in% names(rv))) {
        stop("Internal error: consensus rows have no tool column")
    }
    n_tools <- vapply(
        strsplit(as.character(rv$tool), ",", fixed = TRUE),
        function(parts) {
            parts <- if (is.na(parts[1L]) && length(parts) == 1L) {
                character(0)
            } else {
                parts[!is.na(parts)]
            }
            parts <- unique(trimws(parts[nzchar(trimws(parts))]))
            length(parts)
        },
        integer(1)
    )
    if (any(n_tools < 2L)) {
        bad <- rv[which(n_tools < 2L), ]
        key <- if (all(c("chr", "start", "end", "strand") %in% names(bad))) {
            paste(bad$chr, bad$start, bad$end, bad$strand, sep = ":")
        } else {
            as.character(which(n_tools < 2L))
        }
        stop("Internal error: consensus row emitted with fewer than 2 ",
             "distinct methods: ", paste(key, collapse = ", "))
    }
    invisible(TRUE)
}
