#!/usr/bin/env python3
"""
Find common circRNA loci across per-method caller BED files.

A locus is reported only when it is supported by at least ``--count-threshold``
DISTINCT methods (default: 2). Multiple records from the same method never
increase the method count for a locus.

A locus is keyed by chromosome, start, end AND strand. All four callers
(CIRIquant, CIRCexplorer2, find_circ, circRNA_finder) report the circular
RNA's strand in column 4 of the normalized caller BED files. Opposite-strand
calls at identical coordinates are therefore distinct loci and never form a
cross-strand "consensus" (which would otherwise emit rows with a single
supporting method).

Coordinates match EXACTLY by default (``-d 0``): a cluster requires the same
chromosome, strand and identical start and end coordinates.
``aggregate_beds.R`` deliberately invokes this script with ``-t 2 -d 0`` so
consensus never merges nearby loci. ``--deviation N`` (N >= 0) is an explicit
opt-in tolerance applied independently to start and end (``abs(delta) <= N``);
strand must still match exactly. The cluster's representative coordinates and
strand are those of its first-seen record. Unknown strand values normalize to
``"."`` and only match other ``"."`` calls.

Usage:
    python common.py -t 2 -d 0 \
        CIRI=results/SAMPLE.ciri.bed \
        circexplorer2=results/SAMPLE.circexplorer2.bed

Each positional input has the form METHOD=PATH (preferred) or PATH (the
method ID defaults to the file basename; an existing bare path wins over
METHOD=PATH parsing). "-" reads stdin under the method name "stdin".
Legacy merged-file/stdin invocations carry one method and yield no loci at
the default -t 2; pass per-caller METHOD=PATH inputs for consensus, or use
"-t 1" if unlabeled input is intended.

Output is headerless tab-separated: chromosome, start, end, strand.
"""

import argparse
import os
import sys

STRANDS = ("+", "-", ".")


def normalize_strand(value):
    """Return '+', '-' or '.'; unknown/missing strand values become '.'."""
    strand = (value or "").strip()
    return strand if strand in STRANDS else "."


def parse_bed_entry(line):
    """Parse a normalized caller BED row into (chr, start, end, strand).

    Caller BED files in this workflow carry the circular RNA strand in column
    4. Rows with fewer than 4 columns (or a non-strand column 4) get the
    unknown strand ``"."``.
    """
    parts = line.strip().split('\t')
    if len(parts) < 3:
        return None
    chromosome = parts[0]
    try:
        start = int(parts[1])
        end = int(parts[2])
    except ValueError:
        return None
    strand = normalize_strand(parts[3]) if len(parts) >= 4 else "."
    return (chromosome, start, end, strand)


def _unpack_entry(entry):
    """Return (chr, start, end, strand, method) from a supported entry shape.

    Supported shapes:
      3-tuple: (chr, start, end)                 -> strand ".", method "default"
      4-tuple: (chr, start, end, method)         -> strand "." (legacy API)
      5-tuple: (chr, start, end, strand, method) -> strand normalized
    """
    if len(entry) == 3:
        chromosome, start, end = entry
        return (chromosome, start, end, ".", "default")
    if len(entry) == 4:
        chromosome, start, end, method = entry
        return (chromosome, start, end, ".", method)
    if len(entry) == 5:
        chromosome, start, end, strand, method = entry
        return (chromosome, start, end, normalize_strand(strand), method)
    raise ValueError(
        "bed entry must be a 3-, 4- or 5-tuple, got %d items" % len(entry)
    )


def find_common_entries(bed_entries, deviation=0, count_threshold=2):
    """
    Find circRNA loci supported by at least count_threshold DISTINCT methods.

    Args:
        bed_entries: iterable of (chr, start, end, strand, method) tuples.
            A 4-tuple is accepted for backwards compatibility as
            (chr, start, end, method) with strand "."; a 3-tuple is treated
            as method "default" with strand "." and can never supply more
            than one method. Strand is part of the locus key and must match
            exactly even when deviation > 0.
        deviation: Allowed position deviation in bp, applied independently to
            start and end (abs(delta) <= deviation). Must be >= 0; 0 requires
            exact coordinates.
        count_threshold: Minimum number of distinct methods

    Returns:
        List of representative (chr, start, end, strand) tuples, in first-seen
        order.
    """
    if deviation < 0:
        raise ValueError("deviation must be >= 0")
    clusters = []  # dicts: rep=(chr, start, end, strand), methods=set(method IDs)
    for entry in bed_entries:
        if entry is None:
            continue
        chromosome, start, end, strand, method = _unpack_entry(entry)

        matched = False
        for cluster in clusters:
            rep = cluster['rep']
            if chromosome == rep[0] and strand == rep[3] and \
                    abs(start - rep[1]) <= deviation and \
                    abs(end - rep[2]) <= deviation:
                cluster['methods'].add(method)
                matched = True
                break
        if not matched:
            clusters.append({
                'rep': (chromosome, start, end, strand),
                'methods': {method},
            })

    return [cluster['rep'] for cluster in clusters
            if len(cluster['methods']) >= count_threshold]


def parse_input_spec(spec):
    """Return (method, path) for a METHOD=PATH or bare PATH input spec.

    An existing file path wins over METHOD=PATH parsing, so bare paths that
    contain '=' (for example /tmp/a=b.bed) remain usable. Method IDs should
    not contain path separators. Legacy stdin/merged-file input is accepted
    under a single method ("stdin" or the basename) and therefore cannot
    reach the default -t 2 consensus threshold on its own.
    """
    if spec == '-':
        return 'stdin', '-'
    if os.path.isfile(spec):
        return os.path.basename(spec), spec
    if '=' in spec:
        method, path = spec.split('=', 1)
        if method and path and '/' not in method and '\\' not in method:
            return method, path
        # Treat a path-like left side as a bare path containing '='.
        return os.path.basename(spec), spec
    return os.path.basename(spec), spec


def main():
    parser = argparse.ArgumentParser(
        description='Find common circRNA entries across caller BED files.'
    )
    parser.add_argument(
        'inputs', nargs='*',
        help='Input BED specs: METHOD=PATH (preferred), a bare PATH '
             '(method = basename), or "-" for stdin (method = stdin).'
    )
    parser.add_argument('-d', '--deviation', type=int, default=0,
                        help='Position deviation tolerance in bp (default: 0)')
    parser.add_argument('-t', '--count-threshold', type=int, default=2,
                        help='Minimum number of DISTINCT methods detecting '
                             'a circRNA (default: 2)')
    args = parser.parse_args()
    if args.deviation < 0:
        parser.error("--deviation must be >= 0")

    inputs = args.inputs if args.inputs else ['-']
    bed_entries = []

    for spec in inputs:
        try:
            method, path = parse_input_spec(spec)
        except ValueError as exc:
            parser.error(str(exc))
        if path == '-':
            handle = sys.stdin
            close = False
        else:
            if not os.path.isfile(path):
                parser.error("input BED not found: %s" % path)
            handle = open(path, 'r')
            close = True
        try:
            for line in handle:
                entry = parse_bed_entry(line)
                if entry:
                    bed_entries.append(
                        (entry[0], entry[1], entry[2], entry[3], method)
                    )
        finally:
            if close:
                handle.close()

    common_entries = find_common_entries(
        bed_entries,
        args.deviation,
        args.count_threshold
    )

    for entry in common_entries:
        print('\t'.join(map(str, entry)))


if __name__ == '__main__':
    main()
