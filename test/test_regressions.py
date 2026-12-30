#!/usr/bin/env python3
"""Regression tests for live-audit A findings in oxo-flow-circrna.

All tests execute the real R/Python scripts on deterministic synthetic
fixtures. The few static guards at the bottom are labelled as such.
"""
import gzip
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_scientific import (  # noqa: E402
    REPO, COMMON_PY, AGG_BEDS_R, AGG_DATASET_R, REPORT_R, GTF,
    AGGR_HEADER, run_cmd, rscript, write_file, write_bed, chmod_x,
    make_aggregate_input, aggr_data_lines, extract_shells,
)


def run_aggregate2(indir, outdir, sample, chrom_filter=None, env=None):
    cmd = [rscript(), AGG_BEDS_R, indir, outdir, GTF, COMMON_PY, sample]
    if chrom_filter is not None:
        cmd.append(chrom_filter)
    return run_cmd(cmd, env=env)


def read_rows(outdir, sample):
    lines, data = aggr_data_lines(outdir, sample)
    header = lines[0].split("\t")
    return header, [dict(zip(header, ln.split("\t"))) for ln in data]


def by_locus(rows):
    return {(r["chr"], r["start"], r["end"]): r for r in rows}


def env_with(key, value):
    env = os.environ.copy()
    env[key] = value
    return env


def test_aggregate_intergenic_and_contigs_retained():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": [
                "chr1\t520\t719\t+\t1",
                "chr1\t10\t90\t+\t1",
                "chrM\t10\t90\t+\t2",
                "chr1_random\t10\t90\t+\t5",
                "chr2\t10\t90\t+\t1",  # single caller: must stay out
            ],
            "find_circ": [
                "chr1\t520\t719\t+\t3",
                "chr1\t10\t90\t+\t10",
                "chrM\t10\t90\t+\t4",
                "chr1_random\t10\t90\t+\t7",
            ],
            "CIRI": ["chr1\t520\t719\t+\t1\t0\t5"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S1")
        assert rc == 0, out + err
        header, rows = read_rows(outdir, "S1")
        assert header == AGGR_HEADER, header
        assert len(rows) == 4, rows
        loci = by_locus(rows)
        annotated = loci[("chr1", "520", "719")]
        assert annotated["gene"] == "G1", annotated
        assert annotated["tool"].split(",") == [
            "CIRI", "circexplorer2", "find_circ"], annotated
        assert abs(float(annotated["count"]) - 3.0) < 1e-9, annotated
        for key, expected in [
            (("chr1_random", "10", "90"), 6.0),
            (("chr1", "10", "90"), 5.5),
            (("chrM", "10", "90"), 3.0),
        ]:
            row = loci[key]
            assert row["gene"] == ".", (key, row)
            assert row["tool"].split(",") == ["circexplorer2", "find_circ"], row
            assert abs(float(row["count"]) - expected) < 1e-9, (key, row)
        assert ("chr2", "10", "90") not in loci, loci


def test_aggregate_empty_gtf_retains_consensus():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        gtf = os.path.join(td, "empty.gtf")
        write_file(gtf, "## comment-only GTF\n")
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t10\t90\t+\t5"],
            "find_circ": ["chr1\t10\t90\t+\t7"],
        })
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, gtf, COMMON_PY, "S1"
        ])
        assert rc == 0, out + err
        _header, rows = read_rows(outdir, "S1")
        assert len(rows) == 1 and rows[0]["gene"] == ".", rows
        assert abs(float(rows[0]["count"]) - 6.0) < 1e-9, rows

        # GTF with non-gene records only (no V3=="gene" rows) behaves the same.
        exon_gtf = os.path.join(td, "exons_only.gtf")
        write_file(
            exon_gtf,
            'chr1\tt\texon\t100\t850\t.\t+\t.\t'
            'gene_id "G1"; gene_name "G1"; transcript_id "T1";\n'
        )
        outdir2 = os.path.join(td, "out2")
        os.makedirs(outdir2)
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir2, exon_gtf, COMMON_PY, "S1"
        ])
        assert rc == 0, out + err
        _header, rows = read_rows(outdir2, "S1")
        assert len(rows) == 1 and rows[0]["gene"] == ".", rows


def test_aggregate_chrom_filter_cli_env_and_empty():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        os.makedirs(indir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": [
                "chr1\t520\t719\t+\t1",
                "chrM\t10\t90\t+\t2",
                "chr1_random\t10\t90\t+\t5",
            ],
            "find_circ": [
                "chr1\t520\t719\t+\t1",
                "chrM\t10\t90\t+\t4",
                "chr1_random\t10\t90\t+\t7",
            ],
        })
        out1 = os.path.join(td, "out_cli")
        rc, out, err = run_aggregate2(indir, out1, "S1", " chr1 , chrM ")
        assert rc == 0, out + err
        _h, rows = read_rows(out1, "S1")
        assert sorted((r["chr"] for r in rows)) == ["chr1", "chrM"], rows

        out2 = os.path.join(td, "out_env")
        rc, out, err = run_aggregate2(
            indir, out2, "S1", env=env_with("CIRRNA_CHROMS", "chr1")
        )
        assert rc == 0, out + err
        _h, rows = read_rows(out2, "S1")
        assert [r["chr"] for r in rows] == ["chr1"], rows

        out3 = os.path.join(td, "out_cli_wins")
        rc, out, err = run_aggregate2(
            indir, out3, "S1", "chrM",
            env=env_with("CIRRNA_CHROMS", "chr1")
        )
        assert rc == 0, out + err
        _h, rows = read_rows(out3, "S1")
        assert [r["chr"] for r in rows] == ["chrM"], rows

        out4 = os.path.join(td, "out_none")
        rc, out, err = run_aggregate2(indir, out4, "S1", "chrUn")
        assert rc == 0, out + err
        lines, data = aggr_data_lines(out4, "S1")
        assert lines[0].split("\t") == AGGR_HEADER and data == [], lines

        out5 = os.path.join(td, "out_blank")
        rc, out, err = run_aggregate2(indir, out5, "S1", " , ")
        assert rc == 0, out + err
        _h, rows = read_rows(out5, "S1")
        assert len(rows) == 3, rows


def test_aggregate_overlap_clamped_selects_correct_gene():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        gtf = os.path.join(td, "genes.gtf")
        genes = [
            ("GA", 150, 500),
            ("GB", 200, 2000),
            ("GC", 2010, 2020),
            ("GD", 2050, 2600),
            ("GE", 2900, 3300),
            ("GF", 4100, 4300),
            ("GG", 4900, 5050),
            ("GH", 5080, 5300),
        ]
        with open(gtf, "w") as handle:
            for name, start, end in genes:
                handle.write(
                    'chr1\tt\tgene\t%d\t%d\t.\t+\t.\t'
                    'gene_id "%s"; gene_name "%s";\n' % (start, end, name, name)
                )
        loci = [
            ("chr1\t100\t1000\t+\t1", "GB"),    # old formula picked GA (851)
            ("chr1\t2000\t2400\t+\t1", "GD"),   # old picked GC (391 vs 351)
            ("chr1\t3000\t3100\t+\t1", "GE"),   # circ contained in gene
            ("chr1\t4000\t4100\t+\t1", "GF"),   # 1 bp inclusive boundary
            ("chr1\t5000\t5100\t+\t1", "GG"),   # partial left overlap
        ]
        rows_by_method = {"circexplorer2": [], "find_circ": []}
        for row, _gene in loci:
            rows_by_method["circexplorer2"].append(row)
            parts = row.split("\t")
            parts[4] = "2"
            rows_by_method["find_circ"].append("\t".join(parts))
        make_aggregate_input(indir, "S1", rows_by_method)
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, gtf, COMMON_PY, "S1"
        ])
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S1")
        got = {(r["start"], r["end"]): r["gene"] for r in rows}
        for row, expected_gene in loci:
            parts = row.split("\t")
            assert got[(parts[1], parts[2])] == expected_gene, (row, got)


def test_aggregate_overlap_bed_gtf_coordinate_systems_and_boundaries():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        gtf = os.path.join(td, "genes.gtf")
        genes = [
            # BED chr1 150 160 is 1-based bases 151..160:
            # A_WRONG 150..157 overlaps 151..157 = 7 bp; Z_RIGHT 151..158
            # overlaps 151..158 = 8 bp and must win (raw closed-interval math
            # tied at 8 and picked A_WRONG alphabetically).
            ("chr1", "A_WRONG", 150, 157),
            ("chr1", "Z_RIGHT", 151, 158),
            # Equal true overlap for BED chr1 399 410 (bases 400..410):
            # deterministic tie-breaking picks the lexicographically first.
            ("chr1", "TIE_A", 400, 410),
            ("chr1", "TIE_B", 400, 410),
            # BED chr2 200 220 is 1-based bases 201..220; a gene ending at
            # 200 has no true overlap (raw closed-interval math reported 1 bp).
            ("chr2", "G_ENDS_200", 100, 200),
            # BED chr1 700 720 is bases 701..720: left gene ends at 700 (no
            # overlap), G_START_701 overlaps 5 bp, G_END_720 overlaps 6 bp,
            # G_AFTER_721 starts after the BED end (no overlap).
            ("chr1", "G_TOUCH_END_700", 600, 700),
            ("chr1", "G_START_701", 701, 705),
            ("chr1", "G_END_720", 715, 720),
            ("chr1", "G_AFTER_721", 721, 800),
        ]
        with open(gtf, "w") as handle:
            for chrom, name, start, end in genes:
                handle.write(
                    '%s\tt\tgene\t%d\t%d\t.\t+\t.\t'
                    'gene_id "%s"; gene_name "%s";\n'
                    % (chrom, start, end, name, name)
                )
        loci = [
            ("chr1\t150\t160\t+\t1", "Z_RIGHT"),
            ("chr1\t399\t410\t+\t1", "TIE_A"),
            ("chr2\t200\t220\t+\t1", "."),
            ("chr1\t700\t720\t+\t1", "G_END_720"),
        ]
        rows_by_method = {"circexplorer2": [], "find_circ": []}
        for row, _gene in loci:
            rows_by_method["circexplorer2"].append(row)
            parts = row.split("\t")
            parts[4] = "2"
            rows_by_method["find_circ"].append("\t".join(parts))
        make_aggregate_input(indir, "S1", rows_by_method)
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, gtf, COMMON_PY, "S1"
        ])
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S1")
        got = {(r["chr"], r["start"], r["end"]): r["gene"] for r in rows}
        for row, expected_gene in loci:
            parts = row.split("\t")
            assert got[(parts[0], parts[1], parts[2])] == expected_gene, (
                row, got)


def test_aggregate_consensus_requires_exact_coordinates():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        for idx, (start, end) in enumerate([("101", "200"), ("100", "201")]):
            outdir = os.path.join(td, "out_shifted_%d" % idx)
            make_aggregate_input(indir, "S1", {
                "circexplorer2": ["chr1\t100\t200\t+\t3"],
                "find_circ": ["chr1\t%s\t%s\t+\t4" % (start, end)],
            })
            rc, out, err = run_aggregate2(indir, outdir, "S1")
            assert rc == 0, out + err
            lines, data = aggr_data_lines(outdir, "S1")
            assert lines[0].split("\t") == AGGR_HEADER and data == [], (
                start, end, lines)
        outdir = os.path.join(td, "out_exact")
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t100\t200\t+\t3"],
            "find_circ": ["chr1\t100\t200\t+\t4"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S1")
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S1")
        assert len(rows) == 1, rows
        assert (rows[0]["start"], rows[0]["end"]) == ("100", "200"), rows


def test_aggregate_count_semantics_mean_of_per_method_means():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": [
                "chr1\t520\t719\t+\t2",
                "chr1\t520\t719\t+\t4",
                "chr1\t600\t800\t+\t1",
            ],
            "CIRI": ["chr1\t520\t719\t+\t1\t0\t10"],
            "find_circ": [
                "chr1\t520\t719\t+\t6",
                "chr1\t520\t719\t+\t8",
            ],
            "circRNA_finder": ["chr1\t600\t800\t+\t10"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S1")
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S1")
        loci = by_locus(rows)
        first = loci[("chr1", "520", "719")]
        expected = (3.0 + 10.0 + 7.0) / 3.0
        assert abs(float(first["count"]) - expected) < 1e-9, first
        second = loci[("chr1", "600", "800")]
        assert abs(float(second["count"]) - 5.5) < 1e-9, second


def test_aggregate_autodiscover_and_missing_inputs():
    with tempfile.TemporaryDirectory() as td:
        results = os.path.join(td, "results")
        os.makedirs(results)
        os.makedirs(os.path.join(td, "scripts"))
        shutil.copy(COMMON_PY, os.path.join(td, "scripts", "common.py"))
        make_aggregate_input(results, "S1", {
            "circexplorer2": ["chr1\t520\t719\t+\t1"],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        make_aggregate_input(results, "S2", {
            "circexplorer2": ["chr1\t10\t90\t+\t1"],
            "find_circ": ["chr1\t10\t90\t+\t3"],
        })
        # No sample argument, no explicit common.py argument: auto-discover
        # both samples and resolve dirname(outdir)/scripts/common.py.
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, results, results, GTF
        ])
        assert rc == 0, out + err
        _h, rows1 = read_rows(results, "S1")
        _h, rows2 = read_rows(results, "S2")
        assert len(rows1) == 1 and rows1[0]["gene"] == "G1", rows1
        assert len(rows2) == 1 and rows2[0]["gene"] == ".", rows2

        bad_out = os.path.join(td, "bad_out")
        os.makedirs(bad_out)
        stale = os.path.join(bad_out, "S1.aggr.txt")
        write_file(stale, "stale\n")
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, results, bad_out,
            os.path.join(td, "missing.gtf"), COMMON_PY, "S1"
        ])
        assert rc != 0 and "GTF file required" in err, out + err
        assert not os.path.exists(stale)

        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, results, bad_out, GTF,
            os.path.join(td, "missing_common.py"), "S1"
        ])
        assert rc != 0 and "common.py not found" in err, out + err

        one = os.path.join(td, "one")
        os.makedirs(one)
        write_bed(os.path.join(one, "S1.circexplorer2.bed"),
                  ["chr1\t520\t719\t+\t1"])
        write_file(stale, "stale again\n")
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, one, bad_out, GTF, COMMON_PY, "S1"
        ])
        assert rc != 0 and "at least 2 are required" in err, out + err
        assert not os.path.exists(stale)


def test_dataset_tool_union_zero_fill_and_stale_rerun():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        outdir = os.path.join(td, "out")
        os.makedirs(indir)
        os.makedirs(outdir)
        write_file(
            os.path.join(indir, "S1.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n" +
            "chr1\t100\t200\t+\tG1\tcircexplorer2,find_circ\t2\tS1\n" +
            "chr2\t300\t400\t+\t.\tcircRNA_finder,find_circ\t1\tS1\n"
        )
        write_file(
            os.path.join(indir, "S2.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n" +
            "chr1\t100\t200\t+\tG1\tCIRI,circexplorer2,find_circ\t4\tS2\n"
        )
        write_file(os.path.join(indir, "S3.aggr.txt"),
                   "\t".join(AGGR_HEADER) + "\n")
        rc, out, err = run_cmd([
            rscript(), AGG_DATASET_R, indir, outdir, "S1,S2,S3,S9"
        ])
        assert rc == 0, out + err
        out_path = os.path.join(outdir, "results_circRNA.tsv.gz")
        with gzip.open(out_path, "rt") as handle:
            lines = [ln for ln in handle.read().splitlines() if ln.strip()]
        header = lines[0].split("\t")
        assert header == [
            "id", "gene", "strand", "chrom", "startUpBSE", "endDownBSE",
            "tool", "S1", "S2", "S3", "S9"], header
        rows = {ln.split("\t")[0]: dict(zip(header, ln.split("\t")))
                for ln in lines[1:]}
        assert len(rows) == 2, rows
        a = rows["G1:+:chr1:100:200"]
        assert a["tool"] == "CIRI,circexplorer2,find_circ", a
        assert (float(a["S1"]), float(a["S2"]), float(a["S3"]),
                float(a["S9"])) == (2.0, 4.0, 0.0, 0.0), a
        b = rows[".:+:chr2:300:400"]
        assert b["tool"] == "circRNA_finder,find_circ", b
        assert (float(b["S1"]), float(b["S2"])) == (1.0, 0.0), b

        # Single-sample list (no comma) keeps all files, zero-fills others.
        out_single = os.path.join(td, "out_single")
        os.makedirs(out_single)
        rc, out, err = run_cmd([
            rscript(), AGG_DATASET_R, indir, out_single, "S1"
        ])
        assert rc == 0, out + err
        with gzip.open(
            os.path.join(out_single, "results_circRNA.tsv.gz"), "rt"
        ) as handle:
            single_header = handle.read().splitlines()[0].split("\t")
        assert single_header[-2:] == ["S1", "S2"], single_header

        # Rerun with all-zero aggregates must replace stale matrix rows.
        for sample in ["S1", "S2"]:
            write_file(os.path.join(indir, sample + ".aggr.txt"),
                       "\t".join(AGGR_HEADER) + "\n")
        rc, out, err = run_cmd([
            rscript(), AGG_DATASET_R, indir, outdir, "S1,S2,S3,S9"
        ])
        assert rc == 0, out + err
        with gzip.open(out_path, "rt") as handle:
            lines = [ln for ln in handle.read().splitlines() if ln.strip()]
        assert len(lines) == 1, lines
        assert "four_methods" not in lines[0]

        # Malformed input fails closed and removes a pre-existing stale output.
        bad_in = os.path.join(td, "bad_in")
        os.makedirs(bad_in)
        write_file(os.path.join(bad_in, "S1.aggr.txt"),
                   "chr\tstart\tend\tstrand\tgene\tcount\tsample\n")
        bad_out_path = os.path.join(outdir, "bad_in_circRNA.tsv.gz")
        with open(bad_out_path, "wb") as handle:
            handle.write(b"stale\n")
        rc, out, err = run_cmd([
            rscript(), AGG_DATASET_R, bad_in, outdir, "S1"
        ])
        assert rc != 0 and "unexpected columns" in err, out + err
        assert not os.path.exists(bad_out_path)


def test_report_escaping_deterministic_key_and_top20():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        os.makedirs(indir)
        write_file(
            os.path.join(indir, "S1.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n" +
            "chr1\t100\t200\t+\tG1\tcircexplorer2,find_circ\t1\tS1\n" +
            "chr1\t500\t600\t+\tG1\tcircexplorer2,find_circ\t4\tS1\n" +
            "chrM\t10\t90\t+\t.\tcircexplorer2,find_circ\t2\tS1\n" +
            "chrX\t1\t2\t+\t<script>alert(\"x\")&'\ta&b,c<d\t5\tS1\n"
        )
        write_file(
            os.path.join(indir, "S2.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n" +
            "chr1\t100\t200\t+\tG1\tCIRI,find_circ\t3\tS2\n"
        )
        # Header-only zero-consensus sample must still count as a sample and
        # enter the per-locus average denominator as zero.
        write_file(
            os.path.join(indir, "S3.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n"
        )
        out1 = os.path.join(td, "r1.html")
        out2 = os.path.join(td, "r2.html")
        rc, out, err = run_cmd([rscript(), REPORT_R, indir, out1])
        assert rc == 0, out + err
        time.sleep(1.1)
        rc, out, err = run_cmd([rscript(), REPORT_R, indir, out2])
        assert rc == 0, out + err
        with open(out1) as handle:
            html1 = handle.read()
        with open(out2) as handle:
            html2 = handle.read()
        assert html1 == html2, "report must be byte-reproducible"
        assert "Report generated" not in html1
        assert "<script>alert" not in html1
        assert "&lt;script&gt;alert(&quot;x&quot;)&amp;&#39;" in html1
        assert "a&amp;b" in html1 and "c&lt;d" in html1
        assert html1.count("<td>chr1</td><td>100</td><td>200</td>") == 1
        # (1 + 3 + 0 zero-call sample) / 3 samples = 1.3.
        assert "<td>1.3</td><td>CIRI,circexplorer2,find_circ</td>" in html1
        assert "<td>G1</td><td>chr1</td><td>500</td><td>600</td>" in html1
        # 4 distinct loci across 5 sample-locus rows (S1's 4 + S2's overlap).
        assert "<h3>3</h3><p>Samples</p>" in html1
        assert "<h3>4</h3><p>Total circRNAs</p>" in html1
        assert "<h3>5</h3><p>Methods</p>" in html1
        # Unique Genes excludes the intergenic "." placeholder (G1 + XSS gene).
        assert "<h3>2</h3><p>Unique Genes</p>" in html1

        out_ts = os.path.join(td, "rts.html")
        rc, out, err = run_cmd(
            [rscript(), REPORT_R, indir, out_ts],
            env=env_with("CIRRNA_REPORT_TIMESTAMP", "2026-01-02 <b>&")
        )
        assert rc == 0, out + err
        with open(out_ts) as handle:
            html_ts = handle.read()
        assert ("Report generated: 2026-01-02 &lt;b&gt;&amp;"
                in html_ts), html_ts

        # 25 loci sharing one gene name: all stay distinct, top 20 shown.
        top_dir = os.path.join(td, "top")
        os.makedirs(top_dir)
        lines = ["\t".join(AGGR_HEADER)]
        for i in range(25):
            lines.append(
                "chr1\t%d\t%d\t+\tGENE\tcircexplorer2,find_circ\t%d\tS1"
                % (1000 + i * 100, 1050 + i * 100, 25 - i)
            )
        write_file(os.path.join(top_dir, "S1.aggr.txt"), "\n".join(lines) + "\n")
        out_top = os.path.join(td, "top.html")
        rc, out, err = run_cmd([rscript(), REPORT_R, top_dir, out_top])
        assert rc == 0, out + err
        with open(out_top) as handle:
            html_top = handle.read()
        assert html_top.count("<tr><td>") == 20, html_top.count("<tr><td>")
        assert "<td>1000</td><td>1050</td>" in html_top
        assert "<td>2900</td><td>2950</td>" in html_top
        assert "<td>3000</td><td>3050</td>" not in html_top
        assert "<td>GENE</td><td>chr1</td>" in html_top

        # Malformed input fails closed and removes a stale report.
        bad_dir = os.path.join(td, "bad")
        os.makedirs(bad_dir)
        write_file(os.path.join(bad_dir, "S1.aggr.txt"),
                   "chr\tstart\tend\tstrand\tgene\tcount\tsample\n")
        stale = os.path.join(td, "stale.html")
        write_file(stale, "old report\n")
        rc, out, err = run_cmd([rscript(), REPORT_R, bad_dir, stale])
        assert rc != 0 and "unexpected columns" in err, out + err
        assert not os.path.exists(stale)


def test_report_zero_call_samples_and_configured_sample_list():
    """Zero-call report must count every sample and never crash or mislabel."""
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        os.makedirs(indir)
        header = "\t".join(AGGR_HEADER) + "\n"
        write_file(os.path.join(indir, "S1.aggr.txt"), header)
        write_file(os.path.join(indir, "S2.aggr.txt"), header)
        # S3 is configured but has no aggregate file yet; it must count as a
        # zero-call sample in the report universe.
        out = os.path.join(td, "zero.html")
        rc, stdout, err = run_cmd([
            rscript(), REPORT_R, indir, out, "S1,S2,S3"
        ])
        assert rc == 0, stdout + err
        with open(out) as handle:
            html = handle.read()
        assert "<h3>3</h3><p>Samples</p>" in html
        assert "<h3>0</h3><p>Total circRNAs</p>" in html
        assert "<h3>0</h3><p>Unique Genes</p>" in html
        assert "<h3>0</h3><p>Methods</p>" in html
        assert html.count("<tr><td>") == 0

        # A file whose sample column disagrees with its filename fails closed
        # and removes a stale report.
        bad = os.path.join(td, "bad")
        os.makedirs(bad)
        write_file(
            os.path.join(bad, "S1.aggr.txt"),
            header +
            "chr1\t100\t200\t+\tG1\tCIRI,find_circ\t2\tS2\n"
        )
        stale = os.path.join(td, "stale.html")
        write_file(stale, "old report\n")
        rc, stdout, err = run_cmd([rscript(), REPORT_R, bad, stale])
        assert rc != 0 and "does not match filename" in err, stdout + err
        assert not os.path.exists(stale)


def test_aggregate_opposite_strand_does_not_form_consensus():
    """Audit reproduction: opposite-strand callers must never form a consensus.

    Before the strand-key fix this emitted two rows at chr1:99-200 (one per
    strand), each with only ONE tool, while claiming >=2-method consensus.
    """
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)

        # Exact audit reproduction: 7-column CIRI '+' and CIRCexplorer2 '-'.
        make_aggregate_input(indir, "S1", {
            "CIRI": ["chr1\t99\t200\t+\t0\t.\t5"],
            "circexplorer2": ["chr1\t99\t200\t-\t3"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S1")
        assert rc == 0, out + err
        lines, data = aggr_data_lines(outdir, "S1")
        assert lines[0].split("\t") == AGGR_HEADER, lines
        assert data == [], data

        # common.py agrees: opposite strands are distinct loci.
        rc, sout, serr = run_cmd([
            sys.executable, COMMON_PY, "-t", "2", "-d", "0",
            "CIRI=" + os.path.join(indir, "S1.CIRI.bed"),
            "circexplorer2=" + os.path.join(indir, "S1.circexplorer2.bed"),
        ])
        assert rc == 0 and sout.strip() == "", (sout, serr)

        # A second minus-strand caller forms a minus-strand consensus only;
        # the lone plus-strand CIRI call is not emitted.
        make_aggregate_input(indir, "S2", {
            "CIRI": ["chr1\t99\t200\t+\t0\t.\t5"],
            "circexplorer2": ["chr1\t99\t200\t-\t3"],
            "find_circ": ["chr1\t99\t200\t-\t4"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S2")
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S2")
        assert len(rows) == 1, rows
        row = rows[0]
        assert (row["chr"], row["start"], row["end"], row["strand"]) == (
            "chr1", "99", "200", "-"), row
        assert row["gene"] == "G1", row
        assert row["tool"].split(",") == [
            "circexplorer2", "find_circ"], row
        assert abs(float(row["count"]) - 3.5) < 1e-9, row

        # With two callers on each strand, both strands get independent
        # consensus rows with strand-specific caller lists and counts.
        make_aggregate_input(indir, "S3", {
            "CIRI": ["chr1\t99\t200\t+\t0\t.\t5"],
            "circRNA_finder": ["chr1\t99\t200\t+\t7"],
            "circexplorer2": ["chr1\t99\t200\t-\t3"],
            "find_circ": ["chr1\t99\t200\t-\t4"],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S3")
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S3")
        assert len(rows) == 2, rows
        by_strand = {r["strand"]: r for r in rows}
        assert set(by_strand) == {"+", "-"}, rows
        plus, minus = by_strand["+"], by_strand["-"]
        assert plus["tool"].split(",") == ["CIRI", "circRNA_finder"], plus
        assert abs(float(plus["count"]) - 6.0) < 1e-9, plus
        assert minus["tool"].split(",") == [
            "circexplorer2", "find_circ"], minus
        assert abs(float(minus["count"]) - 3.5) < 1e-9, minus
        for r in rows:
            assert r["gene"] == "G1", r
            assert len(set(r["tool"].split(","))) >= 2, r

        # Downstream consumers keep the two opposite-strand loci distinct:
        # aggregate_dataset keys by gene:strand:chr:start:end and the report
        # groups by the same stable locus key.
        ds_out = os.path.join(td, "ds")
        os.makedirs(ds_out)
        rc, out, err = run_cmd([
            rscript(), AGG_DATASET_R, outdir, ds_out, "S1,S2,S3"
        ])
        assert rc == 0, out + err
        with gzip.open(os.path.join(ds_out, "out_circRNA.tsv.gz"), "rb") as fh:
            ds_lines = [ln for ln in fh.read().decode("utf-8").splitlines()
                        if ln.strip()]
        assert len(ds_lines) == 3, ds_lines  # header + 2 strand loci
        ds_header = ds_lines[0].split("\t")
        ds_rows = {}
        for i in range(1, len(ds_lines)):
            row = dict(zip(ds_header, ds_lines[i].split("\t")))
            ds_rows[(row["gene"], row["strand"], row["chrom"])] = row
        plus_ds = ds_rows[("G1", "+", "chr1")]
        minus_ds = ds_rows[("G1", "-", "chr1")]
        assert plus_ds["tool"] == "CIRI,circRNA_finder", plus_ds
        assert minus_ds["tool"] == "circexplorer2,find_circ", minus_ds
        assert float(plus_ds["S3"]) == 6.0 and float(plus_ds["S2"]) == 0.0, plus_ds
        assert abs(float(minus_ds["S2"]) - 3.5) < 1e-9, minus_ds
        assert abs(float(minus_ds["S3"]) - 3.5) < 1e-9, minus_ds

        report_path = os.path.join(td, "report.html")
        rc, out, err = run_cmd([rscript(), REPORT_R, outdir, report_path])
        assert rc == 0, out + err
        with open(report_path) as fh:
            report_html = fh.read()
        assert "<td>+</td>" in report_html and "<td>-</td>" in report_html
        assert "CIRI,circRNA_finder" in report_html
        assert "circexplorer2,find_circ" in report_html


def test_hg38_ref_fixture_uses_ucsc_zero_based_coordinates():
    """CIRCexplorer2 ref must use 0-based starts / half-open ends."""
    gtf_path = os.path.join(REPO, "test", "fixtures", "reference", "genes.gtf")
    ref_path = os.path.join(
        REPO, "test", "fixtures", "reference", "hg38_ref.txt")
    gtf_exons = []
    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if cols[2] == "exon":
                gtf_exons.append((int(cols[3]), int(cols[4])))

    with open(ref_path) as handle:
        fields = handle.read().strip().split("\t")
    assert len(fields) == 11, fields
    tx_start, tx_end = int(fields[4]), int(fields[5])
    starts = [int(x) for x in fields[9].rstrip(",").split(",")]
    ends = [int(x) for x in fields[10].rstrip(",").split(",")]
    assert len(starts) == len(ends) == len(gtf_exons), (starts, ends)
    # UCSC genePred: starts are 0-based, ends are half-open (= 1-based GTF
    # inclusive end). GTF EXONS are 1-based inclusive.
    assert starts == [s - 1 for s, _ in gtf_exons]
    assert ends == [e for _, e in gtf_exons]
    assert tx_start == gtf_exons[0][0] - 1
    assert tx_end == gtf_exons[-1][1]

    # Boundary assertion: first exon is 0-based [99, 250), i.e. the 150 GTF
    # bases 100..250. A BED interval starting at 0-based 99 corresponds to
    # 1-based base 100 (aggregate_beds.R conversion start + 1).
    assert (starts[0], ends[0]) == (99, 250)
    assert ends[0] - starts[0] == gtf_exons[0][1] - gtf_exons[0][0] + 1
    assert starts[0] + 1 == gtf_exons[0][0]

    # The checked-in fixture must match generate_fixtures.py output.
    gen_path = os.path.join(
        REPO, "test", "fixtures", "generate_fixtures.py")
    spec = importlib.util.spec_from_file_location(
        "circrna_generate_fixtures", gen_path)
    gen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gen)
    old_ref = gen.REF
    with tempfile.TemporaryDirectory() as td:
        gen.REF = td
        try:
            gen.build_reference()
        finally:
            gen.REF = old_ref
        with open(os.path.join(td, "hg38_ref.txt")) as handle:
            generated_ref = handle.read()
        with open(os.path.join(td, "genes.gtf")) as handle:
            generated_gtf = handle.read()
    with open(ref_path) as handle:
        assert generated_ref == handle.read()
    with open(gtf_path) as handle:
        assert generated_gtf == handle.read()


def test_common_python_branches_and_multi_record_callers():
    spec = importlib.util.spec_from_file_location("circrna_common", COMMON_PY)
    common = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(common)
    assert common.parse_bed_entry("chr1\t100") is None
    assert common.parse_bed_entry("chr1\tx\t200") is None
    assert common.parse_bed_entry("chr1\t100\t200") == (
        "chr1", 100, 200, ".")
    assert common.parse_bed_entry("chr1\t100\t200\t+\t5") == (
        "chr1", 100, 200, "+")
    # Unknown/non-strand column 4 values normalize to "." instead of leaking
    # names or scores into the locus key.
    assert common.parse_bed_entry("chr1\t100\t200\tname\t5") == (
        "chr1", 100, 200, ".")
    assert common.find_common_entries([None], 0, 1) == []
    assert common.find_common_entries(
        [("chr1", 1, 2)], 0, 1) == [("chr1", 1, 2, ".")]
    assert common.find_common_entries(
        [("chr1", 1, 2)], 0, 2) == []
    boundary = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 102, 200, "toolB"),
    ]
    assert common.find_common_entries(boundary, 1, 2) == []
    assert common.find_common_entries(boundary, 2, 2) == [
        ("chr1", 100, 200, ".")]
    end_boundary = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 202, "toolB"),
    ]
    assert common.find_common_entries(end_boundary, 1, 2) == []
    assert common.find_common_entries(end_boundary, 2, 2) == [
        ("chr1", 100, 200, ".")]
    cross_boundary = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 101, 203, "toolB"),
    ]
    assert common.find_common_entries(cross_boundary, 2, 2) == []
    assert common.find_common_entries(cross_boundary, 3, 2) == [
        ("chr1", 100, 200, ".")]

    # 5-tuple strand normalization: invalid / NA / whitespace values become
    # "." or the trimmed valid strand, and unknown never matches a known
    # strand.
    assert common.find_common_entries([
        ("chr1", 100, 200, "x", "toolA"),
        ("chr1", 100, 200, "NA", "toolB"),
    ], 0, 2) == [("chr1", 100, 200, ".")]
    assert common.find_common_entries([
        ("chr1", 100, 200, " + ", "toolA"),
        ("chr1", 100, 200, "+", "toolB"),
    ], 0, 2) == [("chr1", 100, 200, "+")]
    assert common.find_common_entries([
        ("chr1", 100, 200, " - ", "toolA"),
        ("chr1", 100, 200, "-", "toolB"),
    ], 0, 2) == [("chr1", 100, 200, "-")]
    assert common.find_common_entries([
        ("chr1", 100, 200, "x", "toolA"),
        ("chr1", 100, 200, "+", "toolB"),
    ], 0, 2) == []
    # Invalid entry lengths fail closed with a clear message.
    for bad in [("chr1", 100),
                ("chr1", 100, 200, "+", "toolA", "extra")]:
        try:
            common.find_common_entries([bad], 0, 1)
        except ValueError as exc:
            assert "BedEntry or a 3-, 4- or 5-tuple" in str(exc), exc
        else:
            raise AssertionError(
                "invalid bed entry length must be rejected: %r" % (bad,))
    try:
        common.find_common_entries([], -1, 2)
    except ValueError as exc:
        assert "deviation must be >= 0" in str(exc)
    else:
        raise AssertionError("negative deviation must be rejected")
    assert common.parse_input_spec("-") == ("stdin", "-")

    with tempfile.TemporaryDirectory() as td:
        bed = os.path.join(td, "a=b.bed")
        write_bed(bed, ["chr1\t100\t200\t+\t1"])
        assert common.parse_input_spec(bed) == ("a=b.bed", bed)
        assert common.parse_input_spec("toolA=" + bed) == ("toolA", bed)
        assert common.parse_input_spec("/no/such/a=b.bed") == (
            "a=b.bed", "/no/such/a=b.bed")
        rc, _out, err = run_cmd([
            sys.executable, COMMON_PY, os.path.join(td, "missing.bed")
        ])
        assert rc != 0 and "not found" in err, err
        proc = subprocess.run(
            [sys.executable, COMMON_PY, "-t", "1", "--deviation=-1", "-"],
            input=b"", stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        assert proc.returncode != 0, proc.stdout
        assert "--deviation must be >= 0" in proc.stderr.decode(), proc.stderr
        proc = subprocess.run(
            [sys.executable, COMMON_PY, "-t", "1", "-"],
            input=b"chr1\t5\t9\t+\t1\n", stdout=subprocess.PIPE,
            stderr=subprocess.PIPE
        )
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.decode().strip() == "chr1\t5\t9\t+"

        bed_a = os.path.join(td, "A.bed")
        bed_b = os.path.join(td, "B.bed")
        write_bed(bed_a, [
            "chr1\t100\t200\t+\t1",
            "chr1\t100\t200\t+\t1",
            "chr2\t300\t400\t+\t1",
            "chr3\t500\t600\t+\t1",
        ])
        write_bed(bed_b, [
            "chr1\t101\t200\t+\t1",
            "chr2\t300\t400\t+\t1",
        ])
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "-t", "2", "-d", "0",
            "A=" + bed_a, "B=" + bed_b
        ])
        assert rc == 0, err
        assert out.strip().splitlines() == ["chr2\t300\t400\t+"], out
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "-t", "2", "-d", "1",
            "A=" + bed_a, "B=" + bed_b
        ])
        assert rc == 0, err
        assert out.strip().splitlines() == [
            "chr1\t100\t200\t+", "chr2\t300\t400\t+"], out


def test_aggregate_unknown_strand_normalization_and_gene():
    """D2: invalid/NA/whitespace strands normalize to '.' through R.

    Executed through scripts/aggregate_beds.R: raw invalid strand values
    must not leak into the output, must match common.py's normalized locus
    key, must keep GTF gene annotation on the normalized '.' locus, and
    must form consensus only with other normalized-unknown callers.
    """
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "CIRI": [
                "chr1\t520\t719\tx\t0\t.\t2",       # invalid -> "."
                "chr1\t600\t800\t + \t0\t.\t7",     # whitespace '+' -> "+"
                "chr1\t10\t90\t   \t0\t.\t5",       # whitespace-only -> "."
            ],
            "circexplorer2": [
                "chr1\t520\t719\tNA\t4",            # NA -> "."
                "chr1\t600\t800\t+\t3",
                "chr1\t10\t90\t?\t3",               # unknown -> "."
            ],
            "find_circ": [
                "chr1\t520\t719\t+\t10",            # lone '+' at 520: not emitted
            ],
        })
        rc, out, err = run_aggregate2(indir, outdir, "S1")
        assert rc == 0, out + err
        _header, rows = read_rows(outdir, "S1")
        assert len(rows) == 3, rows
        by_locus = {(r["chr"], r["start"], r["end"]): r for r in rows}
        expected = {
            ("chr1", "10", "90"): (".", ".", 4.0),
            ("chr1", "520", "719"): (".", "G1", 3.0),
            ("chr1", "600", "800"): ("+", "G1", 5.0),
        }
        for key, (strand, gene, count) in expected.items():
            row = by_locus[key]
            assert row["strand"] == strand, (key, row)
            assert row["gene"] == gene, (key, row)
            assert row["tool"].split(",") == [
                "CIRI", "circexplorer2"], (key, row)
            assert abs(float(row["count"]) - count) < 1e-9, (key, row)
        assert all(r["strand"] in ("+", "-", ".") for r in rows), rows
        assert all("find_circ" not in r["tool"] for r in rows), rows
        assert ("chr1", "520", "719") not in {
            (r["chr"], r["start"], r["end"]) for r in rows
            if r["strand"] == "+"}, rows

        # common.py normalizes the same caller files to the same loci/strands.
        common_py = [sys.executable, COMMON_PY, "-t", "2", "-d", "0",
                     "CIRI=" + os.path.join(indir, "S1.CIRI.bed"),
                     "circexplorer2=" + os.path.join(
                         indir, "S1.circexplorer2.bed")]
        rc, sout, serr = run_cmd(common_py)
        assert rc == 0, sout + serr
        assert sorted(sout.strip().splitlines()) == [
            "chr1\t10\t90\t.",
            "chr1\t520\t719\t.",
            "chr1\t600\t800\t+",
        ], sout


def test_aggregate_helpers_normalize_and_consensus_support():
    """D3: execute aggregate_helpers.R directly (unit + fail-closed)."""
    helpers_r = os.path.join(REPO, "scripts", "aggregate_helpers.R")
    assert os.path.isfile(helpers_r), helpers_r
    r_code = """
source("%s")
vals <- normalize_strand(c("+", "-", ".", "x", "NA", "?", " + ", " - ",
                           "   ", "", NA_character_))
expected <- c("+", "-", ".", ".", ".", ".", "+", "-", ".", ".", ".")
stopifnot(identical(vals, expected))
stopifnot(!anyNA(vals))
ok <- data.frame(chr = "chr1", start = 1L, end = 2L, strand = "+",
                 gene = "G1", tool = "A,B", count = 1.5, sample = "S1")
stopifnot(isTRUE(assert_consensus_support(ok)))
stopifnot(isTRUE(assert_consensus_support(ok[0, , drop = FALSE])))
expect_err <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
  if (is.null(msg)) stop("expected error containing: ", pattern)
  if (!grepl(pattern, msg, fixed = TRUE)) {
    stop("error '", msg, "' does not contain '", pattern, "'")
  }
  msg
}
expect_err(assert_consensus_support(transform(ok, tool = "A")),
           "fewer than 2 distinct methods")
expect_err(assert_consensus_support(transform(ok, tool = "A,A")),
           "fewer than 2 distinct methods")
expect_err(assert_consensus_support(transform(ok, tool = "A, A ")),
           "fewer than 2 distinct methods")
expect_err(assert_consensus_support(transform(ok, tool = "")),
           "fewer than 2 distinct methods")
expect_err(assert_consensus_support(ok[, setdiff(names(ok), "tool")]),
           "no tool column")
msg <- expect_err(assert_consensus_support(transform(ok, tool = "A")),
                  "chr1:1:2:+")
cat("HELPERS_OK\\n")
""" % helpers_r.replace("\\", "\\\\").replace('"', '\\"')
    with tempfile.TemporaryDirectory() as td:
        script = os.path.join(td, "helpers_test.R")
        write_file(script, r_code)
        rc, out, err = run_cmd([rscript(), script])
        assert rc == 0, out + err
        assert "HELPERS_OK" in out, out


def test_aggregate_common_output_ncol_guard():
    """D3: a fake common.py emitting <4 columns must fail closed."""
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t520\t719\t+\t1"],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        fake_common = os.path.join(td, "fake_common3.sh")
        write_file(fake_common,
                   "#!/usr/bin/env bash\n"
                   "printf 'chr1\\t520\\t719\\n'\n")
        chmod_x(fake_common)
        stale = os.path.join(outdir, "S1.aggr.txt")
        write_file(stale, "stale\n")
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, GTF, fake_common, "S1"
        ])
        assert rc != 0, out + err
        assert "common.py output has fewer than 4 columns" in err, err
        assert not os.path.exists(stale), "stale aggregate must be removed"


def test_env_pins_and_static_guards():
    env_dir = os.path.join(REPO, "envs")
    yaml_files = sorted(f for f in os.listdir(env_dir)
                        if f.endswith(".yaml") and not f.startswith("."))
    assert len(yaml_files) >= 8, yaml_files
    for fname in yaml_files:
        deps = []
        in_deps = False
        with open(os.path.join(env_dir, fname)) as handle:
            for line in handle:
                stripped = line.strip()
                if stripped.startswith("dependencies:"):
                    in_deps = True
                    continue
                if in_deps and stripped.startswith("- "):
                    deps.append(stripped[2:].strip())
        assert deps, "no dependencies parsed from %s" % fname
        for dep in deps:
            assert re.match(r"^[A-Za-z0-9_.+-]+=[^=<>!~\s]+$", dep), (
                fname, dep)

    # Static guards (not executed behaviour) complement the executed tests.
    with open(AGG_BEDS_R) as handle:
        agg_text = handle.read()
    assert 'paste0("chr", c(1:22' not in agg_text
    assert "start := start + 1L" in agg_text
    assert "pmin(end, i.end) - pmax(start, i.start) + 1L" in agg_text
    assert "ov <- ov[ovp_len > 0L]" in agg_text
    assert '"-t", "2", "-d", "0"' in agg_text
    assert "all.x = TRUE, all.y = FALSE" in agg_text
    # Shared helper file is sourced and the consensus-support invariant is
    # wired into aggregate_beds.R (unit-tested in
    # test_aggregate_helpers_normalize_and_consensus_support).
    helpers_path = os.path.join(REPO, "scripts", "aggregate_helpers.R")
    assert os.path.isfile(helpers_path), helpers_path
    with open(helpers_path) as handle:
        helpers_text = handle.read()
    assert "normalize_strand <- function" in helpers_text
    assert "assert_consensus_support <- function" in helpers_text
    assert "source(helpers_file)" in agg_text
    assert "assert_consensus_support(rv)" in agg_text
    assert "normalize_strand <- function" not in agg_text
    with open(os.path.join(REPO, "rules", "aggregation.oxoflow")) as handle:
        agg_rule_text = handle.read()
    assert '"scripts/aggregate_helpers.R"' in agg_rule_text
    with open(AGG_DATASET_R) as handle:
        ds_text = handle.read()
    assert "four_methods" not in ds_text
    with open(REPORT_R) as handle:
        report_text = handle.read()
    assert "Sys.time()" not in report_text
    assert "html_escape" in report_text

    shell_files = [
        os.path.join(REPO, "rules", "qc.oxoflow"),
        os.path.join(REPO, "rules", "callers.oxoflow"),
        os.path.join(REPO, "rules", "aggregation.oxoflow"),
        os.path.join(REPO, "rules", "report.oxoflow"),
    ]
    shells = []
    for path in shell_files:
        shells.extend(extract_shells(path))
    assert len(shells) == 9, len(shells)
    for shell in shells:
        assert "set -euo pipefail" in shell
        assert "rm -f {output[0]}" in shell
    agg_shells = extract_shells(os.path.join(REPO, "rules",
                                             "aggregation.oxoflow"))
    assert '"{config.chrom_filter}"' in agg_shells[0]

    # circRNA_finder STAR parameters must match the pinned upstream
    # runStar.pl defaults (audit finding: 100 kb intron cap, absolute
    # mismatch count, missing two-pass mode).
    callers_path = os.path.join(REPO, "rules", "callers.oxoflow")
    with open(callers_path) as handle:
        callers_text = handle.read()
    star_shells = [s for s in shells if "--chimSegmentMin 20" in s]
    assert len(star_shells) == 1, len(star_shells)
    assert re.search(r"--alignIntronMax\s+1000000\b", callers_text)
    assert not re.search(r"--alignIntronMax\s+100000\b", callers_text)
    assert re.search(r"--outFilterMismatchNoverReadLmax\s+0\.02\b",
                     callers_text)
    assert "--outFilterMismatchNmax" not in callers_text
    assert re.search(r"--twopassMode\s+Basic\b", callers_text)


def test_aggregate_missing_gene_name_and_malformed_inputs():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        gtf = os.path.join(td, "noname.gtf")
        write_file(gtf, 'chr1\tt\tgene\t100\t850\t.\t+\t.\tgene_id "G9";\n')
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t520\t719\t+\t2"],
            "find_circ": ["chr1\t520\t719\t+\t4"],
        })
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, gtf, COMMON_PY, "S1"
        ])
        assert rc == 0, out + err
        _h, rows = read_rows(outdir, "S1")
        assert len(rows) == 1 and rows[0]["gene"] == ".", rows
        assert abs(float(rows[0]["count"]) - 3.0) < 1e-9, rows

        stale = os.path.join(outdir, "S1.aggr.txt")
        bad_gtf = os.path.join(td, "bad.gtf")
        write_file(bad_gtf, "chr1\tt\tgene\t100\t850\n")
        write_file(stale, "stale\n")
        rc, out, err = run_cmd([
            rscript(), AGG_BEDS_R, indir, outdir, bad_gtf, COMMON_PY, "S1"
        ])
        assert rc != 0 and "fewer than 9 columns" in err, out + err
        assert not os.path.exists(stale)

        bad_in = os.path.join(td, "bad_in")
        os.makedirs(bad_in)
        make_aggregate_input(bad_in, "S1", {
            "circexplorer2": ["chr1\t520\t719"],  # only 3 columns
            "find_circ": ["chr1\t520\t719\t+\t4"],
        })
        write_file(stale, "stale\n")
        rc, out, err = run_aggregate2(bad_in, outdir, "S1")
        assert rc != 0 and "Failed to read BED for method circexplorer2" in err, (
            out + err)
        assert not os.path.exists(stale)


def test_readme_recipe_and_test_scope_guards():
    """Static guards for README usability fixes (memory recipe, test scope,
    fixture detection truth, repo-root reference paths)."""
    with open(os.path.join(REPO, "README.md")) as handle:
        readme = handle.read()
    with open(os.path.join(REPO, "rules", "callers.oxoflow")) as handle:
        callers = handle.read()
    with open(os.path.join(REPO, "test", "run.sh")) as handle:
        run_sh = handle.read()

    # Memory recipe (review finding 1): ciriquant has [rules.resources],
    # circrna_finder has rule-level thread/memory keys. README must document
    # each real key location and the silent no-op for an added table.
    assert "their existing `[rules.resources]` sections" not in readme
    mem_section = readme.split("### Memory warnings", 1)[1].split(
        "### Conda environment errors", 1)[0]
    assert "ciriquant" in mem_section and "circrna_finder" in mem_section
    assert "[rules.resources]" in mem_section
    assert "rule-level" in mem_section
    assert "silent no-op" in mem_section
    assert 'memory = "24G"' in mem_section

    blocks = callers.split("[[rules]]")

    def rule_block(name):
        hits = [b for b in blocks if re.search(
            r'(?m)^name = "%s"\s*$' % re.escape(name), b)]
        assert len(hits) == 1, (name, len(hits))
        return hits[0]

    ciriquant_block = rule_block("ciriquant")
    assert "[rules.resources]" in ciriquant_block
    assert re.search(r'\[rules\.resources\][^\[]*?memory = "32G"',
                     ciriquant_block, re.S)
    finder_block = rule_block("circrna_finder")
    assert "[rules.resources]" not in finder_block
    assert re.search(r'(?m)^memory = "32G"\s*$', finder_block)
    assert finder_block.index('memory = "32G"') < finder_block.index(
        'shell = """')

    # Test-scope wording (review finding 2): test/run.sh does not run the
    # workflow/real callers; README must say the offline suite stub-executes
    # the CIRIquant branches and that the kit is only exercised live.
    assert "shipped minimal kit still exercises" not in readme
    assert "does not invoke `oxo-flow run`" in readme
    assert "zero-junction" in readme and "stub" in readme
    assert not re.search(r'"\$OXO"\s+run\b', run_sh)
    assert not re.search(r'\boxo-flow\s+run\b', run_sh)

    # Fixture detection truth (review finding 3): only find_circ detects the
    # synthetic circle in the live run; no contradictory "other 3 methods".
    assert "other 3 methods, which do detect" not in readme
    assert "aggregation then relies on the other 3 methods" not in readme
    assert re.search(r"find_circ detects\s+the\s+synthetic circle", readme)
    assert re.search(r"other callers report\s+zero\s+calls", readme)

    # Repo-root reference path consistency (review finding 4).
    assert "samtools faidx genome.fa" not in readme
    assert "samtools faidx reference/genome.fa" in readme


def test_readme_engine_diagnostics_guards():
    """Static guard for the engine-diagnostics wording (PR #21 review r1):
    the troubleshooting paragraph must match measured engine behavior on the
    pinned engines 0.36.1/0.37.0 — the run log path and rotation, the
    checkpoint.json rule_runs exit_code/stderr_tail fields, the size-
    conditional rule-logs sidecars named per rule instance, and reports that
    exist only for successful/partial runs and carry no stderr_tail fields."""
    with open(os.path.join(REPO, "README.md")) as handle:
        readme = handle.read()
    with open(os.path.join(REPO, "circrna.oxoflow")) as handle:
        main_wf = handle.read()

    # Slice the diagnostics paragraph so guards cannot be satisfied by an
    # unrelated mention elsewhere in the README.
    assert "For engine-side diagnostics" in readme
    para = readme.split("For engine-side diagnostics", 1)[1].split(
        "A caller that completes legitimately", 1)[0]
    flat = re.sub(r"\s+", " ", para)

    # Paths must be spelled exactly (guards catch corrupted/wrong paths).
    assert "`.oxo-flow/logs/oxo-flow.log`" in para
    assert "`.oxo-flow/logs/oxo-flow.log.1`" in para
    assert "`.oxo-flow/checkpoint.json`" in para
    assert "`.oxo-flow/rule-logs/<rule-instance>.stderr.tail`" in para
    assert "`ciriquant_auto-discovered_S1.stderr.tail`" in flat
    assert "`.oxo-flow/reports/report-*.json`" in para

    # checkpoint.json rule_runs carries exit_code and the inline stderr_tail.
    assert "rule_runs" in para
    assert "`exit_code`" in para
    assert "`stderr_tail`" in para

    # Sidecar truth (review r1 finding 1): sidecars are conditional on stderr
    # exceeding the inline capture, not on a rule merely emitting stderr. A
    # typical failing-caller stderr has no sidecar.
    assert "written when a rule emits stderr" not in readme
    assert "per-rule stderr is kept in" not in readme
    assert "only when a rule's stderr exceeds" in flat

    # Instance naming (review r1 finding 3): sidecars are named per rule
    # instance, and this workflow auto-discovers samples from sample_pattern,
    # so the measured instance name is <rule>_auto-discovered_<sample>.
    assert "sample_pattern" in main_wf
    assert "`<rule>_auto-discovered_<sample>`" in flat
    assert "`<rule>.stderr.tail`" not in readme
    assert "`<rule>_samples_<sample>`" not in readme

    # Report truth (review r1 finding 2): report-*.json exists only for
    # successful/partial (--keep-going) runs, is absent on an ordinary failed
    # run, and carries no per-rule stderr_tail fields.
    assert "plus the newest" not in readme
    assert "for successful and partial (`--keep-going`) runs only" in flat
    assert "writes no report" in flat
    assert "no per-rule `stderr_tail`" in flat


def test_script_usage_and_missing_file_branches():
    with tempfile.TemporaryDirectory() as td:
        for script in [AGG_BEDS_R, AGG_DATASET_R, REPORT_R]:
            rc, out, err = run_cmd([rscript(), script])
            assert rc != 0 and "Usage:" in err, (script, out + err)
        empty = os.path.join(td, "empty")
        outdir = os.path.join(td, "out")
        os.makedirs(empty)
        os.makedirs(outdir)
        rc, out, err = run_cmd([rscript(), AGG_DATASET_R, empty, outdir])
        assert rc != 0 and "No aggregation files found" in err, out + err
        rc, out, err = run_cmd([
            rscript(), REPORT_R, empty, os.path.join(td, "r.html")
        ])
        assert rc != 0 and "No aggregation files found" in err, out + err


def main():
    tests = [
        test_aggregate_intergenic_and_contigs_retained,
        test_aggregate_empty_gtf_retains_consensus,
        test_aggregate_chrom_filter_cli_env_and_empty,
        test_aggregate_overlap_clamped_selects_correct_gene,
        test_aggregate_overlap_bed_gtf_coordinate_systems_and_boundaries,
        test_aggregate_consensus_requires_exact_coordinates,
        test_aggregate_count_semantics_mean_of_per_method_means,
        test_aggregate_autodiscover_and_missing_inputs,
        test_aggregate_missing_gene_name_and_malformed_inputs,
        test_dataset_tool_union_zero_fill_and_stale_rerun,
        test_report_escaping_deterministic_key_and_top20,
        test_report_zero_call_samples_and_configured_sample_list,
        test_aggregate_opposite_strand_does_not_form_consensus,
        test_hg38_ref_fixture_uses_ucsc_zero_based_coordinates,
        test_aggregate_unknown_strand_normalization_and_gene,
        test_aggregate_helpers_normalize_and_consensus_support,
        test_aggregate_common_output_ncol_guard,
        test_common_python_branches_and_multi_record_callers,
        test_env_pins_and_static_guards,
        test_readme_recipe_and_test_scope_guards,
        test_readme_engine_diagnostics_guards,
        test_script_usage_and_missing_file_branches,
    ]
    for test in tests:
        test()
        print("ok - %s" % test.__name__)
    print("PASS: %d regression tests" % len(tests))


if __name__ == "__main__":
    main()
