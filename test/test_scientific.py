#!/usr/bin/env python3
"""Offline scientific-correctness tests for oxo-flow-circrna.

These tests use only the local Python/R toolchain and synthetic files; they
never run the full oxo-flow workflow or require network access.
"""

import gzip
import importlib.util
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True
COMMON_PY = os.path.join(REPO, "scripts", "common.py")
AGG_BEDS_R = os.path.join(REPO, "scripts", "aggregate_beds.R")
AGG_DATASET_R = os.path.join(REPO, "scripts", "aggregate_dataset.R")
REPORT_R = os.path.join(REPO, "scripts", "generate_report.R")
GTF = os.path.join(REPO, "test", "fixtures", "reference", "genes.gtf")
METHODS = ["circexplorer2", "circRNA_finder", "CIRI", "find_circ"]
AGGR_HEADER = ["chr", "start", "end", "strand", "gene", "tool", "count", "sample"]


def run_cmd(cmd, cwd=None, env=None, timeout=120):
    proc = subprocess.run(
        cmd, cwd=cwd, env=env, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, timeout=timeout
    )
    out = proc.stdout.decode("utf-8", "replace")
    err = proc.stderr.decode("utf-8", "replace")
    return proc.returncode, out, err


def rscript():
    cand = os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not cand:
        raise AssertionError(
            "Rscript not found; install R or set RSCRIPT for offline tests"
        )
    return cand


def write_file(path, text):
    with open(path, "w") as handle:
        handle.write(text)


def chmod_x(path):
    mode = os.stat(path).st_mode
    os.chmod(path, mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def write_bed(path, rows):
    write_file(path, "".join(row + "\n" for row in rows))


def make_aggregate_input(indir, sample, method_rows):
    os.makedirs(indir, exist_ok=True)
    for method in METHODS:
        rows = method_rows.get(method, [])
        write_bed(os.path.join(indir, "%s.%s.bed" % (sample, method)), rows)


def run_aggregate(indir, outdir, sample, common_py=None):
    if common_py is None:
        common_py = COMMON_PY
    return run_cmd([
        rscript(), AGG_BEDS_R, indir, outdir, GTF, common_py, sample
    ])


def aggr_data_lines(outdir, sample):
    path = os.path.join(outdir, "%s.aggr.txt" % sample)
    assert os.path.exists(path), "missing aggregate output: %s" % path
    with open(path) as handle:
        lines = handle.read().splitlines()
    return lines, [line for line in lines[1:] if line.strip()]


def test_common_python_distinct_methods():
    spec = importlib.util.spec_from_file_location("circrna_common", COMMON_PY)
    common = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(common)

    # Two records from the same caller are still one method.
    same_caller = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolA"),
    ]
    assert common.find_common_entries(same_caller, 0, 2) == []

    # Two distinct callers at the same locus form a consensus. Legacy
    # 4-tuples carry no strand and normalize to ".".
    distinct = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolB"),
    ]
    assert common.find_common_entries(distinct, 0, 2) == [
        ("chr1", 100, 200, ".")]

    # Duplicates from toolA plus one toolB still yield one locus.
    mixed = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolB"),
    ]
    assert common.find_common_entries(mixed, 0, 2) == [
        ("chr1", 100, 200, ".")]

    # Distinct methods within the deviation window count once per method.
    dev = [
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolA"),
        ("chr1", 101, 200, "toolB"),
    ]
    assert common.find_common_entries(dev, 1, 2) == [("chr1", 100, 200, ".")]

    # Strand is part of the locus key: opposite-strand callers at identical
    # coordinates never form a consensus, even within the deviation window.
    opposite = [
        ("chr1", 100, 200, "+", "toolA"),
        ("chr1", 100, 200, "-", "toolB"),
    ]
    assert common.find_common_entries(opposite, 0, 2) == []
    assert common.find_common_entries(opposite, 5, 2) == []
    assert common.find_common_entries([
        ("chr1", 100, 200, ".", "toolA"),
        ("chr1", 100, 200, "+", "toolB"),
    ], 0, 2) == []

    # Same-strand 5-tuples form a consensus and keep the strand.
    same_strand = [
        ("chr1", 100, 200, "-", "toolB"),
        ("chr1", 100, 200, "-", "toolC"),
        ("chr1", 100, 200, "+", "toolA"),
    ]
    assert common.find_common_entries(same_strand, 0, 2) == [
        ("chr1", 100, 200, "-")]

    # D1 composition regression: parse_bed_entry returns a typed BedEntry
    # that find_common_entries recognizes as strand-aware (not as a legacy
    # (chr, start, end, method) 4-tuple). Opposite-strand parse outputs must
    # never form a false cross-strand consensus.
    plus = common.parse_bed_entry("chr1\t100\t200\t+\t5")
    minus = common.parse_bed_entry("chr1\t100\t200\t-\t5")
    assert isinstance(plus, common.BedEntry)
    assert isinstance(minus, common.BedEntry)
    assert plus == ("chr1", 100, 200, "+")
    assert minus == ("chr1", 100, 200, "-")
    assert common.find_common_entries([plus, minus], 0, 2) == []
    assert common.find_common_entries([plus, minus], 5, 2) == []
    # Each BedEntry is an unlabeled ("default") record: threshold 1 returns
    # its real strand (never "."); two unlabeled records cannot make 2 methods.
    assert common.find_common_entries([plus], 0, 1) == [
        ("chr1", 100, 200, "+")]
    assert common.find_common_entries([minus], 0, 1) == [
        ("chr1", 100, 200, "-")]
    assert common.find_common_entries([plus, plus], 0, 2) == []
    # Legacy 3-/4-tuple compatibility is preserved (strand ".").
    assert common.find_common_entries([
        ("chr1", 100, 200, "toolA"),
        ("chr1", 100, 200, "toolB"),
    ], 0, 2) == [("chr1", 100, 200, ".")]
    assert common.find_common_entries([
        ("chr1", 100, 200),
        ("chr1", 100, 200),
    ], 0, 1) == [("chr1", 100, 200, ".")]
    # A plain 4-tuple carrying a strand token is ambiguous with the legacy
    # method field and is rejected instead of silently ignoring the strand.
    for bad in [("chr1", 100, 200, "+"), ("chr1", 100, 200, "-"),
                ("chr1", 100, 200, "."), ("chr1", 100, 200, " + ")]:
        try:
            common.find_common_entries([bad], 0, 1)
        except ValueError as exc:
            assert "ambiguous 4-item bed entry" in str(exc), exc
        else:
            raise AssertionError(
                "ambiguous 4-tuple must be rejected: %r" % (bad,))


def test_common_python_cli_labels():
    with tempfile.TemporaryDirectory() as td:
        bed_a = os.path.join(td, "a.bed")
        bed_b = os.path.join(td, "b.bed")
        # Same caller, duplicate records (with strand/count columns present).
        write_bed(bed_a, ["chr1\t100\t200\t+\t1", "chr1\t100\t200\t+\t1"])
        write_bed(bed_b, [])
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "toolA=" + bed_a, "toolB=" + bed_b
        ])
        assert rc == 0, err
        assert out.strip() == "", "duplicate records from one caller must not pass"

        write_bed(bed_b, ["chr1\t100\t200\t+\t1"])
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "-t", "2", "-d", "0",
            "toolA=" + bed_a, "toolB=" + bed_b
        ])
        assert rc == 0, err
        assert out.strip() == "chr1\t100\t200\t+", out


def test_aggregate_same_caller_duplicates_rejected():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": [
                "chr1\t520\t719\t+\t1",
                "chr1\t520\t719\t+\t1",
            ],
        })
        rc, out, err = run_aggregate(indir, outdir, "S1")
        assert rc == 0, err
        lines, data_lines = aggr_data_lines(outdir, "S1")
        assert lines[0].split("\t") == AGGR_HEADER, lines[0]
        assert data_lines == [], data_lines
        assert "No circRNAs detected for" not in "\n".join(lines)


def test_aggregate_two_distinct_callers_count_one_passes():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t520\t719\t+\t1"],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        rc, out, err = run_aggregate(indir, outdir, "S1")
        assert rc == 0, err
        lines, data_lines = aggr_data_lines(outdir, "S1")
        header = lines[0].split("\t")
        assert header == AGGR_HEADER, header
        assert len(data_lines) == 1, data_lines
        row = dict(zip(header, data_lines[0].split("\t")))
        assert row["chr"] == "chr1" and row["start"] == "520" and row["end"] == "719"
        assert row["gene"] == "G1"
        assert row["tool"].split(",") == ["circexplorer2", "find_circ"], row
        assert float(row["count"]) == 1.0, row
        assert row["sample"] == "S1"

        # Duplicate records from one caller plus a second caller: one locus,
        # each caller represented once in the method list.
        make_aggregate_input(indir, "S2", {
            "circexplorer2": [
                "chr1\t520\t719\t+\t1",
                "chr1\t520\t719\t+\t1",
            ],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        rc, out, err = run_aggregate(indir, outdir, "S2")
        assert rc == 0, err
        lines, data_lines = aggr_data_lines(outdir, "S2")
        assert len(data_lines) == 1, data_lines
        row = dict(zip(lines[0].split("\t"), data_lines[0].split("\t")))
        assert row["tool"].split(",") == ["circexplorer2", "find_circ"], row


def test_aggregate_failure_is_not_placeholder():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "in")
        outdir = os.path.join(td, "out")
        os.makedirs(outdir)
        make_aggregate_input(indir, "S1", {
            "circexplorer2": ["chr1\t520\t719\t+\t1"],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        # A stale output/placeholder must not survive a failed aggregation.
        write_file(os.path.join(outdir, "S1.aggr.txt"),
                   "No circRNAs detected for S1\n")
        fake_common = os.path.join(td, "fake_common.sh")
        write_file(fake_common, "#!/usr/bin/env bash\nexit 7\n")
        chmod_x(fake_common)
        rc, out, err = run_aggregate(indir, outdir, "S1", fake_common)
        assert rc != 0, out + err
        assert not os.path.exists(os.path.join(outdir, "S1.aggr.txt"))
        assert "common.py failed" in err, err


def test_dataset_zero_fills_comma_and_file_samples():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        os.makedirs(indir)
        write_file(
            os.path.join(indir, "S1.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n" +
            "chr1\t520\t719\t+\tG1\tcircexplorer2,find_circ\t1.5\tS1\n"
        )
        write_file(
            os.path.join(indir, "S2.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n"
        )
        sample_file = os.path.join(td, "samples.txt")
        write_file(sample_file, "S1\nS2\n")

        cases = [("comma", "S1,S2"), ("file", sample_file)]
        for name, arg in cases:
            outdir = os.path.join(td, "out_" + name)
            os.makedirs(outdir)
            rc, out, err = run_cmd([
                rscript(), AGG_DATASET_R, indir, outdir, arg
            ])
            assert rc == 0, name + ": " + err
            out_path = os.path.join(outdir, "results_circRNA.tsv.gz")
            assert os.path.exists(out_path), out_path
            with gzip.open(out_path, "rb") as handle:
                text = handle.read().decode("utf-8")
            lines = [ln for ln in text.splitlines() if ln.strip()]
            assert len(lines) == 2, (name, text)
            header = lines[0].split("\t")
            assert "S1" in header and "S2" in header, (name, header)
            row = dict(zip(header, lines[1].split("\t")))
            assert row["gene"] == "G1" and row["chrom"] == "chr1", row
            assert float(row["S1"]) == 1.5, row
            assert float(row["S2"]) == 0.0, row


def test_common_python_bare_path_with_equals():
    with tempfile.TemporaryDirectory() as td:
        bed = os.path.join(td, "a=b.bed")
        write_bed(bed, ["chr1\t100\t200\t+\t1"])
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "-t", "1", "-d", "0", bed
        ])
        assert rc == 0, err
        assert out.strip() == "chr1\t100\t200\t+", out

        # A METHOD=PATH spec whose path itself contains '=' still labels a method.
        bed_b = os.path.join(td, "other.bed")
        write_bed(bed_b, ["chr1\t100\t200\t+\t1"])
        rc, out, err = run_cmd([
            sys.executable, COMMON_PY, "-t", "2", "-d", "0",
            "toolA=" + bed, "toolB=" + bed_b
        ])
        assert rc == 0, err
        assert out.strip() == "chr1\t100\t200\t+", out


def test_aggregate_paths_with_spaces():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "My Project", "results")
        outdir = os.path.join(td, "My Project", "out")
        os.makedirs(outdir)
        sample = "S 1"
        make_aggregate_input(indir, sample, {
            "circexplorer2": ["chr1\t520\t719\t+\t1"],
            "find_circ": ["chr1\t520\t719\t+\t1"],
        })
        rc, out, err = run_aggregate(indir, outdir, sample)
        assert rc == 0, out + err
        lines, data_lines = aggr_data_lines(outdir, sample)
        assert len(data_lines) == 1, data_lines
        row = dict(zip(lines[0].split("\t"), data_lines[0].split("\t")))
        assert row["tool"].split(",") == ["circexplorer2", "find_circ"], row


def test_dataset_all_zero_keeps_sample_columns():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        os.makedirs(indir)
        for sample in ["S1", "S2"]:
            write_file(
                os.path.join(indir, "%s.aggr.txt" % sample),
                "\t".join(AGGR_HEADER) + "\n"
            )
        sample_file = os.path.join(td, "samples.txt")
        write_file(sample_file, "S1\nS2\n")

        for name, arg in [("comma", "S1,S2"), ("file", sample_file)]:
            outdir = os.path.join(td, "out_" + name)
            os.makedirs(outdir)
            rc, out, err = run_cmd([
                rscript(), AGG_DATASET_R, indir, outdir, arg
            ])
            assert rc == 0, name + ": " + err
            out_path = os.path.join(outdir, "results_circRNA.tsv.gz")
            assert os.path.exists(out_path), out_path
            with gzip.open(out_path, "rb") as handle:
                text = handle.read().decode("utf-8")
            lines = [ln for ln in text.splitlines() if ln.strip()]
            assert len(lines) == 1, (name, text)
            assert lines[0].split("\t") == [
                "id", "gene", "strand", "chrom", "startUpBSE", "endDownBSE",
                "tool", "S1", "S2"
            ], (name, lines[0])


def test_report_zero_rows_no_na():
    with tempfile.TemporaryDirectory() as td:
        indir = os.path.join(td, "results")
        os.makedirs(indir)
        write_file(
            os.path.join(indir, "S1.aggr.txt"),
            "\t".join(AGGR_HEADER) + "\n"
        )
        out_path = os.path.join(td, "report.html")
        rc, out, err = run_cmd([
            rscript(), REPORT_R, indir, out_path
        ])
        assert rc == 0, out + err
        assert os.path.exists(out_path)
        with open(out_path) as handle:
            html = handle.read()
        assert "Top circRNAs" in html
        assert "<td>NA</td>" not in html, html


def extract_shells(path):
    with open(path) as handle:
        text = handle.read()
    return re.findall(r'shell\s*=\s*"""(.*?)"""', text, re.S)


def test_all_rules_fail_loudly():
    rule_files = [
        os.path.join(REPO, "rules", "qc.oxoflow"),
        os.path.join(REPO, "rules", "callers.oxoflow"),
        os.path.join(REPO, "rules", "aggregation.oxoflow"),
        os.path.join(REPO, "rules", "report.oxoflow"),
    ]
    shells = []
    for path in rule_files:
        shells.extend(extract_shells(path))
    assert len(shells) == 9, "expected 9 rule shells, found %d" % len(shells)
    for shell in shells:
        assert "set -euo pipefail" in shell
        assert "touch {output" not in shell
        assert "No circRNAs detected for" not in shell


def test_aggregate_rule_crash_no_placeholder():
    shells = extract_shells(
        os.path.join(REPO, "rules", "aggregation.oxoflow")
    )
    shell = shells[0]
    replacements = {
        "{output[0]}": "results/SAMPLE01.aggr.txt",
        "{sample}": "SAMPLE01",
        "{config.gene_annotation}": GTF,
        "{config.chrom_filter}": "",
    }
    for key, value in replacements.items():
        shell = shell.replace(key, value)

    with tempfile.TemporaryDirectory() as td:
        os.makedirs(os.path.join(td, "results"))
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        fake_r = os.path.join(fakebin, "Rscript")
        write_file(fake_r, "#!/usr/bin/env bash\necho simulated-Rscript-crash >&2\nexit 3\n")
        chmod_x(fake_r)
        env = os.environ.copy()
        env["PATH"] = fakebin + os.pathsep + env.get("PATH", "")
        rc, out, err = run_cmd(["bash", "-c", shell], cwd=td, env=env)
        assert rc != 0, out + err
        assert not os.path.exists(os.path.join(td, "results", "SAMPLE01.aggr.txt"))
        for root, _dirs, files in os.walk(td):
            for fname in files:
                with open(os.path.join(root, fname), "rb") as handle:
                    data = handle.read().decode("utf-8", "replace")
                assert "No circRNAs detected for" not in data


def test_ciriquant_failure_and_legitimate_zero_paths():
    shell = extract_shells(
        os.path.join(REPO, "rules", "callers.oxoflow")
    )[0]
    replacements = {
        "{output[0]}": "results/SAMPLE01.CIRI.bed",
        "{sample}": "SAMPLE01",
        "{threads}": "2",
        "{config.reference_fasta}": "reference/genome.fa",
        "{config.gene_annotation}": "reference/genes.gtf",
        "{config.bwa_index}": "reference/bwa/genome.fa",
        "{config.hisat2_index}": "reference/hisat2/genome.fa",
        "{input[0]}": "trimmed/SAMPLE01_1.fastq.gz",
        "{input[1]}": "trimmed/SAMPLE01_2.fastq.gz",
    }
    for key, value in replacements.items():
        shell = shell.replace(key, value)

    with tempfile.TemporaryDirectory() as td:
        os.makedirs(os.path.join(td, "results"))
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        for name in ["bwa", "hisat2", "stringtie", "samtools"]:
            path = os.path.join(fakebin, name)
            if name == "bwa":
                write_file(path, "#!/usr/bin/env bash\nprintf '>read\\nACGT\\n'\n")
            else:
                write_file(path, "#!/usr/bin/env bash\nexit 0\n")
            chmod_x(path)
        conda_prefix = os.path.join(td, "conda")
        libs_dir = os.path.join(
            conda_prefix, "lib", "python2.7", "site-packages", "libs"
        )
        os.makedirs(libs_dir)
        ciri2 = os.path.join(libs_dir, "CIRI2.pl")
        write_file(ciri2, "#!/usr/bin/env bash\necho simulated-CIRI2-crash >&2\nexit 1\n")
        chmod_x(ciri2)

        env = os.environ.copy()
        env["PATH"] = fakebin + os.pathsep + env.get("PATH", "")
        env["CONDA_PREFIX"] = conda_prefix

        rc, out, err = run_cmd(["bash", "-c", shell], cwd=td, env=env)
        assert rc != 0, out + err
        assert not os.path.exists(
            os.path.join(td, "results", "SAMPLE01.CIRI.bed")
        ), "CIRI2 crash must not be masked by an empty BED"

        # Legitimate zero-junction path: CIRI2 succeeds with header only.
        zero_script = (
            "#!/usr/bin/env bash\n"
            "out=\"\"\n"
            "while [ $# -gt 0 ]; do\n"
            "  if [ \"$1\" = \"-O\" ]; then out=\"$2\"; shift 2; else shift; fi\n"
            "done\n"
            "printf 'junction\\n' > \"$out\"\n"
            "exit 0\n"
        )
        write_file(ciri2, zero_script)
        chmod_x(ciri2)
        rc, out, err = run_cmd(["bash", "-c", shell], cwd=td, env=env)
        assert rc == 0, out + err
        out_bed = os.path.join(td, "results", "SAMPLE01.CIRI.bed")
        assert os.path.exists(out_bed)
        assert os.path.getsize(out_bed) == 0


def main():
    tests = [
        test_common_python_distinct_methods,
        test_common_python_cli_labels,
        test_aggregate_same_caller_duplicates_rejected,
        test_aggregate_two_distinct_callers_count_one_passes,
        test_aggregate_failure_is_not_placeholder,
        test_dataset_zero_fills_comma_and_file_samples,
        test_common_python_bare_path_with_equals,
        test_aggregate_paths_with_spaces,
        test_dataset_all_zero_keeps_sample_columns,
        test_report_zero_rows_no_na,
        test_all_rules_fail_loudly,
        test_aggregate_rule_crash_no_placeholder,
        test_ciriquant_failure_and_legitimate_zero_paths,
    ]
    for test in tests:
        test()
        print("ok - %s" % test.__name__)
    print("PASS: %d offline scientific tests" % len(tests))


if __name__ == "__main__":
    main()
