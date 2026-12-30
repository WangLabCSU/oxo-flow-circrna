#!/usr/bin/env python3
"""Executed branch tests for oxo-flow-circrna rule shells.

Each caller/QC rule shell is expanded with the same placeholders the engine
substitutes and executed under `bash -c` with deterministic stub binaries
(plus real Rscript for the aggregation/report rules). Branches covered:
success/zero-result/empty-output/tool-crash/missing-output/stale cleanup.
"""
import gzip
import os
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_scientific import (  # noqa: E402
    REPO, GTF, COMMON_PY, run_cmd, rscript, write_file, write_bed,
    chmod_x, extract_shells,
)

QC = extract_shells(os.path.join(REPO, "rules", "qc.oxoflow"))
CALLERS = extract_shells(os.path.join(REPO, "rules", "callers.oxoflow"))
AGG = extract_shells(os.path.join(REPO, "rules", "aggregation.oxoflow"))
REPORT = extract_shells(os.path.join(REPO, "rules", "report.oxoflow"))


def expand(shell, replacements):
    for key, value in replacements.items():
        shell = shell.replace(key, str(value))
    assert "{sample}" not in shell, "unexpanded {sample} placeholder"
    assert "config." not in shell, "unexpanded config placeholder"
    return shell


def run_shell(shell, replacements, td, env=None, timeout=180):
    return run_cmd(["bash", "-c", expand(shell, replacements)],
                   cwd=td, env=env, timeout=timeout)


def stub(fakebin, name, body):
    path = os.path.join(fakebin, name)
    write_file(path, body)
    chmod_x(path)
    return path


def base_env(fakebin, log):
    env = os.environ.copy()
    env["PATH"] = fakebin + os.pathsep + env.get("PATH", "")
    env["STUB_LOG"] = log
    return env


def read_log(path):
    with open(path) as handle:
        return handle.read()


def test_fastp_and_multiqc_rule_branches():
    assert len(QC) == 2, len(QC)
    with tempfile.TemporaryDirectory() as td:
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        os.makedirs(os.path.join(td, "raw"))
        os.makedirs(os.path.join(td, "qc"))
        os.makedirs(os.path.join(td, "trimmed"))
        log = os.path.join(td, "stub.log")
        stub(fakebin, "fastp", """#!/usr/bin/env bash
echo "fastp|$*" >> "$STUB_LOG"
mode="${STUB_FASTP_MODE:-ok}"
if [ "$mode" = "crash" ]; then exit 7; fi
out1=""; out2=""; js=""; ht=""
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out1="$2"; shift 2;; -O) out2="$2"; shift 2;;
    --json) js="$2"; shift 2;; --html) ht="$2"; shift 2;;
    *) shift;;
  esac
done
if [ "$mode" = "empty" ]; then
  : > "$out1"; : > "$out2"; : > "$js"; : > "$ht"
else
  printf 't1\\n' > "$out1"; printf 't2\\n' > "$out2"
  printf '{}\\n' > "$js"; printf '<html/>\\n' > "$ht"
fi
""")
        stub(fakebin, "multiqc", """#!/usr/bin/env bash
echo "multiqc|$*" >> "$STUB_LOG"
out=""
while [ $# -gt 0 ]; do
  case "$1" in -o) out="$2"; shift 2;; *) shift;; esac
done
mode="${STUB_MULTIQC_MODE:-ok}"
if [ "$mode" = "crash" ]; then exit 9; fi
if [ "$mode" = "empty" ]; then exit 0; fi
printf '<html>multiqc</html>\\n' > "$out/multiqc_report.html"
""")
        env = base_env(fakebin, log)
        raw1 = os.path.join(td, "raw", "SAMPLE01_1.fastq.gz")
        raw2 = os.path.join(td, "raw", "SAMPLE01_2.fastq.gz")
        write_file(raw1, "raw1\n")
        write_file(raw2, "raw2\n")
        fastp_repl = {
            "{output[0]}": "trimmed/SAMPLE01_1.fastq.gz",
            "{output[1]}": "trimmed/SAMPLE01_2.fastq.gz",
            "{output[2]}": "qc/SAMPLE01_fastp.json",
            "{output[3]}": "qc/SAMPLE01_fastp.html",
            "{input[0]}": "raw/SAMPLE01_1.fastq.gz",
            "{input[1]}": "raw/SAMPLE01_2.fastq.gz",
            "{threads}": "2",
            "{sample}": "SAMPLE01",
        }
        for out in fastp_repl.values():
            if out.startswith(("trimmed/", "qc/")):
                write_file(os.path.join(td, out), "stale\n")
        rc, out, err = run_shell(QC[0], fastp_repl, td, env)
        assert rc == 0, out + err
        for out in fastp_repl.values():
            if out.startswith(("trimmed/", "qc/")):
                assert os.path.getsize(os.path.join(td, out)) > 0, out
        flog = read_log(log)
        for flag in ["--qualified_quality_phred 20", "--length_required 50",
                     "--detect_adapter_for_pe", "--thread 2",
                     "-i raw/SAMPLE01_1.fastq.gz",
                     "-o trimmed/SAMPLE01_1.fastq.gz"]:
            assert flag in flog, (flag, flog)

        for out in fastp_repl.values():
            if out.startswith(("trimmed/", "qc/")):
                write_file(os.path.join(td, out), "stale\n")
        env_crash = env.copy()
        env_crash["STUB_FASTP_MODE"] = "crash"
        rc, out, err = run_shell(QC[0], fastp_repl, td, env_crash)
        assert rc != 0, out + err
        for out in fastp_repl.values():
            if out.startswith(("trimmed/", "qc/")):
                assert not os.path.exists(os.path.join(td, out)), out

        env_empty = env.copy()
        env_empty["STUB_FASTP_MODE"] = "empty"
        rc, out, err = run_shell(QC[0], fastp_repl, td, env_empty)
        assert rc != 0 and "did not produce expected output" in err, out + err

        mq_repl = {"{output[0]}": "results/multiqc_report.html",
                   "{sample}": "SAMPLE01"}
        for f in ["SAMPLE01_1.fastq.gz", "SAMPLE01_2.fastq.gz"]:
            write_file(os.path.join(td, "trimmed", f), "trim\n")
        rc, out, err = run_shell(QC[1], mq_repl, td, env)
        assert rc == 0, out + err
        assert os.path.getsize(
            os.path.join(td, "results", "multiqc_report.html")) > 0
        assert "multiqc|qc/ -o results/ --force" in read_log(log)

        write_file(os.path.join(td, "results", "multiqc_report.html"),
                   "stale\n")
        env_crash = env.copy()
        env_crash["STUB_MULTIQC_MODE"] = "crash"
        rc, out, err = run_shell(QC[1], mq_repl, td, env_crash)
        assert rc != 0 and not os.path.exists(
            os.path.join(td, "results", "multiqc_report.html")), out + err
        env_empty = env.copy()
        env_empty["STUB_MULTIQC_MODE"] = "empty"
        rc, out, err = run_shell(QC[1], mq_repl, td, env_empty)
        assert rc != 0 and "did not produce expected output" in err, out + err


def test_circexplorer2_rule_branches():
    assert len(CALLERS) == 4, len(CALLERS)
    with tempfile.TemporaryDirectory() as td:
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        os.makedirs(os.path.join(td, "results"))
        log = os.path.join(td, "stub.log")
        stub(fakebin, "bwa", """#!/usr/bin/env bash
echo "bwa|$*" >> "$STUB_LOG"
mode="${STUB_BWA_MODE:-ok}"
if [ "$mode" = "crash" ]; then exit 6; fi
if [ "$mode" = "empty" ]; then exit 0; fi
printf '@HD\\tVN:1.6\\nr\\t0\\tchr1\\t1\\t60\\t4M\\t*\\t0\\t0\\tACGT\\tIIII\\n'
""")
        stub(fakebin, "CIRCexplorer2", """#!/usr/bin/env bash
echo "CIRCexplorer2|$*" >> "$STUB_LOG"
sub="$1"; shift
if [ "$sub" = "parse" ]; then
  out=""
  while [ $# -gt 0 ]; do
    case "$1" in -b) out="$2"; shift 2;; *) shift;; esac
  done
  case "${STUB_CE_MODE:-ok}" in
    crash) exit 4;;
    zero) : > "$out";;
    nofile) exit 0;;
    ok) printf 'header\\nrow1\\n' > "$out";;
  esac
elif [ "$sub" = "annotate" ]; then
  out=""
  while [ $# -gt 0 ]; do
    case "$1" in -o) out="$2"; shift 2;; *) shift;; esac
  done
  case "${STUB_CE_ANNOT_MODE:-ok}" in
    crash) exit 5;;
    missing) exit 0;;
    ok)
      # Real CIRCexplorer2 annotate (fix_fusion) writes BED rows with NO header:
      # 18 columns, $6=strand, $13=read count. Single-row case exercises the
      # first (and only) row preservation requirement.
      printf 'chr1\\t100\\t200\\tcircular_RNA/7\\t7\\t+\\t100\\t100\\t0,0,0\\t1\\t100,\\t0,\\t7\\tcircRNA\\tG1\\tG1_t1\\t1\\tNone|None\\n' > "$out"
      ;;
    multi)
      # Two headerless rows: the first row must survive and stay first.
      printf 'chr1\\t100\\t200\\tcircular_RNA/7\\t7\\t+\\t100\\t100\\t0,0,0\\t1\\t100,\\t0,\\t7\\tcircRNA\\tG1\\tG1_t1\\t1\\tNone|None\\n' > "$out"
      printf 'chr1\\t300\\t400\\tcircular_RNA/3\\t3\\t-\\t300\\t300\\t0,0,0\\t1\\t100,\\t0,\\t3\\tcircRNA\\tG2\\tG2_t1\\t1\\tNone|None\\n' >> "$out"
      ;;
  esac
fi
""")
        env = base_env(fakebin, log)
        repl = {
            "{output[0]}": "results/SAMPLE01.circexplorer2.bed",
            "{sample}": "SAMPLE01",
            "{threads}": "2",
            "{config.reference_dir}": "reference",
            "{config.reference_fasta}": "reference/genome.fa",
            "{config.bwa_index}": "reference/bwa/genome.fa",
            "{input[0]}": "trimmed/SAMPLE01_1.fastq.gz",
            "{input[1]}": "trimmed/SAMPLE01_2.fastq.gz",
        }
        out_bed = os.path.join(td, "results", "SAMPLE01.circexplorer2.bed")
        write_file(out_bed, "stale\n")
        env_zero = env.copy()
        env_zero["STUB_CE_MODE"] = "zero"
        rc, out, err = run_shell(CALLERS[1], repl, td, env_zero)
        assert rc == 0, out + err
        assert os.path.exists(out_bed) and os.path.getsize(out_bed) == 0
        assert "CIRCexplorer2|parse" in read_log(log)
        assert "CIRCexplorer2|annotate" not in read_log(log)

        write_file(out_bed, "stale\n")
        rc, out, err = run_shell(CALLERS[1], repl, td, env)
        assert rc == 0, out + err
        with open(out_bed) as handle:
            assert handle.read() == "chr1\t100\t200\t+\t7\n"
        assert "CIRCexplorer2|annotate" in read_log(log)

        # Multi-row headerless output: first row preserved, in order.
        write_file(out_bed, "stale\n")
        e_multi = env.copy()
        e_multi["STUB_CE_ANNOT_MODE"] = "multi"
        rc, out, err = run_shell(CALLERS[1], repl, td, e_multi)
        assert rc == 0, out + err
        with open(out_bed) as handle:
            assert handle.read() == (
                "chr1\t100\t200\t+\t7\n"
                "chr1\t300\t400\t-\t3\n"
            )

        # Mutation guard: reverting the headerless filter to the old NR>1
        # header-skip drops the first (only) row, proving the assertions above
        # detect that regression.
        mutated = CALLERS[1].replace(
            "'NF > 0 && $0 !~ /^#/ {print $1,$2,$3,$6,$13}'",
            "'NR>1 {print $1,$2,$3,$6,$13}'",
        )
        assert mutated != CALLERS[1], "mutation guard did not match shell"
        write_file(out_bed, "stale\n")
        rc, out, err = run_shell(mutated, repl, td, env)
        assert rc == 0, out + err
        assert os.path.getsize(out_bed) == 0, (
            "mutation guard: old NR>1 filter should drop the headerless "
            "first/only row"
        )

        for key, value in [("STUB_CE_MODE", "nofile")]:
            write_file(out_bed, "stale\n")
            e = env.copy()
            e[key] = value
            rc, out, err = run_shell(CALLERS[1], repl, td, e)
            assert rc != 0 and "did not create" in err, out + err
            assert not os.path.exists(out_bed)

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_CE_MODE"] = "crash"
        rc, out, err = run_shell(CALLERS[1], repl, td, e)
        assert rc != 0 and not os.path.exists(out_bed), out + err

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_CE_ANNOT_MODE"] = "missing"
        rc, out, err = run_shell(CALLERS[1], repl, td, e)
        assert rc != 0 and "did not create" in err, out + err
        assert not os.path.exists(out_bed)

        e = env.copy()
        e["STUB_CE_ANNOT_MODE"] = "crash"
        rc, out, err = run_shell(CALLERS[1], repl, td, e)
        assert rc != 0, out + err

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_BWA_MODE"] = "empty"
        rc, out, err = run_shell(CALLERS[1], repl, td, e)
        assert rc != 0 and "bwa mem produced no SAM" in err, out + err
        assert not os.path.exists(out_bed)
        e["STUB_BWA_MODE"] = "crash"
        rc, out, err = run_shell(CALLERS[1], repl, td, e)
        assert rc != 0, out + err


def test_find_circ_rule_branches():
    with tempfile.TemporaryDirectory() as td:
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        os.makedirs(os.path.join(td, "results"))
        log = os.path.join(td, "stub.log")
        stub(fakebin, "bowtie2", """#!/usr/bin/env bash
echo "bowtie2|$*" >> "$STUB_LOG"
mode="${STUB_BOWTIE2_MODE:-ok}"
case " $* " in
  *" -1 "*)
    if [ "$mode" = "crash1" ]; then exit 6; fi
    printf '@HD\\tVN:1.6\\nr1\\t0\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\tACGT\\tIIII\\n'
    ;;
  *)
    if [ "$mode" = "crash2" ]; then exit 7; fi
    printf 'r2\\t4\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\tACGT\\tIIII\\n'
    ;;
esac
""")
        stub(fakebin, "samtools", """#!/usr/bin/env bash
echo "samtools|$*" >> "$STUB_LOG"
sub="$1"; shift
case "$sub" in
  sort)
    out=""
    while [ $# -gt 0 ]; do
      case "$1" in -o) out="$2"; shift 2;; *) shift;; esac
    done
    if [ "${STUB_SAMTOOLS_SORT_MODE:-ok}" = "crash" ]; then exit 8; fi
    cat > "$out"
    ;;
  index) exit 0;;
  view) printf 'dummy-bam\\n';;
esac
""")
        stub(fakebin, "unmapped2anchors.py", """#!/usr/bin/env bash
echo "unmapped2anchors|$*" >> "$STUB_LOG"
if [ "${STUB_ANCHORS_MODE:-ok}" = "empty" ]; then exit 0; fi
printf '@r\\nACGT\\n+\\nIIII\\n'
""")
        stub(fakebin, "find_circ.py", """#!/usr/bin/env bash
echo "find_circ|$*" >> "$STUB_LOG"
if [ ! -t 0 ]; then cat > /dev/null; fi
case "${STUB_FINDCIRC_MODE:-ok}" in
  crash) exit 9;;
  empty) exit 0;;
  chrmonly)
    printf 'chrM\\t300\\t400\\t2\\t9\\t-\\tCIRCULAR\\tfoo\\tUNAMBIGUOUS_BP\\tANCHOR_UNIQUE\\n'
    ;;
  ok)
    printf 'chr1\\t100\\t200\\t5\\t7\\t+\\tCIRCULAR\\tfoo\\tUNAMBIGUOUS_BP\\tANCHOR_UNIQUE\\n'
    printf 'chrM\\t300\\t400\\t2\\t9\\t-\\tCIRCULAR\\tfoo\\tUNAMBIGUOUS_BP\\tANCHOR_UNIQUE\\n'
    printf 'chr1\\t900\\t950\\t1\\t1\\t+\\tLINEAR\\tfoo\\tUNAMBIGUOUS_BP\\tANCHOR_UNIQUE\\n'
    ;;
esac
""")
        stub(fakebin, "maxlength.py", """#!/usr/bin/env bash
echo "maxlength|$*" >> "$STUB_LOG"
cat
""")
        env = base_env(fakebin, log)
        repl = {
            "{output[0]}": "results/SAMPLE01.find_circ.bed",
            "{sample}": "SAMPLE01",
            "{threads}": "2",
            "{config.reference_fasta}": "reference/genome.fa",
            "{config.bowtie2_index}": "reference/bowtie2/genome.fa",
            "{input[0]}": "trimmed/SAMPLE01_1.fastq.gz",
            "{input[1]}": "trimmed/SAMPLE01_2.fastq.gz",
        }
        out_bed = os.path.join(td, "results", "SAMPLE01.find_circ.bed")
        write_file(out_bed, "stale\n")
        rc, out, err = run_shell(CALLERS[2], repl, td, env)
        assert rc == 0, out + err
        with open(out_bed) as handle:
            assert handle.read() == "chr1\t100\t200\t+\t7\t5\n"
        flog = read_log(log)
        assert "unmapped2anchors|" in flog and "find_circ|" in flog
        assert "maxlength|100000" in flog and " -U " in flog

        for mode in ["empty", "chrmonly"]:
            write_file(out_bed, "stale\n")
            e = env.copy()
            e["STUB_FINDCIRC_MODE"] = mode
            rc, out, err = run_shell(CALLERS[2], repl, td, e)
            assert rc == 0, out + err
            assert os.path.exists(out_bed) and os.path.getsize(out_bed) == 0

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_ANCHORS_MODE"] = "empty"
        rc, out, err = run_shell(CALLERS[2], repl, td, e)
        assert rc == 0, out + err
        assert os.path.getsize(out_bed) == 0
        assert "find_circ|" not in read_log(log).split("unmapped2anchors")[-1]

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_FINDCIRC_MODE"] = "empty"
        rc, out, err = run_shell(CALLERS[2], repl, td, e)
        assert rc == 0, out + err
        assert os.path.getsize(out_bed) == 0

        for key, value, msg in [
            ("STUB_BOWTIE2_MODE", "crash1", "bowtie2"),
            ("STUB_SAMTOOLS_SORT_MODE", "crash", "sort"),
            ("STUB_FINDCIRC_MODE", "crash", "find_circ"),
            ("STUB_BOWTIE2_MODE", "crash2", "bowtie2"),
        ]:
            write_file(out_bed, "stale\n")
            e = env.copy()
            e[key] = value
            rc, out, err = run_shell(CALLERS[2], repl, td, e)
            assert rc != 0, (key, value, out, err)
            assert not os.path.exists(out_bed), (key, value)


def test_circrna_finder_rule_branches():
    with tempfile.TemporaryDirectory() as td:
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        os.makedirs(os.path.join(td, "results"))
        log = os.path.join(td, "stub.log")
        stub(fakebin, "STAR", """#!/usr/bin/env bash
echo "STAR|$*" >> "$STUB_LOG"
prefix=""
while [ $# -gt 0 ]; do
  case "$1" in --outFileNamePrefix) prefix="$2"; shift 2;; *) shift;; esac
done
printf 'log\\n' > "${prefix}Log.final.out"
case "${STUB_STAR_MODE:-junction}" in
  fail) exit 8;;
  nolog) rm -f "${prefix}Log.final.out"; exit 0;;
  nojunction) rm -f "${prefix}Chimeric.out.junction";;
  emptyjunction) : > "${prefix}Chimeric.out.junction";;
  junction) printf 'junction\\n' > "${prefix}Chimeric.out.junction";;
esac
""")
        stub(fakebin, "postProcessStarAlignment.pl", """#!/usr/bin/env bash
echo "postProcess|$*" >> "$STUB_LOG"
starDir=""; outDir=""
while [ $# -gt 0 ]; do
  case "$1" in
    --starDir) starDir="$2"; shift 2;;
    --outDir) outDir="$2"; shift 2;;
    *) shift;;
  esac
done
case "${STUB_POST_MODE:-ok}" in
  crash) exit 10;;
  missing) exit 0;;
  ok)
    base=$(basename "${starDir%/}")
    sample="${base%.circRNA_finder}"
    printf 'chr1\\t100\\t200\\t4\\t9\\t+\\textra\\n' > "${outDir%/}/${sample}.filteredJunctions.bed"
    ;;
esac
""")
        env = base_env(fakebin, log)
        repl = {
            "{output[0]}": "results/SAMPLE01.circRNA_finder.bed",
            "{sample}": "SAMPLE01",
            "{threads}": "2",
            "{config.star_index}": "reference/star",
            "{input[0]}": "trimmed/SAMPLE01_1.fastq.gz",
            "{input[1]}": "trimmed/SAMPLE01_2.fastq.gz",
        }
        out_bed = os.path.join(td, "results", "SAMPLE01.circRNA_finder.bed")
        write_file(out_bed, "stale\n")
        rc, out, err = run_shell(CALLERS[3], repl, td, env)
        assert rc == 0, out + err
        with open(out_bed) as handle:
            assert handle.read() == "chr1\t100\t200\t+\t9\n"
        flog = read_log(log)
        assert "STAR|" in flog and "postProcess|" in flog
        # Expanded STAR command must match upstream circRNA_finder
        # runStar.pl defaults (1 Mb intron cap, 0.02 relative mismatch,
        # two-pass mode), not the earlier port deviations.
        for flag in ["--chimSegmentMin 20", "--chimScoreMin 1",
                     "--alignIntronMax 1000000",
                     "--outFilterMismatchNoverReadLmax 0.02",
                     "--alignTranscriptsPerReadNmax 100000",
                     "--twopassMode Basic", "--outFilterMultimapNmax 2"]:
            assert flag in flog, (flag, flog)
        assert "--alignIntronMax 100000 " not in flog, flog
        assert "--outFilterMismatchNmax" not in flog, flog

        for mode in ["nojunction", "emptyjunction"]:
            write_file(out_bed, "stale\n")
            e = env.copy()
            e["STUB_STAR_MODE"] = mode
            rc, out, err = run_shell(CALLERS[3], repl, td, e)
            assert rc == 0, out + err
            assert os.path.getsize(out_bed) == 0
            assert "postProcess|" not in read_log(log).split("STAR|")[-1]

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_STAR_MODE"] = "fail"
        rc, out, err = run_shell(CALLERS[3], repl, td, e)
        assert rc != 0 and not os.path.exists(out_bed), out + err
        e["STUB_STAR_MODE"] = "nolog"
        rc, out, err = run_shell(CALLERS[3], repl, td, e)
        assert rc != 0 and "did not create" in err, out + err

        write_file(out_bed, "stale\n")
        e = env.copy()
        e["STUB_POST_MODE"] = "missing"
        rc, out, err = run_shell(CALLERS[3], repl, td, e)
        assert rc != 0 and "did not create" in err, out + err
        assert not os.path.exists(out_bed)
        e["STUB_POST_MODE"] = "crash"
        write_file(out_bed, "stale\n")
        rc, out, err = run_shell(CALLERS[3], repl, td, e)
        assert rc != 0 and not os.path.exists(out_bed), out + err


def test_ciriquant_rule_branches():
    with tempfile.TemporaryDirectory() as td:
        fakebin = os.path.join(td, "fakebin")
        os.makedirs(fakebin)
        os.makedirs(os.path.join(td, "results"))
        log = os.path.join(td, "stub.log")
        stub(fakebin, "bwa", """#!/usr/bin/env bash
echo "bwa|$*" >> "$STUB_LOG"
case "${STUB_BWA_MODE:-ok}" in
  crash) exit 6;;
  empty) exit 0;;
esac
printf '@HD\\tVN:1.6\\nr\\t0\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\tACGT\\tIIII\\n'
""")
        for name in ["hisat2", "stringtie", "samtools"]:
            stub(fakebin, name, """#!/usr/bin/env bash
echo "%s|$*" >> "$STUB_LOG"
exit 0
""" % name)
        stub(fakebin, "CIRIquant", """#!/usr/bin/env bash
echo "CIRIquant|$*" >> "$STUB_LOG"
outdir=""; prefix=""
while [ $# -gt 0 ]; do
  case "$1" in
    -o) outdir="$2"; shift 2;;
    -p) prefix="$2"; shift 2;;
    *) shift;;
  esac
done
case "${STUB_CIRIQUANT_MODE:-fuse}" in
  crash) exit 9;;
  missing) exit 0;;
  empty) printf '##header\\n' > "$outdir/$prefix.gtf";;
  fuse)
    printf 'chr1\\tCIRIquant\\tcircRNA\\t201\\t300\\t.\\t+\\t.\\tgene_id\\tx\\tx\\tx\\tx\\t12.5\\tx\\tx\\tx\\tx\\tx\\tGeneA\\tx\\tGeneB\\n' > "$outdir/$prefix.gtf"
    ;;
esac
""")
        conda_prefix = os.path.join(td, "conda")
        libs = os.path.join(conda_prefix, "lib", "python2.7",
                            "site-packages", "libs")
        os.makedirs(libs)
        ciri2 = os.path.join(libs, "CIRI2.pl")
        write_file(ciri2, """#!/usr/bin/env bash
echo "CIRI2|$*" >> "$STUB_LOG"
out=""
while [ $# -gt 0 ]; do
  case "$1" in -O) out="$2"; shift 2;; *) shift;; esac
done
case "${STUB_CIRI2_MODE:-fuse}" in
  zero) printf 'junction\\n' > "$out";;
  fuse) printf 'header\\n' > "$out"; printf 'j1\\tdata\\n' >> "$out";;
  crash) exit 1;;
  nofile) exit 0;;
esac
""")
        chmod_x(ciri2)
        env = base_env(fakebin, log)
        env["CONDA_PREFIX"] = conda_prefix
        repl = {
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
        out_bed = os.path.join(td, "results", "SAMPLE01.CIRI.bed")

        def run_case(label, **modes):
            e = env.copy()
            e["STUB_LOG"] = os.path.join(td, "log_%s.txt" % label)
            e.update(modes)
            return run_shell(CALLERS[0], repl, td, e), e["STUB_LOG"]

        write_file(out_bed, "stale\n")
        (rc, out, err), clog = run_case("fuse")
        assert rc == 0, out + err
        with open(out_bed) as handle:
            assert handle.read() == "chr1\t200\t300\t+\tGeneA\tGeneB\t12\n"
        flog = read_log(clog)
        assert "CIRI2|" in flog and "CIRIquant|" in flog
        assert "hisat2" not in flog and "stringtie" not in flog

        write_file(out_bed, "stale\n")
        (rc, out, err), clog = run_case("zero", STUB_CIRI2_MODE="zero")
        assert rc == 0, out + err
        assert os.path.exists(out_bed) and os.path.getsize(out_bed) == 0
        flog = read_log(clog)
        assert "CIRI2|" in flog and "CIRIquant|" not in flog

        write_file(out_bed, "stale\n")
        (rc, out, err), clog = run_case(
            "emptygtf", STUB_CIRIQUANT_MODE="empty")
        assert rc == 0, out + err
        assert os.path.getsize(out_bed) == 0
        assert "zero circRNAs" in err, out + err

        for label, modes, expected_err in [
            ("missinggtf", {"STUB_CIRIQUANT_MODE": "missing"},
             "did not create"),
            ("crashciq", {"STUB_CIRIQUANT_MODE": "crash"}, ""),
            ("bwaempty", {"STUB_BWA_MODE": "empty"},
             "bwa mem produced no SAM"),
            ("bwacrash", {"STUB_BWA_MODE": "crash"}, ""),
            ("ciri2crash", {"STUB_CIRI2_MODE": "crash"}, ""),
            ("ciri2nofile", {"STUB_CIRI2_MODE": "nofile"},
             "did not create"),
        ]:
            write_file(out_bed, "stale\n")
            (rc, out, err), clog = run_case(label, **modes)
            assert rc != 0, (label, out, err)
            assert not os.path.exists(out_bed), label
            if expected_err:
                assert expected_err in err, (label, err)

        os.chmod(ciri2, 0o644)
        (rc, out, err), clog = run_case("noexec")
        assert rc != 0 and "not found or not executable" in err, out + err


def test_aggregation_and_report_rule_shells():
    assert len(AGG) == 2 and len(REPORT) == 1, (len(AGG), len(REPORT))
    with tempfile.TemporaryDirectory() as td:
        os.symlink(os.path.join(REPO, "scripts"),
                   os.path.join(td, "scripts"))
        results = os.path.join(td, "results")
        os.makedirs(results)
        real_env = os.environ.copy()
        rbindir = os.path.dirname(rscript())
        real_env["PATH"] = rbindir + os.pathsep + real_env.get("PATH", "")

        write_bed(os.path.join(results, "SAMPLE01.circexplorer2.bed"), [
            "chr1\t520\t719\t+\t1",
            "chr1\t10\t90\t+\t2",
            "chrM\t10\t90\t+\t4",
        ])
        write_bed(os.path.join(results, "SAMPLE01.find_circ.bed"), [
            "chr1\t520\t719\t+\t1",
            "chr1\t10\t90\t+\t4",
            "chrM\t10\t90\t+\t6",
        ])
        write_bed(os.path.join(results, "SAMPLE01.CIRI.bed"), [])
        write_bed(os.path.join(results, "SAMPLE01.circRNA_finder.bed"), [])

        agg_repl = {
            "{output[0]}": "results/SAMPLE01.aggr.txt",
            "{sample}": "SAMPLE01",
            "{config.gene_annotation}": GTF,
            "{config.chrom_filter}": "",
        }
        out_aggr = os.path.join(results, "SAMPLE01.aggr.txt")
        write_file(out_aggr, "stale\n")
        rc, out, err = run_shell(AGG[0], agg_repl, td, real_env)
        assert rc == 0, out + err
        with open(out_aggr) as handle:
            text = handle.read()
        assert "chrM\t10\t90\t+\t.\tcircexplorer2,find_circ\t5" in text, text
        assert "chr1\t520\t719\t+\tG1\tcircexplorer2,find_circ\t1" in text, text
        assert len([ln for ln in text.splitlines() if ln.strip()]) == 4, text
        assert os.path.getsize(
            os.path.join(results, "SAMPLE01_aggregate.log")) > 0

        # Config-wired chrom_filter allowlist reaches aggregate_beds.R.
        filter_repl = dict(agg_repl)
        filter_repl["{config.chrom_filter}"] = "chr1"
        rc, out, err = run_shell(AGG[0], filter_repl, td, real_env)
        assert rc == 0, out + err
        with open(out_aggr) as handle:
            filtered = handle.read()
        assert "chrM" not in filtered, filtered
        assert len([ln for ln in filtered.splitlines() if ln.strip()]) == 3
        rc, out, err = run_shell(AGG[0], agg_repl, td, real_env)
        assert rc == 0, out + err

        write_file(os.path.join(results, "SAMPLE02.aggr.txt"),
                   "chr\tstart\tend\tstrand\tgene\ttool\tcount\tsample\n")
        ds_repl = {
            "{output[0]}": "results/results_circRNA.tsv.gz",
            "{config.samples_list}": "SAMPLE01,SAMPLE02",
        }
        ds_out = os.path.join(results, "results_circRNA.tsv.gz")
        write_file(ds_out, "stale\n")
        rc, out, err = run_shell(AGG[1], ds_repl, td, real_env)
        assert rc == 0, out + err
        with gzip.open(ds_out, "rt") as handle:
            ds_lines = [ln for ln in handle.read().splitlines() if ln.strip()]
        header = ds_lines[0].split("\t")
        assert header[-2:] == ["SAMPLE01", "SAMPLE02"], header
        assert all("four_methods" not in ln for ln in ds_lines)
        assert any(
            "\tcircexplorer2,find_circ\t" in ln + "\t" and
            "G1:+:chr1:520:719" in ln for ln in ds_lines
        ), ds_lines
        assert os.path.getsize(
            os.path.join(results, "dataset_aggregate.log")) > 0

        rep_repl = {
            "{output[0]}": "results/circrna_report.html",
            "{config.samples_list}": "SAMPLE01,SAMPLE02",
        }
        rep_out = os.path.join(results, "circrna_report.html")
        write_file(rep_out, "stale\n")
        rc, out, err = run_shell(REPORT[0], rep_repl, td, real_env)
        assert rc == 0, out + err
        with open(rep_out) as handle:
            html = handle.read()
        assert "<td>G1</td><td>chr1</td><td>520</td><td>719</td>" in html
        # SAMPLE02 is header-only zero-call: both samples count, and the
        # SAMPLE01 loci (counts 1, 3, 5) average to 0.5, 1.5, 2.5.
        assert "<h3>2</h3><p>Samples</p>" in html
        assert "<h3>3</h3><p>Total circRNAs</p>" in html
        assert "<td>0.5</td>" in html and "<td>2.5</td>" in html
        assert "Report generated" not in html
        assert os.path.getsize(os.path.join(results, "report.log")) > 0

        # Failure injection for the three R rule shells: nonzero Rscript must
        # fail closed and leave no stale output.
        fakebin_crash = os.path.join(td, "fakebin_crash")
        os.makedirs(fakebin_crash)
        stub(fakebin_crash, "Rscript",
             "#!/usr/bin/env bash\necho simulated-Rscript-crash >&2\nexit 3\n")
        env_crash = os.environ.copy()
        env_crash["PATH"] = fakebin_crash + os.pathsep + rbindir + os.pathsep + \
            env_crash.get("PATH", "")
        for shell, repl, out_path in [
            (AGG[0], agg_repl, out_aggr),
            (AGG[1], ds_repl, ds_out),
            (REPORT[0], rep_repl, rep_out),
        ]:
            write_file(out_path, "stale\n")
            rc, out, err = run_shell(shell, repl, td, env_crash)
            assert rc != 0, (out, err)
            assert not os.path.exists(out_path), out_path

        # Rscript exit 0 without writing the declared output must also fail.
        fakebin_noop = os.path.join(td, "fakebin_noop")
        os.makedirs(fakebin_noop)
        stub(fakebin_noop, "Rscript", "#!/usr/bin/env bash\nexit 0\n")
        env_noop = os.environ.copy()
        env_noop["PATH"] = fakebin_noop + os.pathsep + rbindir + os.pathsep + \
            env_noop.get("PATH", "")
        for shell, repl, out_path in [
            (AGG[0], agg_repl, out_aggr),
            (AGG[1], ds_repl, ds_out),
            (REPORT[0], rep_repl, rep_out),
        ]:
            write_file(out_path, "stale\n")
            rc, out, err = run_shell(shell, repl, td, env_noop)
            assert rc != 0 and "did not produce expected output" in err, (
                out + err)
            assert not os.path.exists(out_path), out_path


def main():
    tests = [
        test_fastp_and_multiqc_rule_branches,
        test_circexplorer2_rule_branches,
        test_find_circ_rule_branches,
        test_circrna_finder_rule_branches,
        test_ciriquant_rule_branches,
        test_aggregation_and_report_rule_shells,
    ]
    for test in tests:
        test()
        print("ok - %s" % test.__name__)
    print("PASS: %d branch tests" % len(tests))


if __name__ == "__main__":
    main()
