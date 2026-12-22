#!/usr/bin/env bash
# Acceptance test: validate + lint + dry-run with synthetic fixtures,
# plus offline scientific unit tests.
set -euo pipefail

REPO_ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${OXO:-oxo-flow}
WORKDIR=$(mktemp -d "${TMPDIR:-/tmp}/circrna-test.XXXXXX")
cleanup() {
  rm -rf "$WORKDIR"
}
trap cleanup EXIT

# Run the engine checks in a temporary copy of the repo so the test never
# overwrites or deletes a user's raw/ inputs, results, or reference tree.
mkdir -p "$WORKDIR/repo"
for entry in "$REPO_ROOT"/* "$REPO_ROOT"/.[!.]* "$REPO_ROOT"/..?*; do
  [ -e "$entry" ] || continue
  base=$(basename "$entry")
  case "$base" in
    .git|raw|reference|results|trimmed|qc|aligned|.oxo-flow|evidence) continue ;;
  esac
  cp -R "$entry" "$WORKDIR/repo/"
done

cd "$WORKDIR/repo"
mkdir -p raw
cp test/fixtures/raw/*.fastq.gz raw/
# oxo-flow 0.37+ treats missing declared reference inputs as blocking errors
# during dry-run (0.36.1 only warned); stage minimal placeholders from the
# shipped fixtures so validate/lint/dry-run/debug run on a fresh clone.
mkdir -p reference
cp test/fixtures/reference/genome.fa reference/
cp test/fixtures/reference/genes.gtf reference/
cp test/fixtures/reference/hg38_ref.txt reference/

echo "==> validate"
"$OXO" validate circrna.oxoflow

echo "==> lint (errors fail, warnings ok)"
LINT_LOG="$WORKDIR/lint.txt"
LINT_RC=0
"$OXO" lint circrna.oxoflow > "$LINT_LOG" 2>&1 || LINT_RC=$?
cat "$LINT_LOG"
if [ "$LINT_RC" -ne 0 ]; then
  echo "lint: oxo-flow lint reported errors (engine exit code $LINT_RC) - failing"
  exit 1
fi
# Engine summary wording changed after 0.20.1: "N error(s)" became
# "Summary: N errors, ..." (seen under 0.30.1). Parse the count from either
# form instead of matching a literal phrase; fail closed when no
# machine-readable count is present at all.
LINT_ERRCOUNT=$(grep -m1 -oE "[0-9]+ error\(s\)|[0-9]+ errors?" "$LINT_LOG" | head -1 | grep -oE "[0-9]+" || true)
if [ -z "$LINT_ERRCOUNT" ]; then
  echo "lint: engine exit 0 but no parseable error count in summary - failing closed"
  exit 1
fi
if [ "$LINT_ERRCOUNT" -ne 0 ]; then
  echo "lint: $LINT_ERRCOUNT error(s) reported - failing"
  exit 1
fi
echo "lint: ok (engine exit $LINT_RC, summary error count $LINT_ERRCOUNT)"

echo "==> dry-run (samples and minimal reference placeholders from fixtures; index builds are planned)"
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
DRYRUN_LOG="$WORKDIR/dryrun.txt"
"$OXO" dry-run circrna.oxoflow > "$DRYRUN_LOG" 2>&1
grep -qE "would (execute|run)" "$DRYRUN_LOG"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug circrna.oxoflow 2>&1 | grep -q '{sample}' && { echo "unexpanded wildcards"; exit 1; } || true

echo "==> memory recipe guard (README 24G edits effective in dry-run + lint)"
python3 - "$WORKDIR/repo" "$DRYRUN_LOG" "$OXO" <<'PY'
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

repo = pathlib.Path(sys.argv[1])
baseline_dry = pathlib.Path(sys.argv[2]).read_text()
oxo = sys.argv[3]

def dry_memory(text, rule):
    lines = text.splitlines()
    start = None
    for i, line in enumerate(lines):
        if re.match(r"^\s*\d+\.\s+" + re.escape(rule) + r"\S", line):
            start = i + 1
            break
    assert start is not None, "no dry-run plan entry for %s" % rule
    for line in lines[start:]:
        if re.match(r"^\s*\d+\.\s+", line):
            break
        match = re.match(r"^\s+memory=(\S+)$", line)
        if match:
            return match.group(1)
    raise AssertionError("no memory line in dry-run plan for %s" % rule)

def run_engine(cwd, *args):
    proc = subprocess.run(
        [oxo, *args], cwd=cwd, capture_output=True, text=True, check=False)
    return proc.returncode, proc.stdout + proc.stderr

with tempfile.TemporaryDirectory(dir=repo.parent) as td:
    # Primary README recipe: ciriquant [rules.resources] memory and
    # circrna_finder rule-level memory -> 24G for both, lint 0 errors.
    work = pathlib.Path(td) / "primary"
    shutil.copytree(repo, work)
    rules = work / "rules" / "callers.oxoflow"
    text = rules.read_text()
    old_ciq = '[rules.resources]\nthreads = 8\nmemory = "32G"\ntime_limit = "2h"'
    new_ciq = '[rules.resources]\nthreads = 8\nmemory = "24G"\ntime_limit = "2h"'
    assert text.count(old_ciq) == 1, "ciriquant resources memory block changed"
    text = text.replace(old_ciq, new_ciq)
    old_finder = ('depends_on = ["fastp"]\nthreads = 8\nmemory = "32G"\n'
                  'description = "circRNA_finder detection with STAR"')
    new_finder = ('depends_on = ["fastp"]\nthreads = 8\nmemory = "24G"\n'
                  'description = "circRNA_finder detection with STAR"')
    assert text.count(old_finder) == 1, "circrna_finder inline memory changed"
    rules.write_text(text.replace(old_finder, new_finder))
    rc, out = run_engine(work, "dry-run", "circrna.oxoflow")
    assert rc == 0, out
    for rule in ("circrna_finder", "ciriquant"):
        assert dry_memory(baseline_dry, rule) == "32G", (
            "baseline dry-run unexpectedly not 32G for %s" % rule)
        assert dry_memory(out, rule) == "24G", (
            "README memory recipe did not make %s effective 24G" % rule)
    assert "memory=32G" not in out, "a rule still reports 32G after recipe"
    rc, lint = run_engine(work, "lint", "circrna.oxoflow")
    assert rc == 0, lint
    m = re.search(r"Summary:\s*(\d+) errors?", lint)
    if m is None:
        m = re.search(r"(\d+) error\(s\)", lint)
    assert m and int(m.group(1)) == 0, lint

    # Optional README recipe: remove inline circrna_finder keys and add a
    # [rules.resources] table -> effective 24G and no W025 for that rule.
    work = pathlib.Path(td) / "table"
    shutil.copytree(repo, work)
    rules = work / "rules" / "callers.oxoflow"
    text = rules.read_text()
    inline = ('depends_on = ["fastp"]\nthreads = 8\nmemory = "32G"\n'
              'description = "circRNA_finder detection with STAR"')
    assert text.count(inline) == 1, "circrna_finder inline keys changed"
    text = text.replace(
        inline,
        'depends_on = ["fastp"]\n'
        'description = "circRNA_finder detection with STAR"')
    tail = '\n[rules.environment]\nconda = "envs/circrna_finder.yaml"\n'
    assert text.count(tail) == 1, "circrna_finder environment table changed"
    text = text.replace(
        tail,
        '\n[rules.resources]\nthreads = 8\nmemory = "24G"\n' + tail)
    rules.write_text(text)
    rc, out = run_engine(work, "dry-run", "circrna.oxoflow")
    assert rc == 0, out
    assert dry_memory(out, "circrna_finder") == "24G", out
    assert dry_memory(out, "ciriquant") == "32G", out
    rc, lint = run_engine(work, "lint", "circrna.oxoflow")
    assert rc == 0, lint
    assert not re.search(r"W025[^\n]*\(rule: circrna_finder\)", lint), lint

    # README warning: adding [rules.resources] while keeping the inline 32G
    # key is a silent no-op (inline wins; dry-run still reports 32G).
    work = pathlib.Path(td) / "naive"
    shutil.copytree(repo, work)
    rules = work / "rules" / "callers.oxoflow"
    text = rules.read_text()
    tail = '\n[rules.environment]\nconda = "envs/circrna_finder.yaml"\n'
    assert text.count(tail) == 1, "circrna_finder environment table changed"
    text = text.replace(
        tail,
        '\n[rules.resources]\nthreads = 8\nmemory = "24G"\n' + tail)
    rules.write_text(text)
    rc, out = run_engine(work, "dry-run", "circrna.oxoflow")
    assert rc == 0, out
    assert dry_memory(out, "circrna_finder") == "32G", (
        "adding a table without removing inline memory unexpectedly took effect")
print("memory recipe guard: ok (primary and table recipes effective 24G; "
      "inline-precedence no-op confirmed; lint clean)")
PY

echo "==> offline scientific unit tests"
python3 "$REPO_ROOT/test/test_scientific.py"
python3 "$REPO_ROOT/test/test_regressions.py"
python3 "$REPO_ROOT/test/test_branches.py"

echo "PASS"
