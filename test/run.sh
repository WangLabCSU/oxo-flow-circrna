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

echo "==> offline scientific unit tests"
python3 "$REPO_ROOT/test/test_scientific.py"
python3 "$REPO_ROOT/test/test_regressions.py"
python3 "$REPO_ROOT/test/test_branches.py"

echo "PASS"
