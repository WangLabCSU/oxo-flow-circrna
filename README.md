# oxo-flow-circrna — circRNA detection: four callers with ensemble aggregation

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-circrna-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-circrna-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

circRNA detection pipeline built on [oxo-flow](https://github.com/Traitome/oxo-flow):
four independent callers (CIRIquant, CIRCexplorer2, find_circ, circRNA_finder)
with same-strand ensemble aggregation, auto-built indexes, and HTML/MultiQC reports.

> ✦ Original workflow — part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

## Quick Start (4 steps)

**hg38 only:** this workflow requires an hg38 reference (`genome.fa`, `genes.gtf`,
and `hg38_ref.txt`; see [Reference Data](#reference-data)).

```bash
# 1. Put reference files in ./reference/ (or set reference_dir in circrna.oxoflow):
#      reference/genome.fa        hg38 FASTA (required)
#      reference/genes.gtf        matching GTF annotation (required)
#      reference/hg38_ref.txt     CIRCexplorer2 UCSC genePred reference (required;
#                                 fetch_ucsc.py hg38 > reference/hg38_ref.txt)
#    genome.fa.fai is optional (create with `samtools faidx reference/genome.fa`).
#    Index subdirectories (bwa/, bowtie2/, hisat2/, star/) may be absent and are
#    auto-built on first run.

# 2. Place paired FASTQ files in raw/
#    raw/SAMPLE_01_1.fastq.gz, raw/SAMPLE_01_2.fastq.gz, ...

# 3. Validate and preview the plan (optional but recommended)
oxo-flow validate circrna.oxoflow
oxo-flow dry-run circrna.oxoflow

# 4. Run — missing indexes and conda environments are auto-built on first run
oxo-flow run circrna.oxoflow -j 16
```

No CSV files and no setup script are required; samples are auto-discovered
from `raw/`.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow ≥ 0.36.1** (tested with 0.36.1 and 0.37.0; the CI
acceptance test runs both). Release binary (recommended; pinned to the
tested v0.36.1 asset with SHA-256):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.36.1 (0.37.0 is also tested by CI)
```

Alternative: `conda install -c bioconda oxo-flow-cli` (may lag behind releases;
verify `oxo-flow --version` is >= 0.36.1). Other platform binaries are on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/WangLabCSU/oxo-flow-circrna.git
cd oxo-flow-circrna
```

Run commands from the repository root: `reference_dir`, `raw/`, and
`results/` are relative to the working directory by default.

### 3. Requirements

- **Reference data** (`reference_dir`, **hg38 only**): required files
  `genome.fa` (hg38 FASTA), `genes.gtf` (matching annotation), and
  `hg38_ref.txt` (CIRCexplorer2 11-field UCSC genePred reference; fetch with
  `fetch_ucsc.py hg38 > reference/hg38_ref.txt`). `genome.fa.fai` is optional
  for this workflow (`samtools faidx reference/genome.fa` if a tool or
  downstream inspection needs it). Index subdirectories `bwa/`, `bowtie2/`,
  `hisat2/`, `star/` may be absent and are auto-built on first run — see
  [Reference Data](#reference-data).
- **Reads**: paired FASTQ per sample in `raw/` (`<sample>_1.fastq.gz` /
  `<sample>_2.fastq.gz`); samples are auto-discovered.
- **Compute**: 8 threads per rule at most; default memory is 16 GB per rule,
  while two callers (`ciriquant` and `circrna_finder`) pin 32 GB each (see
  [Requirements](#requirements) and Memory troubleshooting).
- **Tools**: conda environments in `envs/` — one per tool (tool versions
  pinned); conda or mamba builds them automatically on first run; no manual
  tool installation.

See [Test](#test) for the offline acceptance suite.

## Features

- **4 detection methods**: CIRIquant, CIRCexplorer2, find_circ, circRNA_finder
  (circRNA_finder STAR flags follow upstream `runStar.pl`: 1 Mb intron cap,
  0.02 max mismatch fraction, and two-pass mode)
- **Ensemble aggregation**: High-confidence calls on the same strand supported
  by >=2 distinct methods (no read-count threshold; duplicate records from one
  caller count once), with actual per-locus caller support preserved and
  intergenic loci retained
- **Auto-built indexes**: BWA, Bowtie2, STAR, HISAT2 indexes built automatically on first run
- **Explicit failure semantics**: a crashed caller fails its rule; completed
  zero-call callers emit an empty BED and contribute no loci
- **Single config**: Set `reference_dir` — all paths auto-derived
- **Sample auto-discovery**: Place FASTQ files in `raw/`, no CSV needed
- **Comprehensive reports**: HTML reports with statistics and visualizations

### Ensemble definition

A circRNA locus (chromosome, start, end **and strand**) enters
`results/{sample}.aggr.txt` when at least **two distinct caller methods**
(CIRI, CIRCexplorer2, find_circ, circRNA_finder) call that locus on the same
strand. Multiple records from the same caller count as one method, and there
is no per-caller read-count threshold: two distinct methods each calling the
locus with count 1 qualify. Opposite-strand calls at identical coordinates are
distinct loci and never form a cross-strand consensus (which would emit rows
supported by only one method per strand); unknown strand values normalize to
`.`. A sample with no consensus loci gets an explicit header-only `.aggr.txt`
(zero circRNAs); `aggregate_dataset` keeps every sample from `samples_list`
as a matrix column, zero-filling samples with no calls (including when all
samples have zero calls).

**Exact-coordinate consensus constraint:** aggregation invokes
`scripts/common.py` with `-t 2 -d 0`. Calls from different methods form a
consensus only when chromosome, strand, start, and end match **exactly**; any
1-bp coordinate difference or strand mismatch keeps them as separate loci and
therefore yields no consensus. The workflow applies no fuzzy/tolerance
merging. `common.py` accepts `--deviation N` (N >= 0) as an explicit CLI
diagnostic tolerance, applied independently to start and end
(`abs(delta) <= N`); strand must still match exactly, and aggregation
deliberately pins `-d 0` to keep consensus exact and avoid silent locus drift.

`scripts/common.py` CLI compatibility: the caller-labelled input form is
`METHOD=PATH` (an existing bare path wins over this parsing, so paths containing
`=` work when they exist). Normalized caller BED column 4 is the circular RNA
strand (unknown/non-strand values become `.`); the script's headerless output
is `chr`, `start`, `end`, `strand`. Python API: `parse_bed_entry()` returns a
typed `BedEntry(chromosome, start, end, strand)` named tuple; it can be passed
directly to `find_common_entries()` with strand preserved (unlabeled entries
use method `default`). `find_common_entries()` also accepts 5-tuples
`(chr, start, end, strand, method)` and legacy 3-/4-tuples (strand `.`; the
4th field is a method label); a plain 4-tuple carrying a strand token in
field 4 is rejected as ambiguous. Legacy merged-file/stdin invocations
(`cat *.bed | python common.py -t 2`, `python common.py merged.bed -t 2`) now
carry a single method (`stdin` or the file basename) and yield no loci at the
default `-t 2`; pass per-caller `METHOD=PATH` inputs for consensus (or use
`-t 1` for unlabeled input).

Loci without any GTF gene overlap (intergenic/novel circles, or contigs absent
from the GTF) are **retained** and annotated with gene `.`; gene overlap is not
required for consensus. GTF columns 4–5 are 1-based inclusive, while BED
columns 2–3 are 0-based half-open; aggregation converts each BED interval to
1-based inclusive (`start + 1 .. end`) before intersecting GTF genes. When
multiple GTF genes overlap a locus, the host gene is the one with the largest
exact base-pair intersection (`min(end, gene.end) - max(start, gene.start) + 1`
in 1-based inclusive coordinates), with deterministic tie-breaking by gene
name. A BED locus starting at 200 (first base 201) therefore does not overlap a
gene ending at 200.

**Consensus count metric**: within each caller, duplicate records for a locus
are averaged first; then the per-caller means are averaged across the distinct
supporting callers (each caller weighted equally). For example, two callers
with counts 1 and 10 produce consensus count 5.5; duplicate records from one
caller with counts 2 and 4 average to 3 before averaging with the other callers.
The `tool` column in `{sample}.aggr.txt` is the sorted (C-locale/radix) list of
actual supporting callers (e.g. `circexplorer2,find_circ`), never a fixed
placeholder. In `results_circRNA.tsv.gz`, `tool` is the sorted union of callers
supporting that locus in any sample. The HTML report groups rows by stable
locus key (`gene:strand:chr:start:end`), averages counts across samples, and
unions the caller support list for each locus. Zero-consensus samples
(header-only aggregate files, plus any sample in `{config.samples_list}` with
no aggregate file) still count in `Samples` and enter the `Avg Count`
denominator as zero; `Total circRNAs` counts distinct locus keys across all
samples (not sample-by-locus rows).

**Chromosome policy**: aggregation applies **no hard-coded chromosome filter**
by default — every contig present in the caller BEDs (including `chrM`, alt and
scaffold contigs) is retained. Set the optional `chrom_filter` config in
`circrna.oxoflow` (or pass the sixth `aggregate_beds.R` argument, or set
`CIRRNA_CHROMS`) to a comma-separated allowlist when a narrower set is wanted;
the config/CLI value takes precedence over the environment variable. Note
`find_circ`'s own rule keeps its upstream `!/chrM/` filter for find_circ calls.

## Reference Data

**This workflow assumes an hg38 reference.** Place these files in a
directory (default `./reference/`) and set `reference_dir` in
`circrna.oxoflow`:

| Path (`reference_dir/...`) | Required? | Notes |
|---|---|---|
| `genome.fa` | **required** | hg38 reference FASTA. |
| `genes.gtf` | **required** | Matching hg38 gene annotation (GENCODE recommended). |
| `hg38_ref.txt` | **required** | CIRCexplorer2 11-field UCSC genePred reference (`fetch_ucsc.py hg38 > reference/hg38_ref.txt`). |
| `genome.fa.fai` | optional | Not required by the workflow; create with `samtools faidx reference/genome.fa` if a tool or downstream inspection needs it. |
| `bwa/genome.fa.{bwt,pac,ann,amb,sa}` | auto-built | Missing indexes are built on first run. |
| `bowtie2/genome.fa.*.bt2` | auto-built | Missing indexes are built on first run. |
| `hisat2/genome.fa.{1-8}.ht2` | auto-built | Missing indexes are built on first run. |
| `star/` | auto-built | Missing indexes are built on first run. |

```
reference/
├── genome.fa              # hg38 FASTA (required)
├── genome.fa.fai          # optional (samtools faidx)
├── genes.gtf              # hg38 annotation (required)
├── hg38_ref.txt           # CIRCexplorer2 reference (required)
├── bwa/genome.fa.{bwt,pac,ann,amb,sa}    # auto-built if missing
├── bowtie2/genome.fa.*.bt2               # auto-built if missing
├── hisat2/genome.fa.{1-8}.ht2            # auto-built if missing
└── star/                                 # auto-built if missing
```

**Genome-build note (hg38 hardcoded by design):** CIRCexplorer2's annotation
step consumes `hg38_ref.txt` at the literal path `reference_dir/hg38_ref.txt`
(11-field UCSC genePred format: `txStart`/`cdsStart`/exon starts are 0-based
and `txEnd`/`cdsEnd`/exon ends are 0-based half-open; generated by upstream's
`fetch_ucsc.py hg38` — the helper ships with
[CIRCexplorer2](https://github.com/YangLab/CIRCexplorer2)), and the
per-sample CIRIquant config written by the `ciriquant` rule declares
`name: hg38`. Other genome builds are not supported by these two callers as
implemented. The `test/fixtures/reference/` kit is a tiny synthetic fixture,
not a usable reference.

**Missing indexes are auto-built on first run** — BWA, Bowtie2, STAR, HISAT2
(with per-index environments from `envs/`). Already-built indexes are reused
as-is and never rebuilt. Index builds can take substantial time and disk space
(see [Requirements](#requirements)).

> To skip auto-building (e.g., indexes already exist): `oxo-flow run circrna.oxoflow --skip-ref-build`

## Configuration

### circrna.oxoflow (the only file you need to edit)

```toml
[config]
# The only path you need to set:
reference_dir = "./reference"

# Optional: override individual paths if your layout differs
# reference_fasta = "/custom/path/genome.fa"
# gene_annotation = "/custom/path/genes.gtf"
# bwa_index = "/custom/path/bwa/genome.fa"
# hisat2_index = "/custom/path/hisat2/genome.fa"
# bowtie2_index = "/custom/path/bowtie2/genome.fa"
# star_index = "/custom/path/star"

# Optional: comma-separated chromosome allowlist for aggregation.
# Empty (default) retains all contigs including chrM/alt/scaffolds.
# chrom_filter = "chr1,chr2,chr3,chrX,chrY"
```

Index paths (`bwa_index`, `bowtie2_index`, `star_index`, `hisat2_index`) are auto-derived from `reference_dir` and declared as `[[references]]`: existing indexes are reused, missing ones are auto-built on first run. `reference_fasta` defaults to `{reference_dir}/genome.fa` and `gene_annotation` to `{reference_dir}/genes.gtf`; `hg38_ref.txt` is read from the literal path `{reference_dir}/hg38_ref.txt` (no config key). `samples_list` is injected from `sample_pattern` at run time.

| Key / setting | Default | Unit / meaning |
|---|---|---|
| `reference_dir` | `./reference` | Directory containing the required hg38 reference files (`genome.fa`, `genes.gtf`, `hg38_ref.txt`) and auto-built indexes. |
| `reference_fasta`, `gene_annotation` | `{reference_dir}/genome.fa`, `{reference_dir}/genes.gtf` | Genomic FASTA and gene annotation; override only if your files live outside `reference_dir` or use other names. |
| `bwa_index`, `bowtie2_index`, `star_index`, `hisat2_index` | `{reference_dir}/bwa/genome.fa`, `{reference_dir}/bowtie2/genome.fa`, `{reference_dir}/star`, `{reference_dir}/hisat2/genome.fa` | Index paths/basenames used by the callers; auto-built when missing. |
| `chrom_filter` | `""` (empty) | Comma-separated chromosome/contig allowlist for aggregation; empty retains every contig present in caller BEDs (including `chrM`, alt and scaffolds). `find_circ` still applies its upstream `!/chrM/` filter. |
| `[defaults] threads` / `memory` | `8` / `"16G"` | Per-rule defaults. `ciriquant` and `circrna_finder` override memory to `"32G"` each; `circexplorer2`/`find_circ` use 16G; `fastp`/aggregation use 8G; `report` uses 4G; `multiqc` uses the defaults. |
| `sample_pattern` (workflow) | `raw/{sample}_1.fastq.gz` | Sample auto-discovery pattern; matches `<sample>_1.fastq.gz` and corresponding `_2.fastq.gz` in `raw/`. |

### Input Data

Place your paired-end FASTQ files in the `raw/` directory:

```
raw/
├── SAMPLE_01_1.fastq.gz
├── SAMPLE_01_2.fastq.gz
├── SAMPLE_02_1.fastq.gz
└── SAMPLE_02_2.fastq.gz
```

Samples are auto-discovered via `sample_pattern = "raw/{sample}_1.fastq.gz"`.
The sample list is available as `{config.samples_list}` in shell commands.
No CSV file needed.

## Output

| File | Description |
|------|-------------|
| `results/{sample}.CIRI.bed` | CIRIquant/CIRI2 calls (empty file if the caller completes with zero calls) |
| `results/{sample}.circexplorer2.bed` | CIRCexplorer2 calls |
| `results/{sample}.find_circ.bed` | find_circ calls |
| `results/{sample}.circRNA_finder.bed` | circRNA_finder calls |
| `results/{sample}.aggr.txt` | Aggregated calls per sample (actual sorted caller support in `tool`; intergenic gene `.`); header-only if no locus has >=2 callers |
| `results/results_circRNA.tsv.gz` | Combined circRNAs across all samples (`tool` = sorted union of supporting callers) |
| `results/circrna_report.html` | Deterministic HTML report (fields HTML-escaped; no wall-clock timestamp unless `CIRRNA_REPORT_TIMESTAMP` is set) |
| `results/multiqc_report.html` | QC summary |
| `results/{sample}.CIRI/`, `.circexplorer2/`, `.find_circ/`, `.circRNA_finder/` | Per-caller work directories with tool logs/outputs (see failing-caller troubleshooting) |

## Pipeline Architecture

```
FASTQ → fastp → [4 callers in parallel] → aggregate → report
              ↓
           MultiQC
```

Callers are independent. All four caller BED files are declared inputs; a
caller that crashes fails its rule, while a completed zero-call caller emits an
empty BED. Aggregation requires calls from at least two distinct methods per
strand-specific locus (chromosome, start, end, strand).

## Requirements

- **oxo-flow** >= 0.36.1 (tested on 0.36.1 and 0.37.0; CI runs both)
- **Conda / Mamba / Micromamba** (auto-detected)
- **Reference**: hg38 only — `genome.fa`, `genes.gtf`, and `hg38_ref.txt` (required); `genome.fa.fai` optional
- **Memory**: 16 GB default per rule; `ciriquant` and `circrna_finder` pin 32 GB each (so 32 GB max per rule; reduce with `-j 1` / rule-scoped edits if needed)
- **Disk**: 50GB+ for genome indexes, plus space for trimmed reads, `results/` and per-sample work directories
- **Python / R**: `python3` and `Rscript` with `r-data.table` are needed only for running the offline test suite (the pipeline itself uses the pinned conda environments)

## Test

```bash
bash test/run.sh   # validate + lint + dry-run on synthetic fixtures + offline unit tests, exits 0
```

Test dependencies: `python3` for the offline unit tests, plus `Rscript` with
the R `data.table` package (for example the `envs/annotation.yaml` environment
or `conda install -c conda-forge r-data.table`) for the aggregation tests.
CI runs `test/run.sh` on oxo-flow 0.36.1 and 0.37.0. oxo-flow 0.37+ treats
missing declared reference inputs as blocking errors during dry-run, so
`test/run.sh` stages minimal reference placeholders (`genome.fa`, `genes.gtf`,
`hg38_ref.txt`) from the shipped fixtures before validate/lint/dry-run/debug.

The offline suite runs three files: `test_scientific.py` (existing scientific
contracts), `test_regressions.py` (numeric fixtures for intergenic retention,
chromosome policy, clamped host-gene overlap, count semantics, tool provenance,
strand-aware consensus including the opposite-strand no-consensus case and
the typed `BedEntry` Python API composition/ambiguity guards, unknown/NA/
whitespace strand normalization and gene annotation through
`aggregate_beds.R`, direct helper tests for the R `normalize_strand` /
`assert_consensus_support` invariants, a fake <4-column `common.py` guard,
CIRCexplorer2 0-based reference fixture coordinates, report
escaping/reproducibility, stale-output/failure behavior, env pins and
static guards), and `test_branches.py` (every caller/QC/aggregation/report rule
shell expanded and executed with deterministic stubs and real `Rscript`,
covering success, legitimate zero-result, tool-crash, missing-output and stale
cleanup branches). `test/run.sh` does not invoke `oxo-flow run` or any real
caller binary; the shipped minimal kit is exercised end-to-end only in an
external live run. In the offline branch suite, both CIRIquant paths are
executed with deterministic stubs: the zero-junction path (header-only CIRI2
output skips CIRIquant and emits an empty BED) and the non-empty junction path
(a stub CIRIquant GTF is parsed into the asserted 7-column BED).

The synthetic fixtures carry one exon3->exon2 back-splice junction
with splice motifs placed at both the exon boundaries (CIRI2's
gtag_pem_repeat windows) and find_circ's anchor boundaries, so the
callers have real signal. Note the scale caveat: CIRIquant's CIRI2
statistical filters were designed for full-scale RNA-seq — in the
external live run on this minimal kit, CIRI2 reports zero junctions and
the rule emits an empty BED. In that live run, find_circ detects the
synthetic circle while the other callers report zero calls, so the
2-method ensemble reports no consensus — the dataset matrix is written
empty rather than failing. This mirrors the upstream channel semantics:
a caller with zero calls is a completed step, not a failure. A crashed
caller, by contrast, fails its rule: only a successful tool exit with
zero calls produces an empty BED or zero-circRNA aggregate. Both
behaviors exist in the scripts themselves (aggregate_beds.R /
aggregate_dataset.R).

## Troubleshooting

### Index building fails

If a tool is not installed, the auto-build will report which command failed.
Install the missing tool and re-run:
```bash
oxo-flow run circrna.oxoflow -j 16
```
Already-built indexes are tracked and never rebuilt unnecessarily.

### Memory warnings

The shipped default in `circrna.oxoflow` is `[defaults] memory = "16G"`; two
caller rules (`ciriquant` and `circrna_finder` in `rules/callers.oxoflow`)
override it with 32 GB each, but in different places. To lower either rule to
24 GB (for example), edit the key where it is actually defined — do **not**
add a second `[defaults]` table to `circrna.oxoflow` (duplicate TOML tables
are invalid, and `[defaults]` does not override per-rule resources anyway).

**`ciriquant`** has a `[rules.resources]` table; change `memory = "32G"` to
`memory = "24G"` there:

```toml
# rules/callers.oxoflow — ciriquant's existing [rules.resources] table
[rules.resources]
threads = 8
memory = "24G"        # was "32G"
time_limit = "2h"
```

**`circrna_finder`** has no `[rules.resources]` table; its `threads = 8` and
`memory = "32G"` are rule-level keys inside its `[[rules]]` block. Edit the
inline key directly:

```toml
# rules/callers.oxoflow — circrna_finder [[rules]] header
depends_on = ["fastp"]
threads = 8
memory = "24G"        # was "32G" (rule-level key)
description = "circRNA_finder detection with STAR"
```

Do **not** merely add a `[rules.resources]` table while leaving the inline
`memory = "32G"` in place: the inline key takes precedence, so the new table
is a silent no-op and dry-run still reports `memory=32G`. oxo-flow lint flags
the inline `threads`/`memory` keys as deprecated (W025); only after deleting
those inline keys does an added `[rules.resources]` table control the rule.
To standardize instead, delete both inline keys (`threads = 8` and
`memory = "32G"`) from the `circrna_finder` rule header and add this table
before its `[rules.environment]` table:

```toml
# rules/callers.oxoflow — optional replacement for circrna_finder's inline keys
[rules.resources]
threads = 8
memory = "24G"
```

Verify the result with `oxo-flow dry-run circrna.oxoflow`: the plan entries
for both `ciriquant` and `circrna_finder` should print `memory=24G` (and no
`requests 32768MB` warning). `test/run.sh` executes both recipes above (and
the inline-precedence no-op case) on temporary copies and checks the effective
dry-run memory and lint error count.

Only lower the limit if your host/inputs tolerate it; otherwise keep 32 GB or
run fewer rules at once (`-j 1`).

### Conda environment errors

```bash
# Re-create a specific environment
conda env create -f envs/ciriquant.yaml -n circrna_ciriquant

# Or run with --skip-env-setup if environments are pre-built
oxo-flow run circrna.oxoflow --skip-env-setup
```

### Some callers failed

A caller that crashes fails its rule and is not masked as an empty BED; inspect
the caller work directory and its tool log. The four concrete caller
directories are:

- `results/{sample}.CIRI/` — `bwa.log`, `{sample}.ciri2.log`, `ciriquant.yml`, plus `{sample}.gtf` when CIRIquant ran
- `results/{sample}.circexplorer2/` — `{sample}_bwa.log`, `{sample}_parse.log`, `{sample}_circ2_result*.txt`
- `results/{sample}.find_circ/` — `{sample}.bowtie2.log`, `{sample}.bowtie2.2nd.log`, `{sample}.sites.log`
- `results/{sample}.circRNA_finder/` — `{sample}.Log.final.out` and STAR chimeric/filtered outputs

Aggregation also writes `results/{sample}_aggregate.log`; the dataset
aggregation writes `results/dataset_aggregate.log`; the report rule writes
`results/report.log`. For engine-side diagnostics in the working directory:

- The engine's own run log is `.oxo-flow/logs/oxo-flow.log`, rotated as
  `.oxo-flow/logs/oxo-flow.log.1`, `.2`, … after later runs.
- `.oxo-flow/checkpoint.json` records every executed rule instance under
  `rule_runs` with its `exit_code` and an inline `stderr_tail` (about 2 KiB;
  when stderr is longer, the middle is elided and only the first and last
  ~1 KiB are kept). A short warning or traceback from a crashed caller
  normally stays under this capture, so it is found here, not in a sidecar.
- `.oxo-flow/rule-logs/<rule-instance>.stderr.tail` sidecars hold the full
  stderr, written only when a rule's stderr exceeds that inline capture.
  The instance name carries the sample: with this workflow's auto-discovered
  samples it is `<rule>_auto-discovered_<sample>`, e.g.
  `ciriquant_auto-discovered_S1.stderr.tail`.

`.oxo-flow/reports/report-*.json` is generated for successful and partial
(`--keep-going`) runs only — an ordinary failed run writes no report — and
it summarizes exit codes plus stderr/stdout excerpts; it carries no per-rule
`stderr_tail` fields.

A caller that completes legitimately with zero calls writes an empty BED (for
example CIRIquant on a tiny kit with no CIRI2 junctions) and contributes no
loci; aggregation requires at least two distinct caller methods to support a
same-strand locus, and at least two caller BED files must be present.

## Custom Indexes

To add a custom index, declare it in `circrna.oxoflow`:

```toml
[[references]]
name = "my_index"
source = "{reference_dir}/genome.fa"
output = "{reference_dir}/my_index/idx"
build = "my_tool index {source} {output}"
description = "Custom index for my pipeline"
```

See [oxo-flow [[references]] docs](https://traitome.github.io/oxo-flow/reference/workflow-format/#references) for details.

## License

Apache 2.0

## References

- [CIRIquant](https://github.com/bioinfo-biols/CIRIquant)
- [CIRCexplorer2](https://circexplorer2.readthedocs.io/)
- [find_circ](https://github.com/marvin-jens/find_circ)
- [circRNA_finder](https://github.com/orzechoj/circRNA_finder)
- [oxo-flow engine](https://github.com/Traitome/oxo-flow)
