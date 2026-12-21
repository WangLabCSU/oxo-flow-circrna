# oxo-flow-circrna

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-circrna-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-circrna-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

circRNA detection pipeline built on [oxo-flow](https://github.com/Traitome/oxo-flow).

> ✦ Original — current evidence is in the badges above (see the
> [site audit](https://oxo-flow-community.github.io/about/audits/circrna-2026-08/)).
> Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

## Quick Start (3 steps)

```bash
# 1. Set reference_dir in circrna.oxoflow (the only path you need to configure)
#    reference_dir = "./reference"

# 2. Place paired FASTQ files in raw/
#    raw/SAMPLE_01_1.fastq.gz, raw/SAMPLE_01_2.fastq.gz, ...

# 3. Run — indexes and environments are auto-built on first run
oxo-flow run circrna.oxoflow -j 16
```

**That's it.** No manual index building. No CSV files. No setup script required.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow ≥ 0.36.1** (tested with 0.36.1 and 0.37.0; the CI
acceptance test runs both). Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternative: `conda install -c bioconda oxo-flow-cli` (may lag behind releases).

### 2. Get this workflow

```bash
git clone https://github.com/WangLabCSU/oxo-flow-circrna.git
cd oxo-flow-circrna
```

### 3. Requirements

- **Reference data** (`reference_dir`): `genome.fa`, `genes.gtf`, `hg38_ref.txt`
  (CIRCexplorer2) plus index subdirectories `bwa/`, `bowtie2/`, `hisat2/`, `star/`
  — see [Reference Data](#reference-data).
- **Reads**: paired FASTQ per sample in `raw/` (`<sample>_1.fastq.gz` /
  `<sample>_2.fastq.gz`); samples are auto-discovered.
- **Compute**: 8 threads / 32 GB per rule at most.
- **Tools**: conda environments in `envs/` — one per tool (tool versions pinned
  to the versions used by the passing live run); conda or mamba builds them
  automatically on first run; no manual tool installation.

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
cleanup branches). The minimal-kit live run still exercises CIRIquant's
zero-junction path; the non-empty CIRIquant junction path is executed in the
offline branch suite with a deterministic stub writing a CIRIquant GTF and
asserting the extracted 7-column BED.

The synthetic fixtures carry one exon3->exon2 back-splice junction
with splice motifs placed at both the exon boundaries (CIRI2's
gtag_pem_repeat windows) and find_circ's anchor boundaries, so the
callers have real signal. Note the scale caveat: CIRIquant's CIRI2
statistical filters were designed for full-scale RNA-seq — on this
minimal kit it reports zero junctions and the rule emits an empty bed
(aggregation then relies on the other 3 methods, which do detect the
synthetic circle). This mirrors the upstream channel semantics: a
caller with zero calls is a completed step, not a failure.
On the minimal kit, find_circ detects the synthetic circle while the
other callers report zero calls, so the 2-method ensemble reports no
consensus — the dataset matrix is written empty rather than failing.
A crashed caller, by contrast, fails its rule: only a successful tool
exit with zero calls produces an empty BED or zero-circRNA aggregate.
Both behaviors exist in the scripts themselves (aggregate_beds.R /
aggregate_dataset.R).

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
unions the caller support list for each locus.

**Chromosome policy**: aggregation applies **no hard-coded chromosome filter**
by default — every contig present in the caller BEDs (including `chrM`, alt and
scaffold contigs) is retained. Set the optional `chrom_filter` config in
`circrna.oxoflow` (or pass the sixth `aggregate_beds.R` argument, or set
`CIRRNA_CHROMS`) to a comma-separated allowlist when a narrower set is wanted;
the config/CLI value takes precedence over the environment variable. Note
`find_circ`'s own rule keeps its upstream `!/chrM/` filter for find_circ calls.

## Reference Data

Place your reference files in a directory with this structure:

```
reference/
├── genome.fa              # Reference FASTA (required)
├── genome.fa.fai          # FASTA index (samtools faidx)
├── genes.gtf              # Gene annotation (GENCODE, required)
├── hg38_ref.txt           # CIRCexplorer2 11-field reference (see note below; optional: fetch_ucsc.py hg38 > hg38_ref.txt)
├── bwa/genome.fa.{bwt,pac,ann,amb,sa}
├── bowtie2/genome.fa.{1,2,3,4,rev.1,rev.2}.bt2
├── hisat2/genome.fa.{1-8}.ht2
└── star/
```

Set `reference_dir = "./reference"` in `circrna.oxoflow` (or point it at your own directory).

**Genome-build note (hg38 hardcoded by design):** CIRCexplorer2's annotation
step consumes `hg38_ref.txt` at the literal path `reference_dir/hg38_ref.txt`
(11-field UCSC genePred format: `txStart`/`cdsStart`/exon starts are 0-based,
`txEnd`/`cdsEnd`/exon ends are 0-based half-open; generated by upstream's
`fetch_ucsc.py hg38`), and
the per-sample CIRIquant config written by the `ciriquant` rule declares
`name: hg38`. This port therefore assumes an hg38 reference — provide hg38
FASTA/GTF and the `hg38_ref.txt` fetched with `fetch_ucsc.py hg38`. Other
builds are not supported by these two callers as implemented.

**Missing indexes are auto-built on first run** — BWA, Bowtie2, STAR, HISAT2.
Already-built indexes are reused as-is and never rebuilt.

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

Index paths (bwa_index, bowtie2_index, star_index, hisat2_index) are auto-derived from `reference_dir` and declared as `[[references]]`: existing indexes are reused, missing ones are auto-built on first run.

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
| `results/{sample}.CIRI.bed` | CIRIquant calls |
| `results/{sample}.circexplorer2.bed` | CIRCexplorer2 calls |
| `results/{sample}.find_circ.bed` | find_circ calls |
| `results/{sample}.circRNA_finder.bed` | circRNA_finder calls |
| `results/{sample}.aggr.txt` | Aggregated calls per sample (actual sorted caller support in `tool`; intergenic gene `.`) |
| `results/results_circRNA.tsv.gz` | Combined circRNAs across all samples (`tool` = sorted union of supporting callers) |
| `results/circrna_report.html` | Deterministic HTML report (fields HTML-escaped; no wall-clock timestamp unless `CIRRNA_REPORT_TIMESTAMP` is set) |
| `results/multiqc_report.html` | QC summary |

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

- **oxo-flow** >= 0.36.1 (tested on 0.36.1 and 0.37.0)
- **Conda / Mamba / Micromamba** (auto-detected)
- **Memory**: 32GB recommended (CIRIquant and circRNA_finder need 32GB each)
- **Disk**: 50GB+ for indices, varies for outputs

## Troubleshooting

### Index building fails

If a tool is not installed, the auto-build will report which command failed.
Install the missing tool and re-run:
```bash
oxo-flow run circrna.oxoflow -j 16
```
Already-built indexes are tracked and never rebuilt unnecessarily.

### Memory warnings

Reduce the memory in config:
```toml
[defaults]
memory = "24G"
```

### Conda environment errors

```bash
# Re-create a specific environment
conda env create -f envs/ciriquant.yaml -n circrna_ciriquant

# Or run with --skip-env-setup if environments are pre-built
oxo-flow run circrna.oxoflow --skip-env-setup
```

### Some callers failed

A caller that crashes fails its rule and is not masked as an empty BED; inspect
the caller log under `results/{sample}.XXX/` and the rule log. A caller that
completes legitimately with zero calls writes an empty BED and contributes no
loci. Aggregation requires at least two distinct caller methods to support a
same-strand locus; at least two caller BED files must be present.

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
