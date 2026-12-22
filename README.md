# Venus (启明星)

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-venus-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-venus-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/WangLabCSU/oxo-flow-venus/actions/workflows/ci.yml/badge.svg)](https://github.com/WangLabCSU/oxo-flow-venus/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![engine: oxo-flow](https://img.shields.io/badge/engine-oxo--flow-informational)](https://github.com/Traitome/oxo-flow)
[![release](https://img.shields.io/github/v/tag/WangLabCSU/oxo-flow-venus?label=release&sort=semver)](https://github.com/WangLabCSU/oxo-flow-venus/tags)
[![GitHub last commit](https://img.shields.io/github/last-commit/WangLabCSU/oxo-flow-venus)](https://github.com/WangLabCSU/oxo-flow-venus/commits/main)

**Venus** is a tumor multi-omics pipeline built on [oxo-flow](https://github.com/Traitome/oxo-flow), covering the full path from raw FASTQ to a cohort clinical report: somatic SNV/indel calling, copy-number analysis, bulk RNA-seq, single-cell RNA-seq, and an auto-generated methods section.

## Contents

- [Installation and setup](#installation-and-setup)
- [Quick start](#quick-start)
- [What it does](#what-it-does)
- [Heavy-module gates](#heavy-module-gates)
- [Cohort sheets](#cohort-sheets)
- [Groups and assay gating](#groups-and-assay-gating)
- [Library strandedness](#library-strandedness)
- [WGS alignment QC and sex check (per sample)](#wgs-alignment-qc-and-sex-check-per-sample)
- [RNA fusion screening (screening-level)](#rna-fusion-screening-screening-level)
- [scRNA doublet/ambient QC](#scrna-doubletambient-qc)
- [Repository layout](#repository-layout)
- [Environments: materialize with bootstrap_envs.sh](#environments-materialize-with-bootstrap_envssh)
- [Extending venus with a new module](#extending-venus-with-a-new-module)
- [Cleaning intermediates](#cleaning-intermediates)
- [Requirements](#requirements)
- [Reference data](#reference-data)
- [Configuration defaults and units](#configuration-defaults-and-units)
- [Running, provenance and config overrides](#running-provenance-and-config-overrides)
- [Outputs of note](#outputs-of-note)
- [Docs and support](#docs-and-support)
- [License](#license)

## Installation and setup

Run these commands from the repository root. Tested and CI-pinned engine:
**oxo-flow v0.36.1** (Python 3, pixi, and the module environments below).
The workflow features require oxo-flow >= 0.24; the `[engine]` disk-pressure
guard is included in the tested v0.36.1 release.

### 1. Install oxo-flow

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.36.1
```

Alternatively, `conda install -c bioconda oxo-flow-cli` (may lag behind
releases; verify `oxo-flow --version` is >= 0.36.1). Other platform binaries
are on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow and install pixi

```bash
git clone https://github.com/WangLabCSU/oxo-flow-venus.git
cd oxo-flow-venus
# Install pixi if it is not on PATH (see https://pixi.sh for options):
curl -fsSL https://pixi.sh/install.sh | bash
pixi --version
```

### 3. Materialize the module environments

The repository ships only `envs/<module>/pixi.toml` + `pixi.lock`. Materialize
them into `envs/<module>/.pixi/envs/default` before the first run:

```bash
scripts/bootstrap_envs.sh              # all public module envs
scripts/bootstrap_envs.sh amplicon     # one module (prefix match)
```

The optional `envs/pvac` environment (neoantigen module) is skipped by the
default bootstrap because BigMHC is not distributed as a public wheel; see
[Heavy-module gates](#heavy-module-gates) and
[`docs/refdata.md`](docs/refdata.md) §11 for the opt-in setup.

### 4. Prepare inputs, cohort sheets and references

- Stage FASTQs in the run workdir as `raw/{sample}_R1.fastq.gz` /
  `raw/{sample}_R2.fastq.gz`; single-cell FASTQs keep their library naming
  (see `rules/scrna.oxoflow`).
- Edit `config/pairs.tsv` and `config/groups.tsv` for your cohort; see
  [Cohort sheets](#cohort-sheets). A cohort must be homogeneous (all pairs
  paired or all tumor-only); for a tumor-only cohort pass
  `--arg tumor_only=true`.
- Provide reference files. The shipped `[config]` paths are relative
  `refdata/<name>` placeholders so validate/dry-run work before references
  exist; a real run needs those files or per-run overrides (see
  [Reference data](#reference-data) and [`docs/refdata.md`](docs/refdata.md)).
- Optional modules are controlled by string gates; `run_neoantigen` defaults
  to `false` (opt-in `envs/pvac`), while `run_ecdna`, `run_ascat` and
  `run_verifybamid2` default to `true`. Disable any of them with
  `--arg KEY=false`.

## Quick start

```bash
# From the repository root after Installation and setup.
# 1. Static checks and plan preview (do not require the large reference files)
oxo-flow validate venus.oxoflow
oxo-flow dry-run venus.oxoflow

# 2. Full run (background) with output provenance digests
oxo-flow run venus.oxoflow --background --provenance

# 3. Optional: enable the opt-in neoantigen module after setting up envs/pvac
#    (see Heavy-module gates) and staging its references:
oxo-flow run venus.oxoflow --background --provenance --arg run_neoantigen=true

# Reports land in report/ ; delivery files in deliver/
```

Dry-run/validate inspect the workflow and plan only; they do not stage
references or check runtime file availability. The full run requires the
FASTQs, cohort sheets, references, and materialized environments described
above.


## What it does

| Module | Tools | Outputs |
|---|---|---|
| QC | fastp, FastQC, MultiQC | trimmed FASTQs, `qc/multiqc/multiqc_report.html` |
| QC (WGS align) | samtools flagstat/stats, mosdepth | per-sample `qc/alignqc/` metrics + `wgs_alignqc_summary.tsv` (incl. sex check) |
| DNA alignment | BWA-MEM2, Picard MarkDuplicates, GATK BQSR | sorted BAM + BAI per sample |
| Somatic calling | GATK Mutect2 (per-chromosome scatter) + FilterMutectCalls with orientation-bias priors | per-pair VCF (PASS), `stats`, MAF |
| Annotation | vep-rs (JSON cache) → VCF + MAF | `deliver/{pair}.somatic.pass.vep.vcf.gz`, `deliver/{pair}.maf` |
| CNV | CNVkit (`cnv_method`, default `wgs`; `--reference` for tumor-only) | per-pair CNV profiles |
| ASCAT | ASCAT 3.2 + alleleCounter (paired only) | purity/ploidy fit per pair, `ascat/cohort_ascat.tsv` |
| ecDNA | AmpliconSuite-pipeline (CNVkit seed intervals → AmpliconArchitect → AmpliconClassifier; tumor BAM only) | `ecdna/<pair>/` classification TSVs, `report/cohort_ecdna.tsv` |
| Clinical interpretation | bcftools joins (gnomAD AF, ClinVar) + CIViC monthly dump tiering (AMP/ASCO/CAP via VICC mapping) + curated fusion/CNV panels + NMPA/CSCO therapy context; optional OncoKB API (token) | `report/clinical/<pair>.{snv_evidence,cnv_evidence,sv_evidence,biomarkers,therapies}.tsv`, `report/clinical_cohort.tsv` |
| SV | Manta (paired somatic + tumor-only candidates; `--exome` for WES) | `deliver/{pair}.sv.vcf.gz` (PASS, paired) or `deliver/{pair}.sv.tumoronly.vcf.gz` (unscored tumorSV, tumor-only) |
| MSI | MSIsensor-pro (paired only) | `deliver/{pair}.msi.tsv` |
| Signatures | in-house SBS96 counter + NNLS vs COSMIC v3.1 | `report/signatures/{pair}.sbs96.counts.tsv`, `report/signatures/{pair}.exposures.tsv` |
| Bulk RNA | 2-pass STAR, featureCounts | BAM, gene-count matrix, alignment metrics, fusion screening candidates |
| Single-cell | dnbc4tools (`--chemistry {config.scrna_chemistry}`); QC summaries in dependency-light Python | count matrix, QC/clustering metrics |
| Neoantigen | SpecHLA (DNA HLA typing) → VEP+Wildtype/Frameshift plugins → pVACseq/pVACfuse (class-I binding: MHCflurry, MixMHCpred; immunogenicity: PRIME, BigMHC_IM; presentation: BigMHC_EL; class-II: MHCnuggetsII, MixMHC2pred) | `neoantigen/{pair}.candidates.tsv` + `.summary.tsv` + `.report.md`, optional pVACview review app; immunogenicity views (`flag_immuno_bigmhc`, `flag_immuno_consensus`) added non-destructively alongside legacy `flag_immunogenic` |
| Report | venus helper scripts | cohort TSV, TMB, clinical report with methods generated from what actually ran |

Analysis modes:
- **Paired tumor–normal** (`pairs.tsv` with a control sample) — Mutect2 tumor/normal, CNVkit `--normal`.
- **Tumor-only** (empty control column) — Mutect2 without `-normal`, CNVkit with a prebuilt normal `.cnn` reference. Gating is per-pair via `when = "wildcard.control != ''"`, but cohort aggregations assume a **homogeneous** cohort: all pairs paired or all tumor-only (mixed cohorts are unsupported — see the caveat below). Tumor-only calls still consume the germline resource AND the configured PoN (`config.pon`, default the bundled 1000G panel — override with a cohort PoN via `--arg pon=...` once ≥10 normals are available); the report's germline/TMB provenance states the configured PoN.
- **Tumor-only cohort** (every pair has an empty control) — set `--arg tumor_only=true`. The paired-only cohort rules then redirect to header-only tumor-only companions sharing their output paths: `ascat_cohort` → `ascat_cohort_tumoronly`, `msi_cohort` → `msi_cohort_tumoronly` (ASCAT and MSIsensor-pro are paired-only analyses; the report renders their sections with explicit "not run" statements rather than empty tables). Without the flag the cohort rules fail on unproducible per-pair inputs (ascat_paired / msi_paired are never instantiated). The clinical module self-gates the same way per pair: `clinical_sv_fusions_{paired,tumoronly}` and `clinical_biomarkers_{paired,tumoronly}` consume the scored somaticSV or unscored tumorSV delivery respectively, and the interpretation labels every tumor-only call "putative somatic" with MSI marked not_run.
- **Mixed cohort caveat** — some pairs with a control, some without: per-pair rules self-gate via `wildcard.control`, but the cohort aggregations (`ascat_cohort`, `msi_cohort`) fan out over `config.pairs_list` and still reference the unproducible per-pair inputs of the tumor-only pairs. There is no injected list of paired-only pairs to expand over (engine limitation), so a mixed cohort currently requires running the paired and tumor-only chains as separate cohorts or waiting on engine support for paired-only pair lists.
- **WGS vs WES/panel** — set `target_bed` to the capture intervals for WES/panel, plus `mutect_target_args`, `cnv_method`, `cnv_targets_args`, `sv_exome_args`, and `tmb_target_args` per the checklist below; leave empty for WGS.

## Heavy-module gates

Reference-heavy modules can be switched with string config flags (override
with `--arg KEY=true|false`). `run_ecdna`, `run_ascat` and `run_verifybamid2`
default to `"true"`. **`run_neoantigen` defaults to `"false"`** because its
`envs/pvac` environment requires a manually supplied BigMHC checkout; enable it
with `--arg run_neoantigen=true` after the opt-in setup below.

| Gate | Effect | Companion(s) |
|---|---|---|
| `run_ecdna=false` | Disables `ampliconsuite` (AmpliconSuite ecDNA/AA; AA_DATA_REPO reference) | `ampliconsuite_notrun`: same 5 TSVs + `.suite_finished` as header-only/not-run markers; `ecdna_cohort` stays resolvable and the report renders ecDNA as not run |
| `run_neoantigen=false` (default) / `=true` (opt-in) | While false, disables `vep_reannotate_plugins`, `hla_type_dna`, `gene_symbol_map`, `pvacseq_run*`, `neoantigen_report*`, `pvacfuse_run*`, `scrna_corroboration`; also SpecHLA-dependent `hla_loh`, `hla_dna_rna_qc`, `hla_loh_cohort` | `neoantigen_cohort_none` writes the header-only cohort table; `hla_loh_cohort_none` already covers LOH-off; the report renders neoantigen as not run |
| `run_ascat=false` | Disables `ascat_paired`, `ascat_cohort`, `hla_loh`, `hla_loh_cohort` | `ascat_cohort_notrun` writes the header-only cohort table (alongside the existing tumor-only companion); report renders ASCAT as not run |
| `run_verifybamid2=false` | Disables `wgs_verifybamid2` (1000G SVD panel) | `wgs_verifybamid2_notrun` writes not-run `.selfSM`/`.Ancestry` markers; `wgs_alignqc_summary` reports `contamination_freemix = not_assessed(no_selfSM)` |

Companions share the active rules' declared output paths and carry
complementary `when` gates, so the engine schedules exactly one producer per
output. A cohort with no scRNA samples also gets `scrna_integrate_none` /
`scrna_metrics_cohort_none` header-only companions, keeping the report DAG
resolvable without selecting a scRNA sample.

**Opt-in neoantigen environment (BigMHC).** `envs/pvac/pixi.toml` uses a
relative editable dependency on a local BigMHC checkout at
`envs/pvac/refdata/bigmhc_src` (BigMHC has no public wheel). The default
`scripts/bootstrap_envs.sh` skips `pvac`; to enable the module:

```bash
git clone https://github.com/griffithlab/bigmhc.git envs/pvac/refdata/bigmhc_src
git -C envs/pvac/refdata/bigmhc_src checkout 6c37f2cef8e0fc6095c9e1aff90ecfe167032df3
(cd envs/pvac && pixi lock --manifest-path pixi.toml)
scripts/prepare_bigmhc_shim.sh   # writes refdata/bin/bigmhc_predict (-j 4 -b 2048)
scripts/bootstrap_envs.sh pvac
oxo-flow run venus.oxoflow --arg run_neoantigen=true
```

`scripts/prepare_bigmhc_shim.sh` writes the `bigmhc_predict` wrapper into
`config.bigmhc_shim_dir` (`refdata/bin`, created by default): pVACtools
forwards no thread/batch arguments, so the shim pins `-j 4 -b 2048` and
forwards to the real console script in `envs/pvac`.

See [`docs/refdata.md`](docs/refdata.md) §11 for BigMHC/PRIME/MixMHCpred
licences, modeling paths, and pVACview.

## Cohort sheets

Two tab-separated files under `config/` define the cohort. Both are read by
the workflow via `[workflow] pairs_file = "config/pairs.tsv"` and
`sample_groups_file = "config/groups.tsv"`.

### `config/pairs.tsv` (paired and tumor-only cases)

| Column | Meaning |
|---|---|
| `pair_id` | Case/pair identifier used in output paths (`{pair_id}`). |
| `experiment` | Tumor sample id (the `{experiment}` used in per-sample paths/log labels). |
| `control` | Normal sample id. Non-empty selects paired rules; **leave empty for a tumor-only pair**. |

Example (paired cohort; tab-separated):

```tsv
pair_id	experiment	control
Pt01	Pt01-TD	Pt01-B
```

Example (tumor-only cohort; tab-separated):

```tsv
pair_id	experiment	control
Pt12	Pt12-TD	
```

A tumor-only row has an **empty third field** and therefore ends with a
literal tab after `Pt12-TD`. Editors that trim trailing whitespace can drop
it; generate or check the file explicitly, e.g.
`printf 'pair_id\texperiment\tcontrol\nPt12\tPt12-TD\t\n' > config/pairs.tsv`
or `cat -A config/pairs.tsv`. Keep paired and tumor-only rows in separate
files/cohorts: the parser requires the same field count on every row and
cohort aggregations assume a homogeneous cohort.

### `config/groups.tsv` (assay groups)

| Column | Meaning |
|---|---|
| `name` | Group name (e.g. `DNA`, `bulkRNA`, `scRNA`). |
| `samples` | Comma-separated sample ids. Quote the field when it contains commas. |
| `assay` | Assay metadata column exposed per sample as `wildcard.assay`; gate rules with values `wgs`, `rnaseq`, `scrna` (other metadata columns become `wildcard.<key>`). |

Example:

```tsv
name	samples	assay
DNA	"Pt01-TD,Pt01-B"	wgs
bulkRNA	"Pt01-TR"	rnaseq
scRNA	"Pt01"	scrna
```

Key rules and caveats:

- **Homogeneous cohort:** all pairs must be paired or all tumor-only. Mixed
  cohorts are unsupported for cohort aggregation rules (see
  [Analysis modes](#what-it-does)); pass `--arg tumor_only=true` for an
  all-tumor-only cohort so paired-only cohort rules redirect to their
  header-only companions.
- A sample id may appear in both sheets (tumor/control sample and group
  member); output paths are disjoint between group and pair rules.
- The `samples` field in `groups.tsv` is a quoted comma-separated list; sample
  ids in `pairs.tsv` and `groups.tsv` must match the FASTQ basenames
  (`raw/{sample}_R1.fastq.gz`, `raw/{sample}_R2.fastq.gz`).
- A missing `control` cell (empty field) is what drives the tumor-only
  `when = "wildcard.control == ''"` branches; do not fill it with `NA` or `-`.

## Groups and assay gating

`config/groups.tsv` maps sample ids to assay modules via three columns: `name`
(group name), `samples` (comma-separated ids), and `assay` (a group metadata
column that fans out per sample as the `wildcard.assay` value). Rules are
gated per sample instance with `when`:

- `when = "wildcard.assay == 'wgs'"` — DNA chain: fastp/fastqc run for DNA and
  bulk RNA (any non-scRNA assay), but BWA-MEM2/MarkDuplicates/BQSR only for DNA.
- `when = "wildcard.assay == 'rnaseq'"` — STAR + featureCounts.
- `when = "wildcard.assay == 'scrna'"` — dnbc4tools counting (raw FASTQs; no trimming).
- Gates may combine config flags: `when = "config.run_bqsr == 'true' && wildcard.assay == 'wgs'"`.

The `assay` name is arbitrary — any metadata column in `groups.tsv` becomes a
`wildcard.<key>` available to rules. A rule that mentions `{sample}` fans out
over **every** group; the `when` gate then prunes non-matching instances at
plan time, so `star_align` never tries to align a DNA sample. Rules that
aggregate with `expand_inputs` should expand over per-group lists
(`config.samples_DNA`, `config.samples_bulkRNA`, `config.samples_scRNA` —
auto-injected from groups.tsv) rather than the global `config.samples_list`,
which now mixes assays.

Note: a sample id declared both in `groups.tsv` and in `pairs.tsv`
(tumor/control) is allowed — the engine warns about duplicate owners but the
rule paths here are group/pair-disjoint, so outputs never collide.

Platforms: BGI (DNBSEQ/MGISEQ) and Illumina FASTQs are interchangeable downstream of fastp. Single-cell libraries are counted by dnbc4tools 3.0; the chemistry is pinned per run via the `scrna_chemistry` config key (default `scRNAv2HT`; accepted values `auto`, `scRNAv1HT`, `scRNAv2HT`, `scRNAv3HT`, `scRNAv5P` — MGI stomics/DNBSEQ kits). 10x Genomics libraries are not covered by the current scRNA module and would need an additional counting tool.

## Library strandedness

`featureCounts` strand mode is **configurable** via
`featurecounts_strandedness` in `venus.oxoflow` (default `"0"` = unstranded;
`"1"` = sense/forward, `"2"` = antisense/reverse; override per run with
`--arg featurecounts_strandedness=2`). The unstranded default was verified
empirically for this cohort rather than assumed — on a 200k read-pair subset
of one sample aligned with STAR (93.4% unique, 147k spliced reads), three
independent read-geometry checks against GENCODE exon structure all landed at
~50/50:

| Check | Same-strand as R1 | Opposite | Verdict |
|---|---|---|---|
| R1 orientation vs GTF exon strand | 50.4% | 49.6% | unstranded |
| R1 vs STAR `intronMotif` XS tag | 50.3% | 49.7% | unstranded |
| R1 vs splice-donor GT/CT motif from FASTA | 49.4% | 50.6% | unstranded |

Unstranded counting is strand-agnostic and remains correct regardless of the
true library type. If your own library is known stranded, set the config key
accordingly — and verify first: a stranded library counted with the wrong
`-s` silently halves or zeroes counts. Changing the value invalidates the
featurecounts instances and every downstream consumer of the count matrix
(merge_counts, neoantigen expression filter) on the next run.

## WGS alignment QC and sex check (per sample)

Every DNA sample gets `samtools flagstat` (mapping rate / duplicates),
`samtools stats` (insert-size distribution / GC) and a `mosdepth` depth
profile (`--by 1000000 --thresholds 10,20`: 1Mb windows + ≥10x/20x base
fractions — no whole-genome per-base file on disk) on the analysis-ready BQSR
BAM. `scripts/collect_alignqc.py` aggregates them into
`qc/alignqc/wgs_alignqc_summary.tsv` (one row per sample), which feeds
MultiQC, `report/cohort_summary.tsv` and the clinical report's WGS QC
section.

The summary also carries the **sex check** (`predicted_sex`): mosdepth
per-chromosome means vs autosome mean — M if X/A<0.75 and Y/A≥0.05, F if
X/A≥0.85 and Y/A≤0.02, else `ambiguous` (constants disclosed in the
collector; report renders them too). The cohort has no recorded sex metadata, so treat every call as a
coverage-based hypothesis to review, not a sample-sheet correction.

**Cross-sample contamination** is assessed per WGS sample by the gated
VerifyBamID2 rule (`wgs_verifybamid2`, default gate
`run_verifybamid2 = "true"`). It requires the VerifyBamID2 static binary
and the 1000G phase3 100k-marker GRCh38 SVD panel
(`verifybamid2_bin`, `verifybamid2_svd_prefix`; download details and md5/size
checks in [`docs/refdata.md`](docs/refdata.md) §13). The rule emits
`qc/alignqc/{sample}.selfSM` and `.Ancestry`; the collector writes FREEMIX
and depth/SNS/read counts into `qc/alignqc/wgs_alignqc_summary.tsv`
(`contamination_freemix`, `contamination_avg_dp`, `contamination_snp_count`,
`contamination_read_count`). With `--arg run_verifybamid2=false` (or when a
sample has no usable `selfSM` row) the companion `wgs_verifybamid2_notrun`
writes explicit not-run markers and the summary records
`contamination_freemix = not_assessed(no_selfSM)` — never a blank or zero.

## RNA fusion screening (screening-level)

`star_align` runs with `--chimSegmentMin 12 --chimOutType WithinBAM SoftClip
Junctions --chimJunctionOverhangMin 12` (STAR-Fusion sensitivity settings,
unique-mapping chimeras only) and keeps `Chimeric.out.junction` per sample.
`scripts/fusion_screen.py` aggregates split reads per junction, recomputes
anchor lengths from the p-extended CIGARs, annotates both breakpoints against
the GENCODE gene spans and flags hits against the curated
`actionable_fusion_pairs.tsv`. Output:
`rna/fusion/{sample}.fusion_candidates.tsv` →
`report/fusion_screen_cohort.tsv` → clinical report "RNA fusion screening"
section.

This is **screening-level, not a fusion caller** — no spanning-fragment
support, no transcript reconstruction, no RT-artifact filtering. Every row
carries the screening disclosure; positives require orthogonal RNA
confirmation (FISH/RT-PCR/panel). It COMPLEMENTS the Manta BND screen (RNA
junctions vs gDNA breakpoints see different evidence classes), it does not
replace it. Full reconstruction (STAR-Fusion) needs its own CTAT genome lib
index (~tens of GB) — P2.

## scRNA doublet/ambient QC

dnbc4tools 3.0 does not report ambient-RNA or doublet metrics, so the
`scrna_qc_doublet` rule (`rules/scrna.oxoflow`, env `envs/scrna_qc`) computes
them from the protected count matrices: scDblFinder on the called cells
(`filter_matrix/`) and DecontX with the empty-droplet background
(`raw_matrix/` minus `filter_matrix/`). It writes
`scrna/qc/{sample}.doublet_ambient.tsv` (doublet rate, DecontX contamination
quantiles, ambient identifiability cosines, cluster.csv coverage counts) and a
per-cell table.
`report/scrna_metrics.tsv` then carries `doublet_pct`, `ambient_pct`
(100 × DecontX median contamination, with `ambient_pct_method`) and
`ambient_identifiable` (cosine(ambient profile, mean-cell profile) < 0.90: a
homogeneous sample makes the ambient component weakly identifiable, so read
`ambient_pct` together with its cosine covariates; a missing/non-finite cosine
is `not_assessed(no_cosine)`). Cluster cosines are computed only on cells that
also appear in `analysis/cluster.csv`; the summary records
`n_cluster_matched` / `n_cluster_unmatched` so the covered fraction is
visible. Samples that lack a QC summary keep the explicit
`not_assessed(tool_lacks)` / `not_assessed(no_cosine)` markers (never blanks or
zeros — report consumers can tell "never measured" from "measured 0").

## Repository layout

```
venus.oxoflow        # main workflow: config + include list + chromosome scatter
rules/*.oxoflow      # rule fragments (qc, align, varcall, varcall_merge, annotation,
                     #   cnv, ascat, sv, msi, signature, rna, scrna, ecdna, clinical,
                     #   neoantigen, report)
scripts/             # python/R helpers (MAF conversion, TMB, SBS96 fit, cohort tables,
                     #   clinical report, …) + clean_intermediates.sh (disk cleanup)
docs/                # method rationale, reference data, cleanup guide +
                     #   artifacts.md (full output inventory & cleanup classes)
envs/<mod>/pixi.toml # pixi environments, one dir per module (env specs in rules point here)
resources/           # vendored data tables (COSMIC v3.1 SBS96 GRCh38 signature matrix)
config/pairs.tsv     # tumor/control pairing (control may be empty for tumor-only)
config/groups.tsv    # sample groups + assay metadata (DNA, bulkRNA, scRNA)
```

## Environments: materialize with bootstrap_envs.sh

The repo ships only `envs/<mod>/pixi.toml` + `pixi.lock` (~1MB); the
materialized environments (`envs/<mod>/.pixi/envs/default`, several GB per
module) are **not** part of the repo and must not be committed, copied, or
rsync'd around with it. Lifecycle:

```bash
# fresh clone / fresh vendored workdir — materialize all default module envs:
scripts/bootstrap_envs.sh
# after any pixi.toml / pixi.lock change — idempotent re-sync:
scripts/bootstrap_envs.sh            # or one module: scripts/bootstrap_envs.sh amplicon
# opt-in neoantigen env (requires the BigMHC checkout; see Heavy-module gates):
scripts/bootstrap_envs.sh pvac
```

Rules:

- `pixi.lock` is the single source of truth. **Never `pip install` into a
  module env at rule runtime** — that drifts the env from its lock and the
  engine's env fingerprint then re-invalidates the rule on every run
  (for example mosek in the amplicon env; it lives in the lock as a
  `[pypi-dependencies]` entry).
- Run workdirs need materialized envs to execute; checkouts (the portal
  copy, mirrors, backups) do not — keep checkouts lock-only and bootstrap
  only where you run. A checkout that accumulated a materialized `.pixi`
  tree should have it deleted (re-bootstrap on demand); the same class of
  env-drift risk motivated the deletion-by-default policy.
- `.gitignore` covers `envs/*/.pixi/` and the repo-root `.pixi/` cache so
  `git status` stays clean even where envs were materialized.

## Extending venus with a new module

A module is one rule fragment plus one environment; nothing else changes:

1. **`envs/<mod>/pixi.toml`** — the tool's conda-forge/bioconda deps. Keep it
   minimal; one env per module avoids the version conflicts that a shared
   env accumulates (e.g. Manta needs python 2.7 while delivery filtering
   needs modern bcftools — hence the separate `envs/sv` and `envs/varcall`).
2. **`rules/<mod>.oxoflow`** — a `[workflow]` header + `[[rules]]`. Conventions
   the rest of the pipeline relies on:
   - inputs reference upstream deliverables by path (`bqsr/{experiment}/…`,
     `deliver/{pair_id}.maf`) — the engine resolves producers automatically;
   - per-pair deliverables land in `deliver/{pair_id}.<mod>.<ext>`, per-sample
     analyses in `report/<mod>/{pair_id}.<ext>`; run logs go to `logs/`;
   - gate paired-only rules with `when = "wildcard.control != ''"` so a
     tumor-only pair simply skips the instance instead of failing;
   - gate COHORT rules that aggregate paired-only products with
     `when = "config.tumor_only != 'true'"`, and add a tumor-only companion
     rule sharing the same output path with the complementary gate
     `when = "config.tumor_only == 'true'"` (see `ascat_cohort` /
     `ascat_cohort_tumoronly` in `rules/ascat.oxoflow`) so downstream
     consumers keep a hard input to resolve;
   - tunables live as `[config]` keys in `venus.oxoflow` (overridable at run
     time with `--arg KEY=VALUE`), not as literals inside rules.
3. **Wire it up**: `[[include]] path = "rules/<mod>.oxoflow"` in `venus.oxoflow`
   plus any new `[config]` keys. One-off data tables (signature matrices,
   panels) go in `resources/` and are declared as rule inputs so checksums
   cover them.

### WES/panel compatibility checklist

WGS is the default; a WES/panel run needs these config keys set:

| Key | Purpose |
|---|---|
| `target_bed` | capture intervals — the documented anchor for the interval set; tools receive it via the `*_args` fragments below |
| `mutect_target_args` | e.g. `-L /path/regions.bed` — restricts Mutect2 to the capture targets. Mutect2 always adds `--interval-set-rule INTERSECTION` so the per-chromosome scatter interval is intersected with this `-L` set (GATK's default UNION would call the entire chromosome); do not put another `--interval-set-rule` in this fragment |
| `cnv_method` | `hybrid` for WES/panel capture (default `wgs`) |
| `cnv_targets_args` | e.g. `--targets /path/regions.bed` for CNVkit |
| `cnv_annotate_args` | optional, paired mode (reference-building) only: e.g. `--annotate /path/gene.bed` so the built reference `.cnn` and downstream `.cnr/.cns` carry gene names (default "" = gene column "-"). In tumor-only mode batch rejects it (cnvkit ≥0.9 flag conflict) — annotate the reference `.cnn` itself with `scripts/annotate_cnv_reference.py` instead |
| `sv_exome_args` | set `--exome` so Manta's off-target depth filters keep real WES events |
| `tmb_target_args` | e.g. `--target-bed /path/regions.bed` so `all_somatic_mut_per_mb` uses merged capture Mb and `tmb_mut_per_mb` uses the GTF CDS union intersected with the capture (never the whole capture); with no `target_bed` (WGS) coding Mb is the GTF CDS union |
| `msi_coverage` | `20` for WES depth floors — capture-restricted MSI is NOT supported (msisensor-pro has no BED flag). When `target_bed` is set, the raw-MSI fallback uses the WES 15% cutoff; WGS uses 3.5% |

### Operating on a run workdir (vendored workflow copy)

A run workdir (a self-contained vendored copy of this repository,
`<workdir>/`) contains its own copy of `venus.oxoflow`,
`rules/`, `scripts/`, `envs/`, `resources/`. oxo-flow binds environment
manifests and checkpoint fingerprints to **workdir-resolved paths**, so:

- run and dry-run from the workdir against its own copy (`oxo-flow dry-run
  venus.oxoflow`), never against the checkout elsewhere — otherwise every
  env manifest resolves to the checkout and everything looks stale;
- after editing the repo, sync changed files into the workdir first
  (`rsync -a rules/ scripts/ envs/ venus.oxoflow <workdir>/`);
- a config edit only invalidates rules that *reference* the changed keys;
  `oxo-flow dry-run venus.oxoflow` reports the exact stale/skip/completed
  split before anything runs (the `Summary: N rules` line, by contrast,
  counts total graph instances, not stale ones).

### Reviewing candidates in pVACview (neoantigen module)

pVACseq writes its full prediction run under
`neoantigen/{pair_id}/run/` (a D-class scratch directory — see
[docs/artifacts.md](docs/artifacts.md); it is regenerable, but **pVACview
needs it**, so do not delete it if you plan interactive review).
[pVACview](https://pvactools.readthedocs.io/en/latest/pvacview.html) — the
pVACtools review Shiny app — ships inside `envs/pvac` (it is a `pvactools`
entry point, same env as `pvacseq`):

```bash
# from the run workdir, with envs/pvac materialized:
pixi run --manifest-path envs/pvac/pixi.toml -- pvacview run neoantigen/{pair_id}/run/MHC_Class_I/
# --r_path (default "R") and --port (default 3333) are its only other options
```

The app serves on `0.0.0.0:3333` (hardcoded `shiny.host`/default `--port`;
`--port` overrides the in-app default). **On shared or multi-user hosts this
exposes the review interface on every network interface**: restrict access
with firewall rules or reach it through an SSH local-forward tunnel
(`ssh -L 3333:localhost:3333 <host>`) instead of opening the port publicly.
Upload the run dir's
`MHC_Class_I/all_epitopes.aggregated.tsv` as input 1 (Class I toggle) **and**
its `.aggregated.metrics.json` as input 2 — the metrics file is **required**,
not optional (the app hangs with empty threshold/VAF panels without it); an
additional Class II aggregate TSV and a gene-of-interest TSV are optional.
Verified against the pvactools 7.1.1 wheel and cross-checked file-by-file
against the 7.1.5 tag (the versions differ only in transcript-annotation
internals; CLI, inputs, and R stack are identical).

Honest deployment caveats (why pVACview is not a locked venus env):

- **R bring-up is operator-side.** `envs/pvac` is Python-only (pvactools,
  MHCflurry, tensorflow). pVACview is an R Shiny app: it execs
  `R -e "shiny::runApp(...)"` and `library()`s 21 CRAN packages
  (colourpicker, curl, data.table, dplyr, DT, fresh, ggplot2, jsonlite,
  plotly, plyr, purrr, RCurl, reshape2, shiny, shinycssloaders,
  shinydashboard, shinydashboardPlus, shinyWidgets, stringr, tibble, tidyr —
  union of server.R/ui.R/neofox_ui.R/anchor_and_helper_functions.R).
  Install R + these on the operator side; `--r_path` points at that R.
  Upstream's Dockerfile additionally installs shinyjs/shinythemes/RMySQL/
  ggbeeswarm, but nothing in 7.1.1/7.1.5 `library()`s them — the list above
  is the true set.
- **Network dependency at startup**: the app autoloads the cancer-census
  hotspot gene list from `raw.githubusercontent.com` (griffithlab/pVACtools)
  when the main table loads — air-gapped review hosts will hang or lose the
  "Gene of Interest" flagging (the demo-data button fetches from GitHub too).
- Review is a human pass over `neoantigen/{pair_id}/run/` products; nothing
  the app does feeds back into the pipeline's deliverables.

## Cleaning intermediates

Rule definitions carry two cleanup markers (see [docs/cleanup.md](docs/cleanup.md)):

- `temporary = true` on pure-scratch rules (trim FASTQs, per-chunk VCFs, …) —
  once the engine supports wildcard cleanup, a fully successful run reclaims
  them automatically;
- `protected_output = [...]` on delivery/report/ASCAT/CNV/RNA-count/scRNA rules —
  these artifacts survive `oxo-flow clean`.

```bash
scripts/clean_intermediates.sh                    # preview what a full clean deletes
scripts/clean_intermediates.sh --mode all --apply # backup deliver/report/ascat/msi, then clean
```

Note the trade-off: `clean` deletes files but not checkpoint bookkeeping, so a
later `oxo-flow run` lazily regenerates only what downstream rules need. All
detection results and deliverables (MSI scores included — `rules/msi.oxoflow`
protects `deliver/{pair_id}.msi.tsv` and `msi/reference.list`) are
`protected_output`; the script additionally tars the undeclared evidence-grade
side products (per-locus MSI detail, Manta germline VCFs, scRNA per-cell
results) before deleting anything.

Every artifact the pipeline produces, its cleanup class, and how each cleanup
strategy treats it is catalogued in
[docs/artifacts.md](docs/artifacts.md).

## Requirements

- Linux x86-64; tested and CI-pinned **oxo-flow v0.36.1** (workflow features require >= 0.24; v0.36.1 includes the `[engine]` disk-pressure guard).
- [pixi](https://pixi.sh) on PATH (workflow environments are materialized per module under `envs/<module>/.pixi/envs/default` via `scripts/bootstrap_envs.sh`; the optional `pvac` env is opt-in).
- Reference data (see `venus.oxoflow [config]` and [`docs/refdata.md`](docs/refdata.md) for the exact keys): GRCh38 FASTA + BWA-MEM2 index, STAR index + GENCODE GTF, GATK resource bundle (dbsnp/mills/gnomad/PoN), vep-rs binary + JSON cache, single-cell reference for dnbc4tools, CNVkit normal reference for tumor-only CNV, ASCAT G1000 hg38 reference set, AmpliconSuite ecDNA data repo (`aa_data_repo`), clinical knowledgebases (CIViC + ClinVar), and VerifyBamID2 binary + 1000G SVD panel. Opt-in modules additionally need neoantigen/TRUST4/arcasHLA references.

## Reference data

The repository ships **no large reference files**. Every `[config]` path in
`venus.oxoflow` defaults to a relative `refdata/<name>` placeholder, so
`validate`, `lint` and `dry-run` succeed on a fresh clone without touching
inputs. A real run requires the references described below — either stage
them under `refdata/` or override the relevant keys:

```bash
oxo-flow dry-run venus.oxoflow --arg genome_fa=/path/to/GRCh38.d1.vd1.fa \
  --arg gencode_gtf=/path/to/gencode.v47.primary_assembly.annotation.gtf
oxo-flow run venus.oxoflow --arg genome_fa=/path/to/GRCh38.d1.vd1.fa \
  --arg gencode_gtf=/path/to/gencode.v47.primary_assembly.annotation.gtf
```

[`docs/refdata.md`](docs/refdata.md) is the authoritative portable reference
contract: public source URL, version, download or build command, and
verification (checksums where upstream publishes them) for every asset
(genome/BWA index, GATK resources, STAR/GENCODE, VEP cache/binary,
single-cell reference, ASCAT/CNV, clinical knowledgebases, neoantigen tools,
ecDNA data repo, VerifyBamID2 panel). Run
`scripts/verify_refdata.sh venus.oxoflow` to validate a configured layout.

Rules for keys consumed by opt-in modules (`run_tcr`, `run_hla_rna`,
class-II predictors, `run_neoantigen` default false) only fire when that
module is switched on. `run_ecdna`, `run_ascat` and `run_verifybamid2`
default to `true`; disable with `--arg KEY=false` when their references or
tools are absent — header-only companions keep the report chain resolvable.
The `[engine]` disk guard defaults to 20G hold / 100G reclaim; raise both in a
cohort file for large shared volumes.

## Configuration defaults and units

All keys live in `venus.oxoflow [config]`; override any per run with
`--arg KEY=VALUE`. Reference-path keys are covered by
[`docs/refdata.md`](docs/refdata.md); this table lists behavioural defaults.

| Key(s) | Default | Meaning / units |
|---|---|---|
| `pairs_file`, `sample_groups_file` | `config/pairs.tsv`, `config/groups.tsv` | Cohort sheets (see [Cohort sheets](#cohort-sheets)). |
| `featurecounts_strandedness` | `"0"` | featureCounts `-s`: 0 unstranded, 1 sense, 2 antisense. |
| `target_bed`, `target_mb`, `tmb_target_args`, `mutect_target_args` | `""`, `3000`, `""`, `""` | WES/panel capture config: `target_bed` empty = WGS; `target_mb` is the all-somatic TMB denominator in Mb; pass `--arg tmb_target_args="--target-bed ..."`/`mutect_target_args`/`cnv_targets_args`/`sv_exome_args` for capture. |
| `cnv_method` | `"wgs"` | CNVkit binning: `wgs` or `hybrid` (WES/panel). |
| `msi_coverage` | `"15"` | MSIsensor-pro `-c` per-site coverage floor (15 WGS; 20 recommended WES); `msi_targets_args` reserved empty. |
| `run_bqsr` | `"true"` | GATK BQSR; `false` uses `bqsr_passthrough` and keeps downstream paths. |
| `tumor_only`, `has_dna` | `"false"`, `"true"` | Cohort mode / DNA-presence flags; set `tumor_only=true` for an all-tumor-only cohort. |
| `run_ecdna`, `run_ascat`, `run_verifybamid2` | `"true"` | Reference-heavy module gates (see [Heavy-module gates](#heavy-module-gates)). |
| `run_neoantigen` | `"false"` | Opt-in neoantigen module (requires `envs/pvac` + BigMHC checkout); `--arg run_neoantigen=true` enables. |
| `run_tcr`, `run_hla_rna`, `run_hla_loh`, `run_scrna_corr` | `"false"` | Opt-in bulk-RNA TCR/HLA, HLA-LOH and scRNA corroboration modules. |
| `scrna_chemistry`, `scrna_min_umi` | `"scRNAv2HT"`, `1000` | dnbc4tools chemistry (`auto`, `scRNAv1HT`, `scRNAv2HT`, `scRNAv3HT`, `scRNAv5P`) and minimum UMI threshold. |
| `neo_binding_nm`, `neo_min_alleles` | `500`, `2` | pVACseq binding threshold (nM) and minimum alleles per pair. |
| `neo_predictors`, `neo_predictors_seq` | MHCflurry MixMHCpred PRIME BigMHC_EL BigMHC_IM; + MHCnuggetsII MixMHC2pred | Class-I predictor list for pVACfuse; class-I+II list for pvacseq. |
| `verifybamid2_bin`, `verifybamid2_svd_prefix` | `refdata/verifybamid2/...` | VerifyBamID2 binary and 1000G SVD panel prefix. |
| `[engine] min_free_disk`, `reclaim_free_disk` | `"20G"`, `"100G"` | Disk-pressure hold/reclaim thresholds. |

## Running, provenance and config overrides

`--provenance` records a sha256 digest of every rule output into
`.oxo-flow/checkpoint.json` (`checksums`) as the rule executes. Verify any
checkpoint later without re-running anything:

```bash
oxo-flow provenance verify .oxo-flow/checkpoint.json
# Summary: <N> matched, 0 mismatched, 0 missing
```

Digests are content-addressed, so a moved/renamed path or a silently
truncated file is caught on verify rather than discovered downstream — the
reproducibility guarantee that makes a re-run avoidable when nothing changed.
Note the skip path does not backfill: a workdir first run *without*
`--provenance` has up-to-date outputs but no digests, and can be backfilled
in place by writing each up-to-date output's sha256 into `checksums` (no
`pvacseq`/aligner re-execution) — `provenance verify` then reads them
unchanged.

Every config key can be overridden per run without editing the file:

```bash
oxo-flow run venus.oxoflow --arg target_bed=/path/to/exome.bed \
  --arg mutect_target_args="-L /path/to/exome.bed" --arg cnv_method=hybrid \
  --arg cnv_targets_args="--targets /path/to/exome.bed" --arg sv_exome_args="--exome" \
  --arg tmb_target_args="--target-bed /path/to/exome.bed" --arg msi_coverage=20
```

Note: `run_bqsr=false` is supported via the companion rule `bqsr_passthrough`
(rules/align.oxoflow), which publishes the un-recalibrated markdup BAM and
its declared Picard `.markdup.bai` index under the same `bqsr/{sample}/`
paths every downstream caller consumes — the somatic chain stays fully
producible, just without recalibration (`{sample}.recal.table` then holds a
placeholder noting that no model was fit). There is no samtools fallback.

## Outputs of note

- `deliver/{pair_id}.somatic.pass.vcf.gz` — PASS somatic variants (unannotated)
- `deliver/{pair_id}.somatic.pass.vep.vcf.gz` — VEP-annotated VCF
- `deliver/{pair_id}.maf` — MAF (2.4.1 subset) for downstream TMB/mutational-signature tools
- `qc/alignqc/{sample}.selfSM`, `.Ancestry` — VerifyBamID2 contamination estimates for WGS samples (default `run_verifybamid2=true`; see [WGS alignment QC](#wgs-alignment-qc-and-sex-check-per-sample))
- `deliver/{pair_id}.sv.vcf.gz` — Manta somatic SVs filtered to PASS (paired); `deliver/{pair_id}.sv.tumoronly.vcf.gz` — unscored tumorSV candidates with PR/SR support (tumor-only)
- `deliver/{pair_id}.msi.tsv` — MSIsensor-pro MSI score (paired runs only; tumor-only MSI needs a panel-of-normals baseline)
- `report/signatures/{pair_id}.sbs96.counts.tsv` / `.exposures.tsv` — SBS96 channel counts and NNLS-fitted COSMIC v3.1 exposures (with cosine similarity in the run log)
- `report/tmb/{pair_id}.tmb.tsv` — TMB under two conventions: `tmb_mut_per_mb` (coding non-silent per coding Mb — clinical; FDA label ≥13 mut/Mb since 2026-10-16, with 10–<13 legacy context) and `all_somatic_mut_per_mb` (all PASS per target Mb — WGS literature convention). Zero-variant pairs get an explicit zero-call row (0.000), not a missing row.
- `report/venus_clinical_report.html` — cohort report; its methods section is generated from `rule_runs` in `.oxo-flow/checkpoint.json`, so it always describes the commands that actually executed
- `qc/multiqc/multiqc_report.html`, `rna/qc/rna_qc_summary.tsv`, `report/scrna_metrics.tsv`
- `qc/alignqc/wgs_alignqc_summary.tsv` — per-sample WGS mapping rate, duplicate rate, depth, ≥10x/20x fractions, insert-size median, sex check, and VerifyBamID2 contamination (FREEMIX; `not_assessed(no_selfSM)` only when the gate is off or `selfSM` is missing)
- `report/fusion_screen_cohort.tsv` — RNA fusion screening candidates (panel hits first; screening-level, needs orthogonal confirmation)
- `report/msi_frameshift_cohort.{tsv,md}` — MSI-H × frameshift-neoantigen cohort page; missing sides render the explicit `not_available` sentinel (tumor-only cohorts carry header-only MSI; see `docs/method-rationale.md`)

## Docs and support

- [`docs/refdata.md`](docs/refdata.md) — portable reference provenance, download/build commands and verification (checksums where upstream publishes them).
- [`docs/method-rationale.md`](docs/method-rationale.md) — methodology choices and limitations.
- [`docs/artifacts.md`](docs/artifacts.md) — full output inventory and cleanup classes.
- [`docs/cleanup.md`](docs/cleanup.md) — cleanup modes and protected outputs.
- [`docs/env_policy.md`](docs/env_policy.md) — pixi environment and lock policy.
- [`CHANGELOG.md`](CHANGELOG.md) — release history.
- [`docs/internal/`](docs/internal/README.md) — maintainer historical records.

## License

Apache-2.0 — see [LICENSE](LICENSE).
