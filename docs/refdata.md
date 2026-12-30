# Reference data — provenance, download and verification

Every external reference file the venus pipeline consumes: where it comes
from, which version, how to build or download it, and how it is verified.
**Rule:** if a step needs data that is not in the repository, this page must
say exactly how to obtain it — reference provenance must not live only in
someone's shell history.

Two categories exist by design:

1. **Repo-tracked (`resources/`)** — small, stable, versioned with the
   pipeline: `resources/cosmic_v3.1_sbs96_grch38.txt` (COSMIC v3.1 SBS96
   signature matrix, consumed by `signature_fit`).
2. **Host-provided references** — too large or site-specific to commit. In
   the shipped `venus.oxoflow` template, `[config]` paths are relative
   `refdata/<name>` placeholders so the workflow validates and dry-runs
   without the files present. A real run needs those files, or overrides that
   point at your own copies:

```bash
oxo-flow run venus.oxoflow --arg genome_fa=/path/to/GRCh38.d1.vd1.fa ...
```

Use any reference root you like (the examples below use `refdata/` relative
to the run workdir). Keep large data outside the git checkout; do not commit
references. Verify a configured layout with:

```bash
scripts/verify_refdata.sh venus.oxoflow
```

| Asset | Config key(s) | Version | Section |
|---|---|---|---|
| GRCh38 FASTA + BWA-MEM2 index | `genome_fa/fai/dict`, `bwa_prefix` | GATK bundle d1.vd1 | §1 |
| GATK known-sites resources | `dbsnp`, `mills`, `gnomad`, `pon` | hg38 bundle | §2 |
| STAR index | `star_index` | GRCh38 + GENCODE v47 | §3 |
| GENCODE annotation | `gencode_gtf` | v47 (primary assembly) | §4 |
| VEP cache | `vep_cache_dir`, `vep_bin` | Ensembl 113, GRCh38 | §5 |
| dnbc4tools reference | `scrna_reference`, `scrna_bin` | vendor bundle | §6 |
| CNVkit tumor-only reference | `cnv_reference` | optional, not deployed | §7 |
| ASCAT G1000 hg38 WGS set | `ascat_refdir` | ASCAT 3.2 / Zenodo 14008443 | §8 |
| MSIsensor-pro reference list | (derived) | generated per run | §9 |
| Clinical KB (CIViC + ClinVar) | `civic_*_tsv`, `clinvar_vcf` | CIViC monthly + ClinVar weekly | §10 |
| Neoantigen references/tools | `vep_perl_cache`, `vep_plugins_dir`, `mhcflurry_data_dir`, `prime_dir`, `mixmhcpred_dir`, `bigmhc_shim_dir` | VEP 113 layout / MHCflurry 2.x / PRIME 2.1 / MixMHCpred 3.0 / BigMHC 1.0.1 | §11 |
| ecDNA / AmpliconSuite data repo | `aa_data_repo` | suite install.sh bundle | §12 |
| VerifyBamID2 + 1000G SVD panel | `verifybamid2_bin`, `verifybamid2_svd_prefix` | VerifyBamID2 v2.1.0, 100k b38 panel | §13 |

---

## 1. Genome FASTA + BWA-MEM2 index — `GRCh38.d1.vd1`

- **Config paths:** `genome_fa`, `genome_fai`, `genome_dict`, `bwa_prefix`
  (default `refdata/GRCh38.d1.vd1.fa`).
- **Origin:** GATK resource bundle GRCh38 d1.vd1 (decoy-aware, UCSC-style
  `chr`-prefixed contigs), public Broad/Google Cloud bucket:
  `https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta`.
  The bucket object is named `Homo_sapiens_assembly38.fasta`; save it under
  the config default name `refdata/GRCh38.d1.vd1.fa`.
- **Sidecars:** `samtools faidx` produces `.fai`; `gatk CreateSequenceDictionary`
  produces `.dict`.
- **BWA-MEM2 index:** co-located with the FASTA (`.0123`, `.amb`, `.ann`,
  `.bwt.2bit.64`, `.pac`), prefix = `bwa_prefix`; rebuild with
  `bwa-mem2 index <genome.fa>`.
- **Verify:** `scripts/verify_refdata.sh` checks FASTA, `.fai`, `.dict` and
  each BWA index file; mapping fails fast on a missing index.

## 2. GATK known-sites / germline resources (hg38)

From the [Broad resource bundle](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811),
each with a `.tbi` index; point the config keys at your copies:

| File | Config key | Used by |
|---|---|---|
| `Homo_sapiens_assembly38.dbsnp138.vcf.gz` | `dbsnp` | BQSR known-sites (SNV mask), MuSE |
| `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz` | `mills` | BQSR known-sites (indel mask) |
| `af-only-gnomad.hg38.vcf.gz` | `gnomad` | Mutect2 germline resource |
| `1000g_pon.hg38.vcf.gz` | `pon` | Mutect2 panel of normals (tumor-only filtering) |

- **Verify:** `bcftools index -t` succeeds; BQSR/Mutect2 fail fast on
  contig-name mismatch, which cross-checks the build.

## 3. STAR index — `star_index_GRCh38_d1vd1`

- **Config path:** `star_index` (default `refdata/star_index_GRCh38_d1vd1`).
- **Build** from §1 FASTA + §4 GENCODE GTF (set `--sjdbOverhang` to read length
  minus 1):

```bash
STAR --runMode genomeGenerate --runThreadN 24 \
  --genomeDir refdata/star_index_GRCh38_d1vd1 \
  --genomeFastaFiles refdata/GRCh38.d1.vd1.fa \
  --sjdbGTFfile refdata/gencode.v47.primary_assembly.annotation.gtf \
  --sjdbOverhang 149
```

If read length changes, rebuild with the new `--sjdbOverhang`: the 2-pass
STAR junction-insertion pass depends on it.
- **Verify:** `genomeParameters.txt` records the build command, genome and
  GTF; it is the provenance record.

## 4. GENCODE v47 annotation

- **Config path:** `gencode_gtf` (default
  `refdata/gencode.v47.primary_assembly.annotation.gtf`).
- **Origin:**
  `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.primary_assembly.annotation.gtf.gz`
  (gunzip in place). Used by STAR index build, `featureCounts -a` and
  `rna_qc --gtf`.
- **Verify:** `zcat | md5sum` against the release-page checksum; GENCODE
  publishes per-file md5 sums.

## 5. VEP cache — Ensembl 113 (GRCh38)

- **Config paths:** `vep_cache_dir` (default `refdata/vep_cache`) and
  `vep_bin` (default `refdata/vep`; vep-rs 0.3.1, the Rust VEP
  re-implementation).
- **Origin:** Ensembl VEP cache tarball:
  `https://ftp.ensembl.org/pub/release-113/variation/vep/homo_sapiens_vep_113_GRCh38.tar.gz`,
  in the vep-rs layout; `info.json` records `cache_version: 113`,
  `assembly: GRCh38`, with transcripts under `transcripts/`. Install the
  vep-rs 0.3.1 binary from its upstream release at `vep_bin`.
- **Verify:** `info.json` reports cache version/assembly; annotating a
  dbSNP-known variant must return its rsID, and the annotation log echoes the
  cache version.

## 6. dnbc4tools single-cell reference — `ref-Homo_sapiens`

- **Config paths:** `scrna_reference` (default `refdata/ref-Homo_sapiens`)
  and `scrna_bin` (default `refdata/dnbc4tools`). The reference is a ~35 GB
  prebuilt genomeDir + whitelists.
- **Origin:** BGI **vendor bundle** shipped with dnbc4tools 3.0 for DNBelab
  C-series chemistry. Vendor-matched chemistry data cannot be reconstructed
  generically; use the bundle distributed for your exact kit version.
- **Verify:** dnbc4tools validates the reference at startup and reports its
  identity in the count log; `scripts/verify_refdata.sh` checks the directory
  is non-empty and the binary executable through the configured path.

## 7. CNVkit tumor-only reference — optional

- **Config path:** `cnv_reference` (default `refdata/hg38.wgs.reference.cnn`).
- **Status:** optional; paired runs do not need it (`cnvkit_paired` builds a
  per-pair reference from the matched normal). Tumor-only CNV needs a prebuilt
  normal reference built from a normal cohort:

```bash
cnvkit.py batch tumor.sample.bam -n normals/*.bam -m reference \
  -f refdata/GRCh38.d1.vd1.fa --method wgs -d refdata/cnvkit_reference/
```

- **Annotation:** a reference `.cnn` built without `--annotate` has gene `-`;
  paired runs can pass `cnv_annotate_args = --annotate <gene.bed>` when
  building the reference. For a prebuilt tumor-only reference, re-annotate the
  file itself with `scripts/annotate_cnv_reference.py <ref.cnn> <gene.bed>`
  (do not pass `cnv_annotate_args` in tumor-only mode; cnvkit batch rejects
  it as a reference-construction flag). The script imports `skgenome` (a
  CNVkit dependency), so run it inside the CNVkit environment — e.g.
  `pixi run --manifest-path envs/cnv/pixi.toml -- python3 scripts/annotate_cnv_reference.py <ref.cnn> <gene.bed>`
  (the plain `cnvkit.py batch` example above already runs inside that env;
  a bare `python3 scripts/annotate_cnv_reference.py ...` on the host fails
  with `ModuleNotFoundError: No module named 'skgenome'`).
- **Verify:** `test -s "$cnv_reference"` before enabling tumor-only CNV; a
  configured-but-missing reference is WARN-only in `verify_refdata.sh`.

## 8. ASCAT G1000 hg38 WGS reference set (Zenodo 14008443)

- **Config path:** `ascat_refdir` (default `refdata/v3.2-hg38-wgs`).
- **Origin:** official VanLoo-lab ASCAT NGS references,
  `https://zenodo.org/records/14008443` — allele/loci files for alleleCounter,
  GC-content and replication-timing tables for logR correction (see
  `docs/method-rationale.md` §13).
- **Download + verify (automated):**

```bash
scripts/download_ascat_refdata.sh -o refdata/v3.2-hg38-wgs
# flaky link: add -r (resume loop); md5 verification still runs
```

The script size- and md5-checks all four zips (`refdata/ascat_hg38_wgs.md5`,
tracked in the repo) before extraction and validates the unpacked tables
(22 allele + 22 loci files; GC/RT are tab-separated with a header, 18 fields
per row; RT spans chr1–X). The zips ship `GC_G1000_hg38.txt` /
`RT_G1000_hg38.txt`; the script copies them to the `*_WGS_hg38.txt` names the
ASCAT rules pass via `--gc`/`--rt`.
- **Naming:** the pipeline consumes the plain-numbered set
  (`G1000_alleles_hg38_1..22.txt`, `G1000_loci_hg38_1..22.txt`); ASCAT's
  `readAlleleFiles` derives the chromosome from the filename, while file
  content and BAM contigs are chr-prefixed. A chr-prefixed copy is accepted
  as fallback.
- **Verify after any move/re-download:** `scripts/verify_refdata.sh` re-runs
  table validation without downloading.
- **Known failure mode:** never trust a resumed transfer without the md5
  gate — a truncated/concatenated variable-length download can pass a size
  glance and fail later inside ASCAT.

## 9. MSIsensor-pro reference list — derived, not downloaded

`msi_paired` generates the microsatellite locus list per cohort from the
genome FASTA with `msisensor-pro scan -d $genome_fa` (rule `msisensor_scan`,
shared across pairs). Provenance is therefore exactly §1's FASTA.

## 10. Clinical knowledgebases — CIViC monthly dump + ClinVar weekly VCF

Consumed by `rules/clinical.oxoflow`. Stage the files in a directory you
populate (`scripts/prepare_clinical_kb.sh` defaults to
`${CLINICAL_KB_DIR:-refdata/clinical_kb}`):

| File | Origin | Refresh |
|---|---|---|
| `<TAG>-VariantSummaries.tsv` | CIViC monthly release (CC0), `civicdb.org/releases` | monthly |
| `<TAG>-AcceptedClinicalEvidenceSummaries.tsv` | same release | monthly |
| `<TAG>-AcceptedAssertionSummaries.tsv` | same release (`amp_category` carries the AMP tier backbone) | monthly |
| `clinvar.vcf.gz` (+`.tbi`) | NCBI `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/` | weekly |
| **`clinvar.chr.vcf.gz` (+`.tbi`)** | **derived locally**: contigs renamed `1`→`chr1` etc. (`bcftools annotate --rename-chrs`); this is the file `clinvar_vcf` points at, because NCBI's unprefixed contigs would make the join silently empty | rebuilt by the prep script when `clinvar.vcf.gz` updates |
| `.civic_tag` | marker written by the prep script (which CIViC tag this directory is complete for) | per refresh |

`scripts/prepare_clinical_kb.sh` discovers the latest CIViC monthly release
via the public GraphQL API, downloads the TSVs + ClinVar VCF idempotently, and
prints explicit `civic_variant_tsv` / `civic_evidence_tsv` /
`civic_assertion_tsv` / `clinvar_vcf` paths plus `clinical_kb_tag` to paste
into `[config]`. The shipped `[config]` keys point directly at
`refdata/<file>` placeholders (not at `refdata/clinical_kb/`); replace them
with the printed paths (or map your directory layout accordingly).

**Coordinate-build caveat:** CIViC variant coordinates are GRCh37 while the
pipeline is GRCh38. `clinical_snv_annotate` joins only ClinVar and gnomAD by
GRCh38 coordinates; CIViC matching in `scripts/clinical_tier.py` is
build-independent — gene + normalized protein change (primary), ClinVar
VariationID bridge (secondary), GRCh38 coordinates (tertiary), and AA-interval
overlap for in-frame indels/delins/dups (quaternary). Interval matches are
labelled `interval:<op>:<start>-<end>` in `tier_basis`; named events without
residue coordinates fall through to `no_kb_match` honestly.

OncoKB is optional (`oncokb_token_file`): no public bulk download; use the
REST API with a free academic token from <https://www.oncokb.org/api-access>.
Do not commit OncoKB content. `scripts/clinical_oncokb.py` queries the
token-gated annotate endpoint live for missense protein-altering SNVs, scoped
by `cohort_tumor_type` via an OncoTree code (recorded per row as
`oncokb_tumor_type`, with `oncokb_data_version`, `oncokb_level`,
`oncokb_treatment`, `oncokb_mutation_effect`, `oncokb_oncogenic`,
`oncokb_fda_level`). API failures degrade to empty `oncokb_*` columns with a
stderr note; with an empty token file the `clinical_oncokb_skip` companion
passes the CIViC-only table. `scripts/prepare_oncokb_snapshot.sh` targets the
optional demo endpoint and is not used by the rules — offline snapshot mode
is not populated with the academic token, so the live annotate endpoint is
the production path.

## 11. Neoantigen module references — SpecHLA + pVACtools (opt-in)

| Component | Source | License / redistribution | Deployment |
|---|---|---|---|
| SpecHLA 1.0.12 | bioconda (`spechla`), IMGT HLA db bundled (MIT) | MIT | `envs/hla` (pixi) |
| pVACtools 7.1.5 | PyPI (`pvactools`) in `envs/pvac` | BSD-3-Clause-Clear | opt-in `envs/pvac` |
| MHCflurry 2.x | PyPI in `envs/pvac` | Apache-2.0; models pre-fetched by `scripts/prepare_neoantigen_ref.sh` into `refdata/mhcflurry_data` | `mhcflurry_data_dir` |
| PRIME 2.1 | GfellerLab/PRIME tag `V2.1` (GitHub) | **LICR academic license — non-commercial** | Copy to `refdata/PRIME-2.1` (`prime_dir`). Upstream ships Windows `lib/PRIME.exe`; rebuild `lib/PRIME.x` for Linux (`g++ -O3 PRIME.cc -o PRIME.x`) |
| MixMHCpred 3.0 | GfellerLab/MixMHCpred (GitHub) | **LICR academic license — non-commercial** | Copy to `refdata/MixMHCpred-3.0` (`mixmhcpred_dir`); Python deps in `envs/pvac`, `mafft` installed in `envs/pvac`; PRIME's launcher requires MixMHCpred ≥3.0 on PATH |
| BigMHC_IM / BigMHC_EL | `griffithlab/bigmhc` (public repo, version 1.0.1; pinned commit `6c37f2cef8e0fc6095c9e1aff90ecfe167032df3`) | **JHU Academic License — non-commercial** | opt-in `envs/pvac`: place a checkout at `envs/pvac/refdata/bigmhc_src` and regenerate the lock (see below); pVACtools calls `bigmhc_predict`, resolved through `config.bigmhc_shim_dir` (`refdata/bin`, wrapper written by `scripts/prepare_bigmhc_shim.sh`) |
| NetMHCpan 4.1b / NetMHCIIpan | `services.healthtech.dtu.dk` | **DTU academic license — no redistribution** | Excluded from default predictions; operator may install manually into `refdata/dtu_mhc` |
| TRUST4 1.1.10 | bioconda (`trust4`), repo `liulab-dfci/TRUST4` | MIT | `envs/tcr` + `scripts/prepare_trust4_ref.sh` for `bcrtcr.fa` + `human_IMGT+C.fa` |
| arcasHLA 0.6.0 | bioconda (`arcashla`), repo `RabadanLab/arcasHLA` | GPL-3.0 | `envs/arcas` + `scripts/prepare_arcas_ref.sh` (builds `dat/` inside the env prefix) |
| spechla-loh | SpecHLA 1.0.12's built-in `cal.hla.copy.pl` | MIT | via `envs/hla`; DASH is not packaged on bioconda/PyPI (see `rules/hla_qc.oxoflow` and `docs/method-rationale.md`) |
| pVACview | ships in the `pvactools` wheel | BSD-3-Clause-Clear | `envs/pvac` launcher; it execs an operator-side R Shiny stack (21 CRAN packages; see README pVACview section) |

**Opt-in pvac environment (BigMHC):** `envs/pvac/pixi.toml` uses a relative
editable path dependency on BigMHC (`refdata/bigmhc_src` under the pvac env
directory) because BigMHC is not published as a public wheel. Default
`scripts/bootstrap_envs.sh` skips `pvac`; to enable the neoantigen module:

```bash
git clone https://github.com/griffithlab/bigmhc.git envs/pvac/refdata/bigmhc_src
git -C envs/pvac/refdata/bigmhc_src checkout 6c37f2cef8e0fc6095c9e1aff90ecfe167032df3
(cd envs/pvac && pixi lock --manifest-path pixi.toml)   # regenerate after supplying the checkout
scripts/prepare_bigmhc_shim.sh                          # writes refdata/bin/bigmhc_predict
scripts/bootstrap_envs.sh pvac
oxo-flow run venus.oxoflow --arg run_neoantigen=true
```

`run_neoantigen` defaults to `false` so a fresh clone can bootstrap and run
without this opt-in dependency; the companion rules write header-only/not-run
markers and the report renders neoantigen as not run. `config.bigmhc_shim_dir`
points at `refdata/bin`, where `scripts/prepare_bigmhc_shim.sh` writes the
`bigmhc_predict` wrapper pinning `-j 4 -b 2048` and forwarding to the real
console script in `envs/pvac` (pVACtools forwards no thread/batch arguments
and the CLI default batch size can OOM).

Data flow: `bqsr/{sample}.bqsr.bam` → SpecHLA (`hla/{sample}/`) →
`hla_parse.py` → alleles TSV → `pvac_alleles.py` (∩ MHCflurry-supported) →
`vep_reannotate_plugins` (offline Perl VEP + Wildtype/Frameshift plugins) →
`pvacseq run` → `neoantigen_report.py` (expression filter TPM≥1 from
`rna/counts/{pair_id}-TR.featurecounts.txt`). Tumor purity is not passed in
the tumor-only organoid cohort (near-clonal tumor; ASCAT needs matched
normal); pvactools estimates purity from variant VAFs. pvactools 7.x has no
`--tumor-ploidy` argument. Class-II predictions use the free/open
MHCnuggetsII + MixMHC2pred predictors; DTU tools are not required.

Immunogenicity layer: the class-I predictor list includes MixMHCpred, PRIME,
BigMHC_EL and BigMHC_IM, resolved as bare names along the `PATH` exported in
`rules/neoantigen.oxoflow` (`{config.bigmhc_shim_dir}`, `{config.prime_dir}`,
`{config.mixmhcpred_dir}`, `{config.mixmhc2pred_dir}`, `{config.pvac_env_bin}`).
pVACtools writes native per-method score columns; `neoantigen_report.py`
carries them through (`immuno_method`, `immuno_pct`, `flag_immuno_bigmhc`,
`flag_immuno_consensus`, `prime_im_score`, `bigmhc_im_score`,
`bigmhc_el_score`, `mixmhcpred_score`) alongside the legacy PRIME-only
`flag_immunogenic`. `collect_neoantigen.py` pivots the corresponding cohort
counts. `icb_linkage_page` joins neoantigen burden counts from
`report/neoantigen_cohort.tsv` with MSI status, TMB and HLA-LOH into
`report/icb_linkage_cohort.{tsv,md}`; unavailable sides use an explicit
`not_available` sentinel.

The offline-VEP deployment is separate from §5's vep-rs setup: config keys
`vep_perl_cache` (standard Ensembl cache layout readable by Perl VEP) and
`vep_plugins_dir` (Wildtype.pm + Frameshift.pm from Ensembl/VEP_plugins at the
matching release tag). Build both from the same Ensembl release-113 tarball
§5 names; `scripts/prepare_neoantigen_ref.sh` audits the plugin directory.

P1 additions: pVACfuse consumes Manta SV output converted to Arriba format
(`scripts/manta_to_arriba.py`); TRUST4 (`run_tcr`) and arcasHLA (`run_hla_rna`)
are opt-in bulk-RNA modules; spechla-loh (`run_hla_loh`) reuses `envs/hla`;
pVACview review is operator-side R (README section).

## 12. ecDNA / AmpliconSuite data repo — `aa_data_repo`

- **Config path:** `aa_data_repo` (default `refdata/aa_data_repo`; ~27 GB with
  GRCh38/GRCh38_viral/mm10 subdirectories).
- **Origin:** AmpliconSuite's data repo, downloaded once with the suite's
  `install.sh` (github.com/AmpliconSuite/AmpliconSuite-pipeline): conserved
  region seed blacklist (`GRCh38/conserved_gain5_hg38.bed`), gene models,
  centromere gaps and the prebuilt tumor-only CNVkit reference
  (`GRCh38/GRCh38_cnvkit_filtered_ref.cnn`) consumed via `AA_DATA_REPO`.
- **Verify:** `scripts/verify_refdata.sh` checks the directory is non-empty,
  the species subdirectories, and the CNVkit reference/seed blacklist files.

## 13. VerifyBamID2 + 1000G phase3 100k-marker b38 SVD panel — `verifybamid2_*`

Consumed by `rules/qc.oxoflow` `wgs_verifybamid2` (cross-sample contamination;
FREEMIX → `contamination_freemix` in `qc/alignqc/wgs_alignqc_summary.tsv`).

- **Config paths:** `verifybamid2_bin` (default
  `refdata/verifybamid2/VerifyBamID`) and `verifybamid2_svd_prefix` (default
  `refdata/verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat`).
- **Origin:** `github.com/Griffan/VerifyBamID` release v2.1.0 — download a
  Linux x86_64 release ZIP (assets named `VerifyBamID-Linux-*.zip`) and
  extract the binary named `VerifyBamID` (static Linux x86_64 binary with
  bundled htslib, 1,879,424 bytes, md5
  `2b1c86735109a1a4dd201ba312dd151a`); place it at
  `refdata/verifybamid2/VerifyBamID`. Panel files come from the repo's
  `resource/` directory (`1000g.phase3.100k.b38.vcf.gz.dat.{bed,V,UD,mu}`):
  `.bed` 2,785,762 bytes with 100,000 chr-prefixed markers; `.V` 130,367 bytes;
  `.UD` 3,455,114 bytes, md5 `e93de9cf95d30486606e3f35b381d93c`; `.mu`
  3,757,973 bytes.
- **Contig match:** panel `.bed` contig names are chr-prefixed and match
  `GRCh38.d1.vd1.fa` (chr1 first marker 874495).
- **Verify:** md5/size check the four panel files and binary. A run on one BAM
  emits `*.selfSM` (header `#SEQ_ID RG CHIP_ID #SNPS #READS AVG_DP FREEMIX ...`)
  and `*.Ancestry` (PC1/PC2 Intended/Contaminating). Runtime on a ~55 GB WGS
  BAM is ~1.5 min at 4 threads.
- **Not-assessed semantics:** if `run_verifybamid2=false`, the companion
  `wgs_verifybamid2_notrun` writes not-run `.selfSM`/`.Ancestry` markers and
  `wgs_alignqc_summary` records `contamination_freemix =
  not_assessed(no_selfSM)`; the same marker applies when a `selfSM` row is
  missing.

---

## Adding a new host reference — checklist

1. Find the canonical public source (vendor bundle, consortium FTP, Zenodo
   DOI); record the exact URL/version here.
2. Write/extend a download script under `scripts/` with size+md5 gates
   (pattern: `scripts/download_ascat_refdata.sh`); verify before extraction.
3. Deploy under your chosen reference root (the template uses `refdata/`) and
   point the `venus.oxoflow` config key at it (or override with `--arg`). Keep
   site-specific paths in operator-local files, not in this repo.
4. Confirm the rule environment has the reader tool (e.g. `unzip`, `bcftools`).
5. Run `scripts/verify_refdata.sh venus.oxoflow` and extend its checks if the
   new asset has structure to validate (file counts, table shapes, md5-known
   artifacts).
6. Update the table at the top of this page.
