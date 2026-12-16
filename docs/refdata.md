# Reference data — provenance, download and verification

Every external reference file the venus pipeline consumes: where it comes
from, which version, how it was built, how to re-download/rebuild it, and how
it is verified. **Rule:** if a step needs data that is not in the repository,
this page must say exactly how to obtain it — a pipeline whose reference
provenance lives only in someone's shell history is not reproducible.

Two categories exist by design:

1. **Repo-tracked** (`resources/`, committed) — small, stable, versioned with
   the pipeline. Currently: `resources/cosmic_v3.1_sbs96_grch38.txt` (COSMIC
   v3.1 SBS96 signature matrix, consumed by `signature_fit`).
2. **Host-path references** — too large or too site-specific to commit. Each
   is listed below with origin and verification, and every entry includes the
   rebuild/re-download command so another site can reconstruct them. In the
   **shipped repo template** these `[config]` values are relative `refdata/`
   placeholders so a fresh clone validates without the files present (the
   gated contract -- see README); the resolved production paths use the
   `lab-wsx-in` host layout documented throughout this page.

Host reference root: `/home/data/reference/`. Since 2026-10-11 every asset
below lives physically under this single shared root. Two config strings still
carry historical locations outside it (`scrna_reference`/`scrna_bin` under
`/home/data/data-resource/dnbc4tools`, `ascat_refdir` under
`/home/data/wsx/hnzl_data/refdata/ascat`); those paths are now **compat
symlinks** into the root. The strings stay byte-identical on purpose — rule
commands embed them, so changing them would stale every fingerprint that
touches the affected references. Flip the strings to the physical paths only
with a deliberate staleness review. Verify the whole set on the host with:

```bash
scripts/verify_refdata.sh    # from the repo root, on the reference host
```

| Asset | Config key(s) | Version | Origin |
|---|---|---|---|
| GRCh38 FASTA + BWA-MEM2 index | `genome_fa/fai/dict` | GATK bundle d1.vd1 | see §1 |
| GATK known-sites resources | `dbsnp/mills/gnomad/pon` | hg38 bundle | see §2 |
| STAR index | `star_index` | GRCh38 + GENCODE v47 | see §3 |
| GENCODE annotation | `gencode_gtf` | v47 (primary assembly) | see §4 |
| VEP cache | `vep_cache_dir` | Ensembl 113, GRCh38 | see §5 |
| dnbc4tools reference | `scrna_reference` | vendor bundle | see §6 |
| CNVkit tumor-only reference | `cnv_reference` | not deployed here | see §7 |
| ASCAT G1000 hg38 WGS set | `ascat_refdir` | ASCAT 3.2 / Zenodo 14008443 | see §8 |
| MSIsensor reference list | (derived) | generated per run | see §9 |
| Clinical KB (CIViC dump + ClinVar VCF) | `civic_*_tsv`, `clinvar_vcf` | CIViC monthly + ClinVar weekly | see §10 |
| Neoantigen: Perl-VEP cache + plugins, MHCflurry models, SpecHLA db, PRIME 2.1 + MixMHCpred 3.0 + BigMHC | `vep_perl_cache`, `vep_plugins_dir`, `mhcflurry_data_dir`, `prime_dir`, `mixmhcpred_dir`, `bigmhc_shim_dir` | VEP 113 layout / MHCflurry 2.x models / PRIME 2.1 / MixMHCpred 3.0 / BigMHC | see §11 |
| ecDNA: AmpliconSuite data repo | `aa_data_repo` | suite install.sh bundle | see §12 |

---

## 1. Genome FASTA + BWA-MEM2 index — `GRCh38.d1.vd1`

- **Path:** `/home/data/reference/GRCh38.d1.vd1.fa` (+ `.fai`, `.dict`)
- **Origin:** GATK resource bundle `GRCh38d1` (b37→hg38 decoy-aware build used
  by GATK and by the Sarek/nf-core ecosystem),
  `https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta`.
- **BWA-MEM2 index:** co-located with the FASTA
  (`GRCh38.d1.vd1.fa.{0123,amb,ann,bwt.2bit.64,pac}`), prefix = genome_fa.
  `bwa-mem2 index` is deterministic; rebuild with
  `bwa-mem2 index GRCh38.d1.vd1.fa` if missing.
- **Verify:** `samtools faidx` + `gatk CreateSequenceDictionary` regenerate
  the sidecars byte-comparably; index presence is asserted by `bwa-mem2 mem`
  failing fast otherwise.

## 2. GATK known-sites / germline resources (hg38)

All under `/home/data/reference/gatk-resources/hg38/`, from the
[Broad resource bundle](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811),
each with `.tbi`:

| File | Used by |
|---|---|
| `Homo_sapiens_assembly38.dbsnp138.vcf.gz` | BQSR known-sites (SNV mask) |
| `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz` | BQSR known-sites (indel mask) |
| `af-only-gnomad.hg38.vcf.gz` | Mutect2 germline resource |
| `1000g_pon.hg38.vcf.gz` | Mutect2 panel of normals (tumor-only filtering) |

- **Verify:** `bcftools index -t` succeeds; BQSR/Mutect2 fail fast on
  contig-name mismatch, which cross-checks the build.

## 3. STAR index — `star_index_GRCh38_d1vd1`

- **Path:** `/home/data/reference/star_index_GRCh38_d1vd1/`
- **Origin:** built locally from §1 FASTA + §4 GENCODE v47 GTF:
  ```bash
  STAR --runMode genomeGenerate --runThreadN 24 \
    --genomeDir star_index_GRCh38_d1vd1 \
    --genomeFastaFiles GRCh38.d1.vd1.fa \
    --sjdbGTFfile gencode.v47.primary_assembly.annotation.gtf \
    --sjdbOverhang 149        # readLength - 1 (150 bp runs)
  ```
  If read length changes, `--sjdbOverhang` must be `readLength − 1` and the
  index rebuilt (2-pass STAR's junction-insertion pass depends on it).
- **Verify:** `STAR --version` + `cat star_index_GRCh38_d1vd1/genomeParameters.txt`
  records the exact build command, genome and GTF — that file IS the
  provenance record.

## 4. GENCODE v47 annotation

- **Path:** `/home/data/reference/gencode_v47/gencode.v47.primary_assembly.annotation.gtf`
- **Origin:** `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.primary_assembly.annotation.gtf.gz`
  (gunzip in place). Used by STAR index build, `featureCounts -a` and `rna_qc --gtf`.
- **Verify:** `zcat | md5sum` against the release-page checksum; GENCODE
  publishes per-file md5 sums.

## 5. VEP cache — Ensembl 113 (GRCh38)

- **Path:** `/home/data/reference/vep_cache/` (`info.json` records
  `cache_version: 113`, `assembly: GRCh38`; transcripts under `transcripts/`)
- **Binary:** `/home/data/reference/vep-rs/vep-0.3.1-x86_64-unknown-linux-gnu/vep`
  (vep-rs 0.3.1, the Rust VEP re-implementation).
- **Origin:** standard Ensembl VEP cache installer content
  (`https://ftp.ensembl.org/pub/release-113/variation/vep/homo_sapiens_vep_113_GRCh38.tar.gz`),
  ingested into the vep-rs layout. The cache version must match what the
  binary supports; `info.json` is the local provenance record.
- **Verify:** annotating a dbSNP-known variant must return its rsID; cache
  version is echoed in the annotation log.

## 6. dnbc4tools single-cell reference — `ref-Homo_sapiens`

- **Path (physical):** `/home/data/reference/dnbc4tools/ref-Homo_sapiens/`
  (35 GB; sibling `/home/data/reference/dnbc4tools/dnbc4tools3.0/` holds the
  binary — config keys `scrna_reference` / `scrna_bin`). The config strings
  still read `/home/data/data-resource/dnbc4tools/...` and resolve through the
  compat symlink
  `/home/data/data-resource/dnbc4tools -> /home/data/reference/dnbc4tools`
  (layout unified 2026-10-11; see the note at the top of this page).
- **Origin:** BGI **vendor bundle** shipped with dnbc4tools 3.0 for DNBelab
  C-series chemistry (prebuilt genomeDir + whitelists). Vendor-matched
  chemistry data cannot be reconstructed generically; use the bundle the
  vendor distributes for the exact kit version.
- **Verify:** `dnbc4tools` validates the reference at startup and reports its
  identity in the count log; `scripts/verify_refdata.sh` checks the directory
  is non-empty and the binary executable *through the configured string*, so
  a broken symlink is caught before a run starts.

## 7. CNVkit tumor-only reference — configured, NOT deployed on this host

- **Config:** `cnv_reference = /home/data/reference/cnvkit_reference/hg38.wgs.reference.cnn`
- **Status:** the directory is **empty** on this host. Impact: **none for the
  paired run** — `cnvkit_paired` builds a per-pair reference from the matched
  normal and never reads this file. `cnvkit_tumoronly` WOULD fail; if
  tumor-only CNV is ever needed, first build the reference from a normal
  cohort:
  ```bash
  cnvkit.py batch tumor.sample.bam -n normals/*.bam -m reference \
    -f GRCh38.d1.vd1.fa --method wgs -d cnvkit_reference/
  ```
- **Verify:** `test -s "$cnv_reference"` before enabling any tumor-only CNV rule.

- **Gene annotation (`cnv_annotate_args`):** reference `.cnn` files built
  without `--annotate` carry an empty gene column (`-`), and `cnvkit batch`
  against such a reference propagates the gap to every `.cnr/.cns` — report
  tables then need coordinate fallbacks to name a locus (seen on GC01 with
  ERBB2). The fix is asymmetric (verified against cnvkit 0.9.14: `batch
  --reference` **hard-rejects** `--annotate/-n/-t/-a/...` as
  reference-construction flags):
  1. **Paired mode** — the reference is built per-run by `cnvkit_paired`, so
     set `cnv_annotate_args = --annotate <gene.bed>` and the flag flows into
     the batch call that constructs the reference; the annotated `.cnn` then
     names every `.cnr/.cns` bin it produces.
  2. **Tumor-only mode** — the reference is a prebuilt external `.cnn`, and
     batch cannot re-annotate it. Gene names come solely from that file's
     gene column (extracted regions → target bed → coverage → fix keep it).
     So annotate the reference itself: either rebuild it with
     `cnvkit.py reference ... --annotate <gene.bed>`, or re-annotate the
     existing file in place with
     `scripts/annotate_cnv_reference.py <ref.cnn> <gene.bed> [-o out.cnn]`
     (same `into_ranges` call cnvkit's own `target --annotate` uses; verified
     bin-for-bin identical output, ERBB2 bins named on the chr17 test slice).
     Do NOT pass `cnv_annotate_args` in tumor-only runs — the batch call
     would exit with a flag-conflict error.
  Adding the flag (or swapping in an annotated reference) changes rule
  fingerprints, so fold the switch into a planned rerun window.

## 8. ASCAT G1000 hg38 WGS reference set (Zenodo 14008443)

- **Path (physical):** `/home/data/reference/ascat/v3.2-hg38-wgs/` (config
  key `ascat_refdir`; the configured string
  `/home/data/wsx/hnzl_data/refdata/ascat/v3.2-hg38-wgs` resolves through the
  compat symlink
  `/home/data/wsx/hnzl_data/refdata/ascat -> /home/data/reference/ascat`,
  layout unified 2026-10-11 — see the note at the top of this page).
- **Origin:** official VanLoo-lab ASCAT NGS references,
  `https://zenodo.org/records/14008443` — allele/loci files for
  alleleCounter, GC-content and replication-timing tables for logR
  correction (see docs/method-rationale.md §13).
- **Download + verify (automated):**
  ```bash
  scripts/download_ascat_refdata.sh -o /home/data/reference/ascat/v3.2-hg38-wgs
  # flaky link: add -r (resume loop); verification is identical either way
  ```
  The script size-checks and md5-checks all four zips (`refdata/ascat_hg38_wgs.md5`)
  before extraction and validates the unpacked tables (22 alleles + 22 loci
  files; GC/RT are tab-separated with a header, every row 18 fields; RT spans
  chr1–X so chr22 presence is asserted). Note the zips ship inner files named
  `GC_G1000_hg38.txt` / `RT_G1000_hg38.txt` — the script copies them to the
  `*_WGS_hg38.txt` names that `rules/ascat.oxoflow` passes via `--gc`/`--rt`.
- **Two naming generations coexist on disk** (verified 2026-10-11): the
  pipeline consumes the **plain-numbered** set
  (`G1000_alleles_hg38_1..22.txt`, `G1000_loci_hg38_1..22.txt`) —
  `run_ascat.R` probes `..._1.txt` first and only falls back to the
  chr-prefixed names if plain is absent. A chr-prefixed copy
  (`G1000_alleles_hg38_chr1..22,X.txt`) is also present and harmless. Filenames
  stay plain because ASCAT's `readAlleleFiles` recovers the chromosome from
  the filename, while file **content** (and the BAM contigs it is matched
  against) is chr-prefixed. `scripts/verify_refdata.sh` gates on the plain
  set and reports the fallback set informationally.
- **Verify after any move/re-download:** `scripts/verify_refdata.sh` re-runs
  the table validation (22+22 plain files, 18-field GC/RT rows, RT chr22
  sentinel) without re-downloading.
- **Known failure mode (do not repeat):** a *resumed* download that appended
  ~12 MB of garbage once passed a naive size glance and killed ASCAT with
  `Stopped early on line 1813274. Expected 18 fields but found 51`. Never
  trust a resumed transfer without the md5 gate.
- **Cache note:** RT/GC tables are **not** rule inputs (only the `ascat_refdir`
  string is), so replacing them never invalidates other cached steps; failed
  `ascat_paired` outputs re-run automatically on the next invocation.

## 9. MSIsensor reference list — derived, not downloaded

`msi_paired` does not consume an external MSI database: the reference list of
microsatellite loci is **generated per cohort** from the genome FASTA by
`msisensor-pro scan -d $genome_fa` (rule `msisensor_scan`, shared across pairs).
Its provenance is therefore exactly §1's FASTA — nothing to download.

---

## 10. Clinical knowledgebases — CIViC monthly dump + ClinVar weekly VCF

Consumed by `rules/clinical.oxoflow` (`clinical_snv_annotate` and friends).
Deployed at `/home/data/reference/clinical_kb/` (override with
`CLINICAL_KB_DIR` for the prep script):

| File | Origin | Refresh |
|---|---|---|
| `<TAG>-VariantSummaries.tsv` | CIViC monthly release (CC0), `civicdb.org/releases` | monthly |
| `<TAG>-AcceptedClinicalEvidenceSummaries.tsv` | same release | monthly |
| `<TAG>-AcceptedAssertionSummaries.tsv` | same release (carries `amp_category` — the AMP tier backbone) | monthly |
| `clinvar.vcf.gz` (+`.tbi`) | NCBI `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/` | weekly |
| **`clinvar.chr.vcf.gz` (+`.tbi`)** | **derived locally**: contigs renamed `1`→`chr1` etc. (`bcftools annotate --rename-chrs`) — **this is the file `config.clinvar_vcf` points at**; NCBI's unprefixed contigs would make the join silently empty | rebuilt by the prep script when `clinvar.vcf.gz` updates |
| `.civic_tag` | marker written by the prep script (which CIViC tag this directory is complete for; fast-path key) | per refresh |

Download/refresh is one command — `scripts/prepare_clinical_kb.sh` discovers
the latest CIViC monthly release via the public GraphQL API, downloads the
TSVs + ClinVar VCF idempotently, and prints the config lines to paste into
`venus.oxoflow` (bump `clinical_kb_tag` so the report records the KB version).

**Coordinate-build caveat:** CIViC variant coordinates are GRCh37 (checked
2026-10: 1,292 GRCh37 vs 1 GRCh38 records in `VariantSummaries`), while the
pipeline is GRCh38. `clinical_snv_annotate` therefore only joins **ClinVar and
gnomAD** by GRCh38 coordinates via bcftools; CIViC matching happens in
`scripts/clinical_tier.py` build-independently — gene + normalized protein
change (primary), ClinVar VariationID bridge (secondary), GRCh38 coordinates
(tertiary), and — for in-frame indels/delins/dups that have no portable
protein key — AA-interval overlap (quaternary, venus issue #30): both the
query HGVSp and CIViC `variant` names / `hgvs_descriptions` /
`vicc_compliant_name` are parsed into `(op, start, end)` keys (`del` /
`delins` / `ins`, with `dup` normalized to `ins`) and matched by same-op
interval overlap, nearest candidate wins. Interval matches are labeled
`interval:<op>:<start>-<end>` in `tier_basis` so overlap-based recall stays
auditable; named events without residue coordinates (e.g. MET
"EX14 skipping") are deliberately not indexed and fall through to
`no_kb_match` honestly.

Verification is integrated into `scripts/verify_refdata.sh` (column-shape
checks on the TSVs; WARN-only until first download, like §7).

OncoKB (optional enrichment, `oncokb_token_file` in config) has **no public
bulk download** — the REST API with a free academic token from
<https://www.oncokb.org/api-access> (institutional email; Chakravarty et al.
2017, JCO PO) is the only official channel, and OncoKB content must NOT be
committed into any repository (redistribution restricted). Deployment mode:
`scripts/clinical_oncokb.py` queries the token-gated annotation endpoint
`https://www.oncokb.org/api/v1/annotate/mutations/byProteinChange` live
(missense protein-altering SNVs only; batch POST), scoped to the cohort's
`cohort_tumor_type` via an OncoTree code (`colorectal` -> `COADREAD`,
`gastric_gej` -> `STAD`; an explicit `--tumor-type` overrides the mapping).
OncoKB levels are disease-specific, so the scope is recorded per row in
`oncokb_tumor_type` and the API's `dataVersion` in `oncokb_data_version`,
alongside `oncokb_level` / `oncokb_treatment` / `oncokb_mutation_effect` /
`oncokb_oncogenic` / `oncokb_fda_level`. API/network failures degrade to
empty `oncokb_*` columns with a stderr note (the CIViC layer remains the
backbone); with `oncokb_token_file = ""` the paired `clinical_oncokb_skip`
rule cp-passes the CIViC-only table instead. The optional
`scripts/prepare_oncokb_snapshot.sh` helper (demo host
`https://demo.oncokb.org/api/v1`) is NOT used by the rules — the academic
token is not authorized for the bulk `/genes` routes (403 on www.oncokb.org,
404 on api.oncokb.org, checked 2026-12), so offline snapshot mode cannot be
populated with the current token; the live annotate endpoint is the
production path.

---

## 11. Neoantigen module references — SpecHLA + pVACtools (venus#31)

| Component | Source | License / redistribution | Deploy |
|---|---|---|---|
| SpecHLA 1.0.12 | bioconda (`spechla`), IMGT HLA db bundled (repo `db/`, MIT) | MIT — redistributable | `envs/hla` (pixi) |
| pVACtools 7.1.5 | bioconda (`pvactools`) | BSD-3-Clause-Clear | `envs/pvac` (pixi) |
| MHCflurry 2.x | bioconda (`mhcflurry`) | Apache-2.0 — models pre-fetched by `scripts/prepare_neoantigen_ref.sh` into `/home/data/reference/mhcflurry_data` | via `envs/pvac` |
| PRIME 2.1 | GfellerLab/PRIME tag V2.1 (github) → `/home/data/reference/PRIME-2.1` | **LICR academic license — free for academic/non-commercial use only; for-profit needs a license from LICR** (README; cite Gfeller et al. *Cell Systems* 2023) | `config.prime_dir` (repo default `refdata/PRIME-2.1`); upstream ships Windows `lib/PRIME.exe` — `lib/PRIME.x` is rebuilt for Linux (`g++ -O3 PRIME.cc -o PRIME.x`) |
| MixMHCpred 3.0 | GfellerLab/MixMHCpred master (github) → `/home/data/reference/MixMHCpred-3.0` | **LICR academic license — non-commercial** (README; cite Tadros et al. *Genome Medicine* 2025) | `config.mixmhcpred_dir` (repo default `refdata/MixMHCpred-3.0`); Python deps from `envs/pvac`; needs `mafft` (installed in `envs/pvac` via pixi); PRIME's launcher requires MixMHCpred >=3.0 on PATH (its `-h` prints `MixMHCpred3.0`) |
| BigMHC_IM / BigMHC_EL | griffithlab/bigmhc editable pypi dep in `envs/pvac/pixi.toml`; source at `/home/data/reference/bigmhc_src` | **JHU Academic License — non-commercial free** (LICENSE) | via `envs/pvac`; pVACtools calls the bare binary name `bigmhc_predict`, resolved through `config.bigmhc_shim_dir` (`/home/data/reference/bin/bigmhc_predict`), which pins `-j 4 -b 2048` because pVACtools forwards no thread/batch args and the CLI default (192 workers) OOM-killed the slice |
| NetMHCpan 4.1b / NetMHCIIpan | `services.healthtech.dtu.dk` | **DTU academic license — no redistribution, commercial use paid** | **excluded from P0**; operator may install manually into `/home/data/reference/dtu_mhc` (prepare script audits presence) |
| TRUST4 1.1.10 | bioconda (`trust4`), repo liulab-dfci/TRUST4 | MIT (LICENSE.txt, verified via GitHub API) — redistributable | `envs/tcr` (pixi; lock tracked at `envs/tcr/pixi.lock`) + `scripts/prepare_trust4_ref.sh` for `bcrtcr.fa` + `human_IMGT+C.fa` |
| arcasHLA 0.6.0 | bioconda (`arcashla`), repo RabadanLab/arcasHLA (org Irrational1 is gone) | GPL-3.0 (verified via GitHub API) — redistributable | `envs/arcas` (pixi; lock tracked at `envs/arcas/pixi.lock`) + `scripts/prepare_arcas_ref.sh` (arcasHLA builds its `dat/` index inside the env prefix) |
| spechla-loh | SpecHLA 1.0.12's built-in `cal.hla.copy.pl` | MIT (ships with SpecHLA) | via `envs/hla` — no new env. DASH is **not** packaged on bioconda/PyPI (checked 2026-11); the LOH rule uses spechla-loh instead, see `rules/hla_qc.oxoflow` + docs/method-rationale.md |
| pVACview (pVACtools entry point) | ships in the `pvactools` wheel | BSD-3-Clause-Clear (same) | `envs/pvac` for the Python launcher — but it execs an **operator-side R Shiny stack** (21 CRAN packages; see README "Reviewing candidates in pVACview"): R bring-up stays outside the pixi lock policy by design |

Data flow: `bqsr/{sample}.bqsr.bam` → SpecHLA (`hla/{sample}/`) → `hla_parse.py` →
alleles TSV → `pvac_alleles.py` (∩ MHCflurry-supported) → `vep_reannotate_plugins`
(offline VEP + Wildtype/Frameshift plugins — pVACtools hard-requires their CSQ
fields plus TSL, which the vep-rs annotation does not carry) → `pvacseq run` →
`neoantigen_report.py` (expression filter TPM>=1 from
`rna/counts/{pair_id}-TR.featurecounts.txt`). Tumor purity is not passed in the
tumor-only organoid cohort (near-clonal tumor; ASCAT needs matched normal) —
pvactools then estimates purity directly from the variant VAFs. pvactools 7.x has
no `--tumor-ploidy` argument. Class-II predictions run with the free/open
MHCnuggetsII + MixMHC2pred predictors (`neo_predictors_seq`; DTU tools are
not required).

Immunogenicity layer (P0-1): the class-I predictor list includes MixMHCpred,
PRIME, BigMHC_EL and BigMHC_IM, all resolved as bare names along the `PATH`
exported in `rules/neoantigen.oxoflow` (`{config.bigmhc_shim_dir}`,
`{config.prime_dir}`, `{config.mixmhcpred_dir}`, `{config.mixmhc2pred_dir}`,
`{config.pvac_env_bin}`). pVACtools writes every predictor's raw score as a
native per-method column in `all_epitopes` (`PRIME MT Immunogenicity Score`,
`BigMHC_IM MT Immunogenicity Score`, `BigMHC_EL MT Presentation Score`,
`MixMHCpred MT Binding Score`) and per-predictor percentile columns where the
tool provides one — PRIME and MixMHCpred emit percentiles, BigMHC (IM/EL)
emits none — so the aggregate `Best MT Immunogenicity Percentile` / `... Method`
is PRIME-only. `neoantigen_report.py` carries these through as
additive columns (`immuno_method`, `immuno_pct`, `flag_immuno_bigmhc`,
`flag_immuno_consensus`, `prime_im_score`, `bigmhc_im_score`,
`bigmhc_el_score`, `mixmhcpred_score`) alongside the legacy PRIME-only
`flag_immunogenic`; `collect_neoantigen.py` pivots the corresponding cohort
counts (`flag_immunogenic_count`, `immuno_predictor_count`,
`flag_immuno_bigmhc_count`, `flag_immuno_consensus_count`). The
`icb_linkage_page` rule (`scripts/icb_linkage.py`) joins the neoantigen
burden counts from `report/neoantigen_cohort.tsv` (`burden_strong_500nM`,
`burden_highaff_100nM`, `frameshift_neoantigens`) with MSI status, TMB and
HLA-LOH into `report/icb_linkage_cohort.{tsv,md}` — every unavailable side
is an explicit `not_available` sentinel rather than an implied zero.

The offline-VEP deployment for this rule is SEPARATE from §5's vep-rs setup:
config keys `vep_perl_cache` (standard Ensembl cache layout the Perl VEP can
read — the vep-rs JSON cache is not) and `vep_plugins_dir` (Wildtype.pm +
Frameshift.pm copied from Ensembl/VEP_plugins at the matching VEP release tag).
Build both from the same Ensembl release-113 tarball §5 names; `scripts/
prepare_neoantigen_ref.sh` audits the plugin dir.

P1 additions (venus#31): pVACfuse consumes the Manta SV deliverable converted
to Arriba format (`scripts/manta_to_arriba.py`); TRUST4 (`run_tcr`) and
arcasHLA (`run_hla_rna`) are opt-in bulk-RNA modules with reference bring-up
scripts; spechla-loh (`run_hla_loh`) reuses `envs/hla`; pVACview review is
operator-side R (README section "Reviewing candidates in pVACview").

---

## 12. ecDNA / AmpliconSuite data repo — `aa_data_repo`

- **Path (config):** `/home/data/reference/aa_data_repo` (config key
  `aa_data_repo`; ~27 GB with the GRCh38/GRCh38_viral/mm10 subdirs).
- **Origin:** AmpliconSuite's own data repo, downloaded once with the suite's
  `install.sh` (github.com/AmpliconSuite/AmpliconSuite-pipeline) — holds the
  conserved-region seed blacklist (`GRCh38/conserved_gain5_hg38.bed`), gene
  models, centromere gaps and the prebuilt tumor-only CNVkit reference
  (`GRCh38/GRCh38_cnvkit_filtered_ref.cnn`) that `ampliconsuite` consumes via
  the exported `AA_DATA_REPO` environment variable.
- **Verify:** `scripts/verify_refdata.sh` checks the directory is non-empty
  plus the three species subdirs and the CNVkit reference / seed blacklist
  files named above.

---

## 13. VerifyBamID2 + 1000G phase3 100k-marker b38 SVD panel — `verifybamid2_*`

Consumed by rules/qc.oxoflow `wgs_verifybamid2` (N11 cross-sample
contamination; FREEMIX -> `contamination_freemix` in
`qc/alignqc/wgs_alignqc_summary.tsv`).

- **Path:** `/home/data/reference/verifybamid2/VerifyBamID` (static Linux
  x86_64 binary with bundled htslib, v2.1.0, 1,879,424 bytes, md5
  `2b1c86735109a1a4dd201ba312dd151a`); panel prefix
  `/home/data/reference/verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat` with
  sidecars `.bed` (2,785,762 B, 100,000 chr-prefixed markers), `.V`
  (130,367 B), `.UD` (3,455,114 B, md5
  `e93de9cf95d30486606e3f35b381d93c`), `.mu` (3,757,973 B).
- **Config keys:** `verifybamid2_bin`, `verifybamid2_svd_prefix` (shipped
  template uses `refdata/verifybamid2/...`; workdirs use the absolute paths).
- **Origin:** github.com/Griffan/VerifyBamID release v2.1.0
  (`bin/VerifyBamID.linux.x86_64`); panel files from the repo's `resource/`
  directory (`1000g.phase3.100k.b38.vcf.gz.dat.{bed,V,UD,mu}`). Server
  fetch note: `raw.githubusercontent.com` times out; the GitHub contents API
  (`Accept: application/vnd.github.raw`) works — always verify the byte size
  equals the API-reported size (a truncated UD download was caught this way).
- **Contig match:** panel `.bed` contig names are chr-prefixed and match
  `GRCh38.d1.vd1.fa` (chr1 first marker 874495).
- **Verify:** `md5sum` the four panel files + binary; a run on one BAM emits
  `*.selfSM` (header `#SEQ_ID RG CHIP_ID #SNPS #READS AVG_DP FREEMIX ...`)
  and `*.Ancestry` (PC1/PC2 Intended/Contaminating). Runtime on a ~55 GB WGS
  BAM is ~1.5 min at 4 threads; GC01-TD test FREEMIX 0.000975.

---

## Adding a new host reference — checklist

1. Find the canonical source (vendor bundle, consortium FTP, Zenodo DOI);
   record the exact URL/version here.
2. Write/extend a download script under `scripts/` with size+md5 gates
   (pattern: `scripts/download_ascat_refdata.sh`); verify before extraction.
3. Deploy under the canonical root `/home/data/reference/` (or add a compat
   symlink if the config string must stay put) and point the `venus.oxoflow`
   config key at the deployed path.
4. Confirm the rule environment has the reader tool (e.g. `unzip`, `bcftools`).
5. Run `scripts/verify_refdata.sh` on the host — extend its checks if the new
   asset has its own structure to validate (file counts, table shapes,
   md5-known artifacts).
6. Update the table at the top of this page.
