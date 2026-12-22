# Changelog

All notable changes to Venus will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added
- **Heavy-module opt-out gates and header-only report companions.**
  `run_ecdna`, `run_neoantigen`, `run_ascat` and `run_verifybamid2` (all
  default `"true"`, preserving the production plan) disable their
  reference-heavy producers when set to `"false"` via `--arg`;
  complementary companion rules (`ampliconsuite_notrun`,
  `ascat_cohort_notrun`, `neoantigen_cohort_none`,
  `wgs_verifybamid2_notrun`, and the existing `hla_loh_cohort_none`
  extended) write the same declared output paths as header-only tables or
  not-run markers, so the report DAG stays resolvable and the clinical report
  renders explicit not-run text. No-scRNA cohorts get `scrna_integrate_none`
  and `scrna_metrics_cohort_none` companions; `collect_neoantigen.py`,
  `scrna_metrics.py` and `scrna_integrate.py` accept empty/`--none` inputs to
  emit header-only tables. Static contract tests live in
  `tests/test_gated_contract.py`.
- **N13 scRNA doublet + ambient-RNA QC is now measured, not disclosed**
  (`scrna_qc_doublet` rule in `rules/scrna.oxoflow`, env `envs/scrna_qc`,
  script `scripts/scrna_qc_doublet.R`). Per sample it runs scDblFinder on the
  called cells (`filter_matrix/`) and DecontX with the empty-droplet
  background (`raw_matrix/` minus `filter_matrix/`, non-zero barcodes),
  emitting `scrna/qc/{sample}.doublet_ambient.tsv` (summary) and
  `...cells.tsv` (per-cell). The summary also carries identifiability
  covariates: cosine(ambient, mean-cell) and per-cluster cosines, plus
  `n_cluster_matched` / `n_cluster_unmatched` (cluster cosines use only cells
  present in `analysis/cluster.csv`; coverage is reported, never silent).
  `scrna_metrics.py` promotes `doublet_pct`, `ambient_pct`
  (= 100 × DecontX median contamination, with `ambient_pct_method`),
  `ambient_identifiable` (cosine < 0.90; `not_assessed(no_cosine)` when the
  cosine is missing/non-finite) and 16 QC covariates into
  `report/scrna_metrics.tsv`; downstream `cohort_tables` / clinical report
  pick them up automatically. Samples without a QC summary keep the explicit
  `not_assessed(tool_lacks)` / `not_assessed(no_cosine)` markers (all four
  N13 columns). NA/NaN QC values are treated as missing, never promoted.
  `scrna_qc_doublet.R` enforces a strict 11-arg contract, rejects empty /
  zero-count inputs with a clear error (no NaN summaries), drops the
  last-column cluster fallback (dnbc4tools' last column is "Predicted cell
  type"), and asserts filter barcodes ⊆ raw barcodes. `scrna_metrics_cohort`
  now routes its inputs by basename (`--inputs`); unknown basenames are
  skipped with a warning instead of aborting the cohort table.
- **N13 hardening follow-up (review LOW findings).** `scrna_qc_doublet.R` now
  fails loudly when `cluster.csv` is absent (previously warned and emitted
  zero coverage / NA cosines), rejects empty/NA cluster labels, creates the
  DecontX log directory before running, and logs coverage wording as
  "matched in cluster.csv / absent from cluster.csv". `scrna_metrics.py`
  treats a listed-but-missing QC summary as not assessed (stderr note,
  `not_assessed(no_cosine)` markers) instead of raising `FileNotFoundError`;
  docstring clarified that NA source covariates stay blank by design.
  New test `test_missing_qc_file_listed_keeps_markers`.

### Changed
- **Disk-pressure guard thresholds lowered** from `5T`/`2T` to `100G`/`20G`
  (`reclaim_free_disk`/`min_free_disk` in `venus.oxoflow [engine]`): the old
  floor aborted every run on smaller shared volumes (e.g. ~170G free) and
  could not be overridden by a profile or `--arg`. Cohorts on large shared
  production volumes can raise both values in their cohort file.
- **Fleet-conformance: path defaults are now relative placeholders.** Every
  absolute `/home/data/...` value in `venus.oxoflow [config]` is rewritten to a
  relative `refdata/<name>` placeholder, and the gated contract is documented
  in the `[config]` header and README (Reference data (gated contract)).
  Reason: the community fleet check runs on a runner where `/home/data` does
  not exist, so the 19 ungated rules that consumed an absolute reference raised
  E010 (`input file does not exist`) and the fleet status read venus as
  **failing**. With placeholders the workflow validates/lints/dry-runs clean
  as cloned (19 fewer errors, +19 benign W020 warnings under the fleet's
  warnings-accepted policy); the plan is byte-identical (85 nodes). Real runs
  are unchanged -- each cohort workdir ships its own self-contained
  `venus.oxoflow` with resolved absolute paths.
- Cohort-neutrality (audit N4): the repo is no longer tied to one tumor type.
  `notes/interpretation.md` was a CRC-specific narrative ("10 CRC patients")
  tracked in the repo **and** read as the `--notes` input of `clinical_report`
  — so any non-CRC workdir's delivered report inherited CRC text. It is now a
  neutral per-workdir placeholder that documents itself as a workdir input
  (each cohort supplies its own narrative in the workdir). The CRC census in
  `docs/artifacts.md` and the ASCAT sex-chromosome note in
  `docs/method-rationale.md` are reworded to their cohort-neutral intent.

### Fixed
- Multiallelic Mutect2 somatic records are split per ALT in delivery/clinical
  outputs: `vcf2maf_light.py` emits one MAF row per ALT with CSQ selected by
  its `Allele` subfield and FORMAT/AD remapped per ALT (`AD[0]` ref,
  `AD[i+1]` ALT i; per-allele t_ref_count/t_alt_count/t_vaf), and
  `clinical_tier.py` emits one evidence row per ALT with per-ALT
  consequence/HGVSp, FORMAT/AF or AD fallback VAF, gnomAD INFO/AF and
  coordinate match. Previously a multiallelic `A>G,T` record produced one
  corrupted MAF row (comma-joined ALT, first CSQ only) and tiered only the
  first ALT. Tests: `tests/test_maf_tools.py` and
  `tests/test_clinical_tier.py` (`MultiallelicRegression`).
- Multiallelic ClinVar attribution in `scripts/clinical_tier.py` is now
  allele-aware and fail-closed: record-level `ID`/`INFO/CLNSIG` written by
  `bcftools annotate` is applied only to single-ALT records (never copied to
  every ALT or used as a per-ALT CIViC bridge); explicit allele-specific
  `INFO/CLNSIG` Number=A/R vectors are mapped per ALT by exact length for all
  records, including single-ALT (Number=R carries REF and ALT; only the ALT
  value is used), with wrong-length or missing (`.`) entries failing closed.
  Prevents the reproduced `G>A,T` case where a TP53 R175P ALT inherited an
  EGFR L858R ClinVar/CIViC Tier I call and germline-screen count, and the
  single-ALT `Number=R` case where REF/missing values were joined into the ALT
  significance. Tests:
  `tests/test_clinical_tier.py` (`test_multiallelic_record_level_clinvar_not_attributed`,
  `test_multiallelic_allele_specific_clnsig_supported`,
  `test_multiallelic_number_r_clnsig_supported`,
  `test_single_alt_vector_clnsig_supported`,
  `test_single_alt_clinvar_record_keeps_legacy_attribution`,
  `test_clinvar_helpers_fail_closed`,
  `test_multiallelic_clinvar_mutation_self_test`,
  `test_single_alt_vector_clnsig_mutation_self_test`).
- `scripts/str_context.py` `best_repeat` now requires the tandem-repeat run to
  overlap the indel interval instead of accepting any repeat in the ±15 bp
  window; adjacent homopolymers/repeats are no longer mis-annotated as STR
  indels. Tests: `tests/test_str_context.py` (`test_repeat_must_overlap_indel_interval`,
  `test_adjacent_repeat_not_attributed`).
- Independent full-repo audit (accuracy/doc-drift pass):
  - `README.md` license line said "MIT" while the `LICENSE` file, the README
    badge, and `metadata.json` are all Apache-2.0 — corrected to Apache-2.0.
  - `scripts/clinical_cnv.py` emitted an always-empty `notes` column (the
    curated `resources/clinical/actionable_cnv_genes.tsv` has no `notes`
    field, so `p.get("notes","")` silently blanked every row); the column is
    dropped from the emitted `cnv_evidence.tsv` schema.
  - `scripts/sbs96_fit.py` aborted (`sys.exit`) on a zero-countable-SNP
    sample although the `sbs96_fit` rule has no `when` gate; it now writes the
    header-only `exposures.tsv` (compute-all / annotate-only) instead of
    failing the rule.
  - `rules/report.oxoflow` `neoantigen_cohort` comment cited a non-existent
    twin `neoantigen_report_scrna_paired`; corrected to the real rule set
    (`neoantigen_report` / `neoantigen_report_paired` / `_scrna`).
  - Doc counts reconciled: `docs/artifacts.md` coverage statement 81 → **82**
    rules (matches `metadata.json`); CHANGELOG census protected 593 → **693**
    (the two 1,553-file census docs now agree).
- Neoantigen doc drift + test-suite dependency gate:
  - `tests/run_all.py` gained `test_clinical_tier_tumor_id.py` in
    `OPTIONAL_DEPS` (pandas + pysam): the test subprocess-drives
    `scripts/clinical_tier.py`, so on a dependency-free python3 the child
    exited `ModuleNotFoundError` and the suite reported a FAIL instead of
    the intended SKIP. Suite is now 14/14 clean everywhere; all three
    pandas/pysam-dependent tests pass under `envs/clinical`.
  - `docs/refdata.md` §11 gained PRIME 2.1, MixMHCpred 3.0 and BigMHC rows
    (licenses, deploy paths, `bigmhc_shim_dir` thread/batch rationale) plus
    the P0-1 immunogenicity data-flow paragraph; the stale "no pixi.lock yet"
    wording for `envs/tcr` / `envs/arcas` was corrected (both locks are
    tracked).
  - `README.md` neoantigen row, `docs/artifacts.md` (`pvacseq_run`,
    `neoantigen_cohort`, `icb_linkage_page`), `docs/method-rationale.md`
    (P0-1 multi-predictor consensus rationale + references) and CHANGELOG
    now describe the already-merged P0-1 immunogenicity layer / icb_linkage.
  - `scripts/clinical_tier.py`: removed the unused `--normal-id` argument
    (zero callers — `rules/clinical.oxoflow` passes only `--tumor-id`;
    `--normal-id` on `rules/annotation.oxoflow` belongs to `vcf2maf_light.py`).

### Added
- Cross-sample contamination QC (N11, audit 20261104): new `rules/qc.oxoflow`
  rule `wgs_verifybamid2` (`when = "wildcard.assay == 'wgs'"`) runs VerifyBamID2
  v2.1.0 on the BQSR BAM against the 1000G phase3 100k-marker b38 SVD panel and
  writes `qc/alignqc/{sample}.selfSM` (+ `.Ancestry`). New config keys
  `verifybamid2_bin` / `verifybamid2_svd_prefix` (docs/refdata.md §13;
  `scripts/verify_refdata.sh` checks binary + 4 panel files).
  `scripts/collect_alignqc.py` parses selfSM (`FREEMIX → contamination_freemix`,
  plus `contamination_chipmix/snp_count/read_count/avg_dp`), with the existing
  explicit `not_assessed(no_genotype_panel_p2)` marker as fallback — annotate-
  only, never a blank or 0. Tests: `tests/test_alignqc.py SelfSM` (3).
- Tumor-type gate for the curated NMPA/CSCO therapy table (P1). The table
  now carries a `tumor_scope` column (`gastric_gej` / `colorectal` /
  `pan_cancer` / ...), and `clinical_interpret.py` takes `--tumor-type`
  (cohort key `cohort_tumor_type`, default empty). When a cohort declares
  its type, rows matching a *different* solid-tumor indication are
  suppressed from that cohort's therapy table (tissue-agnostic `pan_cancer`
  rows — MSI-H, TMB-H, NTRK/RET/ROS1/ALK fusions — always survive). This
  stops the gastric/GEJ-worded rows (e.g. the BRCA1/2-loss PARP context row)
  from surfacing in the colorectal cohort. Empty `cohort_tumor_type`
  reproduces the pre-gate behaviour (every row emitted), so opt-in is
  per-workdir and non-breaking.
- Content-addressed provenance: the sanctioned run invocation now passes
  `--provenance` (`README.md` quick start), recording a sha256 digest of
  every rule output into `.oxo-flow/checkpoint.json` (`checksums`).
  `oxo-flow provenance verify .oxo-flow/checkpoint.json` re-checks them
  against the files on disk without re-running anything — a moved/renamed
  path or truncated file is caught on verify. README documents the
  skip-path backfill recipe (write up-to-date outputs' digests into
  `checksums` in place; no re-execution) for workdirs first run without
  `--provenance`.
- neoantigen immunogenicity layer P0-1 (venus#31): class-I predictors extended
  from MHCflurry to MHCflurry + MixMHCpred 3.0 + PRIME 2.1 + BigMHC_EL +
  BigMHC_IM (`neo_predictors` / `neo_predictors_seq`; new config keys
  `prime_dir`, `mixmhcpred_dir`, `bigmhc_shim_dir` wired into the
  `rules/neoantigen.oxoflow` PATH export). pVACtools carries each predictor's
  raw score natively; `neoantigen_report.py` adds non-destructive columns
  (`immuno_method`, `immuno_pct`, `flag_immuno_bigmhc`,
  `flag_immuno_consensus`, `prime_im_score`, `bigmhc_im_score`,
  `bigmhc_el_score`, `mixmhcpred_score`) while keeping legacy PRIME-only
  `flag_immunogenic` semantics unchanged; `collect_neoantigen.py` pivots the
  new cohort counts (`flag_immunogenic_count` now populated,
  `immuno_predictor_count`, `flag_immuno_bigmhc_count`,
  `flag_immuno_consensus_count`). New `icb_linkage_page` rule
  (`scripts/icb_linkage.py`) emits `report/icb_linkage_cohort.{tsv,md}`
  joining MSI status, TMB, neoantigen burden and HLA-LOH with explicit
  `not_available` sentinels. Academic-licensed tools (see docs/refdata.md
  §11).
- neoantigen module P1 (venus#31): pVACfuse fusion-neoantigen prediction
  (paired Manta PASS + tumor-only candidateSV complementary twins,
  `scripts/manta_to_arriba.py`); TRUST4 TCRβ clonotypes from bulk RNA
  (`run_tcr`, envs/tcr); arcasHLA RNA-side HLA typing + DNA/RNA
  cross-check (`run_hla_rna`, envs/arcas, rules/hla_qc.oxoflow);
  spechla-loh HLA-LOH with ASCAT purity/ploidy (`run_hla_loh`; DASH not
  packaged — honest substitution documented in docs/method-rationale.md);
  optional scRNA corroboration columns in the neoantigen report
  (`run_scrna_corr`, reuses envs/scrna — no new lock gap); pVACview review
  deployment docs (README; operator-side R stack disclosed); MSI-H
  frameshift-neoantigen join page (uses report/msi_cohort.tsv MSI status
  with WGS 3.5% / WES 15% cutoffs)
- neoantigen module P0 (venus#31): SpecHLA typing, VEP plugin re-annotation
  (Wildtype/Frameshift), pVACseq MHCflurry prediction, burden report with
  expression filter and honest tumor-only/class-II disclosures

### Changed (20261103 full-repo audit)
- `methods_from_rule_runs` now also declares `report/clinical_cohort.tsv` +
  `report/clinical_therapies_cohort.tsv` as inputs: without them the rule ran
  concurrently with the clinical chain and could snapshot a checkpoint missing
  the clinical records (methods rows nondeterministically labelled "no
  checkpoint record"). NOTE: rule-input changes stale the report chain — sync
  workdirs in a planned re-run window.
- `ecdna_cohort` declares `ecdna/<pair>/<pair>_gene_list.tsv` (it was already
  read by `collect_ecdna.py` via a side path, so gene-list changes could not
  invalidate the cohort table).
- `manta_paired` gains the `rm -rf manta/<pair>` retry guard its tumor-only
  sibling already had (configManta.py refuses an existing runDir, so a retry
  after a failed runWorkflow previously failed forever). Same staleness note.
- README: module list completed (ascat/ecDNA/clinical/neoantigen were missing),
  scanpy attribution dropped (no rule uses it), engine requirement corrected to
  ≥ 0.24 + commit a456c796, and the unsafe `--arg run_bqsr=false` example
  replaced (run_bqsr=false currently leaves the whole somatic chain without a
  producer — documented in venus.oxoflow).
- `docs/refdata.md`: rule name `msi_scan` → `msisensor_scan`; new §12 documents
  the AmpliconSuite `aa_data_repo`; §11 now covers the Perl-VEP cache/plugin
  deployment; the asset table gains the neoantigen + ecDNA rows.
- `docs/artifacts.md`: coverage statement updated to the current manifest size
  (16 files / 59 rules; the 561-instance census predates the newer modules);
  ecDNA and neoantigen module tables added; `msi_cohort_tumoronly` and
  `ecdna_cohort` rows added to the reports table.
- Script docstrings corrected: `cohort_tables.py` (ecdna route was implemented
  but undocumented), `tmb_from_maf.py` (the "Precision"-qualified drop claim
  was never implemented). Dead config key `workflow_file` removed.

### Fixed
- neoantigen post-audit (independent review): pvacseq input must be the
  plugin-annotated VCF (pvactools hard-requires FrameshiftSequence/
  WildtypeProtein/TSL CSQ fields); sample_name must match the VCF sample
  column; SpecHLA extract output names and typing outdir nesting;
  mhcflurry-predict --list-supported-alleles; report aliases aligned to
  pVACtools 7.x real column names (Gene Name / Best MT IC50 Score / ...);
  explicit pvacseq filter knobs (exploratory percentile strategy, VAF/depth
  filters off); --tumor-ploidy removed (does not exist in pvactools 7.x);
  MHCFLURRY_DATA_DIR wired into the rule; G-group wide-table parsing;
  unsourced numbers dropped (5-14%, TESLA 100nM attribution)

## [Unreleased]

### Added
- Clinical interpretation module (issue #28): `rules/clinical.oxoflow` +
  `envs/clinical/pixi.toml` (python/pandas/pysam/bcftools) turn the existing
  somatic outputs into actionable per-patient evidence.
  `clinical_snv_annotate` joins gnomAD AF + ClinVar (GRCh38 coordinates,
  bcftools) onto the PASS+VEP VCF and tiers it against the CIViC monthly dump
  (`scripts/clinical_tier.py`; build-independent matching — gene+protein
  change, ClinVar VariationID bridge — because CIViC coordinates are GRCh37;
  AMP tiers via the VICC meta-knowledgebase mapping, assertion
  `amp_category` passthrough when present). `clinical_cnv_genes` maps the
  CNVkit call.cns onto a curated actionability gene panel with ecDNA
  cross-flags; `clinical_sv_fusions_{paired,tumoronly}` screen Manta SV
  against a curated fusion-pair table; `clinical_biomarkers_{paired,tumoronly}`
  merge SNV/CNV/SV + TMB/MSI/signatures into per-patient biomarker and
  therapy tables (CIViC evidence + curated NMPA/CSCO context table);
  `clinical_cohort` collects `report/clinical_cohort.tsv`.
  Optional OncoKB enrichment (`clinical_oncokb` rule, REST API) activates via
  `--arg oncokb_token_file=<token>` (free academic
  registration); without a token a passthrough companion keeps the downstream
  contract. New `[config]` keys: `clinical_kb_tag`, `civic_*_tsv`,
  `clinvar_vcf`, `oncokb_token_file`. `scripts/prepare_clinical_kb.sh` downloads
  the KB dumps host-side (GraphQL release discovery; refdata.md §10);
  `verify_refdata.sh` checks them (WARN-only until deployed).
  `clinical_report.py` gains a `--clinical` section (Tier I/II highlights +
  putative-somatic disclaimers); `methods_from_rule_runs.py` cites
  bcftools/CIViC/OncoKB. Repo-tracked panels:
  `resources/clinical/{nmpa_oncology_approvals,actionable_fusion_pairs,
  actionable_cnv_genes}.tsv`.

## [0.5.0] - 2026-10-24

### Added
- ecDNA / focal-amplification module (issue #19) wrapping AmpliconSuite-
  pipeline 1.6 (bioconda `ampliconsuite`; CNVkit seed intervals ->
  AmpliconArchitect -> AmpliconClassifier). New rule `ampliconsuite`
  (`rules/ecdna.oxoflow`, env `envs/amplicon/pixi.toml`) takes the BQSR tumor
  BAM only — no matched-normal dependency, instantiates in BOTH paired and
  tumor-only cohorts. Outputs the five classification TSVs lifted to
  `ecdna/<pair>/` plus a `.suite_finished` sentinel (the suite's own finish
  flag, renamed — a partially-failed run never satisfies the outputs). New
  `[config]` keys: `aa_data_repo` (suite AA_DATA_REPO dir), `aa_solver`
  (default `clarabel` — no license needed; the rule pip-installs the mosek
  wheel only so the module-level import succeeds), `ecdna_args` (verbatim
  passthrough, e.g. `--normal_bam/--sv_vcf/--cnv_bed`). `scripts/
  verify_refdata.sh` checks the AA data repo (GRCh38/GRCh38_viral/mm10 +
  CNVkit ref + seed blacklist).
- Cohort ecDNA reporting: `ecdna_cohort` rule -> `report/cohort_ecdna.tsv` +
  `report/ecdna_genes.tsv` via `scripts/collect_ecdna.py` (strips the
  suite's `#sample` header prefix; joins amplicon classification from the
  result_table; 0-amplicon samples keep their counts row). `cohort_ecdna.tsv`
  joins into the patient-level summary (`ecdna_count` column) and
  `clinical_report.py` gains an `--ecdna` section (counts table + methods
  note).
- CNVkit gene annotation support, new `[config]` key `cnv_annotate_args`
  (default `""`): names bins with a gene model, e.g.
  `--annotate /path/gene.bed`, so the built reference `.cnn` and downstream
  `.cnn/.cnr/.cns` carry gene names instead of `-`. Valid in **paired mode
  only** (`cnvkit_paired`, where the reference is built): cnvkit ≥0.9 hard-
  rejects `--annotate` (and `-n/-t/-a`) alongside `--reference`, so
  `cnvkit_tumoronly` deliberately does not pass it — tumor-only gene naming
  comes from the reference `.cnn`'s own gene column.
- `scripts/annotate_cnv_reference.py`: re-annotate the gene column of an
  existing reference `.cnn` from a BED4 gene model without rebuilding the
  reference (numeric columns untouched; output verified bin-for-bin against
  `cnvkit.py target --annotate`, ERBB2 bins named on the chr17 test slice,
  end-to-end `batch --reference` run confirmed named `.cnr`/`.cns`).
- `docs/refdata.md` §7: two-level fix description (paired flag vs tumor-only
  reference re-annotation) with the cnvkit 0.9.14 flag-conflict evidence.

### Fixed
- Issue #26 (23G of materialized pixi envs shipped inside repo working
  trees): the repo now ships lock-only env specs and materialization is
  an explicit, idempotent step — `scripts/bootstrap_envs.sh` (all
  modules or a prefix, safe to re-run after lock changes). `.gitignore`
  covers `envs/*/.pixi/` and the repo-root `.pixi/` cache; README gains
  an environment-lifecycle section (bootstrap to run, keep checkouts
  lock-only, never pip-install at rule runtime — cross-ref #23). Ops-side
  shared-store layout is documented as a runbook item pending
  Traitome/oxo-flow#899 include pinning.
- Issue #23 (ampliconsuite perpetual self-invalidation): the rule
  pip-installed mosek into its own pixi env at rule runtime, mutating the
  env away from the committed pixi.lock; the engine's env fingerprint then
  reported "rule definition changed" and re-invalidated ampliconsuite and
  its entire downstream chain on every subsequent run (observed: 661s +
  266GB-peak re-run plus 4 report-chain re-runs per invocation, plus a
  per-run PyPI network dependency). mosek is now declared under
  `[pypi-dependencies]` in `envs/amplicon/pixi.toml` (pixi resolves it
  into pixi.lock; no license needed to import, `--AA_solver clarabel`
  covers runtime) and the runtime pip line is removed from the rule
  shell. Verified on the server: `pixi lock` + `pixi install` +
  `import mosek` / `import ampliconarchitectlib` succeed in a fresh env.
- Issue #21 (clinical report fidelity — four defects verified against the
  GC01 tumor-only workdir): `methods_from_rule_runs.py` attributed
  checkpoint records by bare rule name and missed every per-instance key
  (`<rule>_<instance>`), rendering 33/44 rules as "rotated out of the
  checkpoint window" with empty commands; attribution now walks manifest
  rule names longest-first (so `ascat_cohort_tumoronly` is never
  mis-attributed to `ascat_cohort`), per-instance rules report instance
  counts plus a representative verbatim command, and records with no key
  are labelled "no checkpoint record (rotated out or not instantiated)"
  instead of a false "✓ success". `tool_name`/`citation_for` unwrap
  `pixi run ... bash -c '<script>'` and resolve the inner tool (previously
  "mkdir"/"pixi"); `AmpliconSuite-pipeline.py` joins TOOL_META.
  `clinical_report.py` no longer narrates foreign cohorts: the MSI
  uint16/cutoff notes are derived from THIS cohort's table rows (saturated
  and MSI-H samples called out from data) and render an honest "not run"
  line for header-only tables; the ASCAT interpretation drops the
  hardcoded colorectal-recurrence guidance (tumour-type content belongs in
  cohort notes) and the section renders "not run" when the table is
  empty. The versions-mining loop skips non-dict checkpoint entries
  instead of crashing. Verified with a 16-check fixture suite (both cohort
  modes) plus a full regeneration from the real GC01 checkpoint (rotated
  rows 33 -> 7, all remaining absent for the right reason). Follow-up:
  strip the `set -euo pipefail` shell prelude after the bash -c unwrap and
  scan inner multi-statement scripts for the .py/.R tool token (per-instance
  rules like `tmb_per_pair` previously resolved to the tool "set").
- Issue #17 (empty gene column in CNVkit outputs): root cause is the
  reference `.cnn` being built without `--annotate`; the gene column flows
  reference → target bed → coverage → fix → `.cnr/.cns` unchanged, so
  annotating the reference is both necessary and sufficient for tumor-only
  naming.

## [0.4.0] - 2026-10-21

### Added
- Tumor-only cohort gating for the report chain: new `[config]` flag
  `tumor_only` (string, default `"false"`; set with `--arg tumor_only=true`).
  `ascat_cohort` / `msi_cohort` carry `when = "config.tumor_only != 'true'"`,
  and companion rules `ascat_cohort_tumoronly` / `msi_cohort_tumoronly` share
  their output paths (`ascat/cohort_ascat.tsv`, `report/msi_cohort.tsv`) with
  the complementary gate, writing header-only tables (column names mirror
  `run_ascat.R` / `collect_msi.py` exactly). Without this, a tumor-only
  cohort could not finish: `ascat_paired` / `msi_paired` are never
  instantiated (per-pair `wildcard.control` gating), so the cohort rules'
  expanded inputs were unproducible and `cohort_tables` /
  `clinical_report` / `methods_from_rule_runs` all failed. Mixed cohorts
  (paired + tumor-only pairs in one run) remain unsupported for the ASCAT/MSI
  aggregations — documented in README.
- `docs/method-rationale.md`: why ASCAT/MSI are paired-only, and the
  header-only-companion gating pattern.
### Changed
- `mutect2_tumoronly` now consumes `config.pon` (`--panel-of-normals`), same
  as `mutect2_paired` — tumor-only calls previously skipped PoN filtering
  entirely. Default stays the bundled 1000G panel; override with a cohort
  PoN via `--arg pon=...`.
### Added
- Intermediate-file cleanup support: pure-scratch rules (fastp, bwa_mem2,
  mutect2 scatter/merge chain) carry `temporary = true`; delivery, report,
  ASCAT, CNVkit, RNA-count, scRNA-analysis and QC-report rules declare
  `protected_output` so `oxo-flow clean` preserves them.
- Full filtered somatic call sets preserved: `filter_mutect` outputs
  (`vcf.filtered/{pair_id}.vcf.gz` + `.tbi`) and Manta scored calls
  (`manta/{pair_id}/results/variants/somaticSV.vcf.gz`/`candidateSV.vcf.gz`
  + `.tbi`) are protected — the PASS-only delivery VCFs discard the
  filtered-out records, which would otherwise be unrecoverable without full
  realignment.
- MultiQC aggregation inputs protected (`fastp.json`/`.fastp.html`,
  fastqc HTML reports) so the protected cohort QC report stays re-renderable
  after a clean.
- MSI products protected: `deliver/{pair_id}.msi.tsv` (per-pair clinical
  score) and `msi/reference.list` (cohort-shared msisensor scan, 1–3 h) —
  detection results survive every clean.
- Second protection wave (independent bioinformatics audit): Picard
  `dup_metrics.txt`, Mutect2 `.filteringStats.tsv`, and scRNA FastQC HTMLs are
  protected — all are measurement results and/or ingestion inputs of the
  protected MultiQC report (an unprotected input would silently vanish from a
  re-rendered report).
- `docs/artifacts.md` — complete output inventory: every declared output
  (1,553 files on the reference cohort) classified A/B/C by cleanup handling,
  per-module tables, the never-tracked (D) side-product list, and what each
  cleanup strategy (S1–S5) does to each class.
- `clean_intermediates.sh --apply` tarball extended to capture the
  evidence-grade undeclared side products before deletion: `msi/{pair_id}_all`
  (backs the MSI-cohort BH correction), Manta germline/candidate VCFs, scRNA
  per-cell results (`QC_Cluster.h5ad`, `singlecell.csv`, report HTMLs), and
  STAR `SJ.out.tab` junction tables.
- `scripts/clean_intermediates.sh` — one-click cleanup wrapper: dry-run
  preview by default, `--mode all --apply` backs up `deliver/ report/ ascat/
  msi/` to a timestamped tarball then runs `oxo-flow clean --force`.
- `docs/cleanup.md` — what each mode keeps/deletes, the recompute-on-demand
  trade-off, the MSI caveat, and undeclared leftovers (`markdup.bai`, manta
  workspaces, CNVkit BEDs, dnbc4tools side products).
- Disk-pressure guard armed: `[engine]` section in `venus.oxoflow`
  (`min_free_disk = "2T"`, `reclaim_free_disk = "5T"`) — under disk pressure
  the engine tombstones completed temporary outputs mid-run, holds new
  dispatches below the floor, and aborts with a checkpoint as a last resort
  (oxo-flow PR [#845](https://github.com/Traitome/oxo-flow/pull/845); requires
  engine commit `a456c796` or later, not yet in a release tag).
- `temporary = true` tombstone cleanup is live: the engine gap that silently
  skipped wildcard-rule outputs ([Traitome/oxo-flow#844](https://github.com/Traitome/oxo-flow/issues/844))
  is fixed in the same engine PR, so the seven scratch rules (fastp, bwa_mem2,
  mutect2 scatter/merge chain) are cleaned automatically at run completion.
  `docs/cleanup.md` mode A status updated accordingly.
- Third protection wave (archive-grade intermediates): BQSR analysis-ready
  BAMs + indexes + recal tables (`bqsr/{sample}/{sample}.bqsr.bam`/`.bai`/
  `.recal.table`, ~1 TB cohort-wide), STAR aligned BAMs (~31 GB), scRNA
  matrix trios (`raw_matrix/` for SoupX/DecontX/scDblFinder and
  `filter_matrix/` — the 10x MEX Seurat ingests) + per-sample report HTMLs,
  and MSI per-pair locus detail (`msi/{pair_id}_all`, backs the
  `report/msi_cohort.tsv` BH correction) + `_unstable` summaries are
  protected. Any re-analysis after a clean now needs **no** realignment and
  no recount; the undeclared-path protections are pattern-based, so no
  completed instance goes stale. Census: 693 protected / 840 temporary /
  20 declared-deletable (only `markdup.bam`) of 1,553; a full mode-B clean
  reclaims ≈1.7 TB.
- `scripts/verify_refdata.sh` — host-side one-shot verification of every
  reference path declared in `venus.oxoflow` [config]: genome FASTA + BWA-MEM2
  index, STAR index + `genomeParameters.txt`, GENCODE GTF, GATK resources
  (+`.tbi`), vep-rs binary + cache `info.json`, dnbc4tools reference/binary,
  CNVkit reference (WARN-only, refdata.md §7), and the full ASCAT table
  contract (22 plain alleles + 22 loci, 18-field GC/RT rows, RT chr22
  sentinel) re-validated without re-downloading. Resolves and reports compat
  symlinks, so a broken link into the canonical root fails the check before a
  run starts.

### Changed
- Reference layout unified on the host (2026-10-11): all assets physically
  live under the canonical root `/home/data/reference/` — the dnbc4tools
  bundle (35 GB) moved from `/home/data/data-resource/` and the ASCAT set
  (1.8 GB) from `/home/data/wsx/hnzl_data/refdata/` via same-filesystem
  moves, with compat symlinks left at the old locations. Config strings are
  deliberately unchanged (rule commands embed them; changing them would
  stale every fingerprint touching those references), so
  `scrna_reference`/`scrna_bin`/`ascat_refdir` now resolve through symlinks —
  documented in `docs/refdata.md` and checked by `scripts/verify_refdata.sh`.

### Fixed
- MultiQC aggregation no longer silently drops QC sources (regression of the
  issue-#9 scan whitelist): the shell now also scans `align/` (Picard
  duplicate metrics, 20 WGS samples) and `scrna/fastqc/` (raw scRNA FastQC,
  10 samples), and `expand_inputs` mirrors every scanned root — Picard
  dup metrics over DNA, scRNA FastQC over scRNA, STAR `Log.final.out` +
  `ReadsPerGene.out.tab` and featureCounts `.summary` over bulkRNA — so the
  engine schedules multiqc only after each source exists instead of letting
  the protected report freeze without those sections
  ([#9](https://github.com/WangLabCSU/oxo-flow-venus/issues/9)).
- `star_align` no longer hardcodes the read-group platform: the SAM `PL` tag
  now comes from `config.read_group_platform` (the same key the DNA-side
  `bwa_mem2` params use, default `"BGI"`), so DNA and RNA BAM headers always
  agree. Rendered commands are unchanged on the current config, but the
  engine fingerprints the shell *template*, so merging this stales the 10
  completed `star_align` instances — merge and sync the workdir only in a
  planned re-run window
  ([#2](https://github.com/WangLabCSU/oxo-flow-venus/issues/2)).
- Output census arithmetic: the declared-output total is **1,553** (protected
  **693**), matching the per-module tables; the headline previously
  undercounted by 10.
- S4 backup tarball now captures STAR junctions: the glob matched the wrong
  path (`*_STAR/SJ.out.tab`); STAR writes
  `rna/star/{sample}/{sample}.SJ.out.tab` because `--outFileNamePrefix`
  embeds the sample name. Docs corrected to the real path.
- `rules/msi.oxoflow` comment no longer suggests passing a BED to msisensor-pro:
  its `-b` flag sets the thread count (the rule binds it to `{threads}`), so
  `config.msi_targets_args` must stay empty; capture-restricted MSI is
  unsupported and the only WES/panel lever is `config.msi_coverage`.
- Inventory omissions filled: undeclared `vcf.raw/{pair_id}/{chr}.vcf.gz.tbi`
  indexes (×240, survive `clean`), ASCAT `{experiment}_normalBAF_rawBAF.txt`
  (30 germline-evidence files, not 20), the full msisensor trio
  (`{pair_id}_all` / `_dis` / `_unstable`), and STAR run logs + first-pass
  genome dirs.
- `clean_intermediates.sh --help` no longer prints the `set -euo pipefail`
  line (sed range trimmed).

## [0.3.0] - 2026-10-05

### Changed
- Complete pipeline rebuild on oxo-flow ≥ 0.23: tumor multi-omics (WGS/WES somatic
  SNV/indel + CNV + bulk RNA + single-cell RNA + cohort report).
- Somatic chain: Mutect2 per-chromosome scatter → GatherVcfs → MergeMutectStats →
  LearnReadOrientationModel → FilterMutectCalls → PASS selection; both paired and
  tumor-only modes gated per pair by `wildcard.control`.
- Annotation: vep-rs (JSON cache) → annotated VCF + MAF (zero-Perl conversion).
- Report: clinical report whose methods section is generated from the commands
  that actually ran (rule_runs in `.oxo-flow/checkpoint.json`).
- Environments: pixi tomls under `envs/`, one per module.
- Removed the historical Rust binary + crates.io release workflow; CI now
  validates workflow TOML, helper scripts, and config tables.
