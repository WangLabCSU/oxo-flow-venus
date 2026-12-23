# Internal notes and historical audits

Maintainer-facing records kept out of the user guide:

- `20261027-clinical-production-audit.md` — early clinical-module production audit.
- `20261103-full-repo-audit.md` — full-repository consistency audit.
- `20261104-qc-bundle.md` — WGS alignment-QC / fusion-screen working notes.

Current user instructions are in the repository [README](../../README.md);
reference-data provenance is in [../refdata.md](../refdata.md), methods in
[../method-rationale.md](../method-rationale.md), and outputs in
[../artifacts.md](../artifacts.md).

Note on script references in these notes: helper scripts mentioned here in
prose (e.g. `scripts/cohort_tables.py`, `scripts/tmb_from_maf.py`,
`scripts/collect_fusion.py`, `scripts/scrna_qc_doublet.R`) are rule-consumed
helpers, not direct CLI commands — the workflow invokes them through
interpreters inside their declared rule environments
(`python {config.venus_tools}/<script>.py`, `Rscript {config.venus_tools}/...`),
so several are intentionally non-executable (`100644`;
`scripts/scrna_qc_doublet.R` additionally has no shebang). The executable +
shebang guards in `tests/test_setup_contracts.py` apply to the scripts
documented as directly runnable in README/docs (`100755`).
