## Cohort-specific interpretation notes (placeholder)

> **This file is a per-workdir input, not a repo-committed narrative.**
> `clinical_report` reads `notes/interpretation.md` from the **run workdir**
> (`rules/report.oxoflow`, `--notes`) and appends it verbatim to the delivered
> report. The repo tracks only this neutral placeholder so a fresh workdir has
> the required input present; the repo is cohort-neutral and serves several
> cohorts (e.g. a colorectal workdir and a gastric-organoid workdir).
>
> **Before delivering, replace this file in your workdir** with that cohort's
> own narrative: the findings, MSI/TMB calls, MMR evidence, and therapy
> implications you want in the report. Keep it factual and cohort-specific. The
> rule-based interpretation (TMB outliers, indel-burden MSI hints, clinical
> cutoffs) is computed from the data by `scripts/clinical_report.py` and does
> not belong here.

### What to include

- Cohort identity and composition (tumor type, N pairs, tumor-only vs paired).
- Per-patient findings worth carrying into the report, with the measurement
  criterion stated inline (file + column), so each figure is reproducible.
- Reflex-testing / follow-up recommendations (e.g. MSI confirmation by PCR
  panel or IHC).
- Any known caveats specific to this cohort's sample handling.

Numbers must be recomputed from the delivered artifacts for the workdir in
question; do not copy figures between cohorts.
