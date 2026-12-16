#!/usr/bin/env python3
"""Generate a methods section covering the FULL workflow rule manifest.

Two sources are merged so the section describes every step the pipeline
defines AND records what actually executed:

1. The workflow definition (``--rules-dir`` + ``--workflow``): every
   ``[[rules]]`` entry from every included ``*.oxoflow`` file, in the order
   the root workflow includes them. This is the complete rule manifest —
   unlike the engine checkpoint, which keeps a rolling window of recent runs
   and rotates early rules (qc, align, ...) out of ``rule_runs``.
2. ``.oxo-flow/checkpoint.json`` (``--checkpoint``): per-rule execution
   records (exit status, verbatim command) for whatever still sits inside
   the window.

Each rule row carries a citation from TOOL_META, so the methods section is
self-referencing without a separate bibliography pass.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import tomllib
from collections import OrderedDict
from pathlib import Path

# Command-name -> (tool display name, citation)
TOOL_META = {
    "fastp": ("fastp", "Chen et al. 2018, Nat Biotechnol"),
    "fastqc": ("FastQC", "Andrews 2010"),
    "multiqc": ("MultiQC", "Ewels et al. 2016, Bioinformatics"),
    "bwa-mem2": ("BWA-MEM2", "Vasimuddin et al. 2019, IEEE ACS"),
    "samtools": ("SAMtools", "Danecek et al. 2021, Gigascience"),
    "picard": ("Picard", "Broad Institute"),
    "gatk": ("GATK", "McKenna et al. 2010 / Poplin et al. 2018"),
    "cnvkit.py": ("CNVkit", "Talevich et al. 2016, PLoS Comput Biol"),
    "configManta": ("Manta", "Chen et al. 2016, Nat Methods"),
    "runWorkflow": ("Manta", "Chen et al. 2016, Nat Methods"),
    "msi": ("MSIsensor", "Niu et al. 2014, Bioinformatics"),
    "signature": ("SigProfiler", "Bergstrom et al. 2019, Nature"),
    "STAR": ("STAR", "Dobin et al. 2013, Genome Biology"),
    "featureCounts": ("featureCounts", "Liao et al. 2014, Bioinformatics"),
    "mosdepth": ("mosdepth", "Pedersen & Quinlan 2018, Bioinformatics"),
    "vep": ("vep-rs", "Natera open source (Rust); GRCh38 cache v113"),
    "dnbc4tools": ("dnbc4tools", "DNBC4Tools 3.0 (BGI)"),
    "run_ascat": (
        "ASCAT",
        "Van Loo et al. 2010, PNAS; Raine et al. 2023, NAR Genomics",
    ),
    "alleleCounter": (
        "alleleCounter",
        "Raine et al. 2023, NAR Genomics",
    ),
    "AmpliconSuite-pipeline.py": (
        "AmpliconSuite",
        "Deshpande et al. 2022, Nat Biotechnol",
    ),
    "bcftools": ("bcftools", "Danecek et al. 2021, Gigascience (ClinVar/gnomAD joins)"),
    "clinical_tier.py": (
        "CIViC tiering",
        "CIViC monthly dump (CC0); AMP tiers per VICC meta-knowledgebase, "
        "Wagner et al. 2020, Nat Genet",
    ),
    "clinical_oncokb.py": (
        "OncoKB",
        "Chakravarty et al. 2017, JCO PO (academic API, token-gated)",
    ),
    "pvacseq": ("pVACtools (pVACseq)", "Hurt et al. 2019, Genome Med 11:78"),
    "pvacfuse": ("pVACtools (pVACfuse)", "Hurt et al. 2019, Genome Med 11:78"),
}

# Version-table citations keyed by the DISPLAY NAME used in VERIFIED_VERSIONS.
# TOOL_META display names are merged in first; this map fills the tools whose
# version rows are not a TOOL_META key (Perl VEP vs the vep-rs key, the pixi
# env packages, and the neoantigen predictors). Tools with no locally
# verifiable journal citation stay blank rather than invent one.
VERSION_CITATIONS = {
    "Ensembl VEP (Perl)": "McLaren et al. 2016, Genome Biol 17:122",
    "pvactools": "Hurt et al. 2019, Genome Med 11:78",
    "SpecHLA": "Luo et al. 2024, Nat Biotechnol 42:1318",
    "CIViC": ("CIViC monthly dump (CC0); AMP tiers per VICC "
              "meta-knowledgebase, Wagner et al. 2020, Nat Genet"),
    "PRIME": "Gfeller et al. 2023, Cell Systems",
    "MixMHCpred": "Tadros et al. 2025, Genome Medicine",
    "BigMHC": ("Albert et al. 2023, Nat Mach Intell; "
               "doi:10.1038/s42256-023-00694-6"),
}

# Versions verified from pipeline-run artifacts (BAM @PG VN records, per-run
# logs, binary probes). Provenance column states the KIND of artifact each was
# confirmed from — kept cohort-agnostic so the table stays truthful in any
# cohort's report.
VERIFIED_VERSIONS = [
    ("fastp", "1.3.7", "fastp report (qc log)"),
    ("FastQC", "0.13.0", "qc log"),
    ("MultiQC", "1.35", "qc log"),
    ("BWA-MEM2", "2.2.1 (AVX2)", "BAM @PG VN records"),
    ("SAMtools", "1.24", "BAM @PG VN records"),
    ("Picard", "3.5.0", "BAM @PG record (MarkDuplicates); run log"),
    ("GATK", "4.6.2.0", "BAM @PG record (ApplyBQSR); run log jar banner"),
    ("Manta", "1.6.0", "run log (runWorkflow banner)"),
    ("MSIsensor", "1.3.0", "bioconda env probe"),
    ("CNVkit", "0.9.14", "cnv run log"),
    ("ASCAT", "3.2.0", "pixi env (bioconda)"),
    ("alleleCounter", "4.3.0", "pixi env (cancerit-allelecount)"),
    ("STAR", "2.7.11b", "BAM @PG VN record; STAR Log.out"),
    ("featureCounts", "2.1.1 (subread)", "featurecounts log banner"),
    ("vep-rs", "0.3.1 (GRCh38 JSON cache v113)", "vep run log banner; refdata §10"),
    ("Ensembl VEP (Perl)", "113 (ensembl 113.58650ec; cache 113_GRCh38)", "neoantigen reannotation; refdata §11"),
    ("pvactools", "7.1.5", "pixi env (pypi)"),
    ("MHCflurry", "2.0.6", "pixi env (pypi; pvactools pin)"),
    ("PRIME", "2.1", "reference dir /home/data/reference/PRIME-2.1 (README v2.1; refdata §11)"),
    ("MixMHCpred", "3.0", "reference dir /home/data/reference/MixMHCpred-3.0 (refdata §11)"),
    ("MixMHC2pred", "2.0.2", "reference dir NEWS.md; refdata §11"),
    ("BigMHC", "1.0.1", "pixi env (editable pypi; setup.py version)"),
    ("MHCnuggetsII", "2.4.1", "pixi env (pypi mhcnuggets pin)"),
    ("SpecHLA", "1.0.12", "pixi env (bioconda; IMGT db bundled)"),
    ("NetMHCpan/NetMHCIIpan", "not installed (P0 excluded)", "DTU academic license"),
    ("dnbc4tools", "3.0", "scrna run log (--version)"),
    ("bcftools", ">=1.21", "pixi env (bioconda); clinical joins"),
    ("CIViC", "monthly dump (kb_tag in report)", "report/clinical/kb_versions.tsv"),
]

INTERPRETERS = {"python3", "python", "Rscript", "bash", "sh", "/bin/bash"}

# Shell housekeeping commands that stage files or emit constant tables. When a
# rule's whole command is housekeeping (``printf ... > report/x.tsv``,
# ``cp manta/... deliver/...``), there is no analytical tool to attribute — the
# first token is ``mkdir`` purely by execution order. Returning the base would
# print a nonsense tool cell ("mkdir") into a clinical methods table, so these
# yield "" and the caller renders "—".
HOUSEKEEPING = {
    "mkdir", "cp", "mv", "rm", "ln", "touch", "chmod", "chown",
    "echo", "printf", "cd", "export", "set", "true",
}


def first_word(cmd: str) -> str:
    m = re.match(r"\s*(\S+)", cmd)
    return m.group(1) if m else ""


def unwrap_bash_c(cmd: str) -> str | None:
    """Inner script of a `pixi run --manifest-path X bash -c '<script>'` wrapper.

    Engine-recorded commands are pixi-wrapped; the analytical tool identity
    lives inside the -c payload, not in the wrapper tokens. The shell prelude
    (`set -euo pipefail`) is stripped so the first token is a real command.
    """
    m = re.search(r"\bbash\s+-c\s+'(.*)'", cmd, re.S)
    if not m:
        return None
    # Prelude separator is a NEWLINE in engine-recorded commands; tolerate a
    # trailing ``;`` too so hand-written/legacy forms strip cleanly.
    return re.sub(r"^\s*set\s+-[euo\w]+\s+pipefail\s*;?\s*", "", m.group(1))


def _key_hit(tok: str, key: str) -> bool:
    """True when a token names the tool behind ``key``.

    A token matches by identity (``tok == key``) or by a non-underscore
    continuation: upstream tool binaries and filenames concatenate or
    dash/dot-join (``msisensor-pro``, ``runWorkflow.py``, ``picard.jar``)
    while this pipeline's own scripts and tables are snake_case
    (``msi_frameshift_join.py``, ``report/msi_cohort.tsv``). Raising the bar
    only for ``_`` continuations is what keeps the 3-char key ``msi`` from
    matching every ``msi_*`` artifact — without it, seven rules (5 report +
    1 clinical + 1 neoantigen) were mislabelled MSIsensor/Niu et al. in the
    methods table (20261211 audit).
    """
    if not tok:
        return False
    if tok == key:
        return True
    return tok.startswith(key) and tok[len(key):len(key) + 1] != "_"


_CMD_SEP = re.compile(r"&&|\|\||;|\n|\|")
_CMD_LEAD = re.compile(
    r"^(?:[A-Za-z_][A-Za-z0-9_]*=\S*\s+"
    r"|then\s+|do\s+|else\s+|[({]\s*|!\s*|time\s+|exec\s+|env\s+)"
)
_INTERP_ARG = {"python", "python3", "Rscript", "bash", "sh", "perl"}


def command_identities(cmd: str) -> list[str]:
    """Basenames of commands INVOKED by ``cmd``, in execution order.

    Splits on shell operators and strips leading env assignments / control
    keywords, so only the leading word of each command segment is recorded
    (plus the script argument of an interpreter, or the jar of ``java``).
    Option values and data-file arguments are deliberately NOT identities —
    the old token scan let ``--predictors '... MixMHCpred PRIME ...'`` or
    ``multiqc qc/fastqc ...`` hijack the rule's tool attribution.
    """
    out: list[str] = []
    for seg in _CMD_SEP.split(cmd):
        s = seg.strip()
        for _ in range(8):
            s2 = _CMD_LEAD.sub("", s).strip()
            if s2 == s:
                break
            s = s2
        w = s.split()
        if not w:
            continue
        cw = Path(w[0]).name
        out.append(cw)
        if cw in _INTERP_ARG:
            args = [x for x in w[1:] if not x.startswith("-")]
            if args:
                out.append(Path(args[0].strip("\"'")).name)
        elif cw == "java":
            for i, x in enumerate(w):
                if x == "-jar" and i + 1 < len(w):
                    out.append(Path(w[i + 1].strip("\"'")).name)
                    break
    return out


def _is_vep_perl(cmd: str) -> bool:
    # Both the Rust (vep-rs) and Perl (ensembl-vep) wrappers are named `vep`;
    # plugins + the Perl cache dir only exist in the Perl path.
    return ("--dir_plugins" in cmd or "vep_perl" in cmd
            or "vep_cache_perl" in cmd)


def _vep_meta(cmd: str) -> tuple[str, str]:
    if _is_vep_perl(cmd):
        return ("Ensembl VEP (Perl)",
                "McLaren et al. 2016, Genome Biol 17:122")
    return TOOL_META["vep"]


def _meta_scan(cmd: str) -> tuple[str, str] | None:
    for t in command_identities(cmd):
        for key, meta in TOOL_META.items():
            if _key_hit(t, key):
                if key == "vep":
                    return _vep_meta(cmd)
                return meta
    return None


def _scripts_tool(cmd: str) -> str:
    base = Path(first_word(cmd)).name
    scan = [t for t in cmd.split()[1:] if not t.startswith("-")]
    if base in INTERPRETERS:  # python3 script.py -> script tool identity
        for tok in scan:
            b = Path(tok).name
            if b.endswith((".py", ".R")):
                return b
    # Multi-statement inner scripts (post bash -c unwrap): the first command
    # may be mkdir/export housekeeping while the analytical identity is a
    # later script token — scan for it before falling back to the base.
    for tok in scan:
        b = Path(tok).name
        if b.endswith((".py", ".R")):
            return b
    return base


def tool_name(cmd: str) -> str:
    if first_word(cmd) == "pixi":
        inner = unwrap_bash_c(cmd)
        if inner:
            return tool_name(inner)
    meta = _meta_scan(cmd)
    if meta:
        return meta[0]
    name = _scripts_tool(cmd)
    # A rule whose whole command is file-staging or constant-table housekeeping
    # has no analytical tool; report it as unknown rather than naming a shell
    # builtin ("mkdir") in a clinical methods table.
    return "" if name in HOUSEKEEPING else name


def citation_for(cmd: str) -> str:
    if first_word(cmd) == "pixi":
        inner = unwrap_bash_c(cmd)
        if inner:
            return citation_for(inner)
    meta = _meta_scan(cmd)
    return meta[1] if meta else ""


def shorten_cmd(cmd: str, width: int = 240) -> str:
    cmd = re.sub(r"\s+", " ", cmd.strip())
    return cmd if len(cmd) <= width else cmd[: width - 3] + "..."


def load_manifest(
    rules_dir: Path, workflow: Path
) -> "OrderedDict[str, list[dict]]":
    """Module -> rule dicts, ordered by the root workflow's include order."""
    manifest: "OrderedDict[str, list[dict]]" = OrderedDict()
    try:
        root = tomllib.loads(workflow.read_text())
        include_paths = [
            inc.get("path") or next(v for v in inc.values() if isinstance(v, str))
            for inc in root.get("include", [])
        ]
    except (OSError, tomllib.TOMLDecodeError, StopIteration, KeyError):
        include_paths = []
    if not include_paths:
        # No usable [[include]] list: fall back to scanning the rules dir
        # (legacy workdir layout where rule files are copied under rules/).
        candidates = sorted(rules_dir.glob("*.oxoflow"))
    else:
        # Mirror the engine's [[include]] semantics: absolute paths pass
        # through verbatim, relative paths resolve against the workflow
        # file's OWN directory. Rewriting every include to
        # `rules_dir/<basename>` silently skipped all includes in
        # include-based workdirs (rule files live in the reference repo,
        # not under rules/), yielding an empty manifest and an empty
        # methods section (#5).
        wf_dir = workflow.parent
        candidates = []
        for rel in include_paths:
            p = Path(rel)
            candidates.append(p if p.is_absolute() else wf_dir / p)
    for p in candidates:
        if not p.is_file():
            print(f"[methods] WARNING: include target not found: {p}",
                  file=sys.stderr)
            continue
        try:
            data = tomllib.loads(p.read_text())
        except tomllib.TOMLDecodeError as exc:
            print(f"[methods] skipping unparsable {p}: {exc}", file=sys.stderr)
            continue
        module = p.stem
        for rule in data.get("rules", []):
            manifest.setdefault(module, []).append(rule)
    return manifest


def _attribute_keys(keys, manifest):
    # Map manifest rule name -> checkpoint keys attributed to it.
    # Longest-first so ascat_cohort_tumoronly is never mis-attributed to
    # its prefix sibling ascat_cohort.
    names = sorted(
        (r.get('name', '?') for rules in manifest.values() for r in rules),
        key=len, reverse=True,
    )
    attributed = {}
    for key in keys:
        for name in names:
            if key == name or key.startswith(name + '_'):
                attributed.setdefault(name, []).append(key)
                break
    return attributed


def attribute_when_verdicts(when_verdicts, manifest):
    return {
        name: {k: when_verdicts[k] for k in keys}
        for name, keys in _attribute_keys(when_verdicts, manifest).items()
    }


def attribute_rule_runs(
    rule_runs: dict, manifest: "OrderedDict[str, list[dict]]"
) -> dict[str, dict[str, dict]]:
    """Map manifest rule name -> {checkpoint key: record}.

    Engine checkpoint keys are `<rule>_<instance>` for wildcard-instantiated
    rules (e.g. ``ampliconsuite_GC01``) and the bare rule name for
    singleton rules. Exact-name records were previously found, but every
    per-instance record was missed (``rule_runs.get(name)`` on key
    ``ampliconsuite_GC01``), so fresh per-sample runs were misreported as
    "rotated out of the checkpoint window". Attribution here walks manifest
    rule names LONGEST-FIRST so ``ascat_cohort_tumoronly`` is never
    mis-attributed to its prefix-sibling ``ascat_cohort``.
    """
    dict_runs = {k: v for k, v in rule_runs.items() if isinstance(v, dict)}
    attributed: dict[str, dict[str, dict]] = {}
    for name, keys in _attribute_keys(dict_runs, manifest).items():
        attributed[name] = {k: dict_runs[k] for k in keys}
    return attributed


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--checkpoint", required=True, help=".oxo-flow/checkpoint.json")
    ap.add_argument("--rules-dir", required=True,
                    help="directory of included *.oxoflow rule files")
    ap.add_argument("--workflow", required=True,
                    help="root workflow file (defines include order)")
    ap.add_argument("--output", required=True, help="Markdown fragment to write")
    args = ap.parse_args()

    cp = json.loads(Path(args.checkpoint).read_text())
    rule_runs: dict = cp.get("rule_runs", {})
    manifest = load_manifest(Path(args.rules_dir), Path(args.workflow))
    if not manifest:
        # An empty manifest means the workflow definition was not resolved at
        # all — the section would be silently wrong (a methods section that
        # describes nothing, in a clinical deliverable). Fail loudly instead.
        print(
            "[methods_from_rule_runs] FATAL: resolved 0 rules from the "
            f"workflow manifest (workflow={args.workflow}, "
            f"rules-dir={args.rules_dir}); refusing to write an empty "
            "methods section. Check [[include]] paths and file existence.",
            file=sys.stderr,
        )
        return 2
    attributed = attribute_rule_runs(rule_runs, manifest)
    verdicts = cp.get('when_verdicts', {}) or {}
    completed = set(cp.get('completed_rules', []) or [])
    attributed_v = attribute_when_verdicts(verdicts, manifest)

    lines: list[str] = ["## Methods (generated from actual pipeline execution)", ""]
    n_rules = sum(len(v) for v in manifest.values())
    lines.append(
        f"The following describes the complete venus pipeline manifest — "
        f"{n_rules} rules across {len(manifest)} modules, in execution order "
        f"— as defined by the workflow and executed by the oxo-flow engine. "
        f"Verbatim commands are quoted from the run checkpoint for rules "
        f"with checkpoint records (per-instance rules show the instance "
        f"count and one representative command); rules rotated out of the "
        f"window are listed from the workflow definition only. Rules whose "
        f"engine-level `when` condition evaluated false are marked skipped "
        f"even when stale run records remain in the rolling window."
    )
    lines.append("")

    for module, rules in manifest.items():
        lines.append(f"### {module}")
        lines.append("")
        lines.append(
            "| Rule | Tool | Citation | Status | Command (as executed) |"
        )
        lines.append("|---|---|---|---|---|")
        for rule in rules:
            name = rule.get("name", "?")
            recs = attributed.get(name) or {}
            vkeys = (attributed_v.get(name) or {})
            skipped = sorted(
                k for k, v in vkeys.items()
                if v is False and k not in completed
            )
            keys = sorted(recs)
            if skipped and not keys:
                # Gated off by its `when` condition and never executed:
                # attribute the tool from the workflow template. Do NOT claim
                # success or "no checkpoint record".
                cmd = rule.get("shell", "") or rule.get("script", "") or ""
                probe = cmd + " " + " ".join(
                    str(x) for x in (rule.get("input") or [])
                )
                tool = tool_name(probe) or "—"
                cit = citation_for(probe)
                status = (f"skipped (when condition false; "
                          f"{len(skipped)} instance(s))")
                cmd_cell = "—"
            elif skipped and keys and set(keys) <= set(skipped):
                # Gated off, but stale run record(s) from an earlier window
                # remain in the checkpoint (possibly with exit 1). The current
                # verdict is authoritative: it did NOT run.
                rep_cmd = recs[keys[0]].get("command", "")
                tool = tool_name(rep_cmd) or "—"
                cit = citation_for(rep_cmd)
                status = (f"skipped (when condition false; "
                          f"{len(skipped)} instance(s))")
                cmd_cell = "—"
            elif keys:
                active = [k for k in keys if k not in set(skipped)]
                rep = recs[active[0]]
                cmd = rep.get("command", "")
                tool = tool_name(cmd) or "—"
                cit = citation_for(cmd)
                failed = [k for k in active if recs[k].get("exit_code") != 0]
                if failed:
                    code = recs[failed[0]].get("exit_code")
                    status = (f"exit {code} "
                              f"({len(failed)}/{len(active)} instance(s) failed)")
                else:
                    status = f"✓ success ({len(active)} instance(s))"
                if skipped:
                    status += f" + {len(skipped)} skipped (when false)"
                cmd_cell = f"`{shorten_cmd(cmd)}`" if cmd else "—"
            else:
                # Rotated out of the checkpoint window: identify the tool from
                # the rule's shell template plus its declared inputs (scripts
                # appear as {input[N]} placeholders in the template).
                cmd = rule.get("shell", "") or rule.get("script", "") or ""
                probe = cmd + " " + " ".join(
                    str(x) for x in (rule.get("input") or [])
                )
                tool = tool_name(probe) or "—"
                cit = citation_for(probe)
                # No record: rotated out of the engine's rolling window, or
                # never instantiated in this cohort (paired-only rules in a
                # tumor-only run) — do NOT claim success for either case.
                status = ("no checkpoint record (rotated out of the window, "
                          "or not instantiated in this cohort)")
                cmd_cell = "—"
            lines.append(f"| `{name}` | {tool} | {cit} | {status} | {cmd_cell} |")
        lines.append("")

    # Versions: the verified table is authoritative. Generic stdout mining was
    # removed (20261216 audit): tool self-reporting banners (e.g. an
    # AmpliconArchitect banner attributed to AmpliconSuite, or Python version
    # lines) produced bogus duplicate rows.
    lines.append("### Software versions")
    lines.append("")
    lines.append("| Tool | Version | Citation | Version provenance |")
    lines.append("|---|---|---|---|")
    seen: set[str] = set()
    rows: list[tuple[str, str, str, str]] = []
    cited = {meta[0]: meta[1] for meta in TOOL_META.values()}
    cited.update(VERSION_CITATIONS)
    for tool, ver, prov in VERIFIED_VERSIONS:
        seen.add(f"{tool} {ver}")
        rows.append((tool, ver, cited.get(tool, ""), prov))
    for tool, ver, cit, prov in rows:
        lines.append(f"| {tool} | {ver} | {cit} | {prov} |")
    lines.append("")

    Path(args.output).write_text("\n".join(lines) + "\n")
    print(
        f"[methods_from_rule_runs] manifest {n_rules} rules "
        f"({len(manifest)} modules), {len(rule_runs)} checkpoint records "
        f"-> {args.output}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
