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
    "signature": ("in-house SBS96 NNLS", "Alexandrov et al. 2020, Nature (COSMIC v3.1 profiles)"),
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
    inner = m.group(1)
    # Undo POSIX single-quote escapes produced by the engine's outer quoting.
    inner = inner.replace("'\\''", "'").replace("'\"'\"'", "'")
    return re.sub(r"^\s*set\s+-[euo\w]+\s+pipefail\s*;?\s*", "", inner)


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


_INTERP_ARG = {"python", "python3", "Rscript", "bash", "sh", "perl"}
_LEAD_WORDS = {"then", "do", "else", "time", "exec", "env", "!"}
_ENV_ASSIGN = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")
# Interpreter options that consume the next token as their value. Without
# this, `python3 -W ignore script.py` would take "ignore" as the script name.
_OPTS_WITH_VALUE = {
    "python": {"-W", "-X", "-Q"},
    "python3": {"-W", "-X", "-Q"},
    "perl": {"-I", "-M", "-m"},
    "Rscript": set(),
}


def _shell_segments(cmd: str) -> list[list[str]]:
    """Quote-aware split of shell text into simple-command token lists.

    Separators (``&&``, ``||``, ``;``, ``|``, newline) inside single/double
    quotes are literal text, not command boundaries; whitespace inside quotes
    stays inside one token; ``$(...)`` substitutions stay inside their word.
    """
    segs: list[list[str]] = []
    cur: list[str] = []
    buf: list[str] = []
    in_word = False
    quote = ""
    sub_depth = 0
    i, n = 0, len(cmd)

    def flush_word() -> None:
        nonlocal buf, in_word
        if in_word:
            cur.append("".join(buf))
            buf = []
            in_word = False

    def flush_seg() -> None:
        flush_word()
        if cur:
            segs.append(list(cur))
            cur.clear()

    while i < n:
        ch = cmd[i]
        if quote == "'":
            in_word = True
            if ch == "'":
                quote = ""
            else:
                buf.append(ch)
            i += 1
            continue
        if quote == '"':
            in_word = True
            if ch == "\\" and i + 1 < n and cmd[i + 1] in '"\\$`':
                buf.append(cmd[i + 1])
                i += 2
                continue
            if ch == '"':
                quote = ""
            else:
                buf.append(ch)
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
            in_word = True
            i += 1
            continue
        if ch == "\\" and i + 1 < n:
            buf.append(cmd[i + 1])
            in_word = True
            i += 2
            continue
        if ch == "$" and i + 1 < n and cmd[i + 1] == "(":
            sub_depth += 1
            buf.extend(("$", "("))
            in_word = True
            i += 2
            continue
        if sub_depth > 0:
            if ch == "(":
                sub_depth += 1
            elif ch == ")":
                sub_depth -= 1
            buf.append(ch)
            in_word = True
            i += 1
            continue
        if ch in ("\n", ";"):
            flush_seg()
            i += 1
            continue
        if ch in ("|", "&"):
            if i + 1 < n and cmd[i + 1] == ch:  # && or ||
                i += 1
            flush_seg()
            i += 1
            continue
        if ch in " \t\r":
            flush_word()
            i += 1
            continue
        buf.append(ch)
        in_word = True
        i += 1
    flush_seg()
    return segs


def _strip_lead(tokens: list[str]) -> list[str]:
    """Drop leading shell keywords, env assignments and grouping punctuation."""
    toks = list(tokens)
    while toks:
        t = toks[0]
        stripped = t.lstrip("({!").strip()
        if stripped != t:
            if stripped:
                toks[0] = stripped
            else:
                toks.pop(0)
            continue
        if t in _LEAD_WORDS or _ENV_ASSIGN.match(t):
            toks.pop(0)
            continue
        break
    return toks


def _interp_script_arg(cw: str, args: list[str]) -> str | None:
    """Script/module argument of an interpreter, skipping option values."""
    takes = _OPTS_WITH_VALUE.get(cw, set())
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            return args[i + 1] if i + 1 < len(args) else None
        if a.startswith("-") and a != "-":
            opt = a.split("=", 1)[0]
            if "=" in a:
                i += 1
                continue
            if opt in ("-c", "-e", "-E"):
                return None  # inline command/expression, not a script file
            if opt == "-m":
                return args[i + 1] if i + 1 < len(args) else None
            if opt in takes:
                i += 2
                continue
            i += 1
            continue
        return a
    return None


def command_identities(cmd: str) -> list[str]:
    """Basenames of commands INVOKED by ``cmd``, in execution order.

    Splits on unquoted shell operators and strips leading env assignments /
    control keywords, so only the leading word of each command segment is
    recorded (plus the script argument of an interpreter, or the jar of
    ``java``). Option values and data-file arguments are deliberately NOT
    identities — the old token scan let ``--predictors '... MixMHCpred PRIME
    ...'`` or ``multiqc qc/fastqc ...`` hijack the rule's tool attribution.
    """
    out: list[str] = []
    for tokens in _shell_segments(cmd):
        toks = _strip_lead(tokens)
        if not toks:
            continue
        cw = Path(toks[0]).name
        out.append(cw)
        if cw in _INTERP_ARG:
            arg = _interp_script_arg(cw, toks[1:])
            if arg:
                out.append(Path(arg).name)
        elif cw == "java":
            for i, x in enumerate(toks):
                if x == "-jar" and i + 1 < len(toks):
                    out.append(Path(toks[i + 1]).name)
                    break
    return out


def _is_vep_perl(cmd: str) -> bool:
    # Both the Rust (vep-rs) and Perl (ensembl-vep) wrappers are named `vep`.
    # Decide from the parsed options of the vep invocation itself — a data
    # filename or log path containing "vep_perl" must not relabel vep-rs.
    for tokens in _shell_segments(cmd):
        toks = _strip_lead(tokens)
        if not toks:
            continue
        binary = toks[0]
        cw = Path(binary).name
        if not _key_hit(cw, "vep"):
            continue
        args = toks[1:]
        has_plugins = False
        has_json_cache = False
        cache_val = ""
        for i, a in enumerate(args):
            opt, sep, inline = a.partition("=")
            val = inline if sep else (
                args[i + 1] if i + 1 < len(args)
                and not args[i + 1].startswith("-") else "")
            if opt == "--dir_plugins":
                has_plugins = True
            elif opt == "--dir_cache":
                cache_val = val
            elif opt == "--json_cache":
                has_json_cache = True
        if has_plugins:
            return True
        if has_json_cache:
            return False
        if "vep_perl" in cache_val or "vep_cache_perl" in cache_val:
            return True
        if "vep_perl" in binary or "ensembl-vep" in binary:
            return True
        return False
    toks = [t for seg in _shell_segments(cmd) for t in seg]
    return "--dir_plugins" in toks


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
    segs = _shell_segments(cmd)
    first = _strip_lead(segs[0]) if segs else cmd.split()
    base = Path(first[0]).name if first else ""
    if base in INTERPRETERS:  # python3 script.py -> script tool identity
        arg = _interp_script_arg(base, first[1:])
        if arg and arg.lower().endswith((".py", ".r")):
            return Path(arg).name
    # Multi-statement inner scripts (post bash -c unwrap): the first command
    # may be mkdir/export housekeeping while the analytical identity is a
    # later script token — scan for it before falling back to the base.
    for toks in segs:
        toks = _strip_lead(toks)
        if not toks:
            continue
        cw = Path(toks[0]).name
        cands = []
        if cw in INTERPRETERS:
            a = _interp_script_arg(cw, toks[1:])
            if a:
                cands.append(a)
        else:
            cands.extend(t for t in toks[1:] if not t.startswith("-"))
        for tok in cands:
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


_BUILTIN_VARS = {
    "input", "output", "log", "threads", "params", "wildcard", "rule",
    "resources", "config",
}
_STRUCT_FIELDS = (
    "shell", "script", "input", "output", "expand_inputs", "when", "wildcard",
)


def _rule_allows_instance_suffix(rule: dict) -> bool:
    """Whether the engine can instantiate this rule into ``name_<suffix>`` keys.

    A rule instantiated per wildcard carries unbound ``{placeholder}`` or
    ``wildcard.*`` references in its template. A rule whose expand_inputs
    variables are all bound (e.g. ``pair_id: config.pairs_list``) and whose
    output path has no placeholder is a singleton keyed by the bare rule name;
    a stale ``<name>_<other>`` key must not be folded into it. Rule dicts with
    no structural declaration (minimal manifests in unit tests) keep the
    legacy prefix behaviour.
    """
    if not any(k in rule for k in _STRUCT_FIELDS):
        return True
    bound: set[str] = set()
    ei = rule.get("expand_inputs")
    items = []
    if isinstance(ei, dict):
        items = [ei]
    elif isinstance(ei, list):
        items = [x for x in ei if isinstance(x, dict)]
    if not items:
        # Wildcard-instantiated rules without expand_inputs carry their
        # placeholders in the template (handled below) or are declared only
        # as a name in minimal manifests — allow suffix attribution.
        return True
    for item in items:
        vars_ = item.get("variables")
        if isinstance(vars_, dict):
            bound.update(str(k) for k in vars_)
        pat = item.get("pattern", "")
        if isinstance(pat, str) and "wildcard." in pat:
            return True
        for m in re.findall(r"\{([A-Za-z_][A-Za-z0-9_.]*)", pat):
            base = m.split(".")[0].split("[")[0]
            if base not in _BUILTIN_VARS and base not in bound:
                return True
    texts: list[str] = []
    for k in ("shell", "script", "when"):
        v = rule.get(k)
        if isinstance(v, str):
            texts.append(v)
    for k in ("input", "output", "log"):
        v = rule.get(k)
        if isinstance(v, str):
            texts.append(v)
        elif isinstance(v, list):
            texts.extend(str(x) for x in v)
    for s in texts:
        if "wildcard." in s:
            return True
        for m in re.findall(r"\{([A-Za-z_][A-Za-z0-9_.]*)", s):
            base = m.split(".")[0].split("[")[0]
            if base in _BUILTIN_VARS or base in bound:
                continue
            return True
    return False


def _attribute_keys(keys, manifest):
    # Map manifest rule name -> checkpoint keys attributed to it.
    # Longest-first so ascat_cohort_tumoronly is never mis-attributed to
    # its prefix sibling ascat_cohort.
    rules: dict[str, dict] = {}
    for rules_list in manifest.values():
        for r in rules_list:
            n = r.get("name", "?")
            if isinstance(r, dict) and n not in rules:
                rules[n] = r
    names = sorted(rules, key=len, reverse=True)
    attributed = {}
    for key in keys:
        for name in names:
            if key == name:
                attributed.setdefault(name, []).append(key)
                break
            if key.startswith(name + "_"):
                if _rule_allows_instance_suffix(rules[name]):
                    attributed.setdefault(name, []).append(key)
                    break
                continue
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


_INPUT_REF = re.compile(r"\{input\[(\d+)\]\}")
_CONFIG_REF = re.compile(r"\{config\.([A-Za-z_][A-Za-z0-9_]*)\}")


def _probe_cmd(rule: dict, config: dict | None = None) -> str:
    """Shell template with {input[N]} (and config values) substituted.

    Without substitution ``Rscript {input[2]}`` names no script, so a rule
    rotated out of the checkpoint window could not be attributed to its tool.
    """
    cmd = rule.get("shell", "") or rule.get("script", "") or ""
    inputs = rule.get("input") or []
    if isinstance(inputs, str):
        inputs = [inputs]
    cfg = config or {}

    def sub_input(m):
        i = int(m.group(1))
        return str(inputs[i]) if 0 <= i < len(inputs) else m.group(0)

    def sub_cfg(m):
        key = m.group(1)
        return str(cfg[key]) if key in cfg else m.group(0)

    cmd = _INPUT_REF.sub(sub_input, cmd)
    cmd = _CONFIG_REF.sub(sub_cfg, cmd)
    return cmd


def _probe_for(rule: dict, config: dict | None = None) -> str:
    """Tool/citation probe: substituted shell template plus declared inputs."""
    return _probe_cmd(rule, config) + " " + " ".join(
        str(x) for x in (rule.get("input") or [])
    )


def _rec_state(rec: dict) -> str:
    """Classify a rule_runs record: success / failed / cancelled."""
    if rec.get("status") == "cancelled" or (
        rec.get("exit_code") is None and rec.get("skip_reason")
    ):
        return "cancelled"
    if rec.get("exit_code") == 0:
        return "success"
    return "failed"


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
    config = cp.get('config_snapshot', {}) or {}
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
                probe = _probe_for(rule, config)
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
                # completed_rules is authoritative for the current state: the
                # engine leaves an old rule_runs record intact when a rule is
                # later re-settled by an outputs-up-to-date or already-completed
                # skip, and mark_failed drops the rule from completed_rules.
                # A stale cancelled/failed record from an earlier aborted
                # invocation must therefore not override a completed rule.
                states = {}
                for k in active:
                    st = _rec_state(recs[k])
                    if st != "success" and k in completed:
                        st = "success"
                    states[k] = st
                probe = "" if cmd else _probe_for(rule, config)
                tool = tool_name(cmd or probe) or "—"
                cit = citation_for(cmd or probe)
                failed = [k for k in active if states[k] == "failed"]
                cancelled = [k for k in active if states[k] == "cancelled"]
                succeeded = len(active) - len(failed) - len(cancelled)
                if failed:
                    code = recs[failed[0]].get("exit_code")
                    status = (f"exit {code} "
                              f"({len(failed)}/{len(active)} instance(s) failed)")
                    if cancelled:
                        status += f" + {len(cancelled)} cancelled"
                elif cancelled:
                    reason = recs[cancelled[0]].get("skip_reason") or ""
                    detail = f": {reason}" if reason else ""
                    if succeeded:
                        status = (f"✓ success ({succeeded} instance(s)) + "
                                  f"{len(cancelled)} cancelled{detail}")
                    else:
                        status = (f"cancelled ({len(cancelled)}/{len(active)} "
                                  f"instance(s){detail})")
                else:
                    status = f"✓ success ({len(active)} instance(s))"
                if skipped:
                    status += f" + {len(skipped)} skipped (when false)"
                cmd_cell = f"`{shorten_cmd(cmd)}`" if cmd else "—"
            else:
                # Rotated out of the checkpoint window: identify the tool from
                # the rule's shell template plus its declared inputs (scripts
                # appear as {input[N]} placeholders in the template).
                probe = _probe_for(rule, config)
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
