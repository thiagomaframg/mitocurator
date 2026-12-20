#!/usr/bin/env python3
"""Standalone test for the versioned defaults in mitocurator/assets/default_params.yaml.

The asset is now where a default lives, but the calling code still passes the same
value to safe_get as a backstop, so there are two copies of every default. This
test is what keeps them from drifting: it extracts every literal default from the
source with ast and compares it against the asset.

It also checks the other half of the contract, which is what makes the change
behaviour-preserving: a key whose *absence* means something must not be in the
asset. project.genetic_code is read with a default of 5 in three modules and with
no default in final_molecule_preparation, where its absence has to raise; putting
5 in the asset would silence that. Same for project.gb_division, tools.mitfi_jar
and the polish read paths — and for local_consensus.apply_genes and
approved_candidates, whose absence makes apply refuse to run.

Criterion: every default in the asset equals the code's literal, no sentinel key
is in the asset, and the merge resolves the four cases that matter.
"""

import ast
import sys
import tempfile
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.utils import DEFAULT_PARAMS, load_config

REPO = Path(__file__).parent.parent
PKG  = REPO / "mitocurator"

# Keys whose absence is the signal. Must never gain a default.
SENTINELS = [
    ["project", "genetic_code"],
    ["project", "gb_division"],
    ["project", "rotate_to"],
    ["project", "organism"],
    ["input", "mitogenome"],
    ["input", "reference_gb"],
    ["output", "outdir"],
    ["tools", "mitfi_jar"],
    ["polish", "assembly_fasta"],
    ["polish", "hifi", "reads"],
    ["polish", "illumina", "r1"],
    ["polish", "illumina", "r2"],
    ["reads", "hifi"],
    ["reads", "ont"],
    ["reads", "clr"],
    ["reads", "illumina_r1"],
    ["reads", "illumina_r2"],
    # Absence makes apply refuse to run. A value here would approve genes or
    # candidates nobody listed.
    ["local_consensus", "apply_genes"],
    ["local_consensus", "approved_candidates"],
]

# First argument of safe_get → the config path it is relative to.
PREFIX = {"config": (), "lc": ("local_consensus",), "reads_cfg": ("reads",),
          "polish_cfg": ("polish",)}


def _literal(node):
    try:
        return ast.literal_eval(node)
    except (ValueError, SyntaxError):
        return _NONLITERAL


_NONLITERAL = object()


def code_defaults() -> dict[tuple[str, ...], object]:
    """Every safe_get(config, [...], default) in the package, by key path.

    A path read with more than one distinct default is dropped: the code itself
    disagrees about it, so the asset cannot speak for it.
    """
    seen: dict[tuple[str, ...], list] = {}
    for src in sorted(PKG.glob("*.py")):
        for node in ast.walk(ast.parse(src.read_text(encoding="utf-8"))):
            if not (isinstance(node, ast.Call)
                    and getattr(node.func, "id", None) == "safe_get"):
                continue
            if len(node.args) < 2 or not isinstance(node.args[1], ast.List):
                continue
            keys = tuple(_literal(e) for e in node.args[1].elts)
            if any(not isinstance(k, str) for k in keys):
                continue
            prefix = PREFIX.get(getattr(node.args[0], "id", "config"))
            if prefix is None:
                continue
            default = _literal(node.args[2]) if len(node.args) > 2 else None
            seen.setdefault(prefix + keys, []).append(default)

    out = {}
    for path, defaults in seen.items():
        distinct = []
        for d in defaults:
            if d is not _NONLITERAL and d not in distinct:
                distinct.append(d)
        if len(distinct) == 1 and distinct[0] not in (None, {}, ""):
            out[path] = distinct[0]
    return out


def at(d, path):
    """Value at a key path, or _MISSING."""
    cur = d
    for k in path:
        if not isinstance(cur, dict) or k not in cur:
            return _MISSING
        cur = cur[k]
    return cur


_MISSING = object()


def main() -> int:
    asset = yaml.safe_load(DEFAULT_PARAMS.read_text(encoding="utf-8"))
    fails = []

    # 1. every literal default in the code is in the asset, with the same value
    defaults = code_defaults()
    for path, expected in sorted(defaults.items()):
        got = at(asset, path)
        if got is _MISSING:
            fails.append(f"{'.'.join(path)}: no asset default (code uses {expected!r})")
        elif got != expected:
            fails.append(f"{'.'.join(path)}: asset {got!r} != code {expected!r}")
    print(f"OK   {len(defaults)} code defaults checked against the asset"
          if not fails else f"FAIL in {len(fails)} of {len(defaults)} defaults")

    # 2. no sentinel key has gained a default
    for path in SENTINELS:
        if at(asset, path) is not _MISSING:
            fails.append(f"{'.'.join(path)}: sentinel key must not have a default")
    print(f"OK   {len(SENTINELS)} sentinel keys still have no default in the asset")

    # 3. the merge does what the four cases require
    with tempfile.TemporaryDirectory() as tmp:
        user = Path(tmp) / "config.yaml"
        user.write_text(
            "project:\n"
            "  genetic_code: 2\n"
            "local_consensus:\n"
            "  mode: apply\n"
            "refinement:\n"
            "  control_region_flanks: []\n"
            "mitfi:\n"
            "  enabled: null\n",
            encoding="utf-8",
        )
        cfg = load_config(user)

    cases = [
        ("user overrides the default",     at(cfg, ["local_consensus", "mode"]), "apply"),
        ("default fills what is missing",  at(cfg, ["local_consensus", "min_depth"]), 5),
        ("merge reaches a nested dict",    at(cfg, ["output", "step_dirs", "polish"]), "01_polish"),
        ("empty list replaces the list",   at(cfg, ["refinement", "control_region_flanks"]), []),
        ("explicit null replaces",         at(cfg, ["mitfi", "enabled"]), None),
        ("user-only key survives",         at(cfg, ["project", "genetic_code"]), 2),
    ]
    for label, got, want in cases:
        if got != want:
            fails.append(f"merge: {label}: {got!r} != {want!r}")
    print(f"OK   {len(cases)} merge cases")

    if fails:
        print("\nFAILURES:")
        for f in fails:
            print(f"  - {f}")
        print("\nTEST FAILED")
        return 1
    print("\nTEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
