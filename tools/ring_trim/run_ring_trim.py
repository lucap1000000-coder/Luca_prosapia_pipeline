#!/usr/bin/env python3
"""
Trim a ring of identical subunits and build the RFD4 context inputs, one task per design.

Each design's ring structure (default column: alphafold3_path) is cut by --n-term /
--c-term residues per chain end (numbering kept), its ring neighbours are found by
geometry, and the context / fused-dimer / fused-trimer CIFs are written.

Trim amounts come from --n-term / --c-term (the same for every design) and, if
given, a YAML file with a default and per-design overrides. A key matches a table's
``name`` or its ``orig_name`` column; a key that matches no design is an error
(a typo would otherwise silently leave that design on the default):

    # trim.yaml
    default: {n_term: 8, c_term: 7}
    Slyse_196_nres59_4_f2_f6_f7: {c_term: 5}

Usage:
    sapia run ring_trim . -t table0 --trim trim.yaml --tm-start 9 --tm-end 47
    sapia collect ring_trim . -t table0
"""

from argparse import ArgumentParser
from pathlib import Path

import yaml

from prosapia.core import CommonArgs, ManifestCtx

FIELDS = ("n_term", "c_term")
NONE = "-"  # manifest placeholder for "not given" (an empty field would be trimmed by the shell)


class RingTrimArgs(CommonArgs):
    trim: str | None
    n_term: int
    c_term: int
    tm_start: int | None
    tm_end: int | None
    anchor: str | None


def add_run_ring_trim_args(parser: ArgumentParser) -> None:
    parser.add_argument("--trim", type=str, default=None,
                        help="YAML with a 'default' and per-design {n_term, c_term} overrides.")
    parser.add_argument("--n-term", type=int, default=0,
                        help="Residues to cut from each chain's N-terminus. Default 0 (overridden by the YAML).")
    parser.add_argument("--c-term", type=int, default=0,
                        help="Residues to cut from each chain's C-terminus. Default 0 (overridden by the YAML).")
    parser.add_argument("--tm-start", type=int, default=None,
                        help="First residue of the TM helix (original numbering); only recorded in the table.")
    parser.add_argument("--tm-end", type=int, default=None,
                        help="Last residue of the TM helix (original numbering); only recorded in the table.")
    parser.add_argument("--anchor", type=str, default=None,
                        help="Chain to use as subunit A. Default: the first chain in the file.")


def _check_entry(entry, where: str) -> dict:
    if not isinstance(entry, dict):
        raise ValueError(f"--trim {where}: expected a mapping like {{n_term: 8, c_term: 7}}, got {entry!r}")
    bad = set(entry) - set(FIELDS)
    if bad:
        raise ValueError(f"--trim {where}: unknown field(s) {sorted(bad)}; allowed: {list(FIELDS)}")
    out = {}
    for k, v in entry.items():
        if isinstance(v, bool) or not isinstance(v, int) or v < 0:
            raise ValueError(f"--trim {where}: {k} must be a non-negative integer, got {v!r}")
        out[k] = v
    return out


def resolve_trims(ctx: ManifestCtx[RingTrimArgs]) -> dict[str, tuple[int, int]]:
    """Per-design (n_term, c_term): flags < YAML default < per-design YAML entry."""
    a = ctx.args
    base = {"n_term": a.n_term, "c_term": a.c_term}
    spec: dict = {}
    if a.trim:
        loaded = yaml.safe_load(Path(a.trim).read_text()) or {}
        if not isinstance(loaded, dict):
            raise ValueError(f"--trim {a.trim}: expected a mapping at the top level")
        spec = dict(loaded)
    default = dict(base)
    if "default" in spec:
        default.update(_check_entry(spec.pop("default"), "default"))
    overrides = {str(k): _check_entry(v, str(k)) for k, v in spec.items()}

    # Match YAML keys against the whole table (target_df is unfiltered), by name or orig_name.
    table = ctx.target_df
    alias: dict[str, str] = {}
    for name in table.index:
        alias[str(name)] = str(name)
        if "orig_name" in table.columns and str(table.at[name, "orig_name"]) not in ("", "nan"):
            alias.setdefault(str(table.at[name, "orig_name"]), str(name))
    unmatched = sorted(k for k in overrides if k not in alias)
    if unmatched:
        raise ValueError(f"--trim: no design named {unmatched} (matched against name and orig_name)")
    per_design = {alias[k]: v for k, v in overrides.items()}

    trims = {}
    for n in table.index:
        merged = {**default, **per_design.get(str(n), {})}
        trims[str(n)] = (merged["n_term"], merged["c_term"])
    return trims


def build_ring_trim_manifest(ctx: ManifestCtx[RingTrimArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0
    core = str((Path(__file__).parent / "ring_trim_core.py").resolve())
    trims = resolve_trims(ctx)
    a = ctx.args

    def opt(v):
        return NONE if v is None else str(v)

    rows: list[tuple[str, ...]] = []
    ready = ctx.ready
    for name in ready.index:
        name = str(name)
        n, c = trims[name]
        src = str(ready.at[name, a.input_column])
        rows.append((name, src, str(n), str(c), core, opt(a.tm_start), opt(a.tm_end), opt(a.anchor)))
    return rows
