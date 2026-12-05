#!/usr/bin/env python3
"""
Submit RFdiffusion4 linker-design jobs.

Two modes:

* Per-row (``-t <table>``): the source table holds one ring per row, already
  prepared by ``ring_trim``. Each row becomes one array task with its own spec,
  written here from the row's columns, so ranges and chain letters can never drift
  from the context file. The designs are children of the row (``parent_name``).

      sapia run rfdiffusion4 . -t table0 -i ring_trim_path --linker-range 12-22 \\
          --num-designs 100 --table-label l12_22

  ``-i`` names the ring_trim path column; the numbers (ranges, chain letters,
  subunit_len) are read from the same ring_trim run, so ``-i ring_trim_test_path``
  reads ``ring_trim_test_a_start`` and so on.

* Root (no ``-t``): one job from a hand-written spec, as before.

      sapia run rfdiffusion4 . --spec specs_rfd4/l20_65_hot1.yaml --num-designs 400
"""

import json
from argparse import ArgumentParser
from pathlib import Path

import yaml

from prosapia.core import CommonArgs, ManifestCtx

RING_KEYS = (
    "a_start", "a_end", "b_start", "b_end", "l_start", "l_end", "c_start", "c_end",
    "chain_l", "chain_c", "subunit_len", "subunit_sequence",
)
OPTIONAL_KEYS = ("tm_start", "tm_end")  # recorded when the ring_trim run had them


class RFdiffusion4Args(CommonArgs):
    spec: str | None
    num_designs: int
    batch_size: int
    subunit_len: int | None
    linker_range: str | None


def add_rfdiffusion4_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--spec",
        type=str,
        default=None,
        help="Path to the rfd4 YAML condition spec. Root runs only (no --table).",
    )
    parser.add_argument(
        "--linker-range",
        type=str,
        default=None,
        help="Linker length range in the contig, e.g. 12-22. Required with --table.",
    )
    parser.add_argument(
        "--num-designs",
        type=int,
        default=400,
        help="Designs to generate per spec (num_replicates), i.e. per row with --table. Default: 400.",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=8,
        help="Batch size for generation. Default: 8.",
    )
    parser.add_argument(
        "--subunit-len",
        type=int,
        default=None,
        help="Unused; kept so old command lines still parse. Root runs read subunit_len from "
        "protein_info.json at collect time; --table runs record it per row.",
    )


def parse_linker_range(text: str | None) -> tuple[int, int]:
    if not text:
        raise ValueError("--linker-range is required with --table (e.g. --linker-range 12-22).")
    try:
        lo, hi = (int(x) for x in text.split("-"))
    except ValueError:
        raise ValueError(f"--linker-range {text!r}: expected two integers like 12-22.") from None
    if not 1 <= lo <= hi:
        raise ValueError(f"--linker-range {text!r}: need 1 <= low <= high.")
    return lo, hi


def make_spec(name: str, context: str, r: dict, lo: int, hi: int) -> dict:
    """The rfd4 spec for one ring: fix both subunits and both flanks, design the linker.

    Same shape as the hand-written n6c4 specs: contig ``A9-151, 12-22, A153-295, /0,
    K9-151, /0, C9-151``, with backbone (C_CRD) and sequence (C_SEQ) fixed everywhere.
    """
    a0, a1, b0, b1 = r["a_start"], r["a_end"], r["b_start"], r["b_end"]
    chain_l, l0, l1 = r["chain_l"], r["l_start"], r["l_end"]
    chain_c, c0, c1 = r["chain_c"], r["c_start"], r["c_end"]
    contig = f"A{a0}-{a1}, {lo}-{hi}, A{b0}-{b1}, /0, {chain_l}{l0}-{l1}, /0, {chain_c}{c0}-{c1}"
    fixed = [f"sel('A/*/[{a0}-{a1}]')", f"sel('A/*/[{b0}-{b1}]')", f"sel('{chain_l}')", f"sel('{chain_c}')"]
    return {
        name: {
            "input": context,
            "contig": contig,
            "conditions": {
                "C_CRD": {True: [{"select": f"{s} and is_protein_backbone"} for s in fixed]},
                "C_SEQ": {True: [{"select": s} for s in fixed]},
            },
        }
    }


class _QuotedDumper(yaml.SafeDumper):
    """Double-quote every string, as the hand-written specs do (contigs and selections have
    commas, brackets and asterisks that are only plain-scalar-safe by accident)."""


_QuotedDumper.add_representer(str, lambda d, v: d.represent_scalar("tag:yaml.org,2002:str", v, style='"'))


def _int(v) -> int:
    return int(float(v))


def _missing(v) -> bool:
    return v is None or str(v) in ("", "nan", "<NA>", "None")


def build_rfdiffusion4_manifest(ctx: ManifestCtx[RFdiffusion4Args]) -> list[tuple[str, ...]]:
    a = ctx.args
    num_designs, batch_size = a.num_designs, a.batch_size

    if a.table is None:
        if not a.spec:
            raise ValueError("A root run needs --spec (or give --table to build specs from a ring_trim table).")
        spec = str(Path(a.spec).resolve())
        out_dir = str(ctx.submission_dir.resolve())
        # A root run has no parent table for collect to iterate. RFD4 names outputs
        # <spec key>_<i>, so the spec's top-level keys are the root designs.
        names = [str(k) for k in yaml.safe_load(Path(spec).read_text())]
        ctx.write_meta(root_designs=names)
        return [("rfd4", spec, out_dir, str(num_designs), str(batch_size))]

    lo, hi = parse_linker_range(a.linker_range)
    if not a.input_column.endswith("_path"):
        raise ValueError(
            f"-i {a.input_column!r}: per-row mode reads the ring_trim run named by the input column, "
            "so pass its path column, e.g. -i ring_trim_path or -i ring_trim_test_path."
        )
    prefix = a.input_column[: -len("path")]  # 'ring_trim_test_'
    ready = ctx.ready

    def get(name: str, col: str):
        if col in ready.columns:
            return ready.at[name, col]
        return ctx.lookup(name, col)

    rows: list[tuple[str, ...]] = []
    for name in ready.index:
        name = str(name)
        vals = {k: get(name, prefix + k) for k in RING_KEYS}
        missing = [prefix + k for k, v in vals.items() if _missing(v)]
        if missing:
            raise ValueError(f"{name}: missing {missing}. Did ring_trim run and get collected for this row?")
        r = {k: (str(v) if k.startswith("chain_") or k == "subunit_sequence" else _int(v)) for k, v in vals.items()}
        tm = {k: (None if _missing(get(name, prefix + k)) else _int(get(name, prefix + k))) for k in OPTIONAL_KEYS}
        context = str(Path(str(ready.at[name, a.input_column])).resolve())

        row_dir = (ctx.submission_dir / name).resolve()
        row_dir.mkdir(parents=True, exist_ok=True)
        spec_path = row_dir / "spec.yaml"
        spec_path.write_text(yaml.dump(make_spec(name, context, r, lo, hi), Dumper=_QuotedDumper, sort_keys=False))
        (row_dir / "row.json").write_text(
            json.dumps({"name": name, "context": context, "linker_range": [lo, hi], **r, **tm}, indent=2)
        )
        rows.append(("rfd4", str(spec_path), str(row_dir), str(num_designs), str(batch_size)))
    return rows
