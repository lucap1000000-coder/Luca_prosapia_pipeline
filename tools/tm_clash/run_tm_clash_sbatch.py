#!/usr/bin/env python3
"""
Submit a SLURM array to compute minimum CA distance between the linker
and the TM helix of subunit B.

Manifest columns (tab-separated):
    name  src  subunit_len  tm_start  tm_end
"""

from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, ManifestCtx


class TmClashArgs(CommonArgs):
    tm_start: int | None
    tm_end: int | None


def add_tm_clash_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--tm-start",
        type=int,
        default=None,
        help="First TM helix residue in original numbering. Read from table if not set.",
    )
    parser.add_argument(
        "--tm-end",
        type=int,
        default=None,
        help="Last TM helix residue in original numbering. Read from table if not set.",
    )


# Stamped on every RFD4 child by the collector; older runs carry plain columns instead.
SUBUNIT_LEN_COLS = ("rfdiffusion4_subunit_len", "subunit_len")
TM_START_COLS = ("rfdiffusion4_tm_start", "tm_start")
TM_END_COLS = ("rfdiffusion4_tm_end", "tm_end")


def _first(ctx: ManifestCtx, name: str, cols: tuple[str, ...], what: str) -> int:
    """First non-empty value of ``cols`` for this design, read through the lineage."""
    for col in cols:
        v = ctx.lookup(name, col)
        if not pd.isna(v):
            return int(float(v))
    raise ValueError(f"{name}: no {what} found (looked for {list(cols)}; pass --{what.replace('_', '-')} to set it).")


def build_tm_clash_manifest(ctx: ManifestCtx[TmClashArgs]) -> list[tuple[str, ...]]:
    manifest_rows: list[tuple[str, ...]] = []
    for name in ctx.ready.index:
        name = cast(str, name)
        src = str(ctx.ready.at[name, ctx.args.input_column])
        subunit_len = _first(ctx, name, SUBUNIT_LEN_COLS, "subunit_len")
        # The flag wins; otherwise the table. (The old one-liner fell back to 63/100 whenever the
        # table had no tm column, even with --tm-start given.)
        tm_start = getattr(ctx.args, "tm_start", None) or _first(ctx, name, TM_START_COLS, "tm_start")
        tm_end = getattr(ctx.args, "tm_end", None) or _first(ctx, name, TM_END_COLS, "tm_end")
        manifest_rows.append((name, src, str(subunit_len), str(tm_start), str(tm_end)))
    return manifest_rows
