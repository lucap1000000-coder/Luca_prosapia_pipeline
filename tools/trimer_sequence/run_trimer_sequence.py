#!/usr/bin/env python3
"""
Build trimer sequences from MPNN/rfd4 sequences.

Extracts the linker from the input sequence and builds:
  native_seq + linker + native_seq + linker + native_seq

subunit_len and the native (subunit) sequence are read per design through the
lineage (stamped on RFD4 children as rfdiffusion4_subunit_len / _subunit_sequence).
For older runs, --protein-info (default protein_info.json in run_dir) still supplies
them when the table does not.

Appends trimer_sequence column to the table.
"""

import json
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, ManifestCtx


class TrimerSequenceArgs(CommonArgs):
    protein_info: str
    sequence_column: str


def add_trimer_sequence_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--protein-info",
        type=str,
        default="protein_info.json",
        help="Fallback for older runs: protein_info.json with subunit_len and native_sequence "
        "(used only where the table has none). Default: protein_info.json in run_dir.",
    )
    parser.add_argument(
        "--sequence-column",
        type=str,
        default="proteinmpnn_sequence",
        help="Column with the full fused dimer sequence. Default: proteinmpnn_sequence.",
    )


SUBUNIT_LEN_COLS = ("rfdiffusion4_subunit_len", "subunit_len")
NATIVE_SEQ_COLS = ("rfdiffusion4_subunit_sequence", "native_sequence")


def _lookup_first(ctx: ManifestCtx, name: str, cols: tuple[str, ...]):
    for col in cols:
        v = ctx.lookup(name, col)
        if not pd.isna(v):
            return v
    return None


def build_trimer_sequence_manifest(ctx: ManifestCtx[TrimerSequenceArgs]) -> list[tuple[str, ...]]:
    info_path = Path(ctx.args.protein_info)
    if not info_path.is_absolute():
        info_path = ctx.args.run_dir / info_path
    info = json.loads(info_path.read_text()) if info_path.is_file() else {}
    seq_col = ctx.args.sequence_column

    out_dir = ctx.submission_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    for name in ctx.ready.index:
        name = cast(str, name)
        n = _lookup_first(ctx, name, SUBUNIT_LEN_COLS)
        subunit_len = int(float(n)) if n is not None else info.get("subunit_len")
        native_seq = _lookup_first(ctx, name, NATIVE_SEQ_COLS) or info.get("native_sequence")
        if not subunit_len or not native_seq:
            raise ValueError(
                f"{name}: no subunit_len / native sequence in the table's lineage "
                f"(looked for {list(SUBUNIT_LEN_COLS)} and {list(NATIVE_SEQ_COLS)}) or in {info_path}."
            )
        native_seq = str(native_seq)
        full_seq = str(ctx.ready.at[name, seq_col])
        linker = full_seq[subunit_len:len(full_seq) - subunit_len]
        if not linker:
            continue
        trimer_seq = native_seq + linker + native_seq + linker + native_seq
        # Write just the sequence to a text file
        seq_path = out_dir / f"{name}.txt"
        seq_path.write_text(trimer_seq)
        manifest_rows.append((name, str(seq_path)))

    return manifest_rows
