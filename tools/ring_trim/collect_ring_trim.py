#!/usr/bin/env python3
"""
Collect ring_trim results into the table.

Reads <submission>/<name>/<name>.json written by ring_trim.sh and merges every
number as ``ring_trim_<key>`` (the framework adds the prefix), with the context CIF
as ``ring_trim_path``.

Usage:
    sapia collect ring_trim . -t table0
"""

import json
from typing import Any, Iterable

import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx

KEYS = (
    "n_trim", "c_trim", "n_chains", "first", "last", "full_len", "start", "end", "subunit_len",
    "a_start", "a_end", "b_start", "b_end", "l_start", "l_end", "c_start", "c_end",
    "linker_n_anchor", "linker_c_anchor", "tm_start", "tm_end",
    "gap_min", "gap_max", "gap_mean", "margin_min", "ring_ok",
    "chain_a", "chain_b", "chain_l", "chain_c", "ring_order", "subunit_sequence",
    "context_cif", "dimer_fused_cif", "trimer_fused_cif",
)


def collect_ring_trim(ctx: CollectCtx) -> CollectEach:
    def one(d: DesignCtx) -> Iterable[Collected]:
        path = ctx.out_dir / d.name / f"{d.name}.json"
        if not path.is_file():
            return
        try:
            info = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            yield Collected(status=f"error: {exc.__class__.__name__}: {exc}", path="")
            return
        # Keep every key the task got as far as writing, even on error (gap stats help).
        data: dict[str, Any] = {k: (pd.NA if info.get(k) is None else info[k]) for k in KEYS if k in info}
        status = str(info.get("status", "error: no status"))
        yield Collected(status=status, path=str(info.get("context_cif", "")) if status == "OK" else "", data=data)

    return one
