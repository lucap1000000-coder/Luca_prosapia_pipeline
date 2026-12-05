#!/usr/bin/env python3
"""Collect RFdiffusion4 outputs into a child table.

Per-row runs (``-t``) leave ``<submission>/<name>/{spec.yaml,row.json,inference_samples/}``
for every source row; every design there is a child of that row, and ``linker_len``
comes from the row's recorded ``subunit_len``. Root runs keep the old layout
(``<submission>/inference_samples`` and ``protein_info.json``).
"""

import json
from pathlib import Path
from typing import Iterable

import gemmi
import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx

KEYS = ("path", "sequence", "linker_len", "subunit_len", "subunit_sequence", "tm_start", "tm_end")


def _cif_map(samples_dir: Path) -> dict[str, Path]:
    out: dict[str, Path] = {}
    if samples_dir.exists():
        for design_dir in samples_dir.iterdir():
            if design_dir.is_dir():
                cifs = list(design_dir.glob("*_generated.cif"))
                if cifs:
                    out[design_dir.name] = cifs[0]
    return out


def collect_rfdiffusion4(ctx: CollectCtx) -> CollectEach:
    out_dir = ctx.out_dir

    # Root-run fallbacks: one samples dir for the whole submission, subunit_len from the project.
    root_cifs = _cif_map(out_dir / "inference_samples")
    root_subunit_len = None
    info_path = ctx.args.run_dir / "protein_info.json"
    if info_path.exists():
        root_subunit_len = json.loads(info_path.read_text()).get("subunit_len")

    def one(d: DesignCtx) -> Iterable[Collected]:
        row_dir = out_dir / d.name
        row_json = row_dir / "row.json"
        if row_json.is_file():
            # Per-row layout: everything under row_dir belongs to this design, no name matching.
            children = _cif_map(row_dir / "inference_samples")
            row_info = json.loads(row_json.read_text())
            subunit_len = row_info.get("subunit_len")
        else:
            children = {k: v for k, v in root_cifs.items() if k.startswith(d.name + "_") or k == d.name}
            subunit_len = root_subunit_len
            row_info = {}

        for design_name, cif_path in sorted(children.items()):
            try:
                st = gemmi.read_structure(str(cif_path))
                residues = [r for r in st[0]["A"] if r.find_atom("CA", "*")]
                seq = gemmi.one_letter_code([r.name for r in residues])
                linker_len = len(residues) - 2 * int(subunit_len) if subunit_len else pd.NA
                yield Collected(
                    name=design_name,
                    parent=d.name,
                    data={
                        "path": str(cif_path),
                        "sequence": seq,
                        "linker_len": linker_len,
                        # Stamped on the child so later tools read them through `lookup`,
                        # the same way they read `rfdiffusion4_linker_len`.
                        "subunit_len": int(subunit_len) if subunit_len else pd.NA,
                        "subunit_sequence": row_info.get("subunit_sequence") or pd.NA,
                        "tm_start": row_info.get("tm_start") if row_info.get("tm_start") is not None else pd.NA,
                        "tm_end": row_info.get("tm_end") if row_info.get("tm_end") is not None else pd.NA,
                    },
                )
            except Exception as e:
                yield Collected(
                    name=design_name,
                    parent=d.name,
                    status=f"error: {e}",
                    data={k: pd.NA for k in KEYS},
                )

    return one
