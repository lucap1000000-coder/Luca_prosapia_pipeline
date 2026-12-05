from prosapia.core import ManifestCtx

import pandas as pd

# Stamped on every RFD4 child by the collector; older runs carry a plain column instead.
SUBUNIT_LEN_COLS = ("rfdiffusion4_subunit_len", "subunit_len")


def subunit_len_of(ctx: ManifestCtx, name: str) -> int:
    """This design's subunit length, read through the lineage (nearest table wins)."""
    for col in SUBUNIT_LEN_COLS:
        v = ctx.lookup(name, col)
        if not pd.isna(v):
            return int(float(v))
    raise ValueError(f"{name}: no subunit_len found (looked for {list(SUBUNIT_LEN_COLS)} in this table and its ancestors).")


def build_linker_plddt_manifest(ctx: ManifestCtx):
    rows = []
    for name, row in ctx.ready.iterrows():
        n = subunit_len_of(ctx, name)
        L = int(ctx.lookup(name, "rfdiffusion4_linker_len"))
        rows.append((name, str(row[ctx.args.input_column]), str(n), str(L)))
    return rows
