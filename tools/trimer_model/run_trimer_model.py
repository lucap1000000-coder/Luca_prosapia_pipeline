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


def build_trimer_model_manifest(ctx: ManifestCtx):
    rows = []
    for name, row in ctx.ready.iterrows():
        subunit_len = subunit_len_of(ctx, name)
        src = ctx.lookup(name, ctx.args.input_column)
        if pd.isna(src):
            continue
        rows.append((str(name), str(src), str(subunit_len)))
    return rows
