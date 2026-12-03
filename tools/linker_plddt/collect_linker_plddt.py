import json
from typing import Iterable

import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx

KEYS = ("linker", "subunits")


def collect_linker_plddt(ctx: CollectCtx) -> CollectEach:
    files = {p.stem: p for p in ctx.out_dir.glob("*.json")}
    na = {k: pd.NA for k in KEYS}

    def one(d: DesignCtx) -> Iterable[Collected]:
        f = files.get(d.name)
        if f is None:
            yield Collected(status=f"missing: no .json for {d.name}", data=na)
            return
        m = json.loads(f.read_text())
        if m.get("linker") is None:
            yield Collected(status=f"failed: {m.get('error', 'no value')}", data=na)
            return
        yield Collected(data={k: m[k] for k in KEYS}, path=f)

    return one
