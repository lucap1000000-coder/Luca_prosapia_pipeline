import json
from typing import Iterable

import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx

# Leaf-prefixed by the framework: tm_clash_min, tm_clash_linker_len
KEYS = {"min": "tm_clash_min", "linker_len": "linker_length"}


def collect_tm_clash(ctx: CollectCtx) -> CollectEach:
    files = {p.stem: p for p in ctx.out_dir.glob("*.json")}
    na = {k: pd.NA for k in KEYS}

    def one(d: DesignCtx) -> Iterable[Collected]:
        f = files.get(d.name)
        if f is None:
            yield Collected(status=f"missing: no .json for {d.name}", data=na)
            return
        try:
            m = json.loads(f.read_text())
            data = {k: m.get(src, pd.NA) for k, src in KEYS.items()}
        except Exception as e:
            yield Collected(status=f"error: {e}", data=na)
            return
        yield Collected(data=data, path=f)

    return one
