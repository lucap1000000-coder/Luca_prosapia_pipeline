#!/bin/bash
#SBATCH --job-name=linker_plddt
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

set -uo pipefail
source "${SAPIA_PRELUDE:?}"

set +u
source "${SAPIA_ACTIVATE_LINKER_PLDDT:?set SAPIA_ACTIVATE_LINKER_PLDDT in your .env to a tool activation script}"
set -u

name=$(echo "$SAPIA_LINE" | cut -f1)
src=$(echo "$SAPIA_LINE" | cut -f2)
subunit_len=$(echo "$SAPIA_LINE" | cut -f3)
linker_len=$(echo "$SAPIA_LINE" | cut -f4)
mkdir -p "$OUT_DIR"

python - "$src" "$OUT_DIR/$name.json" "$subunit_len" "$linker_len" <<'PYEOF'
import json, os, sys
import numpy as np

cif, out, n, L = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
d, b = os.path.split(cif)
f = os.path.join(d, "plddt_" + b.replace(".cif", ".npz"))
res = {"linker": None, "subunits": None}
try:
    p = np.load(f)
    p = p[p.files[0]].astype(float)
    k = (len(p) + L) / (n + L)
    if abs(k - round(k)) > 1e-9 or round(k) < 2:
        raise ValueError(f"cannot infer subunit count: length={len(p)} n={n} L={L}")
    k = int(round(k))
    mask = np.zeros(len(p), dtype=bool)
    for i in range(k - 1):
        s = i * (n + L) + n
        mask[s:s + L] = True
    res = {"linker": round(float(p[mask].mean()), 4),
           "subunits": round(float(p[~mask].mean()), 4),
           "n_linkers": k - 1}
except Exception as e:
    res["error"] = str(e)
json.dump(res, open(out, "w"))
PYEOF
