#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --job-name=ring_trim

# Trim one ring, find its neighbours by geometry, write the RFD4 context inputs.
# Manifest line (tab-separated): name, src, n_term, c_term, core script, tm_start, tm_end, anchor
# ("-" = not given). Output: $OUT_DIR/<name>/<name>.json plus three CIFs.

set -uo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required): needs python with gemmi and numpy.
sapia_activate SAPIA_ACTIVATE_RING_TRIM

field() { echo "$SAPIA_LINE" | cut -f"$1"; }
NAME=$(field 1); SRC=$(field 2); N_TERM=$(field 3); C_TERM=$(field 4)
CORE=$(field 5); TM_START=$(field 6); TM_END=$(field 7); ANCHOR=$(field 8)

args=(--src "$SRC" --name "$NAME" --out-dir "$OUT_DIR/$NAME" --n-term "$N_TERM" --c-term "$C_TERM")
[[ "$TM_START" != "-" ]] && args+=(--tm-start "$TM_START")
[[ "$TM_END" != "-" ]] && args+=(--tm-end "$TM_END")
[[ "$ANCHOR" != "-" ]] && args+=(--anchor "$ANCHOR")

echo "[$(date +%T)] task $SAPIA_TASK_ID: ring_trim $NAME ($SRC, n=$N_TERM c=$C_TERM)"
python "$CORE" "${args[@]}"
