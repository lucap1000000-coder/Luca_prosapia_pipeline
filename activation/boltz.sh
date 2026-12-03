# Activation script for Boltz on VUB HPC
module load Boltz-2/2.2.1-foss-2024a-CUDA-12.6.0
export BOLTZ_CACHE="/data/brussel/118/vsc11875/.boltz"

# VUB: every `boltz` call gets the cache path, kernels off and full PAE written.
_boltz_real=$(command -v boltz)
boltz() { "$_boltz_real" "$@" --cache "$BOLTZ_CACHE" --no_kernels --write_full_pae; }
