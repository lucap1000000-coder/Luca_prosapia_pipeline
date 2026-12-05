# Activation script for the `alphafold3` tool: point SAPIA_ACTIVATE_ALPHAFOLD3 here.
# Sourced by alphafold3.sh before it runs `singularity exec ... "$AF3_CONTAINER"`.
# VUB: apptainer/singularity is installed system-wide, so no module is needed.

export AF3_CONTAINER="/apps/brussel/containers/alphafold/alphafold-3.0.1.sif"
export AF3_PARAMETERS="/data/brussel/118/vsc11875/af3/models"            # holds af3.bin (bound to /root/models)
export AF3_DATABASE="/data/brussel/118/vsc11875/af3/public_databases"    # empty: only --search-msa needs real databases
