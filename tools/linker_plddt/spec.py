from pathlib import Path

from prosapia.core import Tool

from .collect_linker_plddt import collect_linker_plddt
from .run_linker_plddt_sbatch import build_linker_plddt_manifest

TOOL = Tool(
    name="linker_plddt",
    action="update",
    description="Mean Boltz pLDDT over the linker residues and over the subunit residues of a fused chain (dimer or trimer).",
    default_script=str(Path(__file__).parent / "linker_plddt.sh"),
    default_input_column="boltz_path",
    build_manifest_fn=build_linker_plddt_manifest,
    collect_fn=collect_linker_plddt,
)
