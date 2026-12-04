from pathlib import Path

from prosapia.core import Tool

from .collect_ring_trim import collect_ring_trim
from .run_ring_trim import add_run_ring_trim_args, build_ring_trim_manifest

TOOL = Tool(
    name="ring_trim",
    action="update",
    description="Trim a ring, find each subunit's neighbours by geometry, and write the RFD4 context inputs.",
    default_script=str(Path(__file__).parent / "ring_trim.sh"),
    default_input_column="alphafold3_path",
    build_manifest_fn=build_ring_trim_manifest,
    add_run_args_fn=add_run_ring_trim_args,
    collect_fn=collect_ring_trim,
)
