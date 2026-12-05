from pathlib import Path
from prosapia.core import Tool
from .collect_trimer_model import collect_trimer_model
from .run_trimer_model import build_trimer_model_manifest

TOOL = Tool(
    name="trimer_model",
    action="update",
    description="Build a trimer model by applying the A->B symmetry transform twice to the dimer design.",
    default_script=str(Path(__file__).parent / "trimer_model.sh"),
    default_input_column="rfdiffusion4_path",
    build_manifest_fn=build_trimer_model_manifest,
    collect_fn=collect_trimer_model,
)
