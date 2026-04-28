"""batch_getorganelle — batch wrapper for GetOrganelle."""
from pathlib import Path

__version__ = "1.0.0"
__all__ = ["workflow_path", "__version__"]


def workflow_path() -> Path:
    """Absolute path to the bundled Snakefile."""
    return Path(__file__).parent / "workflow" / "Snakefile"
