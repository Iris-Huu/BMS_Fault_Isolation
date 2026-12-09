"""Output directory handling for the editable working experiment version."""
from pathlib import Path


def working_output(path):
    """Resolve an existing run directory for summary or online comparison."""
    output = Path(path).resolve()
    if not output.is_dir():
        raise ValueError(f'Working output directory does not exist: {output}')
    return output


def prepare_output(path):
    """Create or reuse a run directory; existing results may be regenerated."""
    output = Path(path).resolve()
    output.mkdir(parents=True, exist_ok=True)
    return output
