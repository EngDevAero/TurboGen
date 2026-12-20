from pathlib import Path
from typing import Any
import json

from src.constants.impeller_dict_types import DesignConstrains, BladeSpanFrac


def read_setup_dir(dir: Path | Any) -> tuple[DesignConstrains, BladeSpanFrac]:
    """
    Read the files in the specified directory and return the dictionary
    stored in those files.
    """
    if not isinstance(dir, Path):
        dir = Path(dir)

    design_constrains_path = dir / "design_constrains.json"
    blade_span_frac_path = dir / "blade_span_frac.json"

    def _read_json(path: Path):
        with open(path) as f:
            return json.load(f)

    return (
        _read_json(design_constrains_path),
        _read_json(blade_span_frac_path),
    )
