from pathlib import Path
from typing import Any, Literal, get_args
import re
import json

from src.constants.impeller_dict_types import DesignConstrains, BladeSpanFrac
from src.constants.literal_types import CurveTypes, RotationDirect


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

    design_constrains = _read_json(design_constrains_path)
    blade_span_frac = _read_json(blade_span_frac_path)

    return design_constrains, blade_span_frac
