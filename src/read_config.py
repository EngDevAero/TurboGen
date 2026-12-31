from pathlib import Path
from typing import Any
import json

from src.constants.impeller_dict_types import (
    DesignConstrains,
    BladeSpanFrac,
    AllSplitters,
)


def read_setup_dir(
    dir: Path | Any,
) -> tuple[DesignConstrains, BladeSpanFrac, AllSplitters | None]:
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
    splitters_span_frac = _read_splitter_blade_dir(dir)

    return design_constrains, blade_span_frac, splitters_span_frac


def _read_splitter_blade_dir(dir: Path | Any) -> AllSplitters | None:
    """
    Check if '/splitter_blades' directory exist. If so, return
    all files contents in the directory, one spliter per file,
    where the file names is the name of the splitter.
    """
    # Check if '/splitter_blades' exist
    splitter_blades_dir = dir / "splitter_blades"
    if not splitter_blades_dir.is_dir():
        return None

    # Get splitter blades (one per file)
    splitters_span_frac: AllSplitters = {}
    for path in splitter_blades_dir.glob("*.json"):
        if path.is_file():
            with open(path, encoding="utf-8") as f:
                splitters_span_frac[path.stem] = json.load(f)

    return splitters_span_frac
