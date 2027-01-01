"""Contains functions for reading the project directory."""

from pathlib import Path
from typing import Any
import json

from src.constants.literal_types import (
    DESIGN_CONSTRAIN_FILENAME,
    BLADE_SPAN_FRAC_FILENAME,
    SPLITTER_BLADES_DIR,
)
from src.constants.impeller_dict_types import (
    DesignConstrains,
    BladeSpanFrac,
    AllSplitters,
)


class ReadConfig:
    @staticmethod
    def get_setup_config(
        dir: Path | Any,
    ) -> tuple[DesignConstrains, BladeSpanFrac, AllSplitters | None, list[Path]]:
        """
        Read the files in the specified directory and return the dictionary
        stored in those files.
        """
        if not isinstance(dir, Path):
            dir = Path(dir)

        design_constrains_path = dir / DESIGN_CONSTRAIN_FILENAME
        blade_span_frac_path = dir / BLADE_SPAN_FRAC_FILENAME
        splitter_blades_path = dir / SPLITTER_BLADES_DIR

        # Extracted data
        design_constrains = get_json_content(design_constrains_path)
        blade_span_frac = get_json_content(blade_span_frac_path)
        splitters_span_frac = ReadConfig._get_splitter_blades_config(
            splitter_blades_path
        )
        return (
            design_constrains,
            blade_span_frac,
            splitters_span_frac,
            [design_constrains_path, blade_span_frac_path, splitter_blades_path],
        )

    @staticmethod
    def _get_splitter_blades_config(
        splitter_blades_dir: Path | Any,
    ) -> AllSplitters | None:
        """
        Check if 'splitter_blades/' directory exist. If so, return
        all files contents in the directory, one spliter per file,
        where the file names is the name of the splitter.
        """
        # Get splitter blades (one per file)
        splitters_span_frac: AllSplitters = {}
        for path in splitter_blades_dir.glob("*.json"):
            if path.is_file():
                splitters_span_frac[path.stem] = get_json_content(path)

        return splitters_span_frac


def get_json_content(path: Path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)
