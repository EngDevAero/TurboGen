from typing import Literal, TypeAlias

# Config files
DESIGN_CONSTRAIN_FILENAME = "design_constraints.json"
BLADE_SPAN_FRAC_FILENAME = "blade_span_frac.json"
SPLITTER_BLADES_DIR = "splitter_blades"

CurveTypes = Literal["constant", "bspline"]

RotationDirect = Literal[1, -1]

EndWallCornerLabel: TypeAlias = Literal[
    "corner_inlet_1", "corner_outlet_1", "corner_inlet_2", "corner_outlet_2"
]

ImpBladeTypes = Literal["blade", "splitter"]
