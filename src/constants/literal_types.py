from typing import Literal, TypeAlias

CurveTypes = Literal["constant", "bspline"]

RotationDirect = Literal[1, -1]

EndWallCornerLabel: TypeAlias = Literal[
    "corner_inlet_1", "corner_outlet_1", "corner_inlet_2", "corner_outlet_2"
]
