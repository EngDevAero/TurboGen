from typing import TypedDict

from ..data_types import Coords3D

class BREPBladeSurfs(TypedDict):
    SS: Coords3D
    PS: Coords3D


class BREPEndWalls(TypedDict):
    hub_camber: Coords3D
    tip_camber: Coords3D
    shroud_camber: Coords3D
    inlet_hub_mid_sect: Coords3D
    inlet_tip_mid_sect: Coords3D
    inlet_shroud_mid_sect: Coords3D
    outlet_hub_mid_sect: Coords3D
    outlet_tip_mid_sect: Coords3D
    outlet_shroud_mid_sect: Coords3D


class BREPSplines(TypedDict):
    blade_surfs: dict[str, BREPBladeSurfs]
    end_walls: BREPEndWalls
    stlines: dict


# class BREPSinglePassage(TypedDict):
#     d_theta: float


class BREPParams(TypedDict):
    splines: BREPSplines
