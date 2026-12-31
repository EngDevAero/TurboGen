from typing import Any, TypedDict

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
    """Stores splines."""
    blade_surfs: dict[str, BREPBladeSurfs]
    splitters_surfs: dict[str, dict[str, BREPBladeSurfs]]
    end_walls: BREPEndWalls
    stlines: dict


class BREPParams(TypedDict):
    splines: BREPSplines


class _InletOutletDmain(TypedDict):
    inlet_face: Any
    outlet_face: Any
    shroud_inlet_face: Any
    shroud_outlet_face: Any


class _BladeSurfs(TypedDict):
    SS: Any
    PS: Any
    LE_at_hub: Any
    TE_at_hub: Any
    LE_at_tip: Any
    TE_at_tip: Any


class _EndWalls(TypedDict):
    surf: Any
    vertices: Any


class BREPFaces(TypedDict):
    """Stores the created faces."""
    inlet_dmain: _InletOutletDmain
    outlet_dmain: _InletOutletDmain
    blade_surfs: _BladeSurfs
    splitters_surfs: dict[str, _BladeSurfs]
    end_walls: dict[str, _EndWalls]
    periodic_faces: dict[str, Any]


class BREPSolids(TypedDict):
    """Stores the created solids."""
    shroud_inlet_dmain: Any
    blade_pass_dmain: Any
    blade: Any
    splitters: Any
    shroud_blade_pass_dmain: Any
    shroud_outlet_dmain: Any
