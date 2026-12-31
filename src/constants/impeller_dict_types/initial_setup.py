from typing import TypedDict

from src.constants.literal_types import RotationDirect, CurveTypes
from ..data_types import Point


class _MeridionalCurves(TypedDict):
    """
    Parameters
    ----------
    pt_h1: x and y Coordinates of hub inlet location (m).
    pt_h2: x and y Coordinates of hub outlet location (m).
    pt_s1: x and y Coordinates of shroud inlet location (m).
    pt_s2: x and y Coordinates of shroud outlet location (m).
    """

    pt_h1: Point
    pt_h2: Point
    pt_s1: Point
    pt_s2: Point
    res: int


class _InletOutletParams(TypedDict):
    l: float
    res: int


class _BladeConstrains(TypedDict):
    """
    Parameters
    ----------
    n_blades:       Number of blades.
    theta_direct:   Direction of theta (1 or -1).
    tip_clrance:    Set tip clearance (m).
    theta_start:    Theta at LE (rad).
    """

    n_blades: int
    theta_direct: RotationDirect
    tip_clrance: float | None
    theta_start: float
    span_dens: int


class DesignConstrains(TypedDict):
    meridional_curves: _MeridionalCurves
    inlet: _InletOutletParams
    outlet: _InletOutletParams
    blade: _BladeConstrains


class _BladeProfile(TypedDict):
    """
    Parameters
    ----------
    res:      Blade profile resolution.
    i_pt_LE:  Number of points from LE to apply trim.
    i_pt_TE:  Number of points from TE to apply trim.
    """

    res: int
    i_pt_LE: int
    i_pt_TE: int


class _CurveConfig(TypedDict):
    distrib: CurveTypes

    # If 'distrib' == 'constant'
    val: float

    # If 'distrib' == 'bspline'
    ctrl_pts: list[list]


class BladeConfigAtSpanFrac(TypedDict):
    beta: _CurveConfig
    t_b: _CurveConfig
    blade_prof: _BladeProfile


BladeSpanFrac = dict[str, BladeConfigAtSpanFrac]


class SplitterConfigAtSpanFrac(TypedDict):
    t_b: _CurveConfig
    blade_prof: _BladeProfile


SplitterSpanFrac = dict[str, BladeConfigAtSpanFrac]


class _SplitterConfig(TypedDict):
    offset: float
    i_pt: int


class Splitter(TypedDict):
    settings: _SplitterConfig
    span_frac: SplitterSpanFrac


AllSplitters = dict[str, Splitter]
