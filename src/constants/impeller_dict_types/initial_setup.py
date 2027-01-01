from typing import Any, TypedDict

from src.constants.literal_types import RotationDirect, CurveTypes
from ..data_types import Point

# --- Global ------------------------------------------------------------------


class CurveConfig(TypedDict):
    """
    Attributes
    ----------
    distrib:    Distribution type of the curve.
    val:        Constant value, required if distrib == 'constant'.
    ctrl_pts:   B-spline control points, required if 'distrib' == 'bspline'.
    """

    distrib: CurveTypes | Any | None
    val: float | Any | None
    ctrl_pts: list[list] | Any | None


class BladeProfile(TypedDict):
    """
    Set LE/TE segment boundaries of a blade profile.

    Attributes
    ----------
    i_pt_LE:  Number of points from LE to apply trim.
    i_pt_TE:  Number of points from TE to apply trim.
    """

    i_pt_LE: int | Any | None
    i_pt_TE: int | Any | None


# --- design_constrains.json --------------------------------------------------


class MeridionalCurves(TypedDict):
    """
    Attributes
    ----------
    pt_h1:  x and y Coordinates of hub inlet location (m).
    pt_h2:  x and y Coordinates of hub outlet location (m).
    pt_s1:  x and y Coordinates of shroud inlet location (m).
    pt_s2:  x and y Coordinates of shroud outlet location (m).
    res:    Resolution of the curve.
    """

    pt_h1: Point | Any | None
    pt_h2: Point | Any | None
    pt_s1: Point | Any | None
    pt_s2: Point | Any | None
    res: int | Any | None


class InletOutletParams(TypedDict):
    """
    Inlet/Outlet domain parameters.

    Attributes
    ----------
    l:      Length of the domain.
    res:    Resolution of the domain.
    """

    l: float | Any | None
    res: int | Any | None


class BladeConstrains(TypedDict):
    """
    Attributes
    ----------
    n_blades:       Number of blades.
    theta_direct:   Direction of theta (1 or -1).
    tip_clrance:    Set tip clearance (m).
    theta_start:    Theta at LE (rad).
    """

    n_blades: int | Any | None
    theta_direct: RotationDirect | Any | None
    tip_clrance: float | Any | None
    theta_start: float | Any | None
    span_dens: int | Any | None


class DesignConstrains(TypedDict):
    """All contents in 'design_constrains.json'."""

    meridional_curves: MeridionalCurves | Any | None
    inlet: InletOutletParams | Any | None
    outlet: InletOutletParams | Any | None
    blade: BladeConstrains | Any | None


# --- blade_span_frac.json ----------------------------------------------------


class BladeConfigAtSpanFrac(TypedDict):
    """All contents at a single span fraction of the blade."""

    beta: CurveConfig
    t_b: CurveConfig
    blade_prof: BladeProfile


# Across all span fraction of the blade
BladeSpanFrac = dict[str, BladeConfigAtSpanFrac]


# --- splitter_blades/ --------------------------------------------------------


class SplitterConfigAtSpanFrac(TypedDict):
    """All contents at a single span fraction of the splitter."""

    blade_prof: BladeProfile | Any | None


# Across all span fraction of the splitter
SplitterSpanFrac = dict[str, BladeConfigAtSpanFrac] | Any | None


class SplitterSettings(TypedDict):
    """
    Attributes
    ----------
    offset: Offset fraction of the splitter from the blade.
    i_pt:   The index of the blade's streamline that the splitter
            will starts from.
    """

    offset: float | Any | None
    i_pt: int | Any | None


class Splitter(TypedDict):
    """All configurations for a single splitter"""

    settings: SplitterSettings | Any | None
    span_frac: SplitterSpanFrac | Any | None


# More than one splitters could be added.
AllSplitters = dict[str, Splitter] | Any | None
