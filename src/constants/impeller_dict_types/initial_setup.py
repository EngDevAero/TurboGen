from dataclasses import dataclass

from src.constants.literal_types import RotationDirect


@dataclass
class PlotSettings:
    grid_dens: int = 30


@dataclass
class MeridionalCurves:
    """
    Parameters
    ----------
    pt_h1: x and y Coordinates of hub inlet location (m).
    pt_h2: x and y Coordinates of hub outlet location (m).
    pt_s1: x and y Coordinates of shroud inlet location (m).
    pt_s2: x and y Coordinates of shroud outlet location (m).
    """

    pt_h1: list[float]
    pt_h2: list[float]
    pt_s1: list[float]
    pt_s2: list[float]
    res: int


@dataclass
class InletOutletParams:
    l: float
    res: int


@dataclass
class BladeConstrains:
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
    tip_clrance: float
    theta_start: float = 0


@dataclass
class DesignConstrains:
    meridional_curves: MeridionalCurves
    inlet: InletOutletParams
    outlet: InletOutletParams
    blade: BladeConstrains


@dataclass
class BladeProfile:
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


@dataclass
class BladeConfigAtSpanFrac:
    beta: dict[str, str | int | list]
    t_b: dict[str, str | int | list]
    blade_prof: BladeProfile


BladeSpanFrac = dict[str, BladeConfigAtSpanFrac]
