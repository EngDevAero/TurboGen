from typing import TypedDict

from ..data_types import Array1D, Array2D, Point


class CurveSettings(TypedDict):
    pt1: Point
    pt2: Point
    pt3: Point
    alpha1: float
    alpha3: float
    phi: float


class ImpBladeValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    m_prime_arr: Array1D
    beta_arr: Array1D
    camber: Array1D
    t_b_dtrib: Array1D
    base_SS: Array1D
    base_PS: Array1D
    LE_SS: Array1D
    LE_PS: Array1D
    TE_SS: Array1D
    TE_PS: Array1D


class ImpSplitterValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    m_prime_arr: Array1D
    beta_arr: Array1D
    camber: Array1D
    t_b_dtrib: Array1D
    base_SS: Array1D
    base_PS: Array1D
    LE_SS: Array1D
    LE_PS: Array1D
    TE_SS: Array1D
    TE_PS: Array1D


class _ImpDmainValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    mid_pt_arr: Array1D


class _ImpDmainStlinesAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    theta_mid_arr: Array1D


class ImpGenVals(TypedDict):
    span_dens: Array1D
    x_arr_ordered: Array2D
    r_arr_ordered: Array2D
    camber_ordered: Array2D
    SS_ordered: Array2D
    PS_ordered: Array2D


class BladeDesignValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    SS: Array1D
    PS: Array1D


class SplitterDesignValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    SS: Array1D
    PS: Array1D


# Blade values
ImpBladeVals = dict[str, ImpBladeValsAtSpan]
ImpSplitterVals = dict[str, dict[str, ImpSplitterValsAtSpan]]

# Domain values
ImpDmainVals = dict[str, _ImpDmainValsAtSpan]

# Streamlines
ImpDmainStlines = dict[str, _ImpDmainStlinesAtSpan]

# Design values
BladeDesignVals = dict[str, BladeDesignValsAtSpan]
SplitterDesignVals = dict[str, dict[str, SplitterDesignValsAtSpan]]


class ImpDesignVals(TypedDict):
    blade: BladeDesignVals
    splitters: SplitterDesignVals
