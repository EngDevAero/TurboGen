from typing import TypedDict

from ..data_types import Array1D, Array2D, Point, Coords3D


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
    periodic_low: Array1D
    periodic_high: Array1D
    t_b_dtrib: Array1D
    base_SS: Array1D
    base_PS: Array1D
    LE_SS: Array1D
    LE_PS: Array1D
    TE_SS: Array1D
    TE_PS: Array1D
    curve_settings: CurveSettings | None


class ImpDmainValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    mid_pt_arr: Array1D
    periodic_low: Array1D
    periodic_high: Array1D


class ImpDmainStlinesAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    theta_mid_arr: Array1D


class ImpGenVals(TypedDict):
    span_dens: Array1D
    x_arr_ordered: Array2D
    r_arr_ordered: Array2D
    camber_ordered: Array2D
    periodic_low_ordered: Array2D
    periodic_high_ordered: Array2D
    SS_ordered: Array2D
    PS_ordered: Array2D


class ImpCoords3D(TypedDict):
    # --- Inlet surfaces ---
    inlet_in_surf: Coords3D
    inlet_out_surf: Coords3D
    # --- Outlet surfaces ---
    outlet_in_surf: Coords3D
    outlet_out_surf: Coords3D
    # --- Shroud inlet surfaces ---
    shroud_inlet_in_surf: Coords3D
    shroud_inlet_out_surf: Coords3D
    # --- Shroud outlet surfaces ---
    shroud_outlet_in_surf: Coords3D
    shroud_outlet_out_surf: Coords3D
    # --- Blade surfaces ---
    SS: Coords3D
    PS: Coords3D
    # --- Hub walls ---
    hub_wall: Coords3D
    inlet_hub_wall: Coords3D
    outlet_hub_wall: Coords3D
    # --- Shroud walls ---
    shroud_wall: Coords3D
    inlet_shroud_wall: Coords3D
    outlet_shroud_wall: Coords3D
    # --- Tip surfaces ---
    tip_surf: Coords3D
    inlet_tip_surf: Coords3D
    outlet_tip_surf: Coords3D
    # --- Periodic lows ---
    periodic_low: Coords3D
    inlet_periodic_low: Coords3D
    outlet_periodic_low: Coords3D
    # --- Periodic highs ---
    periodic_high: Coords3D
    inlet_periodic_high: Coords3D
    outlet_periodic_high: Coords3D
    # --- Shroud periodic lows ---
    shroud_periodic_low: Coords3D
    inlet_shroud_periodic_low: Coords3D
    outlet_shroud_periodic_low: Coords3D
    # --- Shroud periodic highss ---
    shroud_periodic_high: Coords3D
    inlet_shroud_periodic_high: Coords3D
    outlet_shroud_periodic_high: Coords3D


class ImpDesignValsAtSpan(TypedDict):
    x_arr: Array1D
    r_arr: Array1D
    m_prime_arr: Array1D
    beta_arr: Array1D
    camber: Array1D
    periodic_low: Array1D
    periodic_high: Array1D
    t_b_dtrib: Array1D
    SS: Array1D
    PS: Array1D


# Blade values
ImpBladeVals = dict[str, ImpBladeValsAtSpan]

# Domain values
ImpDmainVals = dict[str, ImpDmainValsAtSpan]

# Streamlines
ImpDmainStlines = dict[str, ImpDmainStlinesAtSpan]

# Full impeller in 3D
FullImp3D = dict[str, ImpCoords3D]

# Design values
ImpDesignVals = dict[str, ImpDesignValsAtSpan]
