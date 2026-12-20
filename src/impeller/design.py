"""
Contain all codes during the design process of the impeller, including
meridional design constains, streamline contours, and blade surface
contours.
"""

from typing import Literal
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt

from src.helpers import (
    Curves,
    MeridionalPlots,
    BladePlots2D,
    Blade,
    UnitConverter,
    is_arrays_resolution_match,
    Hooks,
)

from src.constants.data_types import Array1D, Point, Coords2D
from src.constants.impeller_dict_types import (
    CurveSettings,
    ImpBladeVals,
    ImpDmainVals,
    ImpDmainStlines,
    DesignConstrains,
    BladeConfigAtSpanFrac,
    BladeSpanFrac,
)
from src.constants.plot_types import Plot2DList


class ImpellerDesign:
    """
    Parameters
    ----------
    init_pts:         All initial setup points for hub/shroud.
    init_blade_vals:  All initial setup values for impeller blade.
    init_blade_prof:  All initial setup for impeller blade profile.
    l_inlet:          Inlet domain length streamwise (m).
    l_outlet:         Outlet domain length streamwise (m).
    inlet_dmain_res:  Resolution of the contour in the inlet domain streamwise.
    outlet_dmain_res: Resolution of the contour in the outlet domain streamwise.

    Attributes
    ----------
    # --- Meridional profile ---
    self.pt_h1: x and r values of hub inlet location (m).
    self.pt_h2: x and r values of hub outlet location (m).
    self.pt_s1: x and r values of shroud inlet location (m).
    self.pt_s2: x and r values of shroud outlet location (m).
    # --- Blade ---
    self.t_b:            Constant blade thickness (m).
    self.n_blades:       Number of blades.
    self.theta_direct:   Theta direction (1 or -1).
    self.span_frac_list: Specify span fraction values that would be calculated.
    self.tip_clrance:    Tip clearance (m).
    self.theta_start:    Theta at LE (rad).
    self.i_pt_LE:        Number of points from LE to apply trim.
    self.i_pt_TE:        Number of points from TE to apply trim.
    self.d_periodic:  Theta value from the camber to periodic boundary (rad).
    # --- Resolutions ---
    self.res:              Resolution (number of points) for all impeller contours.
    self.inlet_dmain_res:  Resolution of the contour in the inlet domain streamwise.
    self.outlet_dmain_res: Resolution of the contour in the outlet domain streamwise.
    # --- Impeller Inlet/Outlet length ---
    self.l_inlet:  Inlet domain length streamwise (m).
    self.l_outlet: Outlet domain length streamwise (m).
    # --- Impeller data ---
    self.blade_vals:            Impeller blade design values.
    self.blade_pass_dmain_vals: Boundary surface values.
    self.inlet_dmain_vals:      Outlet domain values.
    self.outlet_dmain_vals:     Outlet domain values.
    self.inlet_dmain_stlines:   Inlet domain streamlines values.
    self.outlet_dmain_stlines:  Outlet domain streamlines values.
    """

    def __init__(
        self,
        design_constrains: DesignConstrains,
        blade_span_frac: BladeSpanFrac,
    ):
        # Meridional profile
        self.pt_h1 = design_constrains["meridional_curves"]["pt_h1"]
        self.pt_h2 = design_constrains["meridional_curves"]["pt_h2"]
        self.pt_s1 = design_constrains["meridional_curves"]["pt_s1"]
        self.pt_s2 = design_constrains["meridional_curves"]["pt_s2"]
        self.res = design_constrains["meridional_curves"]["res"]

        # Blade
        self.n_blades = design_constrains["blade"]["n_blades"]
        self.theta_direct = design_constrains["blade"]["theta_direct"]
        self.tip_clrance = design_constrains["blade"]["tip_clrance"]
        self.theta_start = design_constrains["blade"]["theta_start"]
        self.d_periodic = np.pi / self.n_blades

        self.blade_span_frac = blade_span_frac

        # Inlet/Outlet domain
        self.inlet_dmain_res = design_constrains["inlet"]["res"]
        self.l_inlet = design_constrains["inlet"]["l"]
        self.outlet_dmain_res = design_constrains["outlet"]["res"]
        self.l_outlet = design_constrains["outlet"]["l"]

        # Blade values
        self.blade_vals: ImpBladeVals = {}

        # Domain values
        self.blade_pass_dmain_vals: ImpDmainVals = {}
        self.inlet_dmain_vals: ImpDmainVals = {}
        self.outlet_dmain_vals: ImpDmainVals = {}

        # Streamlines
        self.inlet_dmain_stlines: ImpDmainStlines = {}
        self.outlet_dmain_stlines: ImpDmainStlines = {}

    def blade_values_spanwise(self, hooks: Hooks | None = None) -> None:
        """Compute all the values for the meridional profile at stated span fractions."""
        if hooks and hooks.on_loading:
            hooks.on_loading("Calculating blade data values")

        for span_frac, config in self.blade_span_frac.items():
            (x_arr, r_arr), curve_settings = self._get_estimated_streamline_coordinates(
                float(span_frac)
            )
            self._blade_values(
                span_frac=span_frac,
                x_arr=x_arr,
                r_arr=r_arr,
                blade_span_frac_config=config,
            )

            if hooks and hooks.on_stat_change:
                hooks.on_stat_change(f"{" "*4}Span fraction = {span_frac} Done.")

        if hooks and hooks.on_stat_change:
            hooks.on_stat_change("")

    def _get_estimated_streamline_coordinates(
        self, span_frac: float
    ) -> tuple[Coords2D, CurveSettings]:
        """
        Estimate the control points for the three point cubic spline and
        generate the x, r coordinates for the streamline spline.
        """

        def _interpolate_point(span_frac: float, pt_h: Point, pt_s: Point):
            """
            Interpolate the point on the streamline at a span fraction from
            the given point on the streamline at hub and shroud.
            """
            pt_h_arr, pt_s_arr = np.array(pt_h, dtype=float), np.array(
                pt_s, dtype=float
            )
            x, r = span_frac * (pt_s_arr - pt_h_arr) + pt_h_arr
            return float(x), float(r)

        # Starting and ending point of the streamline from span fraction
        pt1 = _interpolate_point(span_frac, pt_h=self.pt_h1, pt_s=self.pt_s1)
        pt3 = _interpolate_point(span_frac, pt_h=self.pt_h2, pt_s=self.pt_s2)

        # Estimate control points and generate contour coordinates
        curve_settings = Curves.estimate_three_point_spline_inputs(pt1=pt1, pt3=pt3)
        return (
            Curves.three_point_cubic_spline_coordinates(
                pt1=curve_settings["pt1"],
                pt2=curve_settings["pt2"],
                pt3=curve_settings["pt3"],
                alpha1=curve_settings["alpha1"],
                alpha3=curve_settings["alpha3"],
                phi=curve_settings["phi"],
                n_pts=self.res,
            ),
            curve_settings,
        )

    def _blade_values(
        self,
        span_frac: str,
        x_arr: Array1D,
        r_arr: Array1D,
        blade_span_frac_config: BladeConfigAtSpanFrac,
    ) -> None:
        """
        The main function for calculating all the required values for constructing
        the blade. The calculated values will be stored in self.blade to avoid
        calculating the same data again.

        Parameters
        ----------
        x_arr:          Axial values from LE to TE (m).
        r_arr:          Radius values from LE to TE (m).
        span_frac:      Current span fraction.
        curve_settings: Curve settings for recreating the curve.
        i_pt_LE:        Number of points from LE, useful for LE trimming.
        i_pt_TE:        Number of points from TE, useful for TE trimming.
        """


        # M-Prime (LE to TE)
        m_prime_arr = UnitConverter.axial_to_m_prime(x=x_arr, r=r_arr)

        i_pt_LE = blade_span_frac_config["blade_prof"]["i_pt_LE"]
        i_pt_TE = blade_span_frac_config["blade_prof"]["i_pt_TE"]

        # Angle distribution
        if blade_span_frac_config["beta"]["distrib"] == "constant":
            beta_arr = Blade.get_constant_beta_distribution(m_prime_arr)
        else:
            ctrl_pts = [[pt[0], np.radians(pt[1])] for pt in blade_span_frac_config["beta"]["ctrl_pts"]]
            deg = blade_span_frac_config["beta"]["deg"]
            _, beta_arr = Curves.bspline_coordinates(ctrl_pts, deg, self.res)

        camber = Blade.get_theta_distribution_from_beta(
            m_prime_arr=m_prime_arr, beta_arr=beta_arr, theta_start=self.theta_start
        )
        periodic_low = camber - self.d_periodic
        periodic_high = camber + self.d_periodic

        # Thickness distribution
        if blade_span_frac_config["t_b"]["distrib"] == "constant":
            t_b = blade_span_frac_config["t_b"]["val"]
            t_b_dtrib = Blade.get_constant_blade_thickness_distribution(
                m_prime_arr, t_b
            )
        else:
            ctrl_pts = blade_span_frac_config["t_b"]["ctrl_pts"]
            deg = blade_span_frac_config["t_b"]["deg"]
            _, t_b_dtrib = Curves.bspline_coordinates(ctrl_pts, deg, self.res)

        # Base blade surface profile
        base_SS = Blade.get_base_SS(
            m_prime_arr=m_prime_arr, camber=camber, r_arr=r_arr, t_b_dtrib=t_b_dtrib
        )
        base_PS = Blade.get_base_PS(
            m_prime_arr=m_prime_arr, camber=camber, r_arr=r_arr, t_b_dtrib=t_b_dtrib
        )

        # Trim blade LE and TE
        LE_SS, LE_PS = Blade.get_trimmed_LE(
            i_pt=i_pt_LE,
            SS=base_SS,
            PS=base_PS,
            camber=camber,
            m_prime_arr=m_prime_arr,
        )
        TE_SS, TE_PS = Blade.get_trimmed_TE(
            i_pt=i_pt_TE,
            SS=base_SS,
            PS=base_PS,
            camber=camber,
            m_prime_arr=m_prime_arr,
        )

        # Update self.blade dictionary
        self._add_blade_data(
            span_frac=span_frac,
            x_arr=x_arr,
            r_arr=r_arr,
            m_prime_arr=m_prime_arr,
            beta_arr=beta_arr,
            camber=camber,
            periodic_low=periodic_low,
            periodic_high=periodic_high,
            t_b_dtrib=t_b_dtrib,
            base_SS=base_SS,
            base_PS=base_PS,
            LE_SS=LE_SS,
            LE_PS=LE_PS,
            TE_SS=TE_SS,
            TE_PS=TE_PS,
        )

    def _add_blade_data(
        self,
        span_frac: str,
        x_arr: Array1D,
        r_arr: Array1D,
        m_prime_arr: Array1D,
        beta_arr: Array1D,
        camber: Array1D,
        periodic_low: Array1D,
        periodic_high: Array1D,
        t_b_dtrib: Array1D,
        base_SS: Array1D,
        base_PS: Array1D,
        LE_SS: Array1D,
        LE_PS: Array1D,
        TE_SS: Array1D,
        TE_PS: Array1D,
    ) -> None:
        """
        Add/overwrite the impeller data at the specfied span fraction in this instance
        attribute dictionary self.blade.

        Parameters
        ----------
        span_frac:      Current span fraction.
        x_arr:          Axial values from LE to TE (m).
        r_arr:          Radius values from LE to TE (m).
        m_prime_arr:    M-Prime from LE to TE.
        beta_arr:       Beta distribution from LE to TE (rad).
        camber:         Camber line's theta values from LE to TE (rad).
        periodic_low:   Theta values from LE to TE where it's half way between current
                        and pervious camber (rad).
        periodic_high:  Theta values from LE to TE where it's half way between current
                        and next camber (rad).
        t_b_dtrib:      Blade thickness from LE to TE (m).
        base_SS:        Theta values from LE to TE of the base SS profile (rad).
        base_PS:        Theta values from LE to TE of the base SS profile (rad).
        LE_SS:          Theta values at the LE section of SS (rad).
        LE_PS:          Theta values at the LE section of PS (rad).
        TE_SS:          Theta values at the TE section of SS (rad).
        TE_PS:          Theta values at the TE section of PS (rad).
        curve_settings: Curve settings for recreating the curve.
        """
        # Entire blade profile resolution
        is_arrays_resolution_match(
            x_arr,
            r_arr,
            m_prime_arr,
            beta_arr,
            camber,
            t_b_dtrib,
            base_SS,
            base_PS,
            raise_err=True,
        )

        # Trim edges resolution
        is_arrays_resolution_match(LE_SS, LE_PS, raise_err=True)
        is_arrays_resolution_match(TE_SS, TE_PS, raise_err=True)

        self.blade_vals[span_frac] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "m_prime_arr": m_prime_arr,
            "beta_arr": beta_arr,
            "camber": camber,
            "periodic_low": periodic_low,
            "periodic_high": periodic_high,
            "t_b_dtrib": t_b_dtrib,
            "base_SS": base_SS,
            "base_PS": base_PS,
            "LE_SS": LE_SS,
            "LE_PS": LE_PS,
            "TE_SS": TE_SS,
            "TE_PS": TE_PS,
        }

    def blade_passage_domain_values(self):
        """
        The hub wall streamwise contour is same as the streamline contour at
        span fraction at 0.

        If clearance is specfied, the shroud wall will be offset from the streamline
        contour at span fraction at 1.

        The blade tip streamwise contour is same as the streamline contour at
        span fraction at 1.
        """

        def _get_blade_passage_domain_values(surf: Literal["0.0", "1.0"]):
            x_arr = self.blade_vals[surf]["x_arr"]
            r_arr = self.blade_vals[surf]["r_arr"]
            mid_pt_arr = self.blade_vals[surf]["camber"]
            periodic_low = self.blade_vals[surf]["periodic_high"]
            periodic_high = self.blade_vals[surf]["periodic_low"]
            return x_arr, r_arr, mid_pt_arr, periodic_low, periodic_high

        x_h_arr, r_h_arr, mid_pt_h_arr, periodic_low_h, periodic_high_h = (
            _get_blade_passage_domain_values("0.0")
        )
        x_s_arr, r_s_arr, mid_pt_s_arr, periodic_low_s, periodic_high_s = (
            _get_blade_passage_domain_values("1.0")
        )

        # Hub wall always same as meridional streamline at span_frac = 0
        self._add_boundary_domain_values(
            dmain_dict=self.blade_pass_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )

        # Tip surface always same as meridional streamline at span_frac = 1
        self._add_boundary_domain_values(
            dmain_dict=self.blade_pass_dmain_vals,
            surf="tip_surf",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
            periodic_low=periodic_low_s,
            periodic_high=periodic_high_s,
        )

        # Shroud wall depends on if tip clearance is applied
        if not self.tip_clrance:
            # Same as meridional streamline at span_frac = 1
            self._add_boundary_domain_values(
                dmain_dict=self.blade_pass_dmain_vals,
                surf="shroud_wall",
                x_arr=x_s_arr,
                r_arr=r_s_arr,
                mid_pt_arr=mid_pt_s_arr,
                periodic_low=periodic_low_s,
                periodic_high=periodic_high_s,
            )
        else:
            # Offset meridional streamline at span_frac = 1
            x_offset_arr, r_offset_arr = Curves.offset_curve(
                x=x_s_arr, y=r_s_arr, offset_dis=self.tip_clrance
            )
            self._add_boundary_domain_values(
                dmain_dict=self.blade_pass_dmain_vals,
                surf="shroud_wall",
                x_arr=x_offset_arr,
                r_arr=r_offset_arr,
                mid_pt_arr=mid_pt_s_arr,
                periodic_low=periodic_low_s,
                periodic_high=periodic_high_s,
            )

    def inlet_domain_values(self):
        """Inlet domain values consist of it's end walls and streamlines."""
        self._inlet_domain_end_walls()
        self._inlet_domain_streamlines()

    def _inlet_domain_end_walls(self):
        """Calculate the hub, tip and shroud boundary coordinates of the inlet domain."""
        x_h_arr, r_h_arr, mid_pt_h_arr, periodic_low_h, periodic_high_h = (
            self._get_inlet_domain_values("hub_wall")
        )
        x_t_arr, r_t_arr, mid_pt_t_arr, periodic_low_t, periodic_high_t = (
            self._get_inlet_domain_values("tip_surf")
        )
        x_s_arr, r_s_arr, mid_pt_s_arr, periodic_low_s, periodic_high_s = (
            self._get_inlet_domain_values("shroud_wall")
        )

        self._add_boundary_domain_values(
            dmain_dict=self.inlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )
        self._add_boundary_domain_values(
            dmain_dict=self.inlet_dmain_vals,
            surf="tip_surf",
            x_arr=x_t_arr,
            r_arr=r_t_arr,
            mid_pt_arr=mid_pt_t_arr,
            periodic_low=periodic_low_t,
            periodic_high=periodic_high_t,
        )
        self._add_boundary_domain_values(
            dmain_dict=self.inlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
            periodic_low=periodic_low_s,
            periodic_high=periodic_high_s,
        )

    def _get_inlet_domain_values(
        self,
        surf: Literal["hub_wall", "shroud_wall", "tip_surf"],
    ):
        """
        Assumtion
        ---------
        The inlet domain extends from the blade inlet in the axial direction.
        """
        # Axial values
        x_1 = np.array(self.blade_pass_dmain_vals[surf]["x_arr"])[0]
        x = x_1 - self.l_inlet
        x_arr = np.linspace(x, x_1, self.inlet_dmain_res)

        # Radial values
        r_1 = np.array(self.blade_pass_dmain_vals[surf]["r_arr"])[0]
        r_arr = np.linspace(r_1, r_1, self.inlet_dmain_res)

        # Theta values
        mid_pt = np.array(self.blade_pass_dmain_vals[surf]["mid_pt_arr"])[0]
        mid_pt_arr = np.linspace(mid_pt, mid_pt, self.inlet_dmain_res)
        periodic_low = mid_pt_arr - self.d_periodic
        periodic_high = mid_pt_arr + self.d_periodic

        return x_arr, r_arr, mid_pt_arr, periodic_low, periodic_high

    def _inlet_domain_streamlines(self):
        """
        A straight line with constant theta taken from the theta of the blade
        camber at LE, and with the same number of sections as the spanwise blade
        profiles.
        """
        for span_frac, vals in self.blade_vals.items():
            x = vals["x_arr"][0]
            r = vals["r_arr"][0]
            beta = vals["beta_arr"][0]
            theta_start = vals["camber"][0]

            x_arr = np.array([x, -self.l_inlet])
            r_arr = np.array([r, r])
            theta_arr = np.array([theta_start, theta_start])
            self.inlet_dmain_stlines[span_frac] = {
                "x_arr": x_arr,
                "r_arr": r_arr,
                "theta_mid_arr": theta_arr,
            }

    def outlet_domain_values(self):
        """Outlet domain values consist of it's end walls and streamlines."""
        self._outlet_domain_end_walls()
        self._outlet_domain_streamlines()

    def _outlet_domain_end_walls(self):
        """
        Calculate the hub, tip and shroud boundary coordinates of the outlet domain,
        and streamline values.
        """
        x_h_arr, r_h_arr, mid_pt_h_arr, periodic_low_h, periodic_high_h = (
            self._get_outlet_domain_values("hub_wall")
        )
        x_s_arr, r_s_arr, mid_pt_s_arr, periodic_low_s, periodic_high_s = (
            self._get_outlet_domain_values("shroud_wall")
        )
        x_t_arr, r_t_arr, mid_pt_t_arr, periodic_low_t, periodic_high_t = (
            self._get_outlet_domain_values("tip_surf")
        )

        self._add_boundary_domain_values(
            dmain_dict=self.outlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )
        self._add_boundary_domain_values(
            dmain_dict=self.outlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
            periodic_low=periodic_low_s,
            periodic_high=periodic_high_s,
        )
        self._add_boundary_domain_values(
            dmain_dict=self.outlet_dmain_vals,
            surf="tip_surf",
            x_arr=x_t_arr,
            r_arr=r_t_arr,
            mid_pt_arr=mid_pt_t_arr,
            periodic_low=periodic_low_t,
            periodic_high=periodic_high_t,
        )

    def _get_outlet_domain_values(
        self,
        surf: Literal["hub_wall", "shroud_wall", "tip_surf"],
    ):
        """
        Assumtion
        ---------
        The outlet domain extends from the blade outlet in the radial direction.
        """
        # Axial values
        x_2 = np.array(self.blade_pass_dmain_vals[surf]["x_arr"])[-1]
        x_arr = np.linspace(x_2, x_2, self.outlet_dmain_res)

        # Radial values
        r_2 = np.array(self.blade_pass_dmain_vals[surf]["r_arr"])[-1]
        r = r_2 + self.l_outlet
        r_arr = np.linspace(r_2, r, self.outlet_dmain_res)

        # Theta values
        mid_pt = np.array(self.blade_pass_dmain_vals[surf]["mid_pt_arr"])[-1]
        mid_pt_arr = np.linspace(mid_pt, mid_pt, self.outlet_dmain_res)
        periodic_low = mid_pt_arr - self.d_periodic
        periodic_high = mid_pt_arr + self.d_periodic

        return x_arr, r_arr, mid_pt_arr, periodic_low, periodic_high

    def _outlet_domain_streamlines(self):
        """
        A straight line with constant theta taken from the theta of the blade
        camber at TE, and with the same number of sections as the spanwise blade
        profiles.
        """
        for span_frac, vals in self.blade_vals.items():
            x = vals["x_arr"][-1]
            r = vals["r_arr"][-1]
            beta = vals["beta_arr"][-1]
            theta_start = vals["camber"][-1]

            x_arr = np.array([x, x])
            r_arr = np.array([r, r + self.l_outlet])
            theta_arr = np.array([theta_start, theta_start])
            self.outlet_dmain_stlines[span_frac] = {
                "x_arr": x_arr,
                "r_arr": r_arr,
                "theta_mid_arr": theta_arr,
            }

    def _add_boundary_domain_values(
        self,
        dmain_dict,
        surf: str,
        x_arr: Array1D,
        r_arr: Array1D,
        mid_pt_arr: Array1D,
        periodic_low: Array1D,
        periodic_high: Array1D,
    ):
        """
        Parameters
        ----------
        dmain_dict:    Data dictionary storing corresponding boundary data of its domain.
        surf:          Surface name.
        x_arr:         Axial values from LE to TE (m).
        r_arr:         Radius values from LE to TE (m).
        mid_pt_arr:    Theta values at the mid point from LE to TE (rad).
        periodic_low:  Theta values from LE to TE where it's half way between current
                       and pervious camber (rad).
        periodic_high: Theta values from LE to TE where it's half way between current
                       and next camber (rad).
        """
        dmain_dict[surf] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "mid_pt_arr": mid_pt_arr,
            "periodic_low": periodic_low,
            "periodic_high": periodic_high,
        }

    def plot_meridional_profiles(self) -> None:
        fig, ax = MeridionalPlots.create_meridional_figure()

        for key, value in self.blade_vals.items():
            if key == "1.0":
                MeridionalPlots.plot_meridional_contour(
                    x_arr=value["x_arr"],
                    r_arr=value["r_arr"],
                    ax=ax,
                    linestyle="solid",
                    linewidth=1,
                    color="black",
                )
            elif key == "0.0":
                continue
            else:
                MeridionalPlots.plot_meridional_contour(
                    x_arr=value["x_arr"],
                    r_arr=value["r_arr"],
                    ax=ax,
                    linestyle="solid",
                    linewidth=1,
                    color="grey",
                )

        # Hub wall
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.inlet_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.inlet_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.blade_pass_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.blade_pass_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.outlet_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.outlet_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )

        # Shroud wall
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.inlet_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.inlet_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.blade_pass_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.blade_pass_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.outlet_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.outlet_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color="black",
        )

        # Meridional boundaries
        MeridionalPlots.plot_meridional_component_axis(
            x_arr=self.blade_vals["0.0"]["x_arr"], ax=ax
        )
        MeridionalPlots.plot_inlet_normal(self.pt_h1, self.pt_s1, ax=ax)
        MeridionalPlots.plot_outlet_normal(self.pt_h2, self.pt_s2, ax=ax)

        ax.grid()

    def plot_angle_distribution(self, span_frac: float, legend: bool = False) -> None:
        fig, ax = BladePlots2D.create_angle_distribution_figure()
        span_frac_str = str(span_frac)
        imp_design = self.blade_vals[span_frac_str]
        BladePlots2D.plot_beta_distribution_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            beta_arr=imp_design["beta_arr"],
            span_frac=span_frac_str,
            ax=ax,
        )
        BladePlots2D.plot_blade_camber_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            camber=imp_design["camber"],
            span_frac=span_frac_str,
            ax=ax,
        )

        ax.grid()
        if legend:
            fig.legend()

    def plot_blade_profile(
        self, span_frac: float, legend: bool = False
    ) -> Plot2DList | None:
        fig, ax = BladePlots2D.create_blade_profile_figure()
        span_frac_str = str(span_frac)
        imp_design = self.blade_vals[span_frac_str]
        SS, PS = Blade.trim_LE(
            LE_SS=imp_design["LE_SS"],
            LE_PS=imp_design["LE_PS"],
            SS=imp_design["base_SS"],
            PS=imp_design["base_PS"],
        )
        SS, PS = Blade.trim_TE(
            TE_SS=imp_design["TE_SS"], TE_PS=imp_design["TE_PS"], SS=SS, PS=PS
        )

        BladePlots2D.plot_blade_profile_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            camber=imp_design["camber"],
            base_SS=imp_design["base_SS"],
            base_PS=imp_design["base_PS"],
            SS=SS,
            PS=PS,
            span_frac=span_frac_str,
            ax=ax,
        )

        ax.grid()
        if legend:
            fig.legend()
