"""
Contain all codes during the design process of the impeller, including
meridional design constains, streamline contours, and blade surface
contours.
"""

from typing import Literal, get_args
import numpy as np
import numpy.typing as npt

from src.helpers import (
    Curves,
    MeridionalPlots,
    BladePlots2D,
    Blade,
    UnitConverter,
    is_arrays_resolution_match,
    Hooks,
)

from src.constants.data_types import Array1D, Array1DList, Array2D, Point, Coords2D
from src.constants.impeller_dict_types import (
    CurveSettings,
    ImpBladeVals,
    ImpDmainVals,
    ImpDmainStlines,
    ImpBladeValsAtSpan,
    ImpDesignVals,
    ImpGenVals,
    DesignConstrains,
    BladeConfigAtSpanFrac,
    BladeSpanFrac,
)
from src.constants.plot_types import Plot2DList
from src.constants.literal_types import (
    DesignConstrainFileString,
    BladeSpanFracFileString,
    CurveTypes,
)


class ImpellerDesign:
    """
    Parameters
    ----------
    design_constrains:  Configuration data for design constrains.
    blade_span_frac:    Configuration data for the blade at all specfied span fraction(s).
    """

    def __init__(
        self,
        design_constrains: DesignConstrains,
        blade_span_frac: BladeSpanFrac,
    ):
        meridional_curves = design_constrains["meridional_curves"]
        blade = design_constrains["blade"]
        inlet = design_constrains["inlet"]
        outlet = design_constrains["outlet"]

        # Meridional profile
        self.pt_h1 = meridional_curves["pt_h1"]
        self.pt_h2 = meridional_curves["pt_h2"]
        self.pt_s1 = meridional_curves["pt_s1"]
        self.pt_s2 = meridional_curves["pt_s2"]
        self.res = meridional_curves["res"]

        # Blade
        self.n_blades = blade["n_blades"]
        self.theta_direct = blade["theta_direct"]
        self.tip_clrance = blade.get("tip_clrance", None)
        self.theta_start = blade["theta_start"]
        self.span_dens = blade["span_dens"]
        self.d_periodic = np.pi / self.n_blades

        self.blade_span_frac = blade_span_frac

        # Inlet/Outlet domain
        self.inlet_dmain_res = inlet["res"]
        self.l_inlet = inlet["l"]
        self.outlet_dmain_res = outlet["res"]
        self.l_outlet = outlet["l"]

        # Blade values
        self.blade_vals: ImpBladeVals = {}

        # Domain values
        self.blade_pass_dmain_vals: ImpDmainVals = {}
        self.inlet_dmain_vals: ImpDmainVals = {}
        self.outlet_dmain_vals: ImpDmainVals = {}

        # Streamlines
        self.inlet_dmain_stlines: ImpDmainStlines = {}
        self.outlet_dmain_stlines: ImpDmainStlines = {}

        # Design values
        self.imp_design_vals: ImpDesignVals = {}

        # Component values
        self.imp_gen_val: ImpGenVals = {}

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
        span_frac:              Current span fraction.
        x_arr:                  Axial values from LE to TE (m).
        r_arr:                  Radius values from LE to TE (m).
        blade_span_frac_config: Configuration data for the blade at specfied span fraction.
        """
        m_prime_arr = UnitConverter.axial_to_m_prime(x=x_arr, r=r_arr)

        # Angle distributions
        beta_arr = self._get_beta_distribution(
            span_frac, m_prime_arr, blade_span_frac_config
        )
        camber = Blade.get_theta_distribution_from_beta(
            m_prime_arr=m_prime_arr, beta_arr=beta_arr, theta_start=self.theta_start
        )

        # Thickness distribution
        t_b_dtrib = self._get_thickness_distribution(
            span_frac, m_prime_arr, blade_span_frac_config
        )

        # Base blade surface profile
        base_SS = Blade.get_base_SS(
            m_prime_arr=m_prime_arr, camber=camber, r_arr=r_arr, t_b_dtrib=t_b_dtrib
        )
        base_PS = Blade.get_base_PS(
            m_prime_arr=m_prime_arr, camber=camber, r_arr=r_arr, t_b_dtrib=t_b_dtrib
        )

        # LE and TE trim
        i_pt_LE = blade_span_frac_config["blade_prof"]["i_pt_LE"]
        i_pt_TE = blade_span_frac_config["blade_prof"]["i_pt_TE"]
        LE_SS, LE_PS = Blade.get_trimmed_LE(
            i_pt_LE,
            SS=base_SS,
            PS=base_PS,
            camber=camber,
            m_prime_arr=m_prime_arr,
        )
        TE_SS, TE_PS = Blade.get_trimmed_TE(
            i_pt_TE,
            SS=base_SS,
            PS=base_PS,
            camber=camber,
            m_prime_arr=m_prime_arr,
        )

        # Periodic values
        periodic_low = camber - self.d_periodic
        periodic_high = camber + self.d_periodic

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

    def _get_beta_distribution(
        self,
        span_frac: str,
        m_prime_arr: Array1D,
        blade_span_frac_config: BladeConfigAtSpanFrac,
    ) -> Array1D:
        """
        Construct beta distribution curve depending on the type of distribution
        that is set in the config.
        """
        distrib = blade_span_frac_config["beta"]["distrib"]

        if distrib == "constant":
            beta_arr = Blade.get_constant_beta_distribution(m_prime_arr)

        elif distrib == "bspline":
            beta = blade_span_frac_config["beta"]
            ctrl_pts = [[pt[0], np.radians(pt[1])] for pt in beta["ctrl_pts"]]
            x_arr, y_arr = Curves.bspline_coordinates(ctrl_pts, self.res)

            m_norm = m_prime_arr / m_prime_arr[-1]
            beta_arr = np.interp(m_norm, x_arr, y_arr)

        else:
            raise ValueError(
                f"Error in '{BladeSpanFracFileString}': 'distrib' "
                f"must be in {get_args(CurveTypes)}, got '{distrib}' "
                f"at span fraction == {span_frac}"
            )

        return beta_arr

    def _get_thickness_distribution(
        self,
        span_frac: str,
        m_prime_arr: Array1D,
        blade_span_frac_config: BladeConfigAtSpanFrac,
    ) -> Array1D:
        """
        Construct thickness distribution curve depending on the type of distribution
        that is set in the config.
        """
        distrib = blade_span_frac_config["t_b"]["distrib"]

        if distrib == "constant":
            t_b = blade_span_frac_config["t_b"]["val"]
            t_b_dtrib = Blade.get_constant_blade_thickness_distribution(
                m_prime_arr=m_prime_arr, t_b=t_b
            )

        elif distrib == "bspline":
            ctrl_pts = blade_span_frac_config["t_b"]["ctrl_pts"]
            _, t_b_dtrib = Curves.bspline_coordinates(ctrl_pts, self.res)

        else:
            raise ValueError(
                f"Error in '{BladeSpanFracFileString}': 'distrib' "
                f"must be in {get_args(CurveTypes)}, got '{distrib}' "
                f"at span fraction == {span_frac}"
            )

        return t_b_dtrib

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
            periodic_low = self.blade_vals[surf]["periodic_low"]
            periodic_high = self.blade_vals[surf]["periodic_high"]
            return x_arr, r_arr, mid_pt_arr, periodic_low, periodic_high

        x_h_arr, r_h_arr, mid_pt_h_arr, periodic_low_h, periodic_high_h = (
            _get_blade_passage_domain_values("0.0")
        )
        x_s_arr, r_s_arr, mid_pt_s_arr, periodic_low_s, periodic_high_s = (
            _get_blade_passage_domain_values("1.0")
        )

        # Hub wall always same as meridional streamline at span_frac = 0
        self._add_boundary_domain_values(
            dmain_vals=self.blade_pass_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )

        # Tip surface won't be processed if self.tip_clrance is None.
        if not self.tip_clrance:
            # Same as meridional streamline at span_frac = 1
            self._add_boundary_domain_values(
                dmain_vals=self.blade_pass_dmain_vals,
                surf="shroud_wall",
                x_arr=x_s_arr,
                r_arr=r_s_arr,
                mid_pt_arr=mid_pt_s_arr,
                periodic_low=periodic_low_s,
                periodic_high=periodic_high_s,
            )
        else:
            # Tip surface always same as meridional streamline at span_frac = 1
            self._add_boundary_domain_values(
                dmain_vals=self.blade_pass_dmain_vals,
                surf="tip_surf",
                x_arr=x_s_arr,
                r_arr=r_s_arr,
                mid_pt_arr=mid_pt_s_arr,
                periodic_low=periodic_low_s,
                periodic_high=periodic_high_s,
            )

            # Offset meridional streamline at span_frac = 1
            x_offset_arr, r_offset_arr = Curves.offset_curve(
                x=x_s_arr, y=r_s_arr, offset_dis=self.tip_clrance
            )
            self._add_boundary_domain_values(
                dmain_vals=self.blade_pass_dmain_vals,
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
        x_s_arr, r_s_arr, mid_pt_s_arr, periodic_low_s, periodic_high_s = (
            self._get_inlet_domain_values("shroud_wall")
        )

        self._add_boundary_domain_values(
            dmain_vals=self.inlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )
        self._add_boundary_domain_values(
            dmain_vals=self.inlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
            periodic_low=periodic_low_s,
            periodic_high=periodic_high_s,
        )

        if self.tip_clrance:
            x_t_arr, r_t_arr, mid_pt_t_arr, periodic_low_t, periodic_high_t = (
                self._get_inlet_domain_values("tip_surf")
            )

            self._add_boundary_domain_values(
                dmain_vals=self.inlet_dmain_vals,
                surf="tip_surf",
                x_arr=x_t_arr,
                r_arr=r_t_arr,
                mid_pt_arr=mid_pt_t_arr,
                periodic_low=periodic_low_t,
                periodic_high=periodic_high_t,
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

        self._add_boundary_domain_values(
            dmain_vals=self.outlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
            periodic_low=periodic_low_h,
            periodic_high=periodic_high_h,
        )
        self._add_boundary_domain_values(
            dmain_vals=self.outlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
            periodic_low=periodic_low_s,
            periodic_high=periodic_high_s,
        )

        if self.tip_clrance:
            x_t_arr, r_t_arr, mid_pt_t_arr, periodic_low_t, periodic_high_t = (
                self._get_outlet_domain_values("tip_surf")
            )

            self._add_boundary_domain_values(
                dmain_vals=self.outlet_dmain_vals,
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
        dmain_vals,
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
        dmain_dict:     Data dictionary storing corresponding boundary data of its domain.
        surf:           Surface name.
        x_arr:          Axial values from LE to TE (m).
        r_arr:          Radius values from LE to TE (m).
        mid_pt_arr:     Theta values at the mid point from LE to TE (rad).
        periodic_low:   Theta values from LE to TE where it's half way between current
                        and pervious camber (rad).
        periodic_high:  Theta values from LE to TE where it's half way between current
                        and next camber (rad).
        """
        dmain_vals[surf] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "mid_pt_arr": mid_pt_arr,
            "periodic_low": periodic_low,
            "periodic_high": periodic_high,
        }

    def load_blade_design_values(self) -> None:
        """
        Apply blade edges trims and load all the necessary data from the
        impeller design dictionary to this instance attribute dictionary
        self.imp_design_vals.

        ONLY CALL ONCE at the start.
        """

        for key, value in self.blade_vals.items():
            SS, PS = self._apply_LE_TE_trims(value)

            self.imp_design_vals[key] = {
                "x_arr": value["x_arr"],
                "r_arr": value["r_arr"],
                "m_prime_arr": value["m_prime_arr"],
                "beta_arr": value["beta_arr"],
                "camber": value["camber"],
                "periodic_low": value["periodic_low"],
                "periodic_high": value["periodic_high"],
                "t_b_dtrib": value["t_b_dtrib"],
                "SS": SS,
                "PS": PS,
            }

    def _apply_LE_TE_trims(self, value: ImpBladeValsAtSpan) -> tuple[Array1D, Array1D]:
        """
        Create blade surface profile for SS and PS and store them into self.imp_design_vals.

        ONLY CALL ONCE in self._load_impeller_data().
        """
        SS, PS = Blade.trim_LE(
            LE_SS=value["LE_SS"],
            LE_PS=value["LE_PS"],
            SS=value["base_SS"],
            PS=value["base_PS"],
        )
        SS, PS = Blade.trim_TE(
            TE_SS=value["TE_SS"],
            TE_PS=value["TE_PS"],
            SS=SS,
            PS=PS,
        )
        return SS, PS

    def pre_process_design_values(self) -> None:
        """
        Retrieve all the values from created blade profile across span and
        sort value arrays by increasing span.
        """
        # Append to value list for every span fraction
        span_frac_list: list[float] = []
        x_arr_span: Array1DList = []
        r_arr_span: Array1DList = []
        camber_span: Array1DList = []
        periodic_low_span: Array1DList = []
        periodic_high_span: Array1DList = []
        SS_span: Array1DList = []
        PS_span: Array1DList = []

        for key, value in sorted(
            self.imp_design_vals.items(), key=lambda kv: float(kv[0])
        ):
            span_frac_list.append(float(key))
            x_arr_span.append(value["x_arr"])
            r_arr_span.append(value["r_arr"])
            camber_span.append(value["camber"])
            periodic_low_span.append(value["periodic_low"])
            periodic_high_span.append(value["periodic_high"])
            SS_span.append(value["SS"])
            PS_span.append(value["PS"])
        span_frac_arr = np.array(span_frac_list, dtype=float)

        self.imp_design_vals_ordered = (
            Blade.sort_blade_surface_lists_by_increasing_span(
                span_frac_arr=span_frac_arr,
                x_arr_span=x_arr_span,
                r_arr_span=r_arr_span,
                camber_span=camber_span,
                periodic_low_span=periodic_low_span,
                periodic_high_span=periodic_high_span,
                SS_span=SS_span,
                PS_span=PS_span,
            )
        )

    def spline_spanwise(
        self,
        method: Literal["cubic", "pchip"] = "cubic",
    ) -> None:
        """
        Create spline across the span of the blade so the blade surface is smooth.

        Method: Either CubicSpline or PchipInterpolator.
        """
        span_ordered = self.imp_design_vals_ordered["span_dens"]
        span_dens = Blade.get_spanwise_density(span_ordered, self.span_dens)

        def _spline(name: str) -> Array2D:
            return Blade.get_spline_across_span(
                span_dens=span_dens,
                span_ordered=span_ordered,
                values_ordered=self.imp_design_vals_ordered[name],
                n_pts=self.span_dens,
                method=method,
            )

        self.imp_gen_val["span_dens"] = span_dens
        self.imp_gen_val["x_arr_ordered"] = _spline("x_arr_ordered")
        self.imp_gen_val["r_arr_ordered"] = _spline("r_arr_ordered")
        self.imp_gen_val["camber_ordered"] = _spline("camber_ordered")
        self.imp_gen_val["periodic_low_ordered"] = _spline("periodic_low_ordered")
        self.imp_gen_val["periodic_high_ordered"] = _spline("periodic_high_ordered")
        self.imp_gen_val["SS_ordered"] = _spline("SS_ordered")
        self.imp_gen_val["PS_ordered"] = _spline("PS_ordered")
