"""
Contain all codes during the design process of the impeller, including
meridional design constains, streamline contours, and blade surface
contours.
"""

from typing import Literal, get_args
import numpy as np

from src.helpers import (
    Curves,
    Blade,
    UnitConverter,
    is_arrays_resolution_match,
    Hooks,
)

from src.constants.data_types import Array1D, Array1DList, Point, Coords2D
from src.constants.impeller_dict_types import (
    CurveSettings,
    ImpBladeVals,
    ImpDmainVals,
    ImpDmainStlines,
    ImpDesignVals,
    DesignConstrains,
    BladeConfigAtSpanFrac,
    BladeSpanFrac,
    SplitterConfigAtSpanFrac,
    AllSplitters,
    ImpSplitterVals,
)
from src.constants.literal_types import (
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
        all_splitters: AllSplitters | None = None,
    ):
        # Design constrains
        meridional_curves = design_constrains["meridional_curves"]
        blade = design_constrains["blade"]
        inlet = design_constrains["inlet"]
        outlet = design_constrains["outlet"]

        # Across span fractions
        self.blade_span_frac = blade_span_frac
        self.all_splitters = all_splitters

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

        # Inlet/Outlet domain
        self.inlet_dmain_res = inlet["res"]
        self.outlet_dmain_res = outlet["res"]
        self.l_inlet = inlet["l"]
        self.l_outlet = outlet["l"]

        # Blade values
        self.blade_vals: ImpBladeVals = {}
        self.splitter_vals: ImpSplitterVals = {}
        self._initialise_splitter_values()

        # Domain values
        self.blade_pass_dmain_vals: ImpDmainVals = {}
        self.inlet_dmain_vals: ImpDmainVals = {}
        self.outlet_dmain_vals: ImpDmainVals = {}

        # Streamlines
        self.inlet_dmain_stlines: ImpDmainStlines = {}
        self.outlet_dmain_stlines: ImpDmainStlines = {}

        # Design values
        self.imp_design_vals: ImpDesignVals = {
            "blade": {},
            "splitters": {},
        }

    def _initialise_splitter_values(self):
        """
        If splitters are enabled, calculate the periodic offset values and
        initialise the self.splitter_vals dictionary for all splitters.
        """
        if self.all_splitters:
            # Set offset as the largest splitter offset out of all the values
            max_offset = max(
                vals["settings"]["offset"] for vals in self.all_splitters.values()
            )
            self.periodic_offset = (0.5 * max_offset) * self.d_periodic

            # Initialise dictionary
            for splitter_str in self.all_splitters:
                self.splitter_vals[splitter_str] = {}

    def blade_values_spanwise(self, hooks: Hooks | None = None) -> None:
        """Compute all the values for the meridional profile at stated span fractions."""
        if hooks and hooks.on_loading:
            hooks.on_loading("Calculating blades data values")

        for span_frac, config in self.blade_span_frac.items():
            # Calculate streamline at the current span fraction
            (x_arr, r_arr), _ = self._get_estimated_streamline_coordinates(
                float(span_frac)
            )

            # Calculate blade values at the current span fraction
            self._blade_profile_values(
                span_frac=span_frac,
                x_arr=x_arr,
                r_arr=r_arr,
                blade_span_frac_config=config,
            )

            # Calculate splitter blade if added
            if self.all_splitters:
                beta_arr = self.blade_vals[span_frac]["beta_arr"]
                camber = self.blade_vals[span_frac]["camber"]
                t_b_dtrib = self.blade_vals[span_frac]["t_b_dtrib"]

                for splitter_str, vals in self.all_splitters.items():
                    offset = vals["settings"]["offset"]
                    i_pt = vals["settings"]["i_pt"]

                    config = vals["span_frac"][span_frac]
                    self._splitter_profile_values(
                        splitter_str,
                        span_frac,
                        config,
                        offset,
                        i_pt,
                        x_arr,
                        r_arr,
                        beta_arr,
                        camber,
                        t_b_dtrib,
                    )

            if hooks and hooks.on_stat_change:
                hooks.on_stat_change(f"{' ' * 4}Span fraction = {span_frac} Done.")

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
            pt_h_arr, pt_s_arr = (
                np.array(pt_h, dtype=float),
                np.array(pt_s, dtype=float),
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

    def _blade_profile_values(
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
        m_prime_arr = UnitConverter.axial_to_m_prime(x_arr, r_arr)

        # Angle distributions
        beta_arr = self._get_beta_distribution(
            self.res, span_frac, m_prime_arr, blade_span_frac_config
        )
        camber = Blade.get_theta_distribution_from_beta(
            m_prime_arr, beta_arr, self.theta_start
        )

        # Thickness distribution
        t_b_dtrib = self._get_thickness_distribution(
            self.res, span_frac, m_prime_arr, blade_span_frac_config
        )

        # Base blade surface profile
        base_SS = Blade.get_base_SS(m_prime_arr, r_arr, camber, t_b_dtrib)
        base_PS = Blade.get_base_PS(m_prime_arr, r_arr, camber, t_b_dtrib)

        # LE and TE trim
        i_pt_LE = blade_span_frac_config["blade_prof"]["i_pt_LE"]
        i_pt_TE = blade_span_frac_config["blade_prof"]["i_pt_TE"]
        LE_SS, LE_PS = Blade.get_trimmed_LE(
            m_prime_arr=m_prime_arr,
            camber=camber,
            SS=base_SS,
            PS=base_PS,
            i_pt=i_pt_LE,
        )
        TE_SS, TE_PS = Blade.get_trimmed_TE(
            m_prime_arr=m_prime_arr,
            camber=camber,
            SS=base_SS,
            PS=base_PS,
            i_pt=i_pt_TE,
        )

        # Store values
        self._add_blade_data(
            span_frac=span_frac,
            x_arr=x_arr,
            r_arr=r_arr,
            m_prime_arr=m_prime_arr,
            beta_arr=beta_arr,
            camber=camber,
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
        res: int,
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
            x_arr, y_arr = Curves.bspline_coordinates(ctrl_pts, res)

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
        res: int,
        span_frac: str,
        m_prime_arr: Array1D,
        blade_span_frac_config: BladeConfigAtSpanFrac | SplitterConfigAtSpanFrac,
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
            _, t_b_dtrib = Curves.bspline_coordinates(ctrl_pts, res)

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
        t_b_dtrib: Array1D,
        base_SS: Array1D,
        base_PS: Array1D,
        LE_SS: Array1D,
        LE_PS: Array1D,
        TE_SS: Array1D,
        TE_PS: Array1D,
    ) -> None:
        """Store calculated blade values of the current span fraction."""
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

        # Store values
        self.blade_vals[span_frac] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "m_prime_arr": m_prime_arr,
            "beta_arr": beta_arr,
            "camber": camber,
            "t_b_dtrib": t_b_dtrib,
            "base_SS": base_SS,
            "base_PS": base_PS,
            "LE_SS": LE_SS,
            "LE_PS": LE_PS,
            "TE_SS": TE_SS,
            "TE_PS": TE_PS,
        }

    def _splitter_profile_values(
        self,
        splitter_str: str,
        span_frac: str,
        config: SplitterConfigAtSpanFrac,
        offset: float,
        i_pt: int,
        x_arr: Array1D,
        r_arr: Array1D,
        beta_arr: Array1D,
        camber: Array1D,
        t_b_dtrib: Array1D,
    ):
        """
        Calculate a single splitter blade values from the calculated axial, radial and
        theta values of the main blade.

        Parameters
        ----------
        splitter_str:   Name of the splitter, for identification.
        span_frac:      Current span fraction.
        config:         Configuration of the splitter profile at current span fraction.
        offset:         Offset fraction from the main blade.
        i_pt:           Index number of the main blade's streamline that the splitter will
                        be starting from.
        x_arr:          Axial values of the main blade (m).
        r_arr:          Radial values of the main blade (m).
        beta_arr:       Beta values of the main blade (rad).
        camber:         Main blade's camber values (rad).
        t_b_dtrib:      Thickness distribution of the main blade (m).
        """
        # From the main blade
        x_arr_s = x_arr[i_pt:]
        r_arr_s = r_arr[i_pt:]
        beta_arr_s = beta_arr[i_pt:]
        camber_s = camber[i_pt:] - self.d_periodic * offset
        t_b_dtrib_s = t_b_dtrib[i_pt:]

        # Local M-Prime
        m_prime_arr_s = UnitConverter.axial_to_m_prime(x_arr_s, r_arr_s)

        # Base blade surface profile
        base_SS = Blade.get_base_SS(m_prime_arr_s, r_arr_s, camber_s, t_b_dtrib_s)
        base_PS = Blade.get_base_PS(m_prime_arr_s, r_arr_s, camber_s, t_b_dtrib_s)

        # LE and TE trim
        i_pt_LE = config["blade_prof"]["i_pt_LE"]
        i_pt_TE = config["blade_prof"]["i_pt_TE"]
        LE_SS, LE_PS = Blade.get_trimmed_LE(
            m_prime_arr=m_prime_arr_s,
            camber=camber_s,
            SS=base_SS,
            PS=base_PS,
            i_pt=i_pt_LE,
        )
        TE_SS, TE_PS = Blade.get_trimmed_TE(
            m_prime_arr=m_prime_arr_s,
            camber=camber_s,
            SS=base_SS,
            PS=base_PS,
            i_pt=i_pt_TE,
        )

        # Store calculated data
        self._add_splitter_data(
            splitter_str=splitter_str,
            span_frac=span_frac,
            x_arr=x_arr_s,
            r_arr=r_arr_s,
            m_prime_arr=m_prime_arr_s,
            beta_arr=beta_arr_s,
            camber=camber_s,
            t_b_dtrib=t_b_dtrib_s,
            base_SS=base_SS,
            base_PS=base_PS,
            LE_SS=LE_SS,
            LE_PS=LE_PS,
            TE_SS=TE_SS,
            TE_PS=TE_PS,
        )

    def _add_splitter_data(
        self,
        splitter_str: str,
        span_frac: str,
        x_arr: Array1D,
        r_arr: Array1D,
        m_prime_arr: Array1D,
        beta_arr: Array1D,
        camber: Array1D,
        t_b_dtrib: Array1D,
        base_SS: Array1D,
        base_PS: Array1D,
        LE_SS: Array1D,
        LE_PS: Array1D,
        TE_SS: Array1D,
        TE_PS: Array1D,
    ) -> None:
        """Store calculated splitter values of the current span fraction."""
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

        # Store values
        self.splitter_vals[splitter_str][span_frac] = {}
        self.splitter_vals[splitter_str][span_frac] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "m_prime_arr": m_prime_arr,
            "beta_arr": beta_arr,
            "camber": camber,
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
            return x_arr, r_arr, mid_pt_arr

        x_h_arr, r_h_arr, mid_pt_h_arr = _get_blade_passage_domain_values("0.0")
        x_s_arr, r_s_arr, mid_pt_s_arr = _get_blade_passage_domain_values("1.0")

        # Hub wall always same as meridional streamline at span_frac = 0
        self._add_boundary_domain_values(
            dmain_vals=self.blade_pass_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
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
            )
        else:
            # Tip surface always same as meridional streamline at span_frac = 1
            self._add_boundary_domain_values(
                dmain_vals=self.blade_pass_dmain_vals,
                surf="tip_surf",
                x_arr=x_s_arr,
                r_arr=r_s_arr,
                mid_pt_arr=mid_pt_s_arr,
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
            )

    def inlet_domain_values(self):
        """Inlet domain values consist of it's end walls and streamlines."""
        self._inlet_domain_end_walls()
        self._inlet_domain_streamlines()

    def _inlet_domain_end_walls(self):
        """Calculate the hub, tip and shroud boundary coordinates of the inlet domain."""
        x_h_arr, r_h_arr, mid_pt_h_arr = self._get_inlet_domain_values("hub_wall")
        x_s_arr, r_s_arr, mid_pt_s_arr = self._get_inlet_domain_values("shroud_wall")

        self._add_boundary_domain_values(
            dmain_vals=self.inlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
        )
        self._add_boundary_domain_values(
            dmain_vals=self.inlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
        )

        if self.tip_clrance:
            x_t_arr, r_t_arr, mid_pt_t_arr = self._get_inlet_domain_values("tip_surf")

            self._add_boundary_domain_values(
                dmain_vals=self.inlet_dmain_vals,
                surf="tip_surf",
                x_arr=x_t_arr,
                r_arr=r_t_arr,
                mid_pt_arr=mid_pt_t_arr,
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

        return x_arr, r_arr, mid_pt_arr

    def _inlet_domain_streamlines(self):
        """
        A straight line with constant theta taken from the theta of the blade
        camber at LE, and with the same number of sections as the spanwise blade
        profiles.
        """
        for span_frac, vals in self.blade_vals.items():
            x = vals["x_arr"][0]
            r = vals["r_arr"][0]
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
        x_h_arr, r_h_arr, mid_pt_h_arr = self._get_outlet_domain_values("hub_wall")
        x_s_arr, r_s_arr, mid_pt_s_arr = self._get_outlet_domain_values("shroud_wall")

        self._add_boundary_domain_values(
            dmain_vals=self.outlet_dmain_vals,
            surf="hub_wall",
            x_arr=x_h_arr,
            r_arr=r_h_arr,
            mid_pt_arr=mid_pt_h_arr,
        )
        self._add_boundary_domain_values(
            dmain_vals=self.outlet_dmain_vals,
            surf="shroud_wall",
            x_arr=x_s_arr,
            r_arr=r_s_arr,
            mid_pt_arr=mid_pt_s_arr,
        )

        if self.tip_clrance:
            x_t_arr, r_t_arr, mid_pt_t_arr = self._get_outlet_domain_values("tip_surf")

            self._add_boundary_domain_values(
                dmain_vals=self.outlet_dmain_vals,
                surf="tip_surf",
                x_arr=x_t_arr,
                r_arr=r_t_arr,
                mid_pt_arr=mid_pt_t_arr,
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

        return x_arr, r_arr, mid_pt_arr

    def _outlet_domain_streamlines(self):
        """
        A straight line with constant theta taken from the theta of the blade
        camber at TE, and with the same number of sections as the spanwise blade
        profiles.
        """
        for span_frac, vals in self.blade_vals.items():
            x = vals["x_arr"][-1]
            r = vals["r_arr"][-1]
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
    ):
        """
        Parameters
        ----------
        dmain_dict:     Data dictionary storing corresponding boundary data of its domain.
        surf:           Surface name.
        x_arr:          Axial values from LE to TE (m).
        r_arr:          Radius values from LE to TE (m).
        mid_pt_arr:     Theta values at the mid point from LE to TE (rad).
        """
        dmain_vals[surf] = {
            "x_arr": x_arr,
            "r_arr": r_arr,
            "mid_pt_arr": mid_pt_arr,
        }

    def finalise_design_values(self, hooks: Hooks | None = None) -> None:
        """
        Apply blade/splitters edges trims and load all the necessary data into
        the self.imp_design_vals.
        """
        self._finalise_blade_profilesl(hooks=hooks)
        self._finalise_splitters_profilesl(hooks=hooks)

    def _finalise_blade_profilesl(
        self,
        surf_trim_fac: float = 0.04,
        LE_trim_fac: float = 0.3,
        TE_trim_fac: float = 0.2,
        hooks: Hooks | None = None,
    ):
        """
        Apply LE/TE trims of the blade profile and reduces the
        resolution of the profile.
        """
        if hooks and hooks.on_loading:
            hooks.on_loading("Finalising blade profile")

        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None

        if stat_change:
            stat_change(
                f"{' ' * 4}Number of indices at each segments"
            )

        for span_frac, value in self.blade_vals.items():
            LE_SS = value["LE_SS"]
            LE_PS = value["LE_PS"]
            TE_SS = value["TE_SS"]
            TE_PS = value["TE_PS"]
            x_arr = value["x_arr"]
            r_arr = value["r_arr"]

            # LE/TE trims
            SS, PS = Blade.trim_LE(
                value["base_SS"],
                value["base_PS"],
                LE_SS=LE_SS,
                LE_PS=LE_PS,
            )
            SS, PS = Blade.trim_TE(
                SS,
                PS,
                TE_SS=TE_SS,
                TE_PS=TE_PS,
            )

            idx, idx_LE, idx_mid, idx_TE = (
                Blade.get_reduce_blade_profile_resolution_indices(
                    SS,
                    PS,
                    LE_SS=LE_SS,
                    LE_PS=LE_PS,
                    TE_SS=TE_SS,
                    TE_PS=TE_PS,
                    x_arr=x_arr,
                    r_arr=r_arr,
                    surf_trim_fac=surf_trim_fac,
                    LE_trim_fac=LE_trim_fac,
                    TE_trim_fac=TE_trim_fac,
                )
            )

            self.imp_design_vals["blade"][span_frac] = {
                "x_arr": x_arr[idx],
                "r_arr": r_arr[idx],
                "SS": SS[idx],
                "PS": PS[idx],
            }

            if stat_change:
                stat_change(
                    f"{' ' * 4}{' ' * 4}At span fraction = {span_frac}"
                )
                stat_change(
                    f"{' ' * 4}{' ' * 4}{' ' * 4}LE: {idx_LE}, Mid: {idx_mid}, TE: {idx_TE} Done."
                )

        if stat_change:
            stat_change("")

    def _finalise_splitters_profilesl(
        self,
        surf_trim_fac: float = 0.04,
        LE_trim_fac: float = 0.3,
        TE_trim_fac: float = 0.2,
        hooks: Hooks | None = None,
    ):
        if not self.splitter_vals:
            return

        # Splitter(s)
        for splitter_str, span_frac_config in self.splitter_vals.items():
            if hooks and hooks.on_loading:
                hooks.on_loading(f"Finalising splitter '{splitter_str}' profile")

            stat_change = (
                hooks.on_stat_change if hooks and hooks.on_stat_change else None
            )

            if stat_change:
                stat_change(
                    f"{' ' * 4}Number of indices at each segments"
                )

            self.imp_design_vals["splitters"][splitter_str] = {}

            for span_frac, config in span_frac_config.items():
                LE_SS = config["LE_SS"]
                LE_PS = config["LE_PS"]
                TE_SS = config["TE_SS"]
                TE_PS = config["TE_PS"]
                x_arr = config["x_arr"]
                r_arr = config["r_arr"]

                # LE/TE trims
                SS, PS = Blade.trim_LE(
                    config["base_SS"],
                    config["base_PS"],
                    LE_SS=LE_SS,
                    LE_PS=LE_PS,
                )
                SS, PS = Blade.trim_TE(
                    SS,
                    PS,
                    TE_SS=TE_SS,
                    TE_PS=TE_PS,
                )

                idx, idx_LE, idx_mid, idx_TE = (
                    Blade.get_reduce_blade_profile_resolution_indices(
                        SS,
                        PS,
                        LE_SS=LE_SS,
                        LE_PS=LE_PS,
                        TE_SS=TE_SS,
                        TE_PS=TE_PS,
                        x_arr=x_arr,
                        r_arr=r_arr,
                        surf_trim_fac=surf_trim_fac,
                        LE_trim_fac=LE_trim_fac,
                        TE_trim_fac=TE_trim_fac,
                    )
                )

                if stat_change:
                    stat_change(
                        f"{' ' * 4}{' ' * 4}At span fraction = {span_frac}"
                    )
                    stat_change(
                        f"{' ' * 4}{' ' * 4}{' ' * 4}LE: {idx_LE}, Mid: {idx_mid}, TE: {idx_TE} Done."
                    )

                self.imp_design_vals["splitters"][splitter_str][span_frac] = {}
                self.imp_design_vals["splitters"][splitter_str][span_frac] = {
                    "x_arr": x_arr[idx],
                    "r_arr": r_arr[idx],
                    "SS": SS[idx],
                    "PS": PS[idx],
                }

            if stat_change:
                stat_change("")

    def pre_process_design_values(self) -> None:
        """
        Retrieve all the values from created blade/splitter profile across span and
        sort value arrays by increasing span.
        """
        # Append to value list for every span fraction
        span_frac_list: list[float] = []
        x_arr_span: Array1DList = []
        r_arr_span: Array1DList = []
        SS_span: Array1DList = []
        PS_span: Array1DList = []

        for key, value in sorted(
            self.imp_design_vals["blade"].items(), key=lambda kv: float(kv[0])
        ):
            span_frac_list.append(float(key))
            x_arr_span.append(value["x_arr"])
            r_arr_span.append(value["r_arr"])
            SS_span.append(value["SS"])
            PS_span.append(value["PS"])

        span_frac_arr = np.array(span_frac_list, dtype=float)

        # Only useful for plotting spline spanwise
        self.imp_design_vals_ordered = (
            Blade.sort_blade_surface_lists_by_increasing_span(
                span_frac_arr=span_frac_arr,
                x_arr_span=x_arr_span,
                r_arr_span=r_arr_span,
                SS_span=SS_span,
                PS_span=PS_span,
            )
        )
