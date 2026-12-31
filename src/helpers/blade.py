"""Blade geometry and angle distributions functions."""

from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.integrate import cumulative_trapezoid
from typing import Literal
import numpy as np
import numpy.typing as npt

from .curves import Curves

from .validations import is_arrays_resolution_match

from src.constants.data_types import Array1D, Array1DList, Array2D
from src.constants.impeller_dict_types import ImpGenVals


class Blade:
    @staticmethod
    def get_constant_beta_distribution(
        m_prime_arr: Array1D, beta: float = np.radians(20)
    ) -> Array1D:
        """Returns an array for the constant beta distribution values across M-Prime."""
        return np.full_like(m_prime_arr, beta)

    @staticmethod
    def get_theta_distribution_from_beta(
        m_prime_arr: Array1D,
        beta_arr: Array1D,
        theta_start: float,
    ) -> Array1D:
        """
        Compute all the theta values from beta, the calculated theta values represents
        the blade camber.

        Parameters
        ----------
        m_prime_arr: M-Prime from LE to TE.
        beta_arr:    Beta distribution from LE to TE (rad).
        theta_start: Theta at M-prime = 0 (rad).
        """
        res = len(beta_arr)
        is_arrays_resolution_match(m_prime_arr, res=res, raise_err=True)
        return theta_start + cumulative_trapezoid(
            np.tan(beta_arr), m_prime_arr, initial=0
        )

        theta_dtrib = []
        for i in range(res):
            theta = theta_start + np.tan(beta_arr[i]) * m_prime_arr[i]
            theta_dtrib.append(theta)
        return np.array(theta_dtrib)

    @staticmethod
    def get_constant_blade_thickness_distribution(
        m_prime_arr: Array1D, t_b: float
    ) -> Array1D:
        """Returns an array for the constant blade thickness values across M-Prime."""
        return np.full_like(m_prime_arr, t_b)

    @staticmethod
    def get_base_SS(
        m_prime_arr: Array1D,
        r_arr: Array1D,
        camber: Array1D,
        t_b_dtrib: Array1D,
    ) -> Array1D:
        """
        Compute the coordinates for the base profile of the suction surface.

        Parameters
        ----------
        m_prime_arr: M-Prime from LE to TE.
        r_arr:       Radius values from LE to TE (m).
        camber:      Camber line's theta values from LE to TE (rad).
        t_b_dtrib:   Blade thickness from LE to TE (m).
        """
        t_b_dtrib_from_camber = t_b_dtrib / (2 * r_arr)
        return Curves.offset_curve(
            m_prime_arr, camber, offset_dtrib=t_b_dtrib_from_camber
        )[1]

    @staticmethod
    def get_base_PS(
        m_prime_arr: Array1D,
        r_arr: Array1D,
        camber: Array1D,
        t_b_dtrib: Array1D,
    ) -> Array1D:
        """
        Compute the coordinates for the base profile of the Pressure surface where
        the LE and TE are NOT TRIMMED.

        Parameters
        ----------
        m_prime_arr: M-Prime from LE to TE.
        r_arr:       Radius values from LE to TE (m).
        camber:      Camber line's theta values from LE to TE (rad).
        t_b_dtrib:   Blade thickness from LE to TE (m).
        """
        t_b_dtrib_from_camber = -t_b_dtrib / (2 * r_arr)
        return Curves.offset_curve(
            m_prime_arr, camber, offset_dtrib=t_b_dtrib_from_camber
        )[1]

    @staticmethod
    def get_trimmed_LE(
        m_prime_arr: Array1D,
        camber: Array1D,
        SS: Array1D,
        PS: Array1D,
        i_pt: int,
    ) -> tuple[Array1D, Array1D]:
        """
        Compute the theta values of the leading edge of the base blade profile on both
        the suction surface and pressure surface, returns only the modified leading ss
        and ps theta values.

        Parameters
        ----------
        i_pt:        The point of M-Prime from the LE.
        SS:          Suction surface profile.
        PS:          Pressure surface profile.
        camber:      Camber line's theta values from LE to TE (rad).
        m_prime_arr: M-Prime from LE to TE.
        """
        is_arrays_resolution_match(SS, PS, camber, m_prime_arr, raise_err=True)
        m_prime_R = m_prime_arr[i_pt] - m_prime_arr[0]
        t_SS = SS[i_pt] - camber[i_pt]
        t_PS = PS[i_pt] - camber[i_pt]

        LE_SS = Curves.ellipse_tip_coordinates(
            x=m_prime_arr[:i_pt],
            y=camber[:i_pt],
            R=m_prime_R,
            R2=t_SS,
            tip_loc="front",
        )
        LE_PS = Curves.ellipse_tip_coordinates(
            x=m_prime_arr[:i_pt],
            y=camber[:i_pt],
            R=m_prime_R,
            R2=t_PS,
            tip_loc="front",
        )
        return LE_SS, LE_PS

    @staticmethod
    def get_trimmed_TE(
        m_prime_arr: Array1D,
        camber: Array1D,
        SS: Array1D,
        PS: Array1D,
        i_pt: int,
    ) -> tuple[Array1D, Array1D]:
        """
        Compute the theta values of the trailing edge of the base blade profile on both
        the suction surface and pressure surface, returns only the modified trailing ss
        and ps theta values.

        Parameters
        ----------
        i_pt:        The point of M-Prime from the LE.
        SS:          Suction surface profile.
        PS:          Pressure surface profile.
        camber:      Camber line's theta values from LE to TE (rad).
        m_prime_arr: M-Prime from LE to TE.
        """
        is_arrays_resolution_match(SS, PS, camber, m_prime_arr, raise_err=True)
        i_from_start = len(m_prime_arr) - i_pt
        m_prime_R = m_prime_arr[-1] - m_prime_arr[i_from_start - 1]
        t_SS = SS[i_from_start - 1] - camber[i_from_start - 1]
        t_PS = PS[i_from_start - 1] - camber[i_from_start - 1]

        TE_SS = Curves.ellipse_tip_coordinates(
            x=m_prime_arr[i_from_start:],
            y=camber[i_from_start:],
            R=m_prime_R,
            R2=t_SS,
            tip_loc="end",
        )
        TE_PS = Curves.ellipse_tip_coordinates(
            x=m_prime_arr[i_from_start:],
            y=camber[i_from_start:],
            R=m_prime_R,
            R2=t_PS,
            tip_loc="end",
        )
        return TE_SS, TE_PS

    @staticmethod
    def trim_LE(
        SS: Array1D,
        PS: Array1D,
        LE_SS: Array1D,
        LE_PS: Array1D,
    ):
        """
        Replace the leading edge theta values with the trimmed theta values
        on both suction and pressure surface.
        """
        is_arrays_resolution_match(LE_SS, LE_PS, raise_err=True)
        i_pt = len(LE_SS)
        SS = np.concatenate((LE_SS, SS[i_pt:]))
        PS = np.concatenate((LE_PS, PS[i_pt:]))
        return SS, PS

    @staticmethod
    def trim_TE(
        SS: Array1D,
        PS: Array1D,
        TE_SS: Array1D,
        TE_PS: Array1D,
    ):
        """
        Replace the trailing edge theta values with the trimmed theta values
        on both suction and pressure surface.
        """
        is_arrays_resolution_match(TE_SS, TE_PS, raise_err=True)
        i_from_start = len(SS) - len(TE_SS)
        SS = np.concatenate((SS[:i_from_start], TE_SS))
        PS = np.concatenate((PS[:i_from_start], TE_PS))
        return SS, PS

    @staticmethod
    def get_reduce_blade_profile_resolution_indices(
        SS: Array1D,
        PS: Array1D,
        LE_SS: Array1D,
        LE_PS: Array1D,
        TE_SS: Array1D,
        TE_PS: Array1D,
        x_arr: Array1D,
        r_arr: Array1D,
        surf_trim_fac: float,
        LE_trim_fac: float,
        TE_trim_fac: float,
    ) -> tuple[npt.NDArray, int, int, int]:
        is_arrays_resolution_match(LE_SS, LE_PS, raise_err=True)
        is_arrays_resolution_match(TE_SS, TE_PS, raise_err=True)

        # Sample here
        i_pt_surf = len(SS)
        i_pt_LE = len(LE_SS)
        i_pt_TE = len(TE_SS)
        i_pt_mid = i_pt_surf - i_pt_LE - i_pt_TE

        # Segment boundaries
        i_LE_end = i_pt_LE
        i_TE_start = i_pt_surf - i_pt_TE

        # Points to keep
        n_LE = max(2, int(round(i_pt_LE * LE_trim_fac)))
        n_mid = max(2, int(round(i_pt_mid * surf_trim_fac)))
        n_TE = max(2, int(round(i_pt_TE * TE_trim_fac)))

        # Indices for each segment
        idx_LE = np.linspace(0, i_LE_end - 1, n_LE, dtype=int)
        idx_mid = np.linspace(i_LE_end, i_TE_start - 1, n_mid, dtype=int)
        idx_TE = np.linspace(i_TE_start, i_pt_surf - 1, n_TE, dtype=int)

        return (
            np.unique(np.concatenate([idx_LE, idx_mid, idx_TE])),
            len(idx_LE),
            len(idx_mid),
            len(idx_TE),
        )

    @staticmethod
    def sort_blade_surface_lists_by_increasing_span(
        span_frac_arr: Array1D,
        x_arr_span: Array1DList,
        r_arr_span: Array1DList,
        # camber_span: Array1DList,
        SS_span: Array1DList,
        PS_span: Array1DList,
    ) -> ImpGenVals:
        """
        Sort the blade surface profile list and relevant blade data into
        increasing span fraction order.

        THE SURFACE LISTS MUST MATCH IT'S CORRESPONDING SPAN FRACTION LIST
        IN-ORDER TO SORT THE LISTS CORRECTLY.

        Parameters
        ----------
        span_frac_arr:          List of span fraction values.
        axial_arr_list:         Axial values across span (m).
        radial_arr_list:        Radial values across span (m).
        camber_arr_list:        Camber theta vales across span (rad).
        periodic_low_arr_span:  Periodic boundary negatively away from the camber.
        periodic_high_arr_span: Periodic boundary positvely away from the camber.
        SS_list:                SS theta values across span (rad).
        PS_list:                PS theta values across span (rad).
        """
        is_arrays_resolution_match(
            x_arr_span,
            r_arr_span,
            # camber_span,
            SS_span,
            PS_span,
            raise_err=True,
        )

        order = np.argsort(span_frac_arr)
        span_ordered = np.array(span_frac_arr, dtype=float)[order]
        axial_ordered = np.stack(x_arr_span)[order]
        radial_ordered = np.stack(r_arr_span)[order]
        # camber_ordered = np.stack(camber_span)[order]
        SS_ordered = np.stack(SS_span)[order]
        PS_ordered = np.stack(PS_span)[order]
        return {
            "span_dens": span_ordered,
            "x_arr_ordered": axial_ordered,
            "r_arr_ordered": radial_ordered,
            # "camber_ordered": camber_ordered,
            "SS_ordered": SS_ordered,
            "PS_ordered": PS_ordered,
        }

    @staticmethod
    def get_spanwise_density(span_arr: Array1D, n_pts: int) -> Array1D:
        """Create the density fraction array shared by every spline."""
        return np.linspace(span_arr[0], span_arr[-1], n_pts)

    @staticmethod
    def get_spline_across_span(
        span_dens: Array1D,
        span_ordered: Array1D,
        values_ordered: Array2D,
        n_pts: int,
        method: Literal["cubic", "pchip"],
    ) -> Array2D:
        """
        Construct splines across the span direction connecting all SS and PS
        blade profile smoothly.

        Parameters
        ----------
        span_dens:     Span length of every span section (m).
        ss_list:        List of suction surface theta values (rad).
        ps_list:        List of pressure surface theta values (rad).
        span_frac_list: List of span fraction values.
        n_pts:          Set number of points of the spline.
        method:         Either CubicSpline or PchipInterpolator.
        """
        if method == "cubic" and len(span_ordered) < 3:
            raise ValueError("Cubic spline needs at least 3 span fractions")
        if np.any(np.diff(span_ordered) <= 0):
            raise ValueError("'span_sort' must be strictly increasing")

        Interp = CubicSpline if method == "cubic" else PchipInterpolator
        return Interp(span_ordered, values_ordered, axis=0)(span_dens)
