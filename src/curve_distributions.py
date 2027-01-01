from scipy.integrate import cumulative_trapezoid
from typing import Literal, get_args
import numpy as np

from src.helpers.converters import UnitConverter
from src.helpers.curves import Curves, is_arrays_resolution_match

from src.constants.data_types import Array1D
from src.constants.impeller_dict_types import BladeConfigAtSpanFrac
from src.constants.literal_types import CurveTypes


class CurveDistributions:
    @staticmethod
    def get_array_distribution(
        blade_span_frac_config: BladeConfigAtSpanFrac,
        m_prime_arr: Array1D,
        res: int,
        curve: Literal["beta", "t_b"],
    ) -> Array1D:
        """
        Read the .json configuration file, construct and return the array for the curve.

        Parameters
        ----------
        blade_span_frac_config: Blade configuartion at current span fraction.
        m_prime_arr:            M-prime distribution array.
        res:                    Array resolution.
        curve:                  Specific the curve.
        """
        curr_curve = blade_span_frac_config[curve]
        distrib = curr_curve["distrib"]

        if distrib == "constant":
            val = curr_curve["val"]
            return CurveDistributions._get_constant_line_array(m_prime_arr, val)

        if distrib == "bspline":
            ctrl_pts = curr_curve["ctrl_pts"]
            if curve == "beta":
                return CurveDistributions._get_bspline_from_config(
                    UnitConverter.coordinate_list_deg_to_rad(ctrl_pts), m_prime_arr, res
                )
            return CurveDistributions._get_bspline_from_config(
                ctrl_pts, m_prime_arr, res
            )

        raise ValueError(
            f"Cannot create '{curve}' curve: 'distrib' must be in "
            f"{get_args(CurveTypes)}, got '{distrib}'"
        )

    @staticmethod
    def _get_constant_line_array(m_prime_arr: Array1D, val: float) -> Array1D:
        """Returns an array for the constant beta distribution values across M-Prime."""
        return np.full_like(m_prime_arr, val)

    @staticmethod
    def _get_bspline_from_config(
        ctrl_pts: list[list], m_prime_arr: Array1D, res: int
    ) -> Array1D:
        x_arr, y_arr = Curves.bspline_coordinates(ctrl_pts, res)
        m_norm = m_prime_arr / m_prime_arr[-1]
        return np.interp(m_norm, x_arr, y_arr)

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
