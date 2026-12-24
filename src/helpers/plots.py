"""Contains all plot functions."""

from matplotlib import pyplot as plt
from typing import Literal
from matplotlib.lines import lineStyles
import numpy as np

from .converters import UnitConverter

from src.constants.data_types import (
    Array1D,
    Array2D,
    Array2DList,
    Point,
    Coords3D,
)
from src.constants.plot_types import (
    Figure2D,
    AxesFigure2D,
    FigComponents2D,
    Figure3D,
    AxesFigure3D,
    FigComponents3D,
)
from src.constants.themes import Light_THEME, DARK_THEME


def set_theme(dark_mode: bool):
    theme = DARK_THEME if dark_mode else Light_THEME

    plt.rcParams.update(
        {
            "figure.facecolor": theme["bg_primary"],
            "axes.facecolor": theme["bg_primary"],
            "axes.edgecolor": theme["axis"],
            "axes.labelcolor": theme["axis"],
            "xtick.color": theme["axis"],
            "ytick.color": theme["axis"],
            "text.color": theme["axis"],
            "grid.color": theme["gridline"],
            "legend.facecolor": theme["bg_surface"],
            "legend.edgecolor": theme["fg_secondary"],
            "savefig.facecolor": theme["fg_secondary"],
        }
    )
    return theme


class MeridionalPlots:
    """Meridional plots function and controls."""

    @staticmethod
    def create_meridional_figure(**line_kwargs) -> FigComponents2D:
        settings = {}
        settings.update(line_kwargs)

        fig, ax = plt.subplots()
        ax.axis("equal")
        ax.set_xlabel("x-axial (m)")
        ax.set_ylabel("Radius (m)")
        return fig, ax

    @staticmethod
    def plot_meridional_contour(
        x_arr: Array1D,
        r_arr: Array1D,
        ax: AxesFigure2D,
        **line_kwargs,
    ) -> None:
        """Plot the meridional contour (x, r) at a specified span fraction."""
        settings = {}
        settings.update(line_kwargs)

        ax.plot(x_arr, r_arr, **settings)

    @staticmethod
    def plot_meridional_component_axis(
        x_arr: Array1D,
        ax: AxesFigure2D,
        **line_kwargs,
    ) -> None:
        # Custom settings
        settings = {}
        settings.update(line_kwargs)

        axis_r = np.linspace(0, 0, len(x_arr))
        ax.plot(x_arr, axis_r, **settings)

    @staticmethod
    def plot_inlet_normal(
        pt_h1: Point,
        pt_s1: Point,
        ax: AxesFigure2D,
        **line_kwargs,
    ) -> None:
        # Custom settings
        settings = {}
        settings.update(line_kwargs)

        x = [pt_h1[0], pt_s1[0]]
        r = [pt_h1[1], pt_s1[1]]
        ax.plot(x, r, **settings)

    @staticmethod
    def plot_outlet_normal(
        pt_h2: Point,
        pt_s2: Point,
        ax: AxesFigure2D,
        **line_kwargs,
    ) -> None:
        # Custom settings
        settings = {}
        settings.update(line_kwargs)

        x = [pt_h2[0], pt_s2[0]]
        r = [pt_h2[1], pt_s2[1]]
        ax.plot(x, r, **settings)


class BladePlots2D:
    """Blade related plots (Angle distributions and profiles)."""

    @staticmethod
    def plot_control_points(
        m_prime_arr: Array1D,
        ctrl_pts: list[list],
        ax: AxesFigure2D,
        **line_kwargs,
    ):
        settings = {}
        settings.update(line_kwargs)

        m_prime = [pt[0] * m_prime_arr[-1] for pt in ctrl_pts]
        deg = [np.degrees(pt[1]) for pt in ctrl_pts]
        label = "B-spline control points"

        ax.plot(m_prime, deg, label=label, **settings)

    @staticmethod
    def plot_beta_distribution_at_span_fraction(
        m_prime_arr: Array1D,
        beta_arr: Array1D,
        span_frac: str,
        ax: AxesFigure2D,
        disp_beta_unit: Literal["deg", "rad"] = "deg",
        disp_chord_unit: Literal["m_prime"] = "m_prime",
        **line_kwargs,
    ) -> None:
        settings = {}
        settings.update(line_kwargs)

        # Unit convertion
        if disp_beta_unit == "deg":
            beta_arr = UnitConverter.rad_to_deg(rad=beta_arr)

        label = "Blade angle"
        ax.plot(m_prime_arr, beta_arr, label=label, **settings)

    @staticmethod
    def plot_blade_camber_at_span_fraction(
        m_prime_arr: Array1D,
        camber: Array1D,
        span_frac: str,
        ax: AxesFigure2D,
        disp_theta_unit: Literal["deg", "rad"] = "deg",
        disp_chord_unit: Literal["m_prime"] = "m_prime",
        **line_kwargs,
    ) -> None:
        settings = {}
        settings.update(line_kwargs)

        # Unit convertion
        if disp_theta_unit == "deg":
            camber = UnitConverter.rad_to_deg(rad=camber)

        label = "Blade camber"
        ax.plot(m_prime_arr, camber, label=label, **settings)

    @staticmethod
    def plot_blade_thickness_at_span_fraction(
        m_prime_arr: Array1D,
        t_b_arr: Array1D,
        span_frac: str,
        ax: AxesFigure2D,
        disp_chord_unit: Literal["m_prime"] = "m_prime",
        **line_kwargs,
    ) -> None:
        settings = {}
        settings.update(line_kwargs)

        label = r"Blade thickness $t_b$"
        ax.plot(m_prime_arr, t_b_arr, label=label, **settings)

    @staticmethod
    def plot_blade_span_spline(
        dens: Array1D,
        SS_dens: Array2D,
        PS_dens: Array2D,
        span: Array1D,
        SS: Array2D,
        PS: Array2D,
        res: int,
        stream_frac_list: list[float],
        ax: AxesFigure2D,
        disp_ang_unit: Literal["deg", "rad"] = "deg",
        **line_kwargs,
    ) -> None:
        """Plot the spanwise spline at a specified stream fraction."""
        settings = {}
        settings.update(line_kwargs)

        if disp_ang_unit == "deg":
            SS_dens = UnitConverter.rad_to_deg(rad=SS_dens)
            PS_dens = UnitConverter.rad_to_deg(rad=PS_dens)
            SS = UnitConverter.rad_to_deg(rad=SS)
            PS = UnitConverter.rad_to_deg(rad=PS)

        marker_SS = "s"
        marker_PS = "^"
        for k, stream_frac in enumerate(stream_frac_list):
            color = f"C{k}"
            label_SS = f"Suction surface at {stream_frac} streamline"
            label_PS = f"Pressure surface at {stream_frac} streamline"
            no_label = "_nolegend_"
            i = int(round(stream_frac * (res - 1)))  # Point on the streamline

            # Spline curves
            ax.plot(dens, SS_dens[:, i], linestyle="-", color=color, label=label_SS)
            ax.plot(dens, PS_dens[:, i], linestyle="--", color=color, label=label_PS)

            # Original sections
            ax.plot(
                span,
                SS[:, i],
                linestyle="",
                marker=marker_SS,
                color=color,
                label=no_label,
            )
            ax.plot(
                span,
                PS[:, i],
                linestyle="",
                marker=marker_PS,
                color=color,
                label=no_label,
            )

        label_og_SS = "Suction surface of the original blade profile"
        label_og_PS = "Pressure surface of the original blade profile"
        ax.plot([], [], linestyle="", marker=marker_SS, color="k", label=label_og_SS)
        ax.plot([], [], linestyle="", marker=marker_PS, color="k", label=label_og_PS)
