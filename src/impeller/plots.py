import matplotlib.pyplot as plt
import numpy as np
from .design import ImpellerDesign

from src.helpers import MeridionalPlots, BladePlots2D, Blade, UnitConverter
from src.helpers.plots import set_theme

from src.constants.themes import Light_THEME, DARK_THEME
from src.constants.impeller_dict_types import BladeConfigAtSpanFrac


class ImpPlots:
    def __init__(self, imp_design: ImpellerDesign, dark_mode: bool = True):
        self.imp_design = imp_design

        self.pt_h1 = self.imp_design.pt_h1
        self.pt_h2 = self.imp_design.pt_h2
        self.pt_s1 = self.imp_design.pt_s1
        self.pt_s2 = self.imp_design.pt_s2

        self.blade_vals = self.imp_design.blade_vals
        self.inlet_dmain_vals = self.imp_design.inlet_dmain_vals
        self.blade_pass_dmain_vals = self.imp_design.blade_pass_dmain_vals
        self.outlet_dmain_vals = self.imp_design.outlet_dmain_vals

        self.imp_gen_val = self.imp_design.imp_gen_val

        self.theme = set_theme(dark_mode)

    def plot_meridional_profiles(
        self, save: bool = False
    ) -> str | None:
        fig, ax = plt.subplots()

        ax.axis("equal")
        ax.set_xlabel("x-axial (m)")
        ax.set_ylabel("Radius (m)")

        for key, value in self.blade_vals.items():
            if key == "1.0":
                MeridionalPlots.plot_meridional_contour(
                    x_arr=value["x_arr"],
                    r_arr=value["r_arr"],
                    ax=ax,
                    linestyle="solid",
                    linewidth=1,
                    color=self.theme["fg_primary"],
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
                    color=self.theme["fg_muted"],
                )

        # Hub wall
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.inlet_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.inlet_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.blade_pass_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.blade_pass_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.outlet_dmain_vals["hub_wall"]["x_arr"],
            r_arr=self.outlet_dmain_vals["hub_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )

        # Shroud wall
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.inlet_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.inlet_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.blade_pass_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.blade_pass_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )
        MeridionalPlots.plot_meridional_contour(
            x_arr=self.outlet_dmain_vals["shroud_wall"]["x_arr"],
            r_arr=self.outlet_dmain_vals["shroud_wall"]["r_arr"],
            ax=ax,
            linestyle="solid",
            linewidth=1.5,
            color=self.theme["fg_primary"],
        )

        # Inlet/Outlet
        MeridionalPlots.plot_inlet_normal(
            self.pt_h1,
            self.pt_s1,
            ax=ax,
            linestyle="solid",
            linewidth=1,
            color=self.theme["fg_secondary"],
        )
        MeridionalPlots.plot_outlet_normal(
            self.pt_h2,
            self.pt_s2,
            ax=ax,
            linestyle="solid",
            linewidth=1,
            color=self.theme["fg_secondary"],
        )

        # Axis
        MeridionalPlots.plot_meridional_component_axis(
            x_arr=self.blade_vals["0.0"]["x_arr"],
            ax=ax,
            linestyle="dashdot",
            linewidth=1,
            color=self.theme["fg_primary"],
        )

        ax.grid()

        if save:
            filename = "meridional_profile.png"
            fig.savefig(filename, facecolor=fig.get_facecolor())
            return filename

    def plot_angle_distribution(
        self,
        span_frac: float,
        blade_span_frac_config: BladeConfigAtSpanFrac,
        legend: bool = True,
        save: bool = False,
    ) -> str | None:
        fig, ax = plt.subplots()
        ax.set_title(f"Angle distributions at span fraction = {span_frac}")
        ax.set_xlabel("M-Prime (LE to TE)")
        ax.set_ylabel(r"Theta $\theta$ (deg)")

        span_frac_str = str(span_frac)
        imp_design = self.blade_vals[span_frac_str]

        beta = blade_span_frac_config["beta"]
        ctrl_pts = [[pt[0], np.radians(pt[1])] for pt in beta["ctrl_pts"]]

        BladePlots2D.plot_beta_distribution_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            beta_arr=imp_design["beta_arr"],
            span_frac=span_frac_str,
            ax=ax,
            color=self.theme["fg_primary"],
        )
        BladePlots2D.plot_blade_camber_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            camber=imp_design["camber"],
            span_frac=span_frac_str,
            ax=ax,
            color=self.theme["accent"],
        )
        BladePlots2D.plot_control_points(
            m_prime_arr=imp_design["m_prime_arr"],
            ctrl_pts=ctrl_pts,
            ax=ax,
            marker="x",
            linestyle="dotted",
            color=self.theme["highlight"],
        )

        ax.grid()
        if legend:
            fig.legend()

        if save:
            span_frac_str = str(span_frac).replace(".", "")
            filename = f"angle_distributions_at_{span_frac_str}.png"
            fig.savefig(filename, facecolor=fig.get_facecolor())
            return filename

    def plot_blade_thickness_curve(
        self,
        span_frac: float,
        blade_span_frac_config: BladeConfigAtSpanFrac,
        legend: bool = True,
        save: bool = False,
    ) -> str | None:
        fig, ax = plt.subplots()
        ax.set_title(f"Blade thickness at span fraction = {span_frac}")
        ax.set_xlabel("M-Prime (LE to TE)")
        ax.set_ylabel(r"Blade thickness $t_b$ (m)")

        span_frac_str = str(span_frac)
        imp_design = self.blade_vals[span_frac_str]
        t_b = blade_span_frac_config["t_b"]

        t_b = blade_span_frac_config["t_b"]
        ctrl_pts = [[pt[0], np.radians(pt[1])] for pt in t_b["ctrl_pts"]]

        BladePlots2D.plot_blade_thickness_at_span_fraction(
            m_prime_arr=imp_design["m_prime_arr"],
            t_b_arr=imp_design["t_b_dtrib"],
            span_frac=str(span_frac),
            ax=ax,
            color=self.theme["fg_primary"],
        )
        BladePlots2D.plot_control_points(
            m_prime_arr=imp_design["m_prime_arr"],
            ctrl_pts=ctrl_pts,
            ax=ax,
            marker="x",
            linestyle="dotted",
            color=self.theme["highlight"],
        )

        ax.grid()
        if legend:
            fig.legend()

        if save:
            span_frac_str = str(span_frac).replace(".", "")
            filename = f"blade_thickness_distribution_at_{span_frac_str}.png"
            fig.savefig(filename, facecolor=fig.get_facecolor())
            return filename

    def plot_blade_profile(
        self,
        span_frac: float,
        ang="deg",
        legend: bool = False,
        save: bool = False,
    ) -> str | None:
        fig, ax = plt.subplots()
        ax.set_title(f"Blade profile at span fraction = {span_frac}")
        ax.set_xlabel("M-Prime (LE to TE)")
        ax.set_ylabel(r"Theta $\theta$ (deg)")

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

        m_prime_arr = imp_design["m_prime_arr"]
        camber = imp_design["camber"]
        base_SS = imp_design["base_SS"]
        base_PS = imp_design["base_PS"]

        if ang == "deg":
            camber = UnitConverter.rad_to_deg(rad=camber)
            base_SS = UnitConverter.rad_to_deg(rad=base_SS)
            base_PS = UnitConverter.rad_to_deg(rad=base_PS)
            SS = UnitConverter.rad_to_deg(rad=SS)
            PS = UnitConverter.rad_to_deg(rad=PS)

        # Labels
        label_camber = f"Blade camber at span fraction = {span_frac}"
        label_base_SS = f"Suction surface base profile at span fraction = {span_frac}"
        label_base_PS = f"Pressure surface base profile at span fraction = {span_frac}"
        label_SS = f"Suction surface at span fraction = {span_frac}"
        label_PS = f"Pressure surface at span fraction = {span_frac}"

        # Plots
        ax.plot(
            m_prime_arr,
            camber,
            label=label_camber,
            linestyle=":",
            color=self.theme["fg_secondary"],
        )
        ax.plot(
            m_prime_arr,
            base_SS,
            label=label_base_SS,
            linestyle=":",
            color=self.theme["fg_secondary"],
        )
        ax.plot(
            m_prime_arr,
            base_PS,
            label=label_base_PS,
            linestyle=":",
            color=self.theme["fg_secondary"],
        )
        ax.plot(
            m_prime_arr,
            SS,
            label=label_SS,
            color=self.theme["fg_primary"],
        )
        ax.plot(
            m_prime_arr,
            PS,
            label=label_PS,
            color=self.theme["fg_primary"],
        )

        ax.grid()
        if legend:
            fig.legend()

        if save:
            span_frac_str = str(span_frac).replace(".", "")
            filename = f"blade_profile_at_{span_frac_str}.png"
            fig.savefig(filename, facecolor=fig.get_facecolor())
            return filename

    def plot_spline_spanwise(
        self,
        res: int,
        stream_frac_list: list[float] | None,
        ang="deg",
        save: bool = False,
    ) -> str | None:
        """
        Plot every span spline from hub to tip at the specified stream
        location.
        """
        fig, ax = plt.subplots()
        ax.set_xlabel("Span fraction")
        ax.set_ylabel(r"Theta $\theta$ (deg)")

        imp_design_vals_ordered = self.imp_design.imp_design_vals_ordered

        if stream_frac_list is None:
            stream_frac_list = [0.1, 0.5, 0.9]

        dens = self.imp_gen_val["span_dens"]
        span = imp_design_vals_ordered["span_dens"]
        SS_dens = self.imp_gen_val["SS_ordered"]
        PS_dens = self.imp_gen_val["PS_ordered"]
        SS = imp_design_vals_ordered["SS_ordered"]
        PS = imp_design_vals_ordered["PS_ordered"]

        if ang == "deg":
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

        ax.grid()
        fig.legend()

        if save:
            filename = "spline_spanwise.png"
            fig.savefig(filename, facecolor=fig.get_facecolor())
            return filename
