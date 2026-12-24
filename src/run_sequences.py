"""
Contains the sequences for calculating component parameters as some values are
required to be calculated prior the others.
"""

from pathlib import Path
from typing import Any

from src.impeller import ImpellerDesign, BREPModelling, ImpPlots, PreviewComponent
from src.read_config import read_setup_dir
from src.cli import Interface
from src.helpers import Hooks

from src.constants.impeller_dict_types import DesignConstrains, BladeSpanFrac


class RunSequences:

    @staticmethod
    def get_calc_2D_parameters(
        design_constrains: DesignConstrains,
        blade_span_frac: BladeSpanFrac,
        plot_meridional: bool = False,
        plot_ang_distrib: bool = False,
        plot_t_b_distrib: bool = False,
        plot_blade_prof: bool = False,
        plot_all: bool = False,
        span_frac_list: list[float] | None = None,
        save: bool = False,
        hooks: Hooks | None = None,
    ) -> ImpellerDesign:
        """
        Initialise the ImpellerDesign class, then calculate the 2D parameters
        of the impeller.
        """
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None
        imp_design = ImpellerDesign(design_constrains, blade_span_frac)

        imp_design.blade_values_spanwise(hooks=hooks)

        if hooks and hooks.on_loading:
            hooks.on_loading("Calculating boundary domain values")

        imp_design.blade_passage_domain_values()
        if stat_change:
            stat_change(f"{" "*4}Blade passage domain Done.")

        imp_design.inlet_domain_values()
        if stat_change:
            stat_change(f"{" "*4}Inlet domain Done.")

        imp_design.outlet_domain_values()
        if stat_change:
            stat_change(f"{" "*4}Outlet domain Done.")

        stat_change("") if stat_change else None

        imp_plots = ImpPlots(imp_design)
        if span_frac_list:
            for span_frac in span_frac_list:
                RunSequences.plot_design_profiles(
                    imp_plots,
                    blade_span_frac,
                    plot_meridional=plot_meridional,
                    plot_ang_distrib=plot_ang_distrib,
                    plot_t_b_distrib=plot_t_b_distrib,
                    plot_blade_prof=plot_blade_prof,
                    plot_all=plot_all,
                    span_frac=span_frac,
                    save=save,
                    hooks=hooks,
                )
        else:
            RunSequences.plot_design_profiles(
                imp_plots,
                blade_span_frac,
                plot_meridional=plot_meridional,
                plot_ang_distrib=plot_ang_distrib,
                plot_t_b_distrib=plot_t_b_distrib,
                plot_blade_prof=plot_blade_prof,
                plot_all=plot_all,
                save=save,
                hooks=hooks,
            )

        return imp_design

    @staticmethod
    def plot_design_profiles(
        imp_plots: ImpPlots,
        blade_span_frac: BladeSpanFrac,
        plot_meridional: bool,
        plot_ang_distrib: bool,
        plot_t_b_distrib: bool,
        plot_blade_prof: bool,
        plot_all: bool,
        span_frac: float = 0.5,
        save: bool = False,
        hooks: Hooks | None = None,
    ):
        """Plot 2D design values, requires the result of get_calc_2D_parameters()."""
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None
        if plot_all:
            plot_meridional = True
            plot_ang_distrib = True
            plot_t_b_distrib = True
            plot_blade_prof = True

        if hooks and hooks.on_loading:
            hooks.on_loading(f"Plotting 2D figures at span fraction = {span_frac}")

        if plot_meridional:
            filename = imp_plots.plot_meridional_profiles(save=save)
            if stat_change:
                stat_change(f"{' '*4}Meridional profile Done.")
                if filename:
                    stat_change(
                        f"{' '*4}Meridional profile figure has been saved as '{filename}'."
                    )

        if plot_ang_distrib:
            filename = imp_plots.plot_angle_distribution(
                span_frac, blade_span_frac[str(span_frac)], save=save
            )
            if stat_change:
                stat_change(f"{' '*4}Blade's angle distributions Done.")
                if filename:
                    stat_change(
                        f"{' '*4}Blade's angle distributions figure has been saved as '{filename}'."
                    )

        if plot_t_b_distrib:
            filename = imp_plots.plot_blade_thickness_curve(
                span_frac, blade_span_frac[str(span_frac)], save=save
            )
            if stat_change:
                stat_change(f"{' '*4}Blade's thickness distributions Done.")
                if filename:
                    stat_change(
                        f"{' '*4}Blade's thickness distributions figure has been saved as '{filename}'."
                    )

        if plot_blade_prof:
            filename = imp_plots.plot_blade_profile(span_frac, save=save)
            if stat_change:
                stat_change(f"{' '*4}Blade profile Done.")
                if filename:
                    stat_change(
                        f"{' '*4}Blade profile figure has been saved as '{filename}'."
                    )

        stat_change("") if stat_change else None

    @staticmethod
    def get_calc_3D_parameters(
        imp_design: ImpellerDesign,
        plot_check_span: bool = False,
        plot_single_pass: bool = False,
        plot_full_imp: bool = False,
        stream_frac_list: list[float] | None = None,
        save: bool = False,
        hooks: Hooks | None = None,
    ) -> ImpellerDesign:
        """
        Calculate the 3D parameters of the impeller.

        The results from get_calc_2D_parameters() is required before starting.
        """
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None
        imp_design.load_blade_design_values()

        def _process_values():
            if hooks and hooks.on_loading:
                hooks.on_loading("Processing design values for 3D geometry generation")
            stat_change = (
                hooks.on_stat_change if hooks and hooks.on_stat_change else None
            )

            imp_design.pre_process_design_values()
            if stat_change:
                stat_change(f"{' '*4}Done.\n")

            method = "cubic"
            if hooks and hooks.on_loading:
                hooks.on_loading(f"Creating spline spanwise: method = '{method}'")
            imp_design.spline_spanwise(method)
            if stat_change:
                stat_change(f"{' '*4}Done.\n")

        _process_values()

        if plot_check_span:
            imp_plots = ImpPlots(imp_design)
            RunSequences.plot_check_span_wise(
                imp_design, imp_plots, stream_frac_list, save=save, hooks=hooks
            )

        return imp_design

    @staticmethod
    def plot_check_span_wise(
        imp_design: ImpellerDesign,
        imp_plots: ImpPlots,
        stream_frac_list: list[float] | None,
        save: bool = False,
        hooks: Hooks | None = None,
    ):
        """
        Plot spline spanwise to check if they crosses onto all the design points
        requires the result of get_calc_2D_parameters() and get_calc_3D_parameters().
        """
        stream_frac_list = (
            [0.1, 0.5, 0.9] if stream_frac_list is None else stream_frac_list
        )
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None

        if hooks and hooks.on_loading:
            hooks.on_loading(
                f"Plotting spanwise splines at stream fraction = {stream_frac_list}"
            )

        filename = imp_plots.plot_spline_spanwise(
            res=imp_design.res, stream_frac_list=stream_frac_list, save=save
        )
        if stat_change:
            stat_change(f"{" "*4}Spanwise splines Done.")
            if filename:
                stat_change(f"{' '*4}Spline spanwise figure has been saved as '{filename}'.")
            stat_change("")

        stat_change("") if stat_change else None

    @staticmethod
    def get_brep_single_passage_faces(
        imp_design: ImpellerDesign,
        preview: bool = False,
        show_edges: bool = False,
        hooks: Hooks | None = None,
    ) -> BREPModelling:
        """
        Calculate convert the 3D parameters of the impeller into BREP faces.

        The results from get_calc_2D_parameters() and get_calc_3D_parameters()
        is required before starting.
        """
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None

        brep_modelling = BREPModelling(
            imp_design_vals=imp_design.imp_design_vals,
            d_periodic=imp_design.d_periodic,
            theta_direct=imp_design.theta_direct,
            tip_clrance=imp_design.tip_clrance,
            scale=1000,
        )
        brep_modelling.load_splines(
            imp_design.blade_vals,
            imp_design.blade_pass_dmain_vals,
            imp_design.inlet_dmain_vals,
            imp_design.outlet_dmain_vals,
            imp_design.inlet_dmain_stlines,
            imp_design.outlet_dmain_stlines,
            hooks=hooks,
        )

        if hooks and hooks.on_loading:
            hooks.on_loading("Creating faces for a single passage")

        brep_modelling.end_wall_faces()
        if stat_change:
            stat_change(f"{" "*4}End walls Done.")

        brep_modelling.blade_surface_faces()
        if stat_change:
            stat_change(f"{" "*4}Blade surface Done.")

        brep_modelling.inlet_domain_faces()
        if stat_change:
            stat_change(f"{" "*4}Inlet domain Done.")

        brep_modelling.outlet_domain_faces()
        if stat_change:
            stat_change(f"{" "*4}Outlet domain Done.")

        brep_modelling.periodic_faces()
        if stat_change:
            stat_change(f"{" "*4}Periodic boundaries Done.")

        stat_change("") if stat_change else None

        if preview:
            if hooks and hooks.on_loading:
                hooks.on_loading("Grouping all single passage faces")
            faces = brep_modelling.group_all_faces(
                get_blade_surfs=True,
                get_inlet_outlet_dmain=False,
                get_tip_surfs=True,
                get_shroud_surfs=True,
                get_periodic=False,
            )
            if stat_change:
                stat_change(f"{" "*4}Done.\n")

            preview_component = PreviewComponent()
            preview_component.preview_geometries(faces, show_edges)

        return brep_modelling

    @staticmethod
    def get_brep_full_impeller_faces(
        brep_modelling: BREPModelling,
        design_constrains: DesignConstrains,
        tip: bool = False,
        shroud: bool = False,
        preview: bool = False,
        show_edges: bool = False,
        hooks: Hooks | None = None,
    ) -> BREPModelling:
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None
        n_blades = design_constrains["blade"]["n_blades"]

        periodic_passage = brep_modelling.group_all_faces(
            get_blade_surfs=True,
            get_inlet_outlet_dmain=False,
            get_tip_surfs=tip,
            get_shroud_surfs=shroud,
            get_periodic=False,
        )
        full_imp = brep_modelling.full_impeller_surfaces(n_blades, periodic_passage)

        if preview:
            preview_component = PreviewComponent()
            preview_component.preview_geometries(full_imp, show_edges)

        return brep_modelling

    @staticmethod
    def get_brep_single_passage_solids(
        brep_modelling: BREPModelling,
        preview: bool = False,
        show_edges: bool = False,
        hooks: Hooks | None = None,
    ) -> BREPModelling:
        """
        Calculate combine the faces of the single passage to solids.

        The results from get_brep_single_passage_faces() is required
        before starting.
        """
        stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None

        if hooks and hooks.on_loading:
            hooks.on_loading("Creating solids for single passage")

        brep_modelling.shroud_inlet_domain_solid()
        if stat_change:
            stat_change(f"{" "*4}Inlet domain's shroud domain Done.")

        brep_modelling.shroud_outlet_domain_solid()
        if stat_change:
            stat_change(f"{" "*4}Outlet domain's shroud domain Done.")

        brep_modelling.shroud_blade_passage_domain_solid()
        if stat_change:
            stat_change(f"{" "*4}Blade passage's shroud domain Done.")

        brep_modelling.main_passage_domain_solid()
        if stat_change:
            stat_change(f"{" "*4}Main passage Done.")

        stat_change("") if stat_change else None

        if hooks and hooks.on_loading:
            hooks.on_loading("Grouping all single passage solids")
        solids = brep_modelling.group_all_solids()
        if stat_change:
            stat_change(f"{" "*4}Done.\n")

        if preview:
            preview_component = PreviewComponent()
            preview_component.preview_geometries(solids, show_edges)

        return brep_modelling
