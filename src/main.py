from typing import Sequence
import matplotlib.pyplot as plt
import numpy as np
import json
from pathlib import Path

from src.impeller import (
    ImpellerDesign,
    ImpellerGeneration,
    BREPModelling,
)
from src.cli import Interface
from src.helpers import BladePlots3D, Hooks

from src.read_config import read_setup_dir
from src.constants.literal_types import RotationDirect
from src.constants.impeller_dict_types import (
    PlotSettings,
    DesignConstrains,
    BladeSpanFrac,
)

from src.cli import build_parser


hooks = Hooks(
    on_loading=lambda msg: print(f"{msg}..."),
    on_stat_change=lambda msg: print(msg),
    on_warning=lambda msg: print(f"Warning: {msg}"),
    on_error=lambda msg: print(f"Error: {msg}"),
)
build_parser(hooks=hooks)


# design_constrains, blade_span_frac = read_setup_dir("src/parameters")
# 
# 
# plt_settings = PlotSettings(grid_dens=10)
# 
# # Initialise design
# imp_design = ImpellerDesign(
#     design_constrains=design_constrains,
#     blade_span_frac=blade_span_frac,
# )
# 
# 
# def show_info(hooks: Hooks | None = None):
#     if hooks and hooks.on_stat_change:
#         Interface.show_banner(hooks=hooks)
#         Interface.show_design_constrains(design_constrains, hooks=hooks)
#         Interface.show_blade_span_fraction_setups(blade_span_frac, hooks=hooks)
#         hooks.on_stat_change(f"{'-'*80}")
#         hooks.on_stat_change("")
# 
# 
# # Plots
# def plot_2D(
#     span_frac: float = 0.5,
#     stream_frac_list: Sequence[float] = (0.1, 0.5, 0.9),
#     hooks: Hooks | None = None,
# ):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Plotting 2D figures")
# 
#     imp_design.plot_meridional_profiles()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Meridional profile Done.")
# 
#     imp_design.plot_angle_distribution(span_frac)
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(
#             f"{" "*4}Blade's angle distributions at span fraction = {span_frac} Done."
#         )
# 
#     imp_design.plot_blade_profile(span_frac)
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(
#             f"{" "*4}Blade profile at span fraction = {span_frac} Done."
#         )
# 
#     imp_gen.plot_spline_spanwise(res=imp_design.res, stream_frac_list=stream_frac_list)
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(
#             f"{" "*4}Spanwise splines at stream fraction = {stream_frac_list} Done."
#         )
# 
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change("")
# 
# 
# def plot_3D(hooks: Hooks | None = None):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Plotting 3D figures")
# 
#     axes_lim = BladePlots3D.get_axes_limit(pts=init_pts)
# 
#     imp_gen.plot_impeller(axes_lim, linewidth=1, single_passage=True)
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Single passage Done.")
# 
#     imp_gen.plot_impeller(
#         axes_lim,
#         linewidth=1,
#         shroud_wall=False,
#         inlet_shroud_wall=False,
#         outlet_shroud_wall=False,
#         tip_surf=False,
#         inlet_tip_surf=False,
#         outlet_tip_surf=False,
#     )
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Full impeller Done.")
# 
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change("")
# 
# 
# show_info(hooks=hooks)
# 
# 
# # Design
# def boundary_domain_values(imp_design: ImpellerDesign, hooks: Hooks | None = None):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Calculating boundary domain values")
#     stat_change = hooks.on_stat_change if hooks and hooks.on_stat_change else None
# 
#     imp_design.blade_passage_domain_values()
#     stat_change(f"{" "*4}Blade passage domain Done.") if stat_change else None
# 
#     imp_design.inlet_domain_values()
#     stat_change(f"{" "*4}Inlet domain Done.") if stat_change else None
# 
#     imp_design.outlet_domain_values()
#     stat_change(f"{" "*4}Outlet domain Done.") if stat_change else None
# 
#     stat_change("") if stat_change else None
# 
# 
# imp_design.blade_values_spanwise(hooks=hooks)
# boundary_domain_values(imp_design, hooks=hooks)
# 
# 
# # Generate 3D geometry
# imp_gen = ImpellerGeneration(
#     grid_dens=plt_settings.grid_dens,
#     theta_direct=imp_design.theta_direct,
#     n_blades=imp_design.n_blades,
#     blade_vals=imp_design.blade_vals,
#     d_periodic=imp_design.d_periodic,
# )
# 
# if hooks and hooks.on_loading:
#     hooks.on_loading("Processing design values for 3D geometry generation")
# imp_gen.pre_process_design_values()
# if hooks and hooks.on_stat_change:
#     hooks.on_stat_change(f"{" "*4}Done.\n")
# 
# method = "cubic"
# if hooks and hooks.on_loading:
#     hooks.on_loading(f"Creating spline across blade span using '{method}' method")
# imp_gen.spline_spanwise(method)
# if hooks and hooks.on_stat_change:
#     hooks.on_stat_change(f"{" "*4}Done.\n")
# 
# 
# def surfaces_coordinates(hooks: Hooks | None = None):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Calculating cylindrical coordinates")
# 
#     imp_gen.end_walls_coordinates(
#         blade_pass_dmain_vals=imp_design.blade_pass_dmain_vals,
#         inlet_dmain_vals=imp_design.inlet_dmain_vals,
#         outlet_dmain_vals=imp_design.outlet_dmain_vals,
#     )
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}End walls Done.")
# 
#     imp_gen.inlet_outlet_periodic_coordinates(
#         inlet_dmain_vals=imp_design.inlet_dmain_vals,
#         outlet_dmain_vals=imp_design.outlet_dmain_vals,
#         inlet_dmain_res=imp_design.outlet_dmain_res,
#         outlet_dmain_res=imp_design.outlet_dmain_res,
#     )
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Inlet/Outlet domain periodic Done.")
# 
#     imp_gen.inlet_outlet_faces()
#     imp_gen.shroud_inlet_outlet_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Inlet/Outlet faces Done.")
# 
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change("")
# 
# 
# surfaces_coordinates(hooks=hooks)
# imp_gen.convert_to_cartesian_3d(hooks=hooks)
# 
# 
# plot_2D(0.5, hooks=hooks)
# # plot_3D(hooks=hooks)
# plt.show()
# 
# # Run: uv run python -m ocp_viewer
# brep_modelling = BREPModelling(
#     imp_design_vals=imp_gen.imp_design_vals,
#     d_periodic=imp_design.d_periodic,
#     theta_direct=imp_design.theta_direct,
# )
# brep_modelling.load_splines(
#     imp_design.blade_vals,
#     imp_design.blade_pass_dmain_vals,
#     imp_design.inlet_dmain_vals,
#     imp_design.outlet_dmain_vals,
#     imp_design.inlet_dmain_stlines,
#     imp_design.outlet_dmain_stlines,
#     hooks=hooks,
# )
# 
# 
# def single_passage_faces(hooks: Hooks | None = None):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Creating faces for a single passage")
# 
#     brep_modelling.end_wall_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}End walls Done.")
# 
#     brep_modelling.blade_surface_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Blade surface Done.")
# 
#     brep_modelling.inlet_domain_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Inlet domain Done.")
# 
#     brep_modelling.outlet_domain_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Outlet domain Done.")
# 
#     brep_modelling.periodic_faces()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Periodic boundaries Done.")
# 
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change("")
# 
# 
# def single_passage_solids(hooks: Hooks | None = None):
#     if hooks and hooks.on_loading:
#         hooks.on_loading("Creating solids for single passage")
# 
#     brep_modelling.shroud_inlet_domain_solid()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Inlet domain's shroud domain Done.")
# 
#     brep_modelling.shroud_outlet_domain_solid()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Outlet domain's shroud domain Done.")
# 
#     brep_modelling.shroud_blade_passage_domain_solid()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Blade passage's shroud domain Done.")
# 
#     brep_modelling.main_passage_domain_solid()
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change(f"{" "*4}Main passage Done.")
# 
#     if hooks and hooks.on_stat_change:
#         hooks.on_stat_change("")
# 
# 
# # single_passage_faces(hooks=hooks)
# # single_passage_solids(hooks=hooks)
# #
# # if hooks and hooks.on_loading:
# #     hooks.on_loading("Grouping all single passage solids")
# # solids = brep_modelling.group_all_solids()
# # if hooks and hooks.on_stat_change:
# #     hooks.on_stat_change(f"{" "*4}Done.\n")
# #
# # brep_modelling.show_component(solids)
# 
# # full_imp = brep_modelling.full_impeller_surfaces(n_blades, periodic_passage)
# # brep_modelling.export_for_mesh("periodic_passage.step", hooks=hooks)
