import matplotlib.pyplot as plt
import numpy as np

from src.impeller import (
    InitialMeridionalPoints,
    InitialBladeValues,
    ImpellerDesign,
    ImpellerGeneration,
    PlotSettings,
    BREPModelling,
)
from src.helpers import BladePlots3D, Hooks

# Design inputs
n_blades = 11
init_pts = InitialMeridionalPoints(
    pt_h1=(0.0, 0.02),
    pt_h2=(0.04, 0.065),
    pt_s1=(0.0, 0.04),
    pt_s2=(0.032, 0.065),
)
init_blade = InitialBladeValues(t_B=0.003, n_blades=n_blades)
plt_settings = PlotSettings(blade_profile_res=500, grid_dens=10)
tip_clrance = 0.001
theta_direct = -1
span_frac_list = [0, 0.25, 0.5, 0.75, 1]
i_pt_LE = 13
i_pt_TE = 100

hooks = Hooks(
    on_loading=lambda msg: print(f"{msg}..."),
    on_stat_change=lambda msg: print(msg),
    on_warning=lambda msg: print(f"Warning: {msg}"),
    on_error=lambda msg: print(f"Error: {msg}"),
)


# Design
def boundary_domain_values(imp_design: ImpellerDesign, hooks: Hooks | None = None):
    imp_design.blade_passage_domain_values(hooks=hooks)
    imp_design.inlet_domain_values(hooks=hooks)
    imp_design.outlet_domain_values(hooks=hooks)


imp_design = ImpellerDesign(
    init_pts=init_pts,
    init_blade=init_blade,
    tip_clrance=tip_clrance,
    l_inlet=0.01,
    l_outlet=0.02,
)
imp_design.blade_values_spanwise(span_frac_list, hooks=hooks)
boundary_domain_values(imp_design, hooks=hooks)

# Generate 3D geometry
imp_gen = ImpellerGeneration(
    grid_dens=plt_settings.grid_dens,
    theta_direct=theta_direct,
    n_blades=n_blades,
    blade_vals=imp_design.blade_vals,
    d_periodic=imp_design.d_periodic,
)
imp_gen.pre_process_design_values(hooks=hooks)
imp_gen.spline_spanwise(hooks=hooks)
imp_gen.domain_boundaries(
    blade_pass_dmain_vals=imp_design.blade_pass_dmain_vals,
    inlet_dmain_vals=imp_design.inlet_dmain_vals,
    outlet_dmain_vals=imp_design.outlet_dmain_vals,
    hooks=hooks,
)
imp_gen.inlet_outlet_periodic_boundaries(
    inlet_dmain_vals=imp_design.inlet_dmain_vals,
    outlet_dmain_vals=imp_design.outlet_dmain_vals,
    inlet_dmain_res=imp_design.outlet_dmain_res,
    outlet_dmain_res=imp_design.outlet_dmain_res,
    hooks=hooks,
)
imp_gen.inlet_outlet_faces(hooks=hooks)
imp_gen.shroud_inlet_outlet_faces(hooks=hooks)
imp_gen.convert_to_cartesian_3d(hooks=hooks)

# Plots
axes_lim = BladePlots3D.get_axes_limit(pts=init_pts)
imp_design.plot_meridional_profiles(hooks=hooks)
imp_design.plot_angle_distribution(0.5, hooks=hooks)
imp_design.plot_blade_profile(0.5, hooks=hooks)
imp_gen.plot_spline_spanwise(res=imp_design.res, hooks=hooks)
imp_gen.plot_impeller(axes_lim, linewidth=1, single_passage=True, hooks=hooks)
imp_gen.plot_impeller(
    axes_lim,
    linewidth=1,
    shroud_wall=False,
    inlet_shroud_wall=False,
    outlet_shroud_wall=False,
    tip_surf=False,
    inlet_tip_surf=False,
    outlet_tip_surf=False,
    hooks=hooks,
)
# plt.show()

# Run: uv run python -m ocp_viewer
brep_modelling = BREPModelling(
    imp_design_vals=imp_gen.imp_design_vals,
    d_periodic=imp_design.d_periodic,
    theta_direct=theta_direct,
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

brep_modelling.end_wall_surfaces(hooks=hooks)
brep_modelling.blade_surfaces(hooks=hooks)
brep_modelling.inlet_domain_faces(hooks=hooks)
brep_modelling.outlet_domain_faces(hooks=hooks)
brep_modelling.periodic_faces(hooks=hooks)

brep_modelling.shroud_inlet_domain_solid(hooks=hooks)
brep_modelling.shroud_outlet_domain_solid(hooks=hooks)
brep_modelling.shroud_blade_passage_domain_solid(hooks=hooks)
brep_modelling.main_passage_domain_solid(hooks=hooks)
solids = brep_modelling.group_all_solids(hooks=hooks)

# full_imp = brep_modelling.full_impeller_surfaces(n_blades, periodic_passage)
brep_modelling.show_component(solids)
# brep_modelling.show_component(full_imp)
# brep_modelling.export_component(faces, "periodic_passage.step")
# brep_modelling.export_component(solids, "periodic_passage.step")
# brep_modelling.export_for_mesh("periodic_passage.step", hooks=hooks)
