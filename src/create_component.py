from pprint import pprint
from ocp_viewer import show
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
from src.helpers import BladePlots3D

# Design inputs
n_blades = 11
init_pts = InitialMeridionalPoints(
    pt_h1=(0.0, 0.02),
    pt_h2=(0.04, 0.065),
    pt_s1=(0.0, 0.04),
    pt_s2=(0.032, 0.065),
)
init_blade = InitialBladeValues(t_B=0.003, n_blades=n_blades)
plt_settings = PlotSettings(blade_profile_res=100, grid_dens=10)
tip_clrance = 0.001
theta_direct = -1
span_frac_list = [0, 0.25, 0.5, 0.75, 1]
i_pt_LE = 3
i_pt_TE = 10


# Design
def boundary_domain_values(imp_design: ImpellerDesign):
    imp_design.blade_passage_domain_values()
    imp_design.inlet_domain_values()
    imp_design.outlet_domain_values()


imp_design = ImpellerDesign(
    init_pts=init_pts,
    init_blade=init_blade,
    tip_clrance=tip_clrance,
    l_inlet=0.01,
    l_outlet=0.02,
)
imp_design.blade_values_spanwise(span_frac_list)
boundary_domain_values(imp_design)

# Generate 3D geometry
imp_gen = ImpellerGeneration(
    grid_dens=plt_settings.grid_dens, theta_direct=theta_direct, imp_design=imp_design
)
imp_gen.pre_process_design_values()
imp_gen.spline_spanwise()
imp_gen.domain_boundaries()
# imp_gen.inlet_outlet_periodic_boundaries()
# imp_gen.inlet_outlet_surfaces()
imp_gen.convert_to_cartesian_3d()

# Plots
axes_lim = BladePlots3D.get_axes_limit(pts=init_pts)
# imp_design.plot_meridional_profiles()
# imp_design.plot_angle_distribution(0.5)
# imp_design.plot_blade_profile(0.5)
# imp_gen.plot_spline_spanwise(res=imp_design.res)
imp_gen.plot_impeller(
    axes_lim,
    single_passage=True,
)
# imp_gen.plot_impeller(
#     axes_lim,
#     shroud_wall=False,
#     inlet_shroud_wall=False,
#     outlet_shroud_wall=False,
#     tip_surf=False,
#     inlet_tip_surf=False,
#     outlet_tip_surf=False,
# )
plt.show()

# Run: uv run python -m ocp_viewer
brep_modelling = BREPModelling(
    imp_design=imp_design, imp_design_vals=imp_gen.imp_design_vals
)
brep_modelling.load_splines(theta_direct)
bdary_surfs = brep_modelling.boundary_surfaces()
blade_surfs = brep_modelling.blade_surfaces()
full_imp = brep_modelling.full_impeller_surfaces(n_blades)
show(full_imp)
show(bdary_surfs, blade_surfs)
