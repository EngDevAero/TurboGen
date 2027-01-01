# """Contains all validation functions."""
# 
# from typing import Literal
# 
# from src.constants.data_types import Array1D, Array1DList
# 
# from src.constants.impeller_dict_types.initial_setup import (
#     MeridionalCurves,
#     InletOutletParams,
#     BladeConstrains,
#     BladeSpanFrac,
#     BladeProfile,
#     CurveConfig,
# )
# 
# 
# class ValidateJSONValues:
#     @staticmethod
#     def is_integer(val) -> bool:
#         return isinstance(val, (int) or isinstance(val, bool))
# 
#     @staticmethod
#     def is_float(val) -> bool:
#         return isinstance(val, (int, float) or isinstance(val, bool))
# 
# 
# def is_arrays_resolution_match(
#     *arrays: Array1D | Array1DList,
#     res: int | None = None,
#     raise_err: bool = False,
# ) -> bool:
#     """
#     Raise error or return False if resolution does not match.
# 
#     Parameters
#     ----------
#     *arrays:   Any number of arrays to check for matching resolution.
#     res:       Correct resolution.
#     raise_err: Raise error or not.
#     """
#     if not res:
#         res = len(arrays[0])
# 
#     for array in arrays:
#         if len(array) != res:
#             if raise_err:
#                 raise ValueError("Array resolution does not match")
#             return False
#     return True
# 
# 
# def is_point(pt) -> bool:
#     """A 'Point' is a list contains only two floats."""
#     if not isinstance(pt, list) or len(pt) != 2:
#         return False
#     for val in pt:
#         if not ValidateJSONValues.is_float(val):
#             return False
#     return True
# 
# 
# def is_list_of_coordinates_valid(pts) -> bool:
#     """Check if the points matches the type for a list of 'Point'."""
#     for pt in pts:
#         if not isinstance(pt, list) or len(pt) != 2:
#             return False
#         valid = is_point(pt)
#         if not valid:
#             return False
#     return True
# 
# 
# class ValidateDesignConstrains:
#     @staticmethod
#     def is_meridional_curves_config_valid(
#         meridional_curves: MeridionalCurves | None, err_str: str
#     ):
#         if not meridional_curves:
#             raise TypeError(f"{err_str}: missing 'meridional_curves' section")
# 
#         for pt in ("pt_h1", "pt_h2", "pt_s1", "pt_s2"):
#             curr_pt = meridional_curves[pt]
#             valid = is_point(curr_pt)
#             if not valid:
#                 raise TypeError(
#                     f"{err_str}: "
#                     f"meridional curve point '{pt}' must be a"
#                     f"list of two floats, got {type(curr_pt)}"
#                 )
# 
#         res = meridional_curves["res"]
#         if not ValidateJSONValues.is_integer(res):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"meridional curve resolution 'res' must be an"
#                 f"integer, got '{res}'"
#             )
# 
#     @staticmethod
#     def is_inlet_outlet_config_valid(
#         inlet_outlet: InletOutletParams | None,
#         dmain_str: Literal["inlet", "outlet"],
#         err_str: str,
#     ):
#         if not inlet_outlet:
#             raise TypeError(f"{err_str}: missing '{dmain_str}' section")
# 
#         l_str = "l"
#         res_str = "res"
# 
#         l = inlet_outlet[l_str]
#         res = inlet_outlet[res_str]
# 
#         if not ValidateJSONValues.is_float(l):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{l_str}' in the '{dmain_str}' section must be a float, "
#                 f"got '{l}'"
#             )
# 
#         if not ValidateJSONValues.is_integer(res):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{res_str}' in the '{dmain_str}' section must be an"
#                 f"integer, got '{res}'"
#             )
# 
#     @staticmethod
#     def is_blade_config_valid(blade: BladeConstrains | None, err_str):
#         if not blade:
#             raise TypeError(f"{err_str}: missing 'blade' section")
# 
#         sect_str = "blade"
#         n_blades_str = "n_blades"
#         tip_clrance_str = "tip_clrance"
#         theta_direct_str = "theta_direct"
#         theta_start_str = "theta_start"
#         span_dens_str = "span_dens"
# 
#         n_blades = blade[n_blades_str]
#         tip_clrance = blade[tip_clrance_str]
#         theta_direct = blade[theta_direct_str]
#         theta_start = blade[theta_start_str]
#         span_dens = blade[span_dens_str]
# 
#         if not ValidateJSONValues.is_integer(n_blades):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{n_blades_str}' in the '{sect_str}' section must be an "
#                 f"integer, got '{n_blades}'"
#             )
# 
#         if not ValidateJSONValues.is_float(tip_clrance):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{tip_clrance_str}' in the '{sect_str}' section must be a "
#                 f"float, got '{tip_clrance}'"
#             )
# 
#         if theta_direct not in (1, -1):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{theta_direct_str}' in the '{sect_str}' section must be "
#                 f"either '1' or '-1', got '{theta_direct}'"
#             )
# 
#         if not ValidateJSONValues.is_float(theta_start):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{theta_start_str}' in the '{sect_str}' section must be a "
#                 f"float, got '{theta_start}'"
#             )
# 
#         if not ValidateJSONValues.is_integer(span_dens):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{span_dens_str}' in the '{sect_str}' section must be an "
#                 f"integer, got '{span_dens}'"
#             )
# 
# 
# class ValidateBladeSpanFrac:
#     @staticmethod
#     def is_current_blade_span_fraction_valid(
#         blade_span_frac_config: BladeSpanFrac | None, err_str: str
#     ):
#         if not blade_span_frac_config:
#             return
# 
#         for span_frac, config in blade_span_frac_config.items():
#             # Validate curves
#             for curve_str in ("beta", "t_b"):
#                 curve_config = config[curve_str]
#                 if not curve_config:
#                     raise TypeError(
#                         f"{err_str}: missing configuration for '{curve_str}'"
#                     )
#                 ValidateBladeSpanFrac._is_curve_config_valid(
#                     curve_config, span_frac, err_str
#                 )
# 
#             # Validate blade profile
#             if not config["blade_prof"]:
#                 raise TypeError(
#                     f"{err_str}: missing 'blade_prof' section at span fraction = '{span_frac}'"
#                 )
#             ValidateBladeSpanFrac._is_blade_profile_config_valid(
#                 config["blade_prof"], span_frac, err_str
#             )
# 
#     @staticmethod
#     def _is_curve_config_valid(curve_config: CurveConfig, span_frac: str, err_str: str):
#         distrib_str = "distrib"
#         val_str = "val"
#         ctrl_pts_str = "ctrl_pts"
#         constant_str = "constant"
#         bspline_str = "bspline"
# 
#         distrib = curve_config[distrib_str]
# 
#         if not distrib in (constant_str, bspline_str):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{distrib_str}' at span fraction = {span_frac} "
#                 f"must be either '{constant_str}' or '{bspline_str}', "
#                 f"got {distrib}"
#             )
# 
#         if distrib == "constant":
#             val = curve_config[val_str]
#             if not ValidateJSONValues.is_float(val):
#                 raise TypeError(
#                     f"{err_str}: "
#                     f"'{val_str}' at span fraction = {span_frac} "
#                     f"must be a float, got {val}"
#                 )
# 
#         if distrib == "bspline":
#             ctrl_pts = curve_config[ctrl_pts_str]
#             if not is_list_of_coordinates_valid(ctrl_pts):
#                 raise TypeError(
#                     f"{err_str}: "
#                     f"'{ctrl_pts_str}' at span fraction = {span_frac} "
#                     f"must be a list of list that contains "
#                     f"two float only, got {ctrl_pts}"
#                 )
# 
#     @staticmethod
#     def _is_blade_profile_config_valid(
#         blade_prof: BladeProfile, span_frac: str, err_str: str
#     ):
#         i_pt_LE_str = "i_pt_LE"
#         i_pt_TE_str = "i_pt_TE"
#         i_pt_LE = blade_prof[i_pt_LE_str]
#         i_pt_TE = blade_prof[i_pt_TE_str]
# 
#         if not i_pt_LE or not ValidateJSONValues.is_integer(i_pt_LE):
#             raise TypeError(
#                 f"{err_str}:"
#                 f" '{i_pt_LE_str}' at span fraction = {span_frac} "
#                 f"must be an integer, got {i_pt_LE}"
#             )
# 
#         if not i_pt_TE or not ValidateJSONValues.is_integer(i_pt_TE):
#             raise TypeError(
#                 f"{err_str}: "
#                 f"'{i_pt_TE_str}' at span fraction = {span_frac} "
#                 f"must be an integer, got {i_pt_TE}"
#             )
