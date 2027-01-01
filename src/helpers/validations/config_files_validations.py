"""Contains all validation functions for configuration files."""

from pathlib import Path
from typing import Literal

from ..hooks import Hooks
from .global_validations import (
    is_point,
    is_list_of_coordinates_valid,
    ValidateJSONValues,
)

from src.constants.impeller_dict_types.initial_setup import (
    DesignConstrains,
    MeridionalCurves,
    InletOutletParams,
    BladeConstrains,
    BladeSpanFrac,
    BladeProfile,
    BladeConfigAtSpanFrac,
    CurveConfig,
    SplitterConfigAtSpanFrac,
    SplitterSettings,
    AllSplitters,
)


def validate_config_setups(
    design_constrains: DesignConstrains,
    blade_span_frac: BladeSpanFrac,
    all_splitter: AllSplitters,
    design_constrains_path: Path,
    blade_span_frac_path: Path,
    splitter_blades_path: Path,
    hooks: Hooks | None = None,
):
    if hooks and hooks.on_loading:
        hooks.on_loading("Validating configuration files")

    ValidateDesignConstrains.validate_design_constrains(
        design_constrains, design_constrains_path
    )

    ValidateBladeSpanFrac.validate_blade_span_fraction(
        blade_span_frac, blade_span_frac_path
    )

    ValidateSplitterBlades.validate_all_splitter_configs(
        all_splitter, splitter_blades_path
    )
    if hooks and hooks.on_stat_change:
        hooks.on_stat_change(f"{' '*4}Done.\n")


class ValidateDesignConstrains:
    @staticmethod
    def validate_design_constrains(
        design_constrains: DesignConstrains,
        design_constrains_path: Path,
    ):
        design_constrains_err = f"Error in '{design_constrains_path}'"
        meridional_curves = design_constrains["meridional_curves"]
        inlet = design_constrains["inlet"]
        outlet = design_constrains["outlet"]
        blade = design_constrains["blade"]

        ValidateDesignConstrains._validate_meridional_curves_config(
            meridional_curves, design_constrains_err
        )
        ValidateDesignConstrains._validate_inlet_outlet_config(
            inlet, "inlet", design_constrains_err
        )
        ValidateDesignConstrains._validate_inlet_outlet_config(
            outlet, "outlet", design_constrains_err
        )
        ValidateDesignConstrains._validate_blade_config(blade, design_constrains_err)

    @staticmethod
    def _validate_meridional_curves_config(
        meridional_curves: MeridionalCurves | None, err_str: str
    ) -> None:
        if not meridional_curves:
            raise TypeError(f"{err_str}: missing 'meridional_curves' section")

        for pt in ("pt_h1", "pt_h2", "pt_s1", "pt_s2"):
            curr_pt = meridional_curves[pt]
            valid = is_point(curr_pt)
            if not valid:
                raise TypeError(
                    f"{err_str}: "
                    f"meridional curve point '{pt}' must be a"
                    f"list of two floats, got {type(curr_pt)}"
                )

        res = meridional_curves["res"]
        if not ValidateJSONValues.is_integer(res):
            raise TypeError(
                f"{err_str}: "
                f"meridional curve resolution 'res' must be an"
                f"integer, got '{res}'"
            )

    @staticmethod
    def _validate_inlet_outlet_config(
        inlet_outlet: InletOutletParams | None,
        dmain_str: Literal["inlet", "outlet"],
        err_str: str,
    ) -> None:
        if not inlet_outlet:
            raise TypeError(f"{err_str}: missing '{dmain_str}' section")

        l_str = "l"
        res_str = "res"

        l = inlet_outlet[l_str]
        res = inlet_outlet[res_str]

        if not ValidateJSONValues.is_float(l):
            raise TypeError(
                f"{err_str}: "
                f"'{l_str}' in the '{dmain_str}' section must be a float, "
                f"got '{l}'"
            )

        if not ValidateJSONValues.is_integer(res):
            raise TypeError(
                f"{err_str}: "
                f"'{res_str}' in the '{dmain_str}' section must be an"
                f"integer, got '{res}'"
            )

    @staticmethod
    def _validate_blade_config(blade: BladeConstrains | None, err_str) -> None:
        if not blade:
            raise TypeError(f"{err_str}: missing 'blade' section")

        sect_str = "blade"
        n_blades_str = "n_blades"
        tip_clrance_str = "tip_clrance"
        theta_direct_str = "theta_direct"
        theta_start_str = "theta_start"
        span_dens_str = "span_dens"

        n_blades = blade[n_blades_str]
        tip_clrance = blade[tip_clrance_str]
        theta_direct = blade[theta_direct_str]
        theta_start = blade[theta_start_str]
        span_dens = blade[span_dens_str]

        if not ValidateJSONValues.is_integer(n_blades):
            raise TypeError(
                f"{err_str}: "
                f"'{n_blades_str}' in the '{sect_str}' section must be an "
                f"integer, got '{n_blades}'"
            )

        if not ValidateJSONValues.is_float(tip_clrance):
            raise TypeError(
                f"{err_str}: "
                f"'{tip_clrance_str}' in the '{sect_str}' section must be a "
                f"float, got '{tip_clrance}'"
            )

        if theta_direct not in (1, -1):
            raise TypeError(
                f"{err_str}: "
                f"'{theta_direct_str}' in the '{sect_str}' section must be "
                f"either '1' or '-1', got '{theta_direct}'"
            )

        if not ValidateJSONValues.is_float(theta_start):
            raise TypeError(
                f"{err_str}: "
                f"'{theta_start_str}' in the '{sect_str}' section must be a "
                f"float, got '{theta_start}'"
            )

        if not ValidateJSONValues.is_integer(span_dens):
            raise TypeError(
                f"{err_str}: "
                f"'{span_dens_str}' in the '{sect_str}' section must be an "
                f"integer, got '{span_dens}'"
            )


class ValidateBladeSpanFrac:
    @staticmethod
    def validate_blade_span_fraction(
        blade_span_frac_config: BladeSpanFrac | None, blade_span_frac_path: Path
    ):
        if not blade_span_frac_config:
            return

        blade_span_frac_err = f"Error in {blade_span_frac_path}"

        for span_frac, blade_config in blade_span_frac_config.items():
            ValidateBladeSpanFrac._validate_current_blade_span_fraction(
                blade_config, span_frac, blade_span_frac_err
            )

    @staticmethod
    def _validate_current_blade_span_fraction(
        blade_config: BladeConfigAtSpanFrac, span_frac: str, err_str: str
    ) -> None:
        # Validate curves
        for curve_str in ("beta", "t_b"):
            curve_config = blade_config[curve_str]
            if not curve_config:
                raise TypeError(f"{err_str}: missing configuration for '{curve_str}'")
            ValidateBladeSpanFrac._validate_curve_config(
                curve_config, span_frac, err_str
            )

        # Validate blade profile
        if not blade_config["blade_prof"]:
            raise TypeError(
                f"{err_str}: missing 'blade_prof' section at span fraction = '{span_frac}'"
            )
        ValidateBladeSpanFrac._validate_blade_profile_config(
            blade_config["blade_prof"], span_frac, err_str
        )

    @staticmethod
    def _validate_curve_config(curve_config: CurveConfig, span_frac: str, err_str: str) -> None:
        distrib_str = "distrib"
        val_str = "val"
        ctrl_pts_str = "ctrl_pts"
        constant_str = "constant"
        bspline_str = "bspline"

        distrib = curve_config[distrib_str]

        if not distrib in (constant_str, bspline_str):
            raise TypeError(
                f"{err_str}: "
                f"'{distrib_str}' at span fraction = {span_frac} "
                f"must be either '{constant_str}' or '{bspline_str}', "
                f"got {distrib}"
            )

        if distrib == "constant":
            val = curve_config[val_str]
            if not ValidateJSONValues.is_float(val):
                raise TypeError(
                    f"{err_str}: "
                    f"'{val_str}' at span fraction = {span_frac} "
                    f"must be a float, got {val}"
                )

        if distrib == "bspline":
            ctrl_pts = curve_config[ctrl_pts_str]
            if not is_list_of_coordinates_valid(ctrl_pts):
                raise TypeError(
                    f"{err_str}: "
                    f"'{ctrl_pts_str}' at span fraction = {span_frac} "
                    f"must be a list of list that contains "
                    f"two float only, got {ctrl_pts}"
                )

    @staticmethod
    def _validate_blade_profile_config(
        blade_prof: BladeProfile, span_frac: str, err_str: str
    ) -> None:
        i_pt_LE_str = "i_pt_LE"
        i_pt_TE_str = "i_pt_TE"
        i_pt_LE = blade_prof[i_pt_LE_str]
        i_pt_TE = blade_prof[i_pt_TE_str]

        if not i_pt_LE or not ValidateJSONValues.is_integer(i_pt_LE):
            raise TypeError(
                f"{err_str}: "
                f"'{i_pt_LE_str}' at span fraction = {span_frac} "
                f"must be an integer, got {i_pt_LE}"
            )

        if not i_pt_TE or not ValidateJSONValues.is_integer(i_pt_TE):
            raise TypeError(
                f"{err_str}: "
                f"'{i_pt_TE_str}' at span fraction = {span_frac} "
                f"must be an integer, got {i_pt_TE}"
            )


class ValidateSplitterBlades:
    @staticmethod
    def validate_all_splitter_configs(
        all_splitter: AllSplitters, splitter_blades_path: Path
    ):
        # Splitters are optional
        if not all_splitter:
            return

        for splitter_str, config in all_splitter.items():
            err_str = f"Error in '{splitter_blades_path}/{splitter_str}.json'"
            span_frac_str = "span_frac"
            settings_str = "settings"

            settings = config[settings_str]
            splitter_span_frac = config[span_frac_str]

            if not settings:
                raise TypeError(f"{err_str}: '{settings_str}' missing")

            if not splitter_span_frac:
                raise TypeError(f"{err_str}: '{span_frac_str}' is missing")

            ValidateSplitterBlades._validate_settings(settings, err_str)

            for span_frac, span_frac_config in splitter_span_frac.items():
                ValidateSplitterBlades._validate_current_splitter_span_frac(
                    span_frac_config, span_frac, err_str
                )

    @staticmethod
    def _validate_settings(settings: SplitterSettings, err_str: str):
        offset_str = "offset"
        i_pt_str = "i_pt"

        offset = settings[offset_str]
        i_pt = settings[i_pt_str]

        if not offset or not ValidateJSONValues.is_float(offset):
            raise TypeError(f"{err_str}: '{offset_str}' must be a float, got {offset}")

        if not i_pt or not ValidateJSONValues.is_integer(i_pt):
            raise TypeError(f"{err_str}: '{i_pt_str}' must be an integer, got {i_pt}")

    @staticmethod
    def _validate_current_splitter_span_frac(
        splitter_span_frac: SplitterConfigAtSpanFrac, span_frac: str, err_str: str
    ):
        blade_prof_str = "blade_prof"
        blade_prof = splitter_span_frac[blade_prof_str]

        if not blade_prof:
            raise TypeError(
                f"{err_str}: "
                f"'{blade_prof_str}' at span fraction = {span_frac} is missing"
            )

        i_pt_LE_str = "i_pt_LE"
        i_pt_TE_str = "i_pt_TE"
        i_pt_LE = blade_prof[i_pt_LE_str]
        i_pt_TE = blade_prof[i_pt_TE_str]

        if not i_pt_LE or not ValidateJSONValues.is_integer(i_pt_LE):
            raise TypeError(
                f"{err_str}: "
                f"'{i_pt_LE_str}' at span fraction = {span_frac} "
                f"must be an integer, got {i_pt_LE}"
            )

        if not i_pt_TE or not ValidateJSONValues.is_integer(i_pt_TE):
            raise TypeError(
                f"{err_str}: "
                f"'{i_pt_TE_str}' at span fraction = {span_frac} "
                f"must be an integer, got {i_pt_TE}"
            )
