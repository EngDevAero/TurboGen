"""Contains command line interface display information."""

from src.impeller import (
    ImpellerDesign,
)
from src.helpers import Hooks

from src.constants.literal_types import RotationDirect
from src.constants.impeller_dict_types import (
    PlotSettings,
    DesignConstrains,
    BladeSpanFrac,
)


class Interface:

    @staticmethod
    def show_banner(hooks: Hooks | None = None):
        if not (hooks and hooks.on_stat_change):
            return
        stat_change = hooks.on_stat_change
        stat_change(f"{'-'*80}")
        stat_change(r" __________   __ ____ ______  ____  ______ _______ _    __  ")
        stat_change(r" \__   __/ |  | |  _  \  _  \/ __ \/  ____\| ____/  \   | \ ")
        stat_change(r"    | |  | |  | | |_/ / |_/ / |  | | / ___ | |___  _ \  | | ")
        stat_change(r"    | |  | |  | |    /|  _ || |  | | | \_ \| ____/ |\ \ | | ")
        stat_change(r"    | |  | \__/ | |\ \| |_\ \ |__| / \___| | |___  | \ \| | ")
        stat_change(r"    |_|   \____/|_| \_\_____/\____/\______/|_____/_|  \___/ ")
        stat_change(r"                                                            ")
        stat_change(f"{'-'*80}")
        stat_change("")

    @staticmethod
    def show_design_constrains(
        design_constrains: DesignConstrains,
        hooks: Hooks | None = None,
    ):
        if not (hooks and hooks.on_stat_change):
            return

        stat_change = hooks.on_stat_change
        meridional_curves = design_constrains["meridional_curves"]
        blade = design_constrains["blade"]
        inlet = design_constrains["inlet"]
        outlet = design_constrains["outlet"]

        stat_change(f"MERIDIONAL CURVES")
        stat_change(f"{' '*4}Resolution          : {meridional_curves['res']}")
        stat_change(f"{' '*4}Hub at inlet (m)    : {meridional_curves['pt_h1']}")
        stat_change(f"{' '*4}Hub at outlet (m)   : {meridional_curves['pt_h2']}")
        stat_change(f"{' '*4}Shroud at inlet (m) : {meridional_curves['pt_s1']}")
        stat_change(f"{' '*4}Shroud at outlet (m): {meridional_curves['pt_s2']}")
        stat_change("")
        stat_change(f"INLET DOMAIN")
        stat_change(f"{' '*4}length (m): {inlet['l']}")
        stat_change(f"{' '*4}Resolution: {inlet['res']}")
        stat_change("")
        stat_change(f"OUTLET DOMAIN")
        stat_change(f"{' '*4}length (m): {inlet['l']}")
        stat_change(f"{' '*4}Resolution: {inlet['res']}")
        stat_change("")
        stat_change(f"BLADE")
        stat_change(f"{' '*4}Number of blades : {blade['n_blades']}")
        stat_change(f"{' '*4}Tip clearance (m): {blade.get('tip_clrance', 'None')}")
        stat_change(f"{' '*4}Theta direction  : {blade['theta_direct']}")
        stat_change("")

    @staticmethod
    def show_blade_span_fraction_setups(
        blade_span_frac: BladeSpanFrac,
        hooks: Hooks | None = None,
    ):
        if not (hooks and hooks.on_stat_change):
            return

        stat_change = hooks.on_stat_change

        for span_frac, config in blade_span_frac.items():
            beta = config["beta"]
            t_b = config["t_b"]
            blade_prof = config["blade_prof"]

            stat_change(f"BLADE SPAN FRACTION AT {float(span_frac)}")

            if beta["distrib"] == "bspline":
                stat_change(
                    f"{' '*4}Beta distribution     : {beta['deg']} degrees B-spline"
                )
            else:
                stat_change(f"{' '*4}Beta distribution     : Constant")

            if t_b["distrib"] == "bspline":
                stat_change(
                    f"{' '*4}Thickness distribution: {t_b['deg']} degrees B-spline"
                )
            else:
                stat_change(f"{' '*4}Thickness distribution: Constant")

            stat_change("")

    @staticmethod
    def show_info(
        design_constrains: DesignConstrains,
        blade_span_frac: BladeSpanFrac,
        hooks: Hooks | None = None,
    ):
        if hooks and hooks.on_stat_change:
            Interface.show_banner(hooks=hooks)
            Interface.show_design_constrains(design_constrains, hooks=hooks)
            Interface.show_blade_span_fraction_setups(blade_span_frac, hooks=hooks)
            hooks.on_stat_change(f"{'-'*80}")
            hooks.on_stat_change("")
