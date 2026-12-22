from pathlib import Path
import matplotlib.pyplot as plt
import argparse

from .interface import Interface

from src.helpers import Hooks
from src.read_config import read_setup_dir
from src.impeller import ImpellerDesign, ImpellerGeneration
from src.run_sequences import RunSequences

from src.constants.impeller_dict_types import DesignConstrains, BladeSpanFrac


def build_parser(hooks: Hooks | None = None) -> None:
    parser = _create_parser()
    args = parser.parse_args()
    dir = None

    if args.run and args.config:
        if hooks and hooks.on_error:
            hooks.on_error(
                f"{args.run.name} and {args.config.name} cannot be ran together"
            )
        return

    if args.run:
        dir = Path.cwd()
    if args.config:
        dir = args.config

    if dir:
        design_constrains, blade_span_frac = read_setup_dir(dir)
        Interface.show_info(design_constrains, blade_span_frac, hooks=hooks)

        plot = args.plot_design_profs if args.plot_design_profs else False
        span_frac_list = args.span_frac if args.span_frac else None
        imp_design = RunSequences.get_calc_2D_parameters(
            design_constrains,
            blade_span_frac,
            plot=plot,
            span_frac_list=span_frac_list,
            hooks=hooks,
        )
        plt.show()

        plot_check_span = args.plot_check_span if args.plot_check_span else False
        plot_single_pass = args.plot_single_pass if args.plot_single_pass else False
        plot_full_imp = args.plot_full if args.plot_full else False
        stream_frac_list = args.stream_frac if args.stream_frac else None
        imp_gen = RunSequences.get_calc_3D_parameters(
            imp_design,
            plot_check_span=plot_check_span,
            plot_single_pass=plot_single_pass,
            plot_full_imp=plot_full_imp,
            stream_frac_list=stream_frac_list,
            hooks=hooks,
        )
        plt.show()

        if args.create_single_pass:
            brep_modelling = RunSequences.get_brep_single_passage_faces(
                imp_design, imp_gen, hooks=hooks
            )
            brep_modelling = RunSequences.get_brep_single_passage_solids(
                brep_modelling, hooks=hooks
            )
            if args.export_for_mesh:
                file_name = args.out if args.out else None
                brep_modelling.export_for_mesh(file_name, hooks=hooks)

        return


def _create_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--run",
        "-r",
        action="store_true",
        help="Run TurboGen, must be in the config directory",
    )

    parser.add_argument(
        "--config",
        "-c",
        type=str,
        default=None,
        metavar=("PATH/TO/DIRECTORY"),
        help="Run the calculations in the specified directory",
    )

    parser.add_argument(
        "--span-frac",
        type=float,
        nargs="+",
        metavar=("SPAN_FRACTION"),
        help="Specify span fraction(s)",
    )

    parser.add_argument(
        "--stream-frac",
        type=float,
        nargs="+",
        metavar=("STREAM_FRACTION"),
        help="Specify streamwise fraction(s)",
    )

    parser.add_argument(
        "--plot-design-profs",
        action="store_true",
        help="Plot design profiles",
    )

    parser.add_argument(
        "--plot-check-span",
        action="store_true",
        help="Plot spline spanwise to check if it crosses through design points",
    )

    parser.add_argument(
        "--plot-single-pass",
        action="store_true",
        # nargs="+",
        help="Plot single passage geometry",
    )

    parser.add_argument(
        "--plot-full",
        action="store_true",
        help="Plot full impeller geometry",
    )

    parser.add_argument(
        "--create-single-pass",
        action="store_true",
        help="Create the single passage solid",
    )

    parser.add_argument(
        "--export-for-mesh",
        action="store_true",
        help="Export single passage as STEP file that is ready for meshing",
    )

    parser.add_argument(
        "--out",
        "-o",
        type=str,
        default=None,
        metavar=("FILENAME"),
        help="Specify filename",
    )

    return parser
