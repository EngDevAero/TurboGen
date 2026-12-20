from pathlib import Path
import matplotlib.pyplot as plt
import argparse

from src.helpers import Hooks
from src.read_config import read_setup_dir
from .interface import Interface
from src.impeller import ImpellerDesign, ImpellerGeneration
from src.run_sequences import RunSequences


def build_parser(hooks: Hooks | None = None) -> None:
    parser = _create_parser()
    args = parser.parse_args()

    # Get current working directory
    if args.run and args.config:
        if hooks and hooks.on_error:
            hooks.on_error(
                f"{args.run.name} and {args.config.name} cannot be ran together"
            )
        return
    dir = Path.cwd() if args.run else None
    dir = args.config if args.config else None

    if dir:
        design_constrains, blade_span_frac = read_setup_dir(dir)
        Interface.show_info(design_constrains, blade_span_frac, hooks=hooks)

        imp_design = RunSequences.get_calc_2D_parameters(
            design_constrains,
            blade_span_frac,
            plot=args.plot_design_profs if args.plot_design_profs else False,
            span_frac_list=args.span_frac if args.span_frac else None,
            hooks=hooks,
        )

        imp_gen = RunSequences.get_calc_3D_parameters(
            imp_design,
            plot_check_span_wise=(
                args.plot_check_spanwise if args.plot_check_spanwise else False
            ),
            plot_single_pass=(
                args.plot_single_pass if args.plot_single_pass else False
            ),
            plot_full_imp=args.plot_full if args.plot_full else False,
            stream_frac_list=args.stream_frac if args.stream_frac else None,
            hooks=hooks,
        )

        plt.show()

        return
        brep_modelling = RunSequences.get_brep_single_passage_faces(
            imp_design, imp_gen, hooks=hooks
        )
        brep_modelling = RunSequences.get_brep_single_passage_solids(
            brep_modelling, hooks=hooks
        )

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
        help="Read config directory",
    )

    parser.add_argument(
        "--span-frac",
        type=float,
        nargs="+",
        help="Specify span fraction(s)",
    )

    parser.add_argument(
        "--stream-frac",
        type=float,
        nargs="+",
        help="Specify streamwise fraction(s)",
    )

    parser.add_argument(
        "--plot-design-profs",
        action="store_true",
        # nargs="+",
        help="Plot design profiles",
    )

    parser.add_argument(
        "--plot-check-spanwise",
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
        # nargs="+",
        help="Plot full impeller geometry",
    )

    parser.add_argument(
        "--export",
        "-e",
        nargs=1,
        help="Export component as STEP file",
    )

    parser.add_argument(
        "--out",
        "-o",
        nargs=1,
        help="Set file name",
    )

    return parser
