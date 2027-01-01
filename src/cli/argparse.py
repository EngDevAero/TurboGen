from pathlib import Path
import matplotlib.pyplot as plt
import argparse

from .interface import Interface

from src.helpers import Hooks, validate_config_setups
from src.read_config import ReadConfig
from src.run_sequences import RunSequences


class ArgParse:
    @staticmethod
    def create_parser() -> argparse.ArgumentParser:
        parser = argparse.ArgumentParser()

        def _run_args():
            # Run current directory
            parser.add_argument(
                "-r",
                "--run",
                action="store_true",
                help="Run TurboGen, must be in the config directory",
            )

            # Run config directory
            parser.add_argument(
                "-c",
                "--config",
                type=str,
                default=None,
                metavar=("PATH/TO/DIRECTORY"),
                help="Run the calculations in the specified directory",
            )

            # Single passage calculations
            parser.add_argument(
                "--single-pass",
                action="store_true",
                help="Create the single passage",
            )

            # Full impeller calculations
            parser.add_argument(
                "--full-impeller",
                action="store_true",
                help="Create the full impeller",
            )

            # Create solids
            parser.add_argument(
                "--solids",
                action="store_true",
                help="Create components solids",
            )

            # Override error
            parser.add_argument(
                "--override",
                action="store_true",
                help="Override configuration files validations",
            )

        def _blade_frac_args():
            # Specify span fractions
            parser.add_argument(
                "--span-frac",
                type=float,
                nargs="+",
                metavar=("SPAN_FRACTION"),
                help="Specify span fraction(s)",
            )

            # Specify stream fractions
            parser.add_argument(
                "--stream-frac",
                type=float,
                nargs="+",
                metavar=("STREAM_FRACTION"),
                help="Specify streamwise fraction(s)",
            )

        def _plot_args():
            # Meridional profile
            parser.add_argument(
                "--plot-meridional",
                action="store_true",
                help="Plot the meridional profile",
            )

            # Angle distribution
            parser.add_argument(
                "--plot-ang-distrib",
                action="store_true",
                help="Plot the blade's angle distributions",
            )

            # Thickness distribution
            parser.add_argument(
                "--plot-tb-distrib",
                action="store_true",
                help="Plot blade thickness distribution",
            )

            # Blade profile
            parser.add_argument(
                "--plot-blade-prof",
                action="store_true",
                help="Plot blade profile",
            )

            # Blade cascade
            parser.add_argument(
                "--plot-blade-cascade",
                action="store_true",
                help="Plot blade cascade",
            )

            # All
            parser.add_argument(
                "--plot-all",
                action="store_true",
                help="Plot all design profiles",
            )

            # Save plots
            parser.add_argument(
                "--save-plots",
                action="store_true",
                help="Save all plotted figures",
            )

        def _preview_args():
            # Preview with PyVista
            parser.add_argument(
                "-p",
                "--preview",
                action="store_true",
                help="Preview created geometries",
            )

            # Show edges
            parser.add_argument(
                "--edges",
                action="store_true",
                help="Show edges in preview",
            )

        def _export_args():
            # Export single passage for mesh
            parser.add_argument(
                "--export-for-mesh",
                action="store_true",
                help="Export single passage as STEP file that is ready for meshing",
            )

            # Specify output filename
            parser.add_argument(
                "-o",
                "--out",
                type=str,
                default=None,
                metavar=("FILENAME"),
                help="Specify filename",
            )

        _run_args()
        _blade_frac_args()
        _plot_args()
        _preview_args()
        _export_args()

        return parser

    @staticmethod
    def build_parser(hooks: Hooks | None = None) -> None:
        """Parser arguments for running the programme."""
        error = hooks.on_error if hooks and hooks.on_error else None

        parser = ArgParse.create_parser()
        args = parser.parse_args()
        dir = None

        # Set parameters directory with either '--run' or '--config'
        if args.run and args.config:
            if error:
                error(f"{args.run.name} and {args.config.name} cannot be ran together")
            return
        if args.run:
            dir = Path.cwd()
        if args.config:
            dir = args.config
        if not dir:
            return

        # Initialise
        design_constrains, blade_span_frac, splitters_span_frac, paths = (
            ReadConfig.get_setup_config(dir)
        )

        Interface.show_info(design_constrains, blade_span_frac, hooks=hooks)

        # Validations
        if args.override:
            if hooks and hooks.on_warning:
                hooks.on_warning("Overrode configuration files validations\n")
        else:
            validate_config_setups(
                design_constrains,
                blade_span_frac,
                splitters_span_frac,
                paths[0],
                paths[1],
                paths[2],
                hooks=hooks,
            )

        # Plots
        plot_meridional = args.plot_meridional if args.plot_meridional else False
        plot_ang_distrib = args.plot_ang_distrib if args.plot_ang_distrib else False
        plot_t_b_distrib = args.plot_tb_distrib if args.plot_tb_distrib else False
        plot_blade_prof = args.plot_blade_prof if args.plot_blade_prof else False
        plot_blade_cascade = (
            args.plot_blade_cascade if args.plot_blade_cascade else False
        )
        plot_all = args.plot_all if args.plot_all else False
        save = args.save_plots if args.save_plots else False

        # 2D parameters
        span_frac_list = args.span_frac if args.span_frac else None
        imp_design = RunSequences.get_calc_2D_parameters(
            design_constrains,
            blade_span_frac,
            splitters_span_frac,
            plot_meridional=plot_meridional,
            plot_ang_distrib=plot_ang_distrib,
            plot_t_b_distrib=plot_t_b_distrib,
            plot_blade_prof=plot_blade_prof,
            plot_blade_cascade=plot_blade_cascade,
            plot_all=plot_all,
            span_frac_list=span_frac_list,
            save=save,
            hooks=hooks,
        )

        # 3D parameters
        stream_frac_list = args.stream_frac if args.stream_frac else None
        imp_design = RunSequences.get_calc_3D_parameters(
            imp_design,
            stream_frac_list=stream_frac_list,
            save=save,
            hooks=hooks,
        )

        plt.show()

        # Downstream arguments
        args_single_pass = args.single_pass
        args_full_impeller = args.full_impeller
        args_solids = args.solids
        args_export_for_mesh = args.export_for_mesh
        args_out = args.out
        args_preview = bool(args.preview)
        args_edges = bool(args.edges)

        # '--single-pass' flag not given, no single passage faces created.
        if error and not args_single_pass:
            if args_full_impeller:
                error(
                    "Failed to create full impeller: single passage faces are "
                    "required to create the full impeller, use "
                    "'--single-pass' to create single passage faces"
                )

            if args_solids:
                error(
                    "Failed to create single passage solids: single passage faces "
                    "are required to create the solids, use '--single-pass' to "
                    "create single passage faces"
                )

            if args_export_for_mesh and not args_solids:
                error(
                    "Failed to export single passage solid: single passage solids "
                    "are required for exporting, use '--solids' to create single "
                    "passage solids"
                )

        # BREP modelling
        if args_single_pass:
            # Single passage / Full impeller faces
            brep_modelling = RunSequences.get_brep_single_passage_faces(
                imp_design,
                preview=args_preview,
                show_edges=args_edges,
                hooks=hooks,
            )
            if args_full_impeller:
                # Optional: for preview only, does not effect downstream calculations.
                brep_modelling = RunSequences.get_brep_full_impeller_faces(
                    brep_modelling,
                    design_constrains,
                    preview=args_preview,
                    show_edges=args_edges,
                    hooks=hooks,
                )

            # Single passage / Full impeller solids
            if args_solids:
                brep_modelling = RunSequences.get_brep_single_passage_solids(
                    brep_modelling,
                    preview=args_preview,
                    show_edges=args_edges,
                    hooks=hooks,
                )

                # Export single passage solid for meshing
                if args_export_for_mesh:
                    file_name = args_out
                    brep_modelling.export_for_mesh(file_name, hooks=hooks)
