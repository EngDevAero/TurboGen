from src.helpers import Hooks
from src.cli import build_parser

hooks = Hooks(
    on_loading=lambda msg: print(f"{msg}..."),
    on_stat_change=lambda msg: print(msg),
    on_warning=lambda msg: print(f"Warning: {msg}"),
    on_error=lambda msg: print(f"Error: {msg}"),
)

# Run: uv run python -m ocp_viewer
build_parser(hooks=hooks)

# single_passage_faces(hooks=hooks)
# single_passage_solids(hooks=hooks)
#
# if hooks and hooks.on_loading:
#     hooks.on_loading("Grouping all single passage solids")
# solids = brep_modelling.group_all_solids()
# if hooks and hooks.on_stat_change:
#     hooks.on_stat_change(f"{" "*4}Done.\n")
#
# brep_modelling.show_component(solids)

# full_imp = brep_modelling.full_impeller_surfaces(n_blades, periodic_passage)
# brep_modelling.export_for_mesh("periodic_passage.step", hooks=hooks)
