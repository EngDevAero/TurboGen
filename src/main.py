from src.helpers import Hooks
from src.cli import ArgParse

if __name__ == "__main__":

    hooks = Hooks(
        on_loading=lambda msg: print(f"{msg}..."),
        on_stat_change=lambda msg: print(msg),
        on_warning=lambda msg: print(f"[Warning] {msg}"),
        on_error=lambda msg: print(f"[Error] {msg}"),
    )

    ArgParse.build_parser(hooks=hooks)
