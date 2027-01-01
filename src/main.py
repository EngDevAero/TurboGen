from src.helpers import Hooks
from src.cli import ArgParse


def main() -> None:
    """
    Entry function, setup function hooks, and initialise
    command line interface parsers.
    """
    # Print to terminal
    hooks = Hooks(
        on_loading=lambda msg: print(f"{msg}..."),
        on_stat_change=lambda msg: print(msg),
        on_warning=lambda msg: print(f"[Warning] {msg}"),
        on_error=lambda msg: print(f"[Error] {msg}"),
    )

    # Command line interface
    ArgParse.build_parser(hooks=hooks)


if __name__ == "__main__":
    main()
