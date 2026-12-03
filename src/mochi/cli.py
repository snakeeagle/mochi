"""Command-line entry point for mochi."""

from __future__ import annotations

from argparse import REMAINDER, ArgumentParser
from collections.abc import Sequence

from mochi import __version__


def build_parser() -> ArgumentParser:
    """Build the command-line parser."""

    parser = ArgumentParser(
        prog="mochi",
        description="Rotary-compressor simulation utilities.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command")
    subparsers.add_parser("gui", help="launch the supporting motion visualization")
    bush = subparsers.add_parser(
        "bush-gui",
        help="launch the bush clearance / rotor chamber-side opening animation (coupled orbit)",
    )
    bush.add_argument("--gif", type=str, default=None, help="render a GIF to this path and exit")
    bush.add_argument("--cache", type=str, default=None, help="orbit .npz cache (load or write)")
    window = subparsers.add_parser(
        "window", help="vane-fixed observation window viewer (arguments passed through)"
    )
    window.add_argument("args", nargs=REMAINDER, help="passed to the window viewer")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command-line interface."""

    parser = build_parser()
    arguments = parser.parse_args(argv)
    if arguments.command == "gui":
        from mochi.gui import main as run_gui

        return run_gui()
    if arguments.command == "bush-gui":
        from mochi.film9.animation import run_bush_gui

        forward: list[str] = []
        if arguments.gif:
            forward += ["--gif", arguments.gif]
        if arguments.cache:
            forward += ["--cache", arguments.cache]
        return run_bush_gui(forward)
    if arguments.command == "window":
        from mochi.film9.animation import run_window_view

        return run_window_view(arguments.args)
    parser.print_help()
    return 0
