"""Command-line entry point for Taris (``taris`` / ``python -m taris``)."""

from __future__ import annotations

import argparse
import sys
from typing import Sequence

import taris


def _cmd_version(_args: argparse.Namespace) -> int:
    print(f"taris {taris.__version__}")
    return 0


def _cmd_info(_args: argparse.Namespace) -> int:
    print(f"Taris version : {taris.__version__}")
    print(f"Library ver   : {taris.version()}")
    has_gpu = taris.gpu_available()
    print(f"CUDA GPU      : {has_gpu}")
    if has_gpu:
        info = taris.gpu_device_info()
        print(f"  Device      : {info.get('name', 'unknown')} (SM {info.get('sm_major', '?')}.{info.get('sm_minor', '?')})")
        print(f"  VRAM (MiB)  : {info.get('vram_mb', '?')}")
    for pkg in ("ase", "h5py", "scipy", "PIL", "textual"):
        try:
            mod = __import__(pkg)
            ver = getattr(mod, "__version__", "installed")
        except ImportError:
            ver = "not installed"
        print(f"  {pkg:12s}: {ver}")
    return 0


def _cmd_tui(args: argparse.Namespace) -> int:
    try:
        from taris.tui import run_tui
    except ImportError:
        print('Optional TUI dependency missing. Install with: pip install "taris[tui]"', file=sys.stderr)
        return 1
    try:
        run_tui(structure_path=args.structure, preset=args.preset)
    except ImportError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="taris",
        description="Taris relativistic scattering, optical self-energy, and spectroscopy CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_ver = sub.add_parser("version", help="Print Taris version.")
    p_ver.set_defaults(func=_cmd_version)

    p_info = sub.add_parser("info", help="Print runtime, GPU, and optional dependency status.")
    p_info.set_defaults(func=_cmd_info)

    p_tui = sub.add_parser("tui", help='Launch the interactive Textual TUI (requires pip install "taris[tui]").')
    p_tui.add_argument("--structure", type=str, default=None, help="Optional structure file (.cif, .vasp, .extxyz, .json).")
    p_tui.add_argument(
        "--preset",
        choices=("ped", "xas", "leed", "aed"),
        default="ped",
        help="Initial spectroscopy preset (default: ped).",
    )
    p_tui.set_defaults(func=_cmd_tui)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
