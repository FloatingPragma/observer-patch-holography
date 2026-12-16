"""Replay the registered comparisons on the prepared contact and four complete spheres."""

import argparse
import json
from pathlib import Path

from ..reciprocal_seam import engine
from ..reciprocal_seam_v4 import source
from . import NAME, checks, spheres

HERE = Path(__file__).resolve().parent


def rounded(value):
    """Keep platform-level differences in matrix exponentials outside the stored digits."""
    if isinstance(value, float):
        return round(value, 11)
    if isinstance(value, list):
        return list(map(rounded, value))
    if isinstance(value, dict):
        return {k: rounded(v) for k, v in value.items()}
    return value


def verify(path, result, write):
    payload = json.dumps(rounded(result), indent=2) + "\n"
    if write:
        path.write_text(payload, encoding="utf-8")
    if payload != path.read_text(encoding="utf-8"):
        raise ValueError(f"{path.name} differs from replay")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument(
        "--write", action="store_true", help="regenerate both local receipts"
    )
    modes.add_argument(
        "--check", action="store_true", help="compare all registered readings"
    )
    modes.add_argument(
        "--observer", type=int, help="read one home on the selected complete sphere"
    )
    ap.add_argument(
        "--full", action="store_true", help="include all four complete spheres"
    )
    ap.add_argument(
        "--mounted",
        action="store_true",
        help="authenticate the mounted source manifests",
    )
    ap.add_argument(
        "--collider",
        type=Path,
        help="compare the three native files in each level directory",
    )
    ap.add_argument(
        "--level", type=int, choices=range(1, 5), default=1, help="for --observer"
    )
    args = ap.parse_args(argv)
    if not __debug__:
        ap.error("Assertions are part of these replay checks")
    if args.observer is not None:
        if args.full or args.collider:
            ap.error("--observer reads a single preparation")
        board = spheres.preparation(args.level, args.mounted)
        rows, v, e, _ = spheres.sharp_pass(board)
        ports, loads, _, _ = spheres.measured(board, rows, v, e)
        home = spheres.public_home(board, rows, e, args.observer)
        home["seal_version"] = engine.observer_journal(ports, loads, args.observer)[
            "seal_version"
        ]
        print(json.dumps(home, indent=2))
        return 0
    result = checks.run()
    result["chart"] = source.check_chart(args.mounted)
    verify(HERE / "readings.json", result, args.write)
    print(
        f"{NAME} verified {result['local']['columns']} joint input columns and {result['delivery']['probabilities']} booked detector probabilities."
    )
    if args.full or args.write or args.check or args.collider or args.mounted:
        boards = spheres.run(args.mounted, args.collider)
        verify(HERE / "spheres.json", boards, args.write)
        for item in boards["spheres"]:
            t = item["sharp"]
            print(
                f"Level {item['level']}  {item['holders']} homes, {t['equal_strict_odd_abstained'][1]} strict repairs, {t['residual_strict']} strict pairs left, {t['appointment_status'][1]} granted appointments."
            )
    return 0
