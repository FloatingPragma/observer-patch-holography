"""Audit the archived contacts, optionally rerunning the public service."""

import argparse
import json

from . import bounds, receipts


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--native",
        action="store_true",
        help="Repeat the three placements and live controls",
    )
    parser.add_argument(
        "--sweep", action="store_true", help="Also sweep previous grants and cold seeds"
    )
    args = parser.parse_args()
    bank = receipts.load()
    summary = receipts.analyze(bank)
    summary["separation_per_100000"] = {}
    summary["steady_flat_gamma_per_1000"] = {}
    for name, paths in bounds.menus(bank):
        lower = bounds.LIMITS[name]
        bounds.search(paths, lower)
        summary["separation_per_100000"][name] = [lower, lower + 1]
        summary["steady_flat_gamma_per_1000"][name] = int(
            bounds.gamma_floor(lower) * 1000
        )
    if args.native or args.sweep:
        from . import acquire, instruments, returns

        assert acquire.acquire() == bank
        summary["live"] = instruments.challenge()
        summary["three_payments"] = returns.replay()
    if args.sweep:
        summary["sweep"] = {
            f"{s}/{r}": instruments.sweep(s, r)
            for s, r in [(1477, 2), *((i, 1) for i in range(1477, 1485))]
        }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
