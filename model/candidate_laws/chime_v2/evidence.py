"""Reproduce the further tests. Hash every additional raw input."""

from hashlib import sha256
import json
import argparse
from pathlib import Path
from . import channels, finite, static, pulse_read, relay

ROOT = Path(__file__).parent
OUTPUT = ROOT / "comparisons.json"


def hashes():
    return {
        p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest()
        for folder in ("channels_data", "static_data", "finite_data", "pulse_data")
        for p in sorted((ROOT / folder).glob("*"))
        if p.suffix in (".json", ".npz")
    }


def audit():
    return dict(
        payloads=hashes(),
        finite=finite.audit(),
        channels=channels.audit(),
        first_front=[static.audit(level) for level in range(4)],
        pulse=pulse_read.audit(),
        relay=relay.audit(),
        repeat=relay.audit(True),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not args.write and hashes() != json.loads(OUTPUT.read_text())["payloads"]:
        raise ValueError("changed receipts")
    results = audit()
    if args.write:
        OUTPUT.write_text(
            json.dumps(
                results,
                sort_keys=True,
                indent=2,
                allow_nan=False,
                default=lambda x: x.item(),
            )
            + "\n"
        )
    p = results["pulse"]
    for key in ["clock_q", "q_from_travel", "central_tick_ratio", "recorded_interval"]:
        print(key, p["measurements"][key], p["finite_forecast"][key])
    for row in results["relay"]["settings"]:
        print({k: v for k, v in row.items() if k != "flights"})


if __name__ == "__main__":
    main()
