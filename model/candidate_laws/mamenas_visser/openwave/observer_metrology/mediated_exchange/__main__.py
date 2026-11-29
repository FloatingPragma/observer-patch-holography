"""Reproduce the complete native mediator acquisition and the spatial meters."""

import argparse
import json
from pathlib import Path
from ..booking_calibration.banks import encode
from . import instrument, rings, composition
from .headline import audit, signed


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    gate = instrument.run(mutate=args.mutate)
    for station in gate["stations"].values():
        standard = station["modes"]["balanced"]["preparations"]["left"]
        y, radius = signed(
            standard["terminal_plus_complement_other_live_unready"]["parity_Y"]
        )
        if y + radius >= -0.99:
            raise SystemExit(
                f"Balanced exchange rejected by the delivered parity clock, Y={y:.6f} +/- {radius:.6f}."
            )
    evidence = {"mediator": gate, "spatial": rings.run(gate)}
    evidence["composition"] = composition.moving_sources(
        gate, evidence["spatial"]["rings"]
    )
    output = encode(evidence)
    try:
        audit(json.loads(output))
    except ValueError as e:
        raise SystemExit(str(e)) from None
    fp = Path(__file__).with_name("RESULTS.json")
    if args.write:
        fp.write_text(output)
    elif args.mutate:
        raise RuntimeError("parked material passed the ordinary gate")
    elif output != fp.read_text():
        raise SystemExit("native exchange, routes or original outcomes differ")
    print(
        "Two live signed comparisons, shuttles, stationary work and three complete ring spectra reproduced."
    )


if __name__ == "__main__":
    main()
