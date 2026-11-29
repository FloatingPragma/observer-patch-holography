"""Draw a fresh, separate experimental enrollment by the published procedure."""

import argparse
import hashlib
import json
from pathlib import Path
import secrets


def draw(design):
    size = 3 * 20 * 4**202
    bits = size.bit_length()
    mask = (1 << bits) - 1
    records = []
    accepted = 0
    while accepted < 32:
        raw = secrets.token_bytes((bits + 7) // 8)
        index = int.from_bytes(raw, "big") & mask
        fits = index < size
        records.append({"b": raw.hex(), "v": str(index) if fits else None})
        accepted += fits
    return {
        "protocol_sha256": hashlib.sha256(design.read_bytes()).hexdigest(),
        "level": 202,
        "population": str(size),
        "bits": bits,
        "draws": records,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_output_path", type=Path)
    arg = p.parse_args()
    with arg.new_output_path.open("x") as output:
        json.dump(
            draw(Path(__file__).resolve().with_name("DESIGN.md")), output, indent=1
        )
        output.write("\n")
