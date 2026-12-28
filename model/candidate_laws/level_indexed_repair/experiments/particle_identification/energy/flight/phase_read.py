"""Read the two quadratures from station 2603's paid frames alone."""

import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run():
    archive = json.loads(gzip.decompress((HERE / "quadratures.json.gz").read_bytes()))
    decoded = {}
    count = 0
    for setup, fields in archive["readerPages"].items():
        decoded[setup] = {}
        for field, frames in fields.items():
            total = 0
            for i, pages in enumerate(frames):
                intake = []
                for p in pages:
                    intake.extend(
                        p["priority"][w - 3]
                        for w in bytes.fromhex(p["words"])
                        if w >= 3
                    )
                bit = {(2766, 2442, 2446): 1, (2442, 2766, 2446): 0}[tuple(intake)]
                total += bit << i
                count += 1
            decoded[setup][field] = total if total < 2**23 else total - 2**24
    ref = archive["report"]
    assert decoded == ref["decoded"] and count == ref["independentExposures"] == 144
    assert decoded["short/locked4"] == decoded["detour/locked4"]
    angle = lambda row: math.atan2(row["sine"], row["cosine"])
    assert (
        angle(decoded["short/local5"]) - angle(decoded["short/locked4"])
        == ref["localDwellPhaseChangeRadians"]
    )
    assert 2 * math.asin(math.sqrt(2) / (2 * (2**23 - 1))) == ref["phaseBoundRadians"]
    print("Flight: 144 independently received bits and both phase quadratures.")


if __name__ == "__main__":
    run()
