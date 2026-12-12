"""Cross-check matter timing, directional responses and charge release."""

import argparse
from hashlib import sha256
import json

import numpy as np

from ....receipts import matches
from ..measure import clean
from .gradient import local, intervals, waves, TAGS
from .reader import acquire, HERE


def run(d):
    rows = {}
    for face, s in d["stations"].items():
        assert len(s["nearby"]) == 6
        tags = {str(q): local(s, q) for q in TAGS}
        rows[face] = dict(depth=s["depth"], tags=tags)
    phases = intervals(rows)
    theory = waves()

    # Open the held whole-sphere release only after the clock predictions.
    bank = (HERE.parent / "cone/measurements.json").read_bytes()
    cone = json.loads(bank)
    c = cone["spheres"][1]
    assert c["level"] == 4 and c["archive_sha256"] == d["archive_sha256"]
    assert c["manifest_sha256"] == d["manifest_sha256"]
    for f, z in rows.items():
        (ref,) = [v for v in c["readings"] if str(v["face"]) == f]
        assert ref["packet"] == d["stations"][f]["packet"]
        for q, v in z["tags"].items():
            motion = v["motion"]
            target = ref["tags"][q]
            residual = float(motion["inward"] - target["inward"])
            # The held bank has nine significant digits.
            assert abs(residual) < motion["rounding_bound"] + 5e-13
            assert np.isclose(
                1 / v["clocks"]["inverse_recoil"], target["mobility"], rtol=1e-8
            )
            v["held_inward"] = target["inward"]
            v["difference"] = residual
    for q, v in theory["tags"].items():
        target = cone["continuum"]["coefficient"][q]["inward"]
        assert abs(v["motion"] - target) < 1e-12
    return clean(
        dict(
            cone_sha256=sha256(bank).hexdigest(),
            stations=rows,
            pairs=phases,
            continuum=theory,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--acquire", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    if args.acquire:
        station_data = acquire()
        assert matches(HERE / "stations.json", station_data)
    else:
        station_data = json.loads((HERE / "stations.json").read_bytes())
    output = run(station_data)
    if args.verify:
        assert matches(HERE / "readings.json", output)
        print("Replayed material clock and directional echo predictions.")
    else:
        print(json.dumps(output, indent=2, allow_nan=False))
