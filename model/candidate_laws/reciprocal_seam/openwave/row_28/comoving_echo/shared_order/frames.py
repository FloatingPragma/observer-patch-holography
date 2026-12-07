"""Re-express a recorded Level 202 causal diamond in two time-oriented frames."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
SOURCE = LAW / "observer_tests" / "causality"


def pinned(name, checksum):
    raw = (SOURCE / name).read_bytes()
    if sha256(raw).hexdigest() != checksum:
        raise ValueError(f"Record changed: {name}")
    return json.loads(raw)


def boost(point, velocity):
    # Both selected velocities give the same positive gamma of 5/4.
    t, x, y, z = point
    gamma = Q(5, 4)
    return gamma * (t - velocity * x), gamma * (x - velocity * t), y, z


def interval(a, b):
    dt, dx, dy, dz = (right - left for left, right in zip(a, b, strict=True))
    return dt, dt**2 - dx**2 - dy**2 - dz**2


def measure():
    base = pinned(
        "observer-past.json",
        "3b41b899997aff0ea2aab922dfdfc8c3d801d2f5000612e92c803dacd01c339d",
    )
    chart = pinned(
        "order-geometry.json",
        "f6c863db795786b64072fceb568de71f7e50166cd1552c70fab5886286e75d27",
    )
    release = pinned(
        "causal-reading.json",
        "6ebe7c0ba2715009ee041707c3d76c411e70e4b13c8bfe3169a72323e6e99339",
    )
    keys = [
        (node["owner_offset"], node["version"]) for node in base["display"]["nodes"]
    ]
    if [list(k) for k in keys] != chart["events_in_coordinate_order"]:
        raise ValueError("Coordinates and deposited histories have different events")
    witness = chart["nonplanar_order_witness"]
    points = [
        (
            *coord,
            witness["chosen_z_chart_units"]
            if key[0] == witness["owner_given_nonzero_z"]
            else 0,
        )
        for key, coord in zip(
            keys, chart["flat_two_space_one_time_coordinates_t_x_y"], strict=True
        )
    ]
    # Transitive closure of the local interval, independent of placement.
    past = [set() for _ in keys]
    for a, b in sorted(base["display"]["covers"], key=lambda edge: keys[edge[1]][1]):
        if keys[a][1] >= keys[b][1]:
            raise ValueError("Backward or cyclic direct dependency")
        past[b].update(past[a], {a})
    home = base["center_offset"]
    target = witness["owner_given_nonzero_z"]
    a0, a1, b1 = (keys.index(k) for k in ((home, 0), (home, 1), (target, 1)))
    records = []
    for velocity in (Q(-3, 5), Q(3, 5)):
        changed = [boost(p, velocity) for p in points]
        causal = spacelike = 0
        for a, b in combinations(range(len(keys)), 2):
            dt, norm = interval(changed[a], changed[b])
            if interval(points[a], points[b])[1] != norm or norm == 0:
                raise ValueError(
                    "Lorentz interval changed or unexpected null separation"
                )
            if (norm > 0 and dt > 0) != (a in past[b]) or (norm > 0 and dt < 0) != (
                b in past[a]
            ):
                raise ValueError("Transformed causal relation differs from records")
            causal += int(norm > 0)
            spacelike += int(norm < 0)
        records.append(
            dict(
                velocity=str(velocity),
                ordered_pairs=causal,
                spacelike_pairs=spacelike,
                home_preparation_to_beacon_first_update=str(
                    changed[b1][0] - changed[a0][0]
                ),
                home_first_update_to_beacon_first_update=str(
                    changed[b1][0] - changed[a1][0]
                ),
            )
        )
    if not (
        Q(records[0]["home_first_update_to_beacon_first_update"])
        > 0
        > Q(records[1]["home_first_update_to_beacon_first_update"])
    ):
        raise ValueError("Spacelike coordinate-order reversal control failed")
    return dict(
        release=release["release"],
        manifest_sha256=release["manifest_sha256"],
        native_order_sha256=chart["source_order_uncompressed_sha256"],
        central_owner_offset=home,
        beacon_owner_offset=target,
        events=len(keys),
        frames=records,
        scope="Coordinate descriptions of a supplied nonplanar placement of the recorded order. No native velocity or clock calibration is inferred.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(), indent=2) + "\n"
    path = HERE / "frames.json"
    if args.write:
        path.write_text(output)
    elif path.read_text() != output:
        raise ValueError("Frame comparison changed")
    print("Verified both time-oriented descriptions against every recorded comparison.")
