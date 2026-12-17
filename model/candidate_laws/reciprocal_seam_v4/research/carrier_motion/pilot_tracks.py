"""Follow the same contact reports in two different measured geometries."""

import json

import numpy as np

from . import contact_walk as walk
from . import pilot_motion as motion
from . import pilot_reader as read
from . import pilot_space as space
from .registration import HERE, digest

NAMES = read.NAMES
LINKS = ("AB", "BC", "BF", "CD", "DE", "DG")


def differences(x):
    return np.stack([x[NAMES.index(j)] - x[NAMES.index(i)] for i, j in LINKS])


def common(p, x):
    """Compare scalar displacements. Work in the independent AB, BC, BF
    basis of the port reading. Each of its three directions occurs twice.
    """
    v = differences(x)
    assert abs(np.linalg.det(v[:3])) > 0.4
    assert np.max(abs(v[:3] - v[3:])) < 1e-12
    coord = x @ np.linalg.inv(v[:3])
    coord -= coord[0].copy()
    assert abs(coord - np.round(coord)).max() < 1e-12
    coord = np.round(coord).astype(int)
    # A signed response has zero net gradient at the inner three
    # sites. Compare the three balances on both sets of readings.
    lap = np.array(
        [[1, -3, 1, 0, 0, 1, 0], [0, 1, -2, 1, 0, 0, 0], [0, 0, 1, -3, 1, 0, 1]]
    )
    assert np.array_equal(lap @ p, np.zeros((3, 4)))
    assert np.array_equal(lap @ coord, [[-1, 1, 1], [1, -1, 0], [-1, 1, 1]])
    shared = coord @ np.array([1, 1, 0])
    signed = p[:, space.END.index("E")] - p[:, space.END.index("A")]
    assert np.array_equal(signed - signed[0], shared)
    return {
        "port_coefficients": coord.tolist(),
        "three_balances": (lap @ coord).tolist(),
        "common_scalar_from_A": shared.tolist(),
    }


def run():
    raw = walk.visit_clock.read()
    order = walk.programme(raw)
    clock = json.loads((HERE / "visit_clock.json").read_bytes())
    assert clock["visit_sha256"] == digest(walk.visit_clock.FILE)
    step = walk.visit_clock.read_times(
        clock["trials"][1]["paired_filters"], clock["phase_checks"]
    )
    tape = read.read()
    assert tape["manifest_sha256"] == raw["manifest_sha256"]
    assert tape["sites"] == raw["sites"]
    obs = read.contrasts(tape["calibration"], tape["attempts"])
    sites = []
    port = []
    measures = HERE / "walk_polarization.json"
    rates = json.loads(measures.read_bytes())["terminal"]
    for i, (team, pilot) in enumerate(zip(walk.BANKS, walk.PILOTS, strict=True)):
        # A and B use disjoint calibrations and different frames.
        u, _, _ = read.recover(obs[:, i], i)
        p, _, _ = space.local(u)
        sites.append((p - p[i]) @ motion.axes(p, i))
        port.append(
            walk.initial(
                walk.responses(raw["local_program"], team, rates, pilot), NAMES[i]
            )
        )
    x, y = [q[space.OUT] for q in sites]
    transform = np.linalg.solve(x[1:] - x[0], y[1:] - y[0])
    offset = y[0] - x[0] @ transform
    assert np.max(abs(transform.T @ transform - np.eye(3))) < 1e-12
    info = common(p, port[0])
    assert info == common(p, port[1])
    examples = {}
    totals = []
    for cycles, name in enumerate(("one", "two"), 1):
        moving = ambiguous = three = 0
        for records in raw[name].values():
            for den, first, second in records:
                starts = [walk.infer_launch(order, bank) for bank in (first, second)]
                if any(len(s) != 1 for s in starts):
                    assert all(
                        len(set(line)) == 1
                        for bank in (first, second)
                        for line in bank.values()
                    )
                    ambiguous += 1
                    continue
                histories = [
                    walk.follow(order, bank, s[0], cycles)
                    for bank, s in zip((first, second), starts, strict=True)
                ]
                labels = [
                    start[0] + "".join(v[1] for v in h)
                    for start, h in zip(starts, histories, strict=True)
                ]
                assert labels[0] == labels[1]
                word = labels[0]
                assert den == 2 ** (len(word) - 1)
                ids = [NAMES.index(z) for z in word]
                a, b = [chart[ids] for chart in sites]
                t, s = [np.array([step[e] for _, _, e, _ in h]) for h in histories]
                assert np.max(abs(t - s)) < 1e-12 and t.min() > 0
                v, w = np.diff(a, axis=0) / t[:, None], np.diff(b, axis=0) / s[:, None]
                assert np.max(abs(a @ transform + offset - b)) < 1e-12
                assert np.max(abs(v @ transform - w)) < 1e-12
                moving += 1
                rank = int(np.linalg.matrix_rank(v, tol=1e-10))
                three += int(rank == 3)
                if (cycles, word) not in ((2, "ABCDE"), (1, "BCDDG")):
                    continue
                old = [
                    int(np.linalg.matrix_rank(np.diff(c[ids], axis=0), tol=1e-10))
                    for c in port
                ]
                assert old[0] == old[1]
                diff = np.diff(p[ids], axis=0)
                examples[word] = {
                    "banks": [first, second],
                    "probability_given_start": f"1/{den}",
                    "active_intervals": t.tolist(),
                    "field_steps": diff.tolist(),
                    "directions_field_port": [rank, old[0]],
                    "speeds": np.linalg.norm(v, axis=1).tolist(),
                    "velocities_A": v.tolist(),
                    "velocities_B": w.tolist(),
                }
        totals.append(
            {
                "repeats": cycles,
                "ambiguous": ambiguous,
                "both_locate": moving,
                "three_directions": three,
            }
        )
    assert set(examples) == {"ABCDE", "BCDDG"}
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "pilots_sha256": digest(read.FILE),
        "presence_sha256": digest(walk.visit_clock.FILE),
        "visits_sha256": digest(HERE / "visit_clock.json"),
        "port_sha256": digest(measures),
        "trials": totals,
        "examples": examples,
        "common": info,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
