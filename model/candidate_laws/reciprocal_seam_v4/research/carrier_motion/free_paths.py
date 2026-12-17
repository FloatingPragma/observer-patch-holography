"""Compare B's local words and the final site with the same trial label.

Identify the exit from each record separately. Compare positions and
velocities only after the frames have been joined by shared stations.
"""

import json
from itertools import product
from math import exp

import numpy as np

from . import free_centres as c
from . import free_pooling as pool
from . import free_reading as f
from .registration import HERE, digest

DATA = HERE / "free_paths.json"


def routes():
    # A record is a presence bit at B after each of its own visits.
    # Generate all possible continuations, without assigning probabilities.
    paths = ["B"]
    for _, peer in c.exits():
        paths = [p + d for p in paths for d in ("B" + peer if p[-1] == "B" else p[-1])]
    words = {"".join(str(int(l == "B")) for l in p[1:]): p for p in paths}
    assert len(paths) == len(words) == len({p[-1] for p in paths}) == 4
    for j in range(3):
        assert len({w[:j] + w[j + 1 :] for w in words}) < 4
    return words


def decode(groups):
    words = routes()
    errors = []
    for settings, raw in zip(product((0, 1), repeat=3), groups, strict=True):
        for label, hits in raw.items():
            assert tuple(int(l != "-") for l in label) == settings
            for l, n in zip(f.r.NAMES, hits, strict=True):
                if not n:
                    continue
                candidates = [w for w, p in words.items() if p[-1] == l]
                assert len(candidates) == 1
                expected = "".join(
                    x if use else "-"
                    for x, use in zip(candidates[0], settings, strict=True)
                )
                errors.append(n if label != expected else 0)
    assert sum(errors) == 0
    return words


def make():
    data = json.loads(DATA.read_bytes())
    raw = json.loads(c.CLOCK.read_bytes())
    for k in ("manifest_sha256", "registration_sha256", "holders"):
        assert data[k] == raw[k]
    assert data["attempts"] == c.SHOTS and data["sites"] == f.r.NAMES
    assert data["unmonitored_forecast_sha256"] == digest(pool.PLAN)
    reference = np.array(pool.make()["sighting_numerators"]) / pool.SCALE
    panels = data["journal_and_site"]
    words = decode(panels["6"])
    worst = 0
    readings = []
    for stop in (6, 7, 8):
        groups = panels[str(stop)]
        assert len(groups) == 8
        for i, raw_group in enumerate(groups):
            n = np.array(list(raw_group.values()))
            assert (
                n.min() >= 0
                and n.shape == (2 ** i.bit_count(), 9)
                and n.sum() == c.SHOTS
            )
            expected = reference[stop - 1].copy()
            if stop == 8 and i >= 4:
                expected[:2] += [0.25, -0.25]
            p = n.sum(axis=0) / c.SHOTS
            worst = max(worst, abs(p - expected).max())
            if stop == 8:
                readings.append(p[0])
    assert worst < c.EPS
    _, home, peers = c.times(raw)
    d = f.src.matrix()
    x = f.joint.points(d, "GDHI", d)
    y = f.joint.points(d, "BACF", d)
    u, v = f.joint.align(x, y)
    by_site = {p[-1]: p for p in words.values()}
    report = {}
    for word, path in words.items():
        # One bank gets only B's word, the other gets only the final click.
        counts = panels["6"][-1][word]
        site = f.r.NAMES[np.argmax(counts)]
        assert sum(counts) > 0 and by_site[site] == path
        a = x[f.joint.index(path)]
        b = y[f.joint.index(by_site[site])]
        velocity = np.diff(a, axis=0) / home[:, None]
        other = np.diff(b, axis=0) / peers[:, None]
        assert np.max(abs(a @ u + v - b)) < 1e-12
        error = c.largest(velocity @ u - other)
        assert error < 0.00016
        report[word] = {
            "path": path,
            "sightings": sum(counts),
            "positions_from_word": a.tolist(),
            "positions_from_site": b.tolist(),
            "velocities_from_word": velocity.tolist(),
            "velocities_from_site": other.tolist(),
            "speed": np.linalg.norm(velocity, axis=1).tolist(),
            "max_velocity_difference": error,
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "paths_sha256": digest(DATA),
        "clock_sha256": digest(c.CLOCK),
        "ruler_sha256": digest(f.r.PLAN),
        "terminal_6": report,
        "max_site_error": worst,
        "A_at_8": readings,
        "failure_bound": 2 * 216 * exp(-2 * c.SHOTS * (c.EPS - 1e-10) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
