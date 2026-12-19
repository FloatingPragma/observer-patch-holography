"""Audit both trail contrasts on the L3 deliveries at home 1279.

Give the same four archive paths as trail.py. Match each passage against the
backward station search. Use home divergences and the graph Laplacian, with
one row per actual close. No edge coefficients from the primary reader.
"""

from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from ...chime import memory, sphere
from . import audit_carriers, surveys

HERE = Path(__file__).parent
Z = norm.isf(0.01 / 32)


def observations(info, tape, end):
    # Independently identify the other owner of each opening from the two
    # occurrences of its pair of corners. Compare to the recorded neighbours.
    _, _, slots, _ = memory.chart(info)
    n = len(slots)
    owners = np.arange(n)[:, None]
    both = np.bincount(slots.ravel(), np.repeat(owners, 3)).astype(int)
    peers = both[slots] - owners
    assert np.array_equal(np.sort(peers, axis=1), np.sort(info["neighbors"], axis=1))
    orientation = np.sign(peers - owners)
    assert (orientation != 0).all()
    # Row t measures the load at close t+1 and the three opening means at
    # t+2. The final close in this window has no eligible opening.
    words = sphere._codes(info).reshape(n, info["passes"], 3)
    q = (words[:, : end - 1, 2].T // 3 % 3).astype(int) - 1
    assert np.array_equal(q + 1, words[:, 1:end, 0].T // 27)
    g = np.zeros_like(q, dtype=float)
    for side in range(3):
        for port in ("lo", "hi"):
            g += tape[port][1:end, slots[:, side]] * orientation[:, side] / 2
    return q, g, peers


def coefficients(q, homes, start, sign):
    """Form both comparisons directly on the array of home observations."""
    times = np.arange(start - 1, start + len(homes) - 1)
    assert sign in (-1, 1) and np.all(q[times, homes] == sign)
    visits = np.zeros_like(q, dtype=float)
    visits[times, homes] = sign
    reverse = visits.copy()
    reverse[times, homes[::-1]] -= sign
    quiet = visits.copy()
    for home in set(homes):
        empty = q[:, home] == 0
        if empty.any():
            quiet[empty, home] = -visits[:, home].sum() / empty.sum()
        else:
            quiet[:, home] = 0
    return {"quiet": quiet, "reverse": reverse}


def read(w, q, g, peers):
    # For an undirected 3-regular graph, Cov(div Y) = 3 (3I - A)
    # per opening. Shared edges induce negative off-diagonal covariance.
    np.testing.assert_allclose(w.sum(axis=0), 0, atol=1e-10)
    t, i = np.nonzero(w)
    active = w[t, i]
    lap = 3 * active - w[t[:, None], peers[i]].sum(axis=1)
    weight = fsum(active * lap)
    contrast = fsum(active * g[t, i])
    prediction = fsum(active * q[t, i])
    se = sqrt(3 * weight)
    return dict(
        prediction=prediction,
        contrast=contrast,
        weight=weight,
        se=se,
        gain=contrast / prediction if prediction else None,
        conditional_focus=2 * max(0, abs(contrast) / se - Z) ** 2 if se else 0,
    )


def check(info, tape, row, results):
    end = row["end"]
    _, parent, _, paths = audit_carriers.lineage(info, tape, end)
    assert sha256(parent.tobytes()).hexdigest() == row["parent"]
    q, g, peers = observations(info, tape, end)
    stations = audit_carriers.HOMES
    worst = 0.0
    for passage, path, entry in zip(row["passages"], paths, results, strict=True):
        a, start, b, stop, sign, digest = path
        assert [stations[a], start, stations[b], stop, sign] == passage[:5]
        homes = entry["homes"]
        assert 1 <= start < stop < end and len(homes) == stop - start + 1
        assert all(type(i) is int and 0 <= i < q.shape[1] for i in homes)
        assert (
            digest
            == entry["digest"]
            == sha256(np.array(homes, dtype="<i2").tobytes()).hexdigest()
        )
        for mode, w in coefficients(q, homes, start, sign).items():
            actual = read(w, q, g, peers)
            for key, value in actual.items():
                target = entry[mode][key]
                if value is None:
                    assert target is None
                    continue
                error = abs(value - target)
                assert error < 1e-8, (passage, mode, key, value, target)
                worst = max(worst, error)
    return worst


def run(*roots):
    carriers = json.loads((HERE / "carriers.json").read_bytes())
    result = json.loads((HERE / "trail.json").read_bytes())
    assert (
        carriers["plan"] == sha256((HERE / "CARRIERS_PLAN.md").read_bytes()).hexdigest()
    )
    assert result["plan"] == sha256((HERE / "TRAIL_PLAN.md").read_bytes()).hexdigest()
    assert (
        result["carriers"] == sha256((HERE / "carriers.json").read_bytes()).hexdigest()
    )
    assert carriers["homes"] == list(audit_carriers.HOMES)
    assert abs(result["z"] - Z) < 1e-12
    assert result["histories"].keys() == carriers["histories"].keys()
    assert sum(len(row["passages"]) for row in carriers["histories"].values()) == 8
    for (seed, row), root in zip(carriers["histories"].items(), roots, strict=True):
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == row["manifest"]
        results = result["histories"][seed]
        error = check(info, tape, row, results)
        print(
            seed,
            len(results),
            "paths at home 1279, maximum absolute difference",
            error,
            flush=True,
        )
        del info, tape


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
