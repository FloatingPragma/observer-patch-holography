"""Independently trace all preceding closes and home 0 excursions at 1279.

Supply five L3 archive roots in the survey order. Parent row t−1 points
from close label t back to t−1. A value of −1 is an absent identification.
"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ..transit import surveys

HERE = Path(__file__).parent
SEEDS = ("717002", "818010", "919006", "1020040", "1130007")


def previous(words, appointments, t, home, load):
    """Walk a single write backwards over the recorded slots at both homes."""
    assert t > 0 and load in (0, 2)
    slot = 2
    while slot >= 0:
        w = int(words[home, t, slot])
        a, b, x, y = (w // p % 3 for p in (27, 9, 3, 1))
        assert x == load and a + b == x + y
        other = int(appointments[t, home, slot])
        reverse = appointments[t, other].tolist().index(home)
        assert words[other, t, reverse] == 27 * b + 9 * a + 3 * y + x
        if a != 1 and b != 1:
            # Equal nonunit inputs give two indistinguishable outgoing signs.
            # Opposite inputs could not have produced the observed nonunit.
            assert a == b == x == y
            return -1
        assert y == 1
        if a == 1:
            assert b == load
            home, slot = other, reverse
        else:
            assert a == load and b == 1
        slot -= 1
    assert words[home, t - 1, 2] // 3 % 3 == load
    return home


def reconstruct(info, tape):
    n, end = len(info["faces"]), info["passes"]
    assert n == 1280 and tape["lab"].shape == (end, n, 3)
    words = sphere._codes(info).reshape(n, end, 3)
    q = (words[:, :, -1].T // 3 % 3).astype(np.int8) - 1
    assert not np.any(q[-1])
    assert np.array_equal(q[:-1] + 1, words[:, 1:, 0].T // 27)
    parent = np.full((end, n), -1, dtype="<i2")
    for t in range(1, end):
        occupied = np.flatnonzero(q[t])
        for i in occupied:
            parent[t, i] = previous(words, tape["lab"], t, int(i), int(q[t, i]) + 1)
        children = np.flatnonzero(parent[t] >= 0)
        origins = parent[t, children]
        assert len(set(origins.tolist())) == len(origins)
        assert np.array_equal(q[t, children], q[t - 1, origins])
    return parent, q


def excursions(parent, q):
    """Stop at the first earlier *same-lineage* visit, even across other visits."""
    trips = []
    for end in np.flatnonzero(q[:, 0]).tolist():
        h, t = 0, end
        route = [h]
        while t > 0:
            h = int(parent[t, h])
            if h < 0:
                break
            t -= 1
            route.append(h)
            if h:
                continue
            if len(route) > 2:
                route.reverse()
                sign = int(q[end, 0])
                assert 0 not in route[1:-1]
                assert np.all(q[np.arange(t, end + 1), route] == sign)
                # Closes t+1 through end+1, inclusive. All next opening
                # averages from label t+2 to end+2 exist within this survey.
                assert 1 <= t + 1 < end + 1 < len(q)
                trips.append(dict(start=t + 1, sign=sign, homes=route))
            break
    trips.sort(key=lambda row: row["start"])
    assert len({row["start"] for row in trips}) == len(trips)
    return trips


def history(root):
    info, tape, digest = surveys.open_survey(root, 1279)
    parent, q = reconstruct(info, tape)
    return dict(
        manifest=digest,
        parent=sha256(parent.tobytes()).hexdigest(),
        charge=sha256(q.tobytes()).hexdigest(),
        excursions=excursions(parent, q),
    )


def run(*roots):
    rows = {}
    for seed, root in zip(SEEDS, roots, strict=True):
        rows[seed] = history(root)
        print(
            seed,
            len(rows[seed]["excursions"]),
            "returns at home 0, traced from 1279",
            flush=True,
        )
    return rows


def verify(rows, folder=HERE):
    report = json.loads((folder / "survey.json").read_bytes())
    assert report["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    assert set(report["histories"]) == set(rows) == set(SEEDS)
    for seed, row in rows.items():
        expected = report["histories"][seed]
        for name in ("parent", "charge", "manifest"):
            assert row[name] == expected[name], (seed, name)
        # When the full extracts are present, check the saved labels,
        # every entry via both hashes, and the totals used for ranging.
        extract = folder / f"{seed}.npz"
        if extract.is_file():
            with np.load(extract, allow_pickle=False) as saved:
                parent, q = saved["parent"], saved["charge"]
            assert parent.dtype == np.dtype("<i2") and q.dtype == np.dtype("int8")
            assert parent.shape == q.shape == (expected["closes"], 1280)
            assert sha256(parent.tobytes()).hexdigest() == row["parent"]
            assert sha256(q.tobytes()).hexdigest() == row["charge"]
            t, i = np.nonzero(parent >= 0)
            assert len(i) == expected["steps"]
            assert int((i != parent[t, i]).sum()) == expected["moves"]
        for actual, saved in zip(
            row["excursions"], expected["excursions"], strict=True
        ):
            assert all(saved[k] == value for k, value in actual.items()), (
                seed,
                actual["start"],
            )
    print("All five parent tables, charges and excursion paths match.")


if __name__ == "__main__":
    verify(run(*map(Path, sys.argv[1:])))
