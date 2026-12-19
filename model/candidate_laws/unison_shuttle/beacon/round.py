"""Whole round trips, with the path compared to its time reversal."""

from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from . import pair

HERE = pair.HERE
LIMIT, WIDE = (NormalDist().inv_cdf(1 - 0.01 / (2 * n)) for n in (30, 90))


def score(A, D, homes, sign, q, y, gain, rate):
    results = pair.score(A, D, homes, sign, q, y, gain, rate)
    v = np.zeros_like(q, dtype=np.int64)
    v[np.arange(len(homes)), homes] = sign
    d = v - v[::-1]
    w = (D.T @ d.T).T
    results["reverse"] = dict(**pair.measure(w, y), prediction=int(np.sum(q * d)))
    for row in results.values():
        if row["squares"]:
            row["floor"] = 3 * max(0, row["z"] - LIMIT) ** 2
            row["wider_floor"] = 3 * max(0, row["z"] - WIDE) ** 2
    return results


def history(root, data):
    if not data["returns"]:
        return []
    info, tape, digest = pair.surveys.open_survey(root, 0)
    assert digest == data["manifest"]
    end = max(e["local"][1] for e in data["returns"])
    assert end < info["passes"]
    tags, q, edges = pair.carriers.complete_tracks(info, tape, end)
    mesh, _, _, u, _, x = pair.paths.arrangements(info, tape["lab"])
    assert np.array_equal(edges, mesh.pair)
    A, D = pair.balance.matrices(mesh)
    out = []
    for event in data["returns"]:
        n, m = event["local"]
        tag = tags[n - 1, event["origin"]]
        matches = tags[n - 1 : m] == tag
        assert tag >= 0 and np.all(matches.sum(1) == 1)
        homes = np.argmax(matches, axis=1)
        assert homes[0] == homes[-1] == event["origin"]
        other = np.flatnonzero(homes == event["other"]) + n
        assert [other.min(), other.max()] == event["remote"]
        y = (tape["lo"][n : m + 1] + tape["hi"][n : m + 1]) / 2
        values = score(
            A,
            D,
            homes,
            event["sign"],
            q[n - 1 : m],
            y,
            x[n:m] - u[n:m],
            tape["rate"][n:m],
        )
        out.append(dict(homes=homes.tolist(), event=event, **values))
    return out


def run(*roots):
    raw = (HERE / "returns.json").read_bytes()
    data = json.loads(raw)["histories"]
    result = {}
    for root, (key, entry) in zip(roots, data.items(), strict=True):
        result[key] = history(root, entry)
    assert sum(map(len, result.values())) == 5
    return dict(
        histories=result,
        critical=LIMIT,
        wider=WIDE,
        returns=sha256(raw).hexdigest(),
        plan=sha256((HERE / "ROUND_PLAN.md").read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
