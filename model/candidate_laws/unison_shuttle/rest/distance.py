"""Account for scanning every surviving opposite pair between two rests."""

import json
from itertools import combinations
import numpy as np
from scipy.stats import norm
from ..current.read import chart, layers
from ..cycles import paths, prices
from ..balance import work
from .. import records
from .read import ROOT, HERE, PIN, PRICES

GROUPS = ("all", "nondecreasing", "turn", "identical")


def directions(faces):
    xyz = chart(faces).xyz
    faces = np.asarray(faces)
    home = xyz[faces].sum(1)
    home /= np.linalg.norm(home, axis=1)[:, None]
    axis = xyz[np.bincount(faces.ravel()) == 5]
    # A directed parent edge and handedness determine a rotation.
    a, b = np.where(abs(axis @ axis.T - 1 / np.sqrt(5)) < 1e-12)
    frames = np.stack([axis[a], axis[b], np.cross(axis[a], axis[b])], axis=1)
    rotations = np.linalg.inv(frames[0]) @ frames
    close = np.argmax((xyz @ rotations) @ xyz.T, axis=2)
    np.testing.assert_allclose(xyz[close], xyz @ rotations, atol=1e-12)
    np.testing.assert_allclose(np.linalg.det(rotations), 1, atol=1e-12)
    index = {tuple(sorted(f)): i for i, f in enumerate(faces)}
    perm = np.array([[index[tuple(sorted(f))] for f in row[faces]] for row in close])
    assert np.unique(perm, axis=0).shape == (60, len(home))
    np.testing.assert_allclose(home[perm], home @ rotations, atol=1e-12)
    return home, perm


def extract(info, tape):
    mesh, left, right, _, _, _ = paths.arrangements(info, tape["lab"])
    start, end, f, _ = work.response.observed(info, tape)
    home, perm = directions(info["faces"])
    antipode = np.argmin(home @ home.T, axis=1)
    np.testing.assert_allclose(home[antipode], -home, atol=1e-12)
    isometries = np.vstack((perm, antipode[perm]))
    # These particular layers include all maximal events but can defer
    # some minimal ones. Also check both local slots for the latter.
    ready = []
    previous = None
    for t, a in enumerate(f):
        order = layers(mesh, left[t], right[t])
        if (
            t
            and np.count_nonzero(start[t] == 0) == 1
            and not f[t - 1, previous].any()
            and not a[(left[t] == 0) & (right[t] == 0)].any()
        ):
            assert not a[order[0]].any()
            np.testing.assert_array_equal(start[t], end[t - 1])
            assert np.count_nonzero(start[t] == 2) == 1
            ready.append((t, [int(np.argmin(start[t])), int(np.argmax(start[t]))]))
        previous = order[-1]
    meters = list(work.instrument(mesh, f, *prices.instruments(tape)))

    def chord(pair):
        return np.linalg.norm(home[pair[0]] - home[pair[1]])

    for (i, u), (j, v) in combinations(ready, 2):
        if not f[i:j].any():
            continue
        score = {}
        for name, _, instruments in meters:
            x, C = instruments["joint"]
            score[name] = prices.reading(x[i:j].sum(), C[i:j, i:j].sum())
        same = u == v
        turn = np.any((perm[:, u] == v).all(1))
        sep = [chord(u), chord(v)]
        # The Gram matrix gives the same distance whenever a turn exists.
        if turn:
            assert abs(sep[1] - sep[0]) < 1e-12
        larger = sep[1] > sep[0] + 1e-10 or turn
        if not turn and abs(sep[1] - sep[0]) <= 1e-10:
            # Unordered congruence suffices only for the chord comparison.
            assert (np.sort(isometries[:, u], axis=1) == sorted(v)).all(1).any()
            larger = True
        yield dict(
            i=i,
            j=j,
            u=u,
            v=v,
            sep=sep,
            moves=int(np.count_nonzero(f[i:j])),
            score=score,
            classes=[
                k
                for k, ok in zip(GROUPS, [True, larger, turn, same], strict=True)
                if ok
            ],
        )


def run():
    assert records.booking.digest(ROOT / "manifest.json") == PIN
    cases = {k: list(extract(info, tape)) for k, info, tape in records.cases(ROOT)}
    n = sum(map(len, cases.values()))
    z = float(norm.isf(0.01 / (2 * n)))
    results = {}
    for cl in GROUPS:
        subset = []
        for k, rows in cases.items():
            for row in rows:
                if cl not in row["classes"]:
                    continue
                score = row["score"]
                cut = min(score[p]["value"] - z * score[p]["se"] for p in PRICES)
                subset.append(dict(key=k, lower=cut, **row))
        results[cl] = dict(
            count=len(subset),
            histories=len({r["key"] for r in subset}),
            positive=sum(r["lower"] > 0 for r in subset),
            best=max(subset, key=lambda r: r["lower"], default=None),
        )
    return dict(
        manifest=PIN,
        plan=records.booking.digest(HERE / "DISTANCE.md"),
        threshold=z,
        results=results,
        cases=cases,
    )


if __name__ == "__main__":
    data = run()
    (HERE / "distance.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["threshold"], data["results"])
