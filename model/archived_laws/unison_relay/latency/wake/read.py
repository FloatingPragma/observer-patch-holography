"""Predict delayed traces after a recorded neutralization without using signs or closes."""

import json
from pathlib import Path

import numpy as np
from scipy.special import i0e

from ....unison_loom import reader
from ....unison_reply import front, packet
from ...elapsed import circle_runs, ordinary_runs, runs
from ...strings import heat

HERE = Path(__file__).parent
OBSERVER = 14
PANELS = (runs.first, runs.second, ordinary_runs, circle_runs)
GROUPS = ("any", "one_away", "both_away", "one_back", "both_back")
SCOPES = ("all", "off_edge", "off_homes", "local14")


def events(mesh, initial, words, lab):
    """First qualifying event per comparison. Tie order uses local schedules only."""
    index = {tuple(row): j for j, row in enumerate(mesh.pair)}
    tags = list(range(mesh.n))
    away, back, done = set(), set(), set()
    for k, (order, row) in enumerate(zip(lab, words, strict=True)):
        for a, b in front._contacts(order):
            w = int(row[a, list(order[a]).index(b)])
            x, y, new = w // 27, w // 9 % 3, w // 3 % 3
            if {x, y} == {0, 2}:
                ids = [tags[a], tags[b]]
                if [initial[z] for z in ids] != [x, y] or new != 1 or w % 3 != 1:
                    raise ValueError("identity or neutralization")
                eligible = {"any"}
                for seen, one, both in (
                    (away, "one_away", "both_away"),
                    (back, "one_back", "both_back"),
                ):
                    if seen.intersection(ids):
                        eligible.add(one)
                    if seen.issuperset(ids):
                        eligible.add(both)
                groups = sorted(eligible - done)
                if groups:
                    done.update(groups)
                    yield dict(
                        write=k + 1,
                        edge=index[a, b],
                        homes=[a, b],
                        origins=ids,
                        incoming=[x, y],
                        groups=groups,
                    )
            if x != new:
                tags[a], tags[b] = tags[b], tags[a]
        for site, origin in enumerate(tags):
            if site != origin:
                away.add(origin)
            elif origin in away:
                back.add(origin)


def sensors(faces, edge):
    """Deduplicate the copied readings. Drop both contact homes in the stricter test."""
    left, right = (set(faces[a]) for a in edge)
    visible = set(range(12))
    remote = visible - (left | right)
    if len(remote) != 8 or len(left & right) != 2:
        raise ValueError("L0 adjacency")
    return {
        "all": sorted(visible),
        "off_edge": sorted(visible - (left & right)),
        "off_homes": sorted(remote),
        "local14": sorted(remote.intersection(faces[OBSERVER])),
    }


def longitudinal(mesh):
    """Least Euclidean norm among currents with the same oriented divergence."""
    d = np.zeros((mesh.n, len(mesh.pair)))
    e = np.arange(len(mesh.pair))
    d[mesh.pair[:, 0], e] = 1
    d[mesh.pair[:, 1], e] = -1
    # Fix the constant potential by grounding the last home.
    a = d[:-1]
    return d, a.T @ np.linalg.solve(a @ a.T, a)


def predictions(mesh, angles, gains, omitted, replacement=None):
    """For reading j use gains at writes strictly before j. No fitted parameters."""
    links = heat.decode(mesh, angles)
    momentum = np.zeros_like(links)
    for k, gain in enumerate(gains):
        mean, gradient = reader.loops_and_gradient(mesh, links)
        yield mean
        f = gain.astype(float)
        if omitted is not None and omitted["write"] == k + 1:
            e = omitted["edge"]
            if f[e] != 1 - omitted["incoming"][0]:
                raise ValueError("wrong measured gain")
            source = f[e]
            f[e] = 0
            if replacement is not None:
                f += source * replacement[:, e]
        momentum = momentum + f[:, None, None] * reader.Y - reader.H * gradient
        links = links @ reader.drift(momentum)


def scores(y, full, reduced):
    """Signed log likelihood, conditional expected score and radial likelihood per ring."""
    gain = ((y - reduced) ** 2 - (y - full) ** 2).sum(axis=1) / 6
    separation = ((full - reduced) ** 2).sum(axis=1) / 6

    def radial(row):
        return np.linalg.norm(row.reshape(-1, 2, 2), axis=-1)

    r = radial(y)

    def logdensity(row):
        s = radial(row)
        z = r * s / 3
        return (np.log(i0e(z)) + z - s**2 / 6).sum(axis=1)

    return np.stack([gain, separation, logdensity(full) - logdensity(reduced)], axis=1)


def compare(mesh, faces, angles, gains, event, rates, full):
    sets = sensors(faces, event["homes"])
    sums = {name: np.zeros(3) for name in SCOPES}
    steps = []
    for n, (y, x, alt) in enumerate(
        zip(rates, full, predictions(mesh, angles, gains, event), strict=True), 1
    ):
        lag = n - event["write"]
        if lag <= 0:
            np.testing.assert_array_equal(x, alt)
            continue
        if lag == 1:
            # A central impulse rotates only the two incident traces at first.
            np.testing.assert_allclose(
                x[sets["off_edge"]], alt[sets["off_edge"]], atol=1e-11, rtol=0
            )
            for a, b in zip((x[:, :2], x[:, 2:]), (alt[:, :2], alt[:, 2:])):
                np.testing.assert_allclose(
                    np.linalg.norm(a, axis=1),
                    np.linalg.norm(b, axis=1),
                    atol=1e-11,
                    rtol=0,
                )
        s = scores(y, x, alt)
        for name, ids in sets.items():
            sums[name] += s[ids].sum(axis=0)
        steps.append(s[sets["off_homes"]].sum(axis=0).tolist())
    return dict(
        **event,
        rings=sets,
        later=len(steps),
        off_homes_by_lag=steps,
        sums={k: v.tolist() for k, v in sums.items()},
    )


def analyze(i, lab, opening, rates):
    if not len(lab):
        return []
    m = reader.layout(i)
    words = front._words(i)
    gains = front._gains(m, words, lab)
    full = list(predictions(m, opening, gains, None))
    return [
        compare(m, i["faces"], opening, gains, event, rates, full)
        for event in events(m, i["initial_loads"], words, lab)
    ]


def aggregate(rows):
    result = {}
    for category in GROUPS:
        selected = [
            e for items in rows.values() for e in items if category in e["groups"]
        ]
        result[category] = dict(
            starts=len(rows),
            selected=len(selected),
            continuing=sum(e["later"] > 0 for e in selected),
            later=sum(e["later"] for e in selected),
            local_starts=sum(
                bool(e["rings"]["local14"]) and e["later"] > 0 for e in selected
            ),
            local_ring_writes=sum(
                e["later"] * len(e["rings"]["local14"]) for e in selected
            ),
            sums={
                name: sum(
                    (np.array(e["sums"][name]) for e in selected), np.zeros(3)
                ).tolist()
                for name in SCOPES
            },
        )
    return result


def report():
    panels, rows = {}, {}
    for panel in PANELS:
        cases = {}
        for key, (i, t, _) in panel.load():
            if key in rows:
                raise ValueError("duplicate history")
            opening = (t["lo"][0] - t["hi"][0]) / np.sqrt(12) if len(t["lab"]) else None
            cases[key] = analyze(i, t["lab"], opening, t["rate"])
        rows.update(cases)
        panels[panel.BOOK.name] = dict(
            receipts=packet.digest(panel.BOOK),
            data=packet.digest(panel.DATA),
            summary=aggregate(cases),
        )
    return dict(
        observer=OBSERVER,
        columns=["log_ratio", "expected", "radial_log_ratio"],
        summary=aggregate(rows),
        panels=panels,
        cases=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
