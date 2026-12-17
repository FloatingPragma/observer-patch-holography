"""Predict an unbooked sign transfer from independent side comparisons."""

import json
from math import sqrt

import numpy as np

from . import aligned, destinations, ends, fringes, meeting_source, side_signs
from .registration import HERE, digest

FILE = HERE / "sign_release.json"
PIN = "6c534d15da07fcfc3432283faaebe4155fee743a5a4fd9f50085eb4161dd0980"


def address(ab):
    # Joint coordinates plus signed axial mismatch. The order is fixed
    # by which side has the negative transverse count.
    (a, b), (c, d) = ab.tolist()
    assert a - b < 0 < c - d
    return np.array([a + b, c + d, a - b + c - d, c - d - a + b])


def transfer(ab, near, settings):
    # Only the local outgoing ports named by the programme are read.
    steps = {3: [1, 0], 1: [0, 1], 10: [0, 0]}
    return address(ab[near] + np.array([steps[p] for p in settings]))


def decode(record, bank, sides, keys, forecasts, panel, shape):
    pilot, windows, secret = record
    training, faces, _, _ = sides["banks"][bank]["pilots_and_sides"][pilot]
    # Neither the sender's check column nor any later sign enters selection.
    position, _, _ = side_signs.restore(training, faces, bank, shape[0])
    source = keys[position]
    endpoint = forecasts[source]
    predicted = panel.get(tuple(endpoint))
    fixed = []
    for tape in windows:
        raw = side_signs.solve(side_signs.unpack(tape, 1), shape[1])
        fixed.extend(map(int, raw[0]))
    replies = [v ^ (side_signs.ALL if bank else 0) for v in fixed]
    estimate = None if predicted is None else replies[predicted]
    hits = [k for k, v in enumerate(replies) if v == secret]
    assert hits == ([] if predicted is None else [predicted])
    assert estimate is None or estimate == secret
    return source, predicted, estimate


def run():
    assert digest(FILE) == PIN
    rec = json.loads(FILE.read_bytes())
    src, d, menu = destinations.read()
    raw = meeting_source.read()
    sides = side_signs.read()
    assert src["manifest_sha256"] == rec["manifest_sha256"]
    assert rec["registration"] == digest(meeting_source.FILE)
    assert rec["source_sha256"] == fringes.PIN and rec["pilots"] == side_signs.PIN
    names, ab = d["names"], d["ab"].astype(int)
    partners = {a: b for i, j in raw["links"] for a, b in [(i, j), (j, i)]}
    peers = meeting_source.inspect(raw)
    targets = {}
    for key, i, j in raw["teams"][1]:
        row = np.searchsorted(names, [i, j])
        targets[tuple(address(ab[row[np.argsort(ab[row] @ [1, -1])]]))] = key
    assert len(targets) == 46
    forecasts = {}
    results = []
    for key, source, target, table in rec["trials"]:
        start = np.searchsorted(names, source)
        ports = [peers[k][partners[k]][0] for k in source]
        predicted = transfer(ab, start, ports)
        assert np.array_equal(predicted, address(ab[np.searchsorted(names, target)]))
        forecasts[key] = predicted
        selected = targets.get(tuple(predicted))
        assert {source[0], source[1]} == set(menu["reports"][key][1])
        if selected is not None:
            assert set(menu["reports"][selected][1]) == set(target)
        # Whole comparison weight between the two arms is conserved.
        # Discarding the sign in the real quadrature at one misses half.
        values = np.array(table)
        assert np.all((values**2).sum(axis=(1, 2, 3)) == 4)
        assert (values[1, :, :, 1] ** 2).sum() == 2 and values[2, 1, 1, 1] == 2
        results.append([key, selected, *predicted.tolist()])
    assert len(forecasts) == 59
    assert {row[0] for row in results} == {k for k, _, _ in raw["teams"][0]}
    panel = {}
    for number, sites in enumerate(rec["receiver"]):
        # A local rectangular array must actually factor into the
        # signed difference and sum arrays on the other layer.
        idx = np.searchsorted(names, sites)
        assert np.array_equal(names[idx], sites) and np.all(d["versions"][idx] % 2 == 1)
        for k, two in enumerate(idx):
            i, j = divmod(k, 8)
            y, z = [(-4, 27), (-15, 26)][number]
            values = address(ab[two])
            assert values.tolist() == [1, 1, 2 * y + 4 * i, 2 * z + 4 * j]
            panel[tuple(values)] = 56 * number + k
    assert len(panel) == 112
    meta = json.loads((HERE / "destinations.json").read_bytes())["grid"]
    shape = [side_signs.inverse(m, n)[1] for m, n in [(8, 7), (7, 8)]]
    transfers = []
    for case in rec["cases"]:
        readings = [
            decode(r, k, sides, meta["reports"], forecasts, panel, shape)
            for k, r in enumerate(case)
        ]
        key, idx, _ = readings[0]
        assert readings[1][:2] == (key, idx)
        x, y = divmod(meta["reports"].index(key) % 56, 7)
        arm = forecasts[key]
        site = targets.get(tuple(arm))
        if idx is not None:
            block, index = divmod(idx, 56)
            i, j = divmod(index, 8)
            loc = [block, i, j]
            assert 0 < x < 7 and 0 < y < 6 and 0 < i < 6 and 0 < j < 7
            st = address(
                ab[
                    np.searchsorted(
                        names, next(v[1] for v in rec["trials"] if v[0] == key)
                    )
                ]
            )
            dx = arm - st
            assert dx[0] == dx[1] == 1
            delta = [1 / sqrt(3), dx[2] / 2, dx[3] / 2]
            sq = aligned.B**2 * sum(t * t for t in delta) + ends.HEIGHT**2
            assert abs(sq - 1) < 1e-12
        else:
            loc = None
            assert arm[0] != arm[1]
        transfers.append([key, [x, y], site, loc])
    assert len({r[0] for r in transfers}) == len(rec["cases"]) == 5
    return {
        "manifest_sha256": src["manifest_sha256"],
        "receipt_sha256": PIN,
        "launches": len(results),
        "aligned": sum(v[2] == v[3] for v in results),
        "enrolled_targets": sum(v[1] is not None for v in results),
        "aligned_outside": [v[0] for v in results if v[2] == v[3] and v[1] is None],
        "receiver_sites": len(set(np.array(rec["receiver"]).flat)),
        "pilot_launch_and_later_reception": transfers,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
