"""Independently replay both proposed flows in the observed total order."""

import json
import numpy as np
from . import ambiguous as audit

DATA = json.loads((audit.read.HERE / "ambiguous.json").read_bytes())


def ordered_check(info, tape, r):
    start, end, gains, mesh = audit.response.observed(info, tape)
    t = r["write"] - 1
    order = audit.response.schedules(info, tape, mesh, start)[1][t].argsort()
    ring = set(r["ring"])
    for choice in r["paths"]:
        route = choice["path"]
        arcs = set(zip(route, route[1:]))
        x = start[t].tolist()
        flips = []
        for e in order:
            i, j = mesh.pair[e]
            if i in ring or j in ring:
                f = int((j, i) in arcs) - int((i, j) in arcs)
            else:
                f = int(gains[t, e])
            x[i] += f
            x[j] -= f
            assert 0 <= x[i] <= 2 and 0 <= x[j] <= 2 and abs(x[i] - x[j]) <= 1
            if (i in ring) != (j in ring) and x[i] != x[j]:
                if (x[i] > x[j]) != (tape["lo"][t, e] > tape["hi"][t, e]):
                    flips.append(int(e))
        assert sorted(flips) == choice["border_flips"]
        np.testing.assert_array_equal(x, end[t])


def test_panels():
    for k, root in audit.ROOTS.items():
        assert DATA[k]["manifest"] == audit.records.booking.digest(
            root / "manifest.json"
        )
        expected = {
            "quiet": (161, 43, 42, 39, 35, 7),
            "pilot": (131, 25, 21, 19, 16, 5),
        }[k]
        data = DATA[k]["cases"]
        cases = [r for d in data.values() for r in d["rows"]]
        scored = [r for r in cases if r["horizon"]]

        def strong(meter):
            return sum(abs(r["actual"][meter]["score"]) >= 5 for r in scored)

        assert (
            sum(d["candidates"] for d in data.values()),
            len(cases),
            len(scored),
            strong("all"),
            strong("outside"),
            sum(r["length"] > r["other"] for r in scored),
        ) == expected
        for r in scored:
            assert (r["actual"]["all"]["score"] > 0) == (r["truth"] == "a")
            for mode in ("actual", "rounded"):
                assert r[mode]["all"]["tail_" + r["truth"]] >= 0.01 / 63
            for m, a in r["actual"].items():
                z, b = a["score"], r["rounded"][m]["score"]
                assert (
                    abs(z - b) <= 0.1 and z * b > 0 and (abs(z) >= 5) == (abs(b) >= 5)
                )


def test_longer():
    k = "quiet"
    name = "shuttle/L2-244191/quiet"
    root = audit.ROOTS[k]
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][name]
    info, tape, _, _ = audit.records.receive(root, name, pin)
    row = next(r for r in DATA[k]["cases"][name]["rows"] if r["launch"]["write"] == 27)
    r = row["launch"]
    ordered_check(info, tape, r)
    assert all(not p["border_flips"] for p in r["paths"])
    assert row["length"] == 5 and row["other"] == 1
    _, replay = audit.loops.analyze((name, r, 28, info, tape), horizon=20)
    for m in ("all", "outside"):
        z = replay["actual"][m]["score"]
        np.testing.assert_allclose(z, row["actual"][m]["score"], atol=0.1)
        assert z < -5
    assert audit.read.truth(info, tape, r) == "b"


if __name__ == "__main__":
    test_panels()
    for group, root in audit.ROOTS.items():
        pins = json.loads((root / "manifest.json").read_bytes())["cases"]
        for key, d in DATA[group]["cases"].items():
            info, tape, _, _ = audit.records.receive(root, key, pins[key])
            for row in d["rows"]:
                ordered_check(info, tape, row["launch"])
