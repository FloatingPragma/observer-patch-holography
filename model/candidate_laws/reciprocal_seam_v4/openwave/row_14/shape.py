"""Signed enclosure around a uniformly drawn charged report on the two camera trees."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from ...research.free_records.box import cli
from ...research.observer_clock import groups
from ...research.repair_geometry import camera
from ...research.tie_code.study import Q

DETAIL = (0, 1, 2, 8, 16, 22, 37)
FINAL = 37


def ranges(survey):
    d = np.zeros((10, 10), int)
    for a, b, _, _, _, distance in survey["records"]:
        d[a, b] = distance
    assert (d == d.T).all() and np.count_nonzero(d) == 90 and d.max() == 7
    return d


def reader(words, survey):
    # One row per sharp signed report. Retain the probability of every colour order.
    q, which = np.unique(np.array(Q)[words], axis=0, return_inverse=True)
    which = which.ravel()
    assert len(q) == 1260 and (q.sum(axis=1) == 0).all()
    d = ranges(survey)
    charged = q != 0
    assert (charged.sum(axis=1) == 8).all()
    enclosed = np.stack([q @ (d <= k) for k in range(1, 7)], axis=2)
    eight = (enclosed * charged[:, :, None]).sum(axis=1) / 24
    assert np.max(abs(eight.mean(axis=0))) < 1e-13
    # Add either upper as a possible ninth anchor. The other remains external.
    i, j = np.where(~charged)
    nine = (enclosed.sum(axis=1)[i] - enclosed[i, j]).reshape(-1, 2, 6) / 27
    moment = nine.sum(axis=2)
    fixed = q[:, 9] == 0
    original = enclosed[:, :9].sum(axis=1) / 27 * fixed[:, None]
    # Restrict also to observers who can reconstruct three connected triples.
    alternatives = []
    for lay in groups.placements(survey):
        peer = lay["peer"]
        mask = (q[:, peer] == 0) & ((q[:, lay["triples"]] != 1).sum(axis=2) == 1).all(
            axis=1
        )
        score = (enclosed.sum(axis=1) - enclosed[:, peer]).sum(axis=1) / 27
        alternatives.append(np.where(mask, score, np.nan))
    matches = np.stack(alternatives, axis=1)
    ok = np.isfinite(matches).any(axis=1)
    matches[~ok] = 0
    tests = dict(
        eight=eight,
        nine_low=nine.min(axis=1),
        nine_high=nine.max(axis=1),
        any_moment=np.stack((moment.min(axis=1), moment.max(axis=1)), axis=1),
        fixed_nine=original,
        matched=fixed.astype(float),
        groups=np.stack(
            (ok.astype(float), np.nanmin(matches, axis=1), np.nanmax(matches, axis=1)),
            axis=1,
        ),
    )
    for name, m in (
        ("upper", fixed),
        ("lower", q[:, 9] == -3),
        ("colour", q[:, 9] == 1),
    ):
        tests["eight_" + name] = eight * m[:, None]

    def compare(p, detailed):
        prob = np.bincount(which, weights=p, minlength=len(q))
        assert abs(prob.sum() - 1) < 2e-12
        result = {
            k: (prob @ a).tolist() for k, a in tests.items() if detailed or k == "eight"
        }
        result["mask"] = float(np.dot(result["eight"], 2.0 ** (-np.arange(2, 8))))
        return result

    return compare


def trial(survey, row, owners, witness):
    assert survey["owners"] == row["keys"]
    data = camera.sector(row)
    compare = reader(data[0], survey)
    x = camera.inputs(row, owners, witness, data)
    v = np.column_stack(
        (x[:, 0] + x[:, 1], x[:, 0] - x[:, 1], x[:, 2] + x[:, 3])
    ) / np.sqrt(2)
    park = v[:, :1].copy()
    gates = list(camera.gates(row, data))
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None]
    series = []
    controls = {}
    for t in range(FINAL + 1):
        p = abs(v) ** 2
        series.append(compare(p[:, 0], t in DETAIL))
        if t in DETAIL:
            controls[str(t)] = dict(
                reversed=compare(p[:, 1], False),
                copied=compare(p[:, :2].mean(axis=1), False),
                positive=compare(p[:, 2], False),
                parked=compare(abs(park[:, 0]) ** 2, True),
            )
            assert abs(controls[str(t)]["parked"]["matched"] - 1) < 2e-12
        if t < FINAL:
            v *= phase
            park *= phase
            for k in row["layers"][t % len(row["layers"])]:
                a, b, s = gates[k]
                v = a * v + (b * v)[s]
                if 9 not in row["edges"][k]:
                    park = a * park + (b * park)[s]
    panel = np.array([r["eight"] for r in series])
    assert panel[4:11].min() > 0.001 and panel[20:26].max() < -0.00001
    assert min(series[8]["nine_low"]) > 0.008
    assert series[22]["any_moment"][1] < -0.009
    return dict(
        owners=row["keys"],
        layers=len(row["layers"]),
        series=series,
        minimum_4_10=float(panel[4:11].min()),
        maximum_20_25=float(panel[20:26].max()),
        controls=controls,
    )


def read(mounted=False):
    owners, panel, chart = groups.charts(mounted)
    raw = Path(groups.__file__).with_name("echo.json").read_bytes()
    echo = json.loads(raw)
    assert chart["manifest_sha256"] == echo["camera_manifest"]
    assert chart["window"] == echo["camera_window"]
    layouts = [
        trial(*args[:2], owners, args[2])
        for args in zip(
            echo["layouts"], chart["layouts"], panel["witnesses"], strict=True
        )
    ]
    return dict(
        manifest=chart["manifest_sha256"],
        window=chart["window"],
        echo_sha256=sha256(raw).hexdigest(),
        footprints=chart["footprints"],
        run=panel["run"],
        layouts=layouts,
    )


if __name__ == "__main__":
    cli(read, __file__)
