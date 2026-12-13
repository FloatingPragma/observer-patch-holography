"""Transfer the timing calibration to the two strict openings on the archived layouts."""

import json
from pathlib import Path

import numpy as np

from ..free_records.box import cli
from ..repair_geometry import camera
from ..repair_geometry.geometry import charts
from ..common_source.motion import COUNTS


def mark(row):
    # Give each of the three equal-charge alternatives in a word one new name.
    # The same fixed exterior and the same fields solve the charge constraint.
    old, stride, _, flux = camera.sector(row)
    i, j = np.where(old == 3)
    words = old[i].copy()
    words[np.arange(len(words)), j] = 2
    codes = words @ stride
    perm = codes.argsort()
    assert len(codes) == 75600 and np.all(np.diff(codes[perm]) > 0)
    return words[perm], stride, codes[perm], flux[i[perm]]


def run(row, owners, witness, survey, baseline):
    edges = row["edges"]
    assert edges == survey["ordered_edges"] and row["keys"] == survey["owners"]
    home = row["centre"]
    assert row["colours"][home] == 3
    data = mark(row)
    tagged = dict(row, colours=list(row["colours"]))
    tagged["colours"][home] = 2
    x = camera.inputs(tagged, owners, witness, data)
    v = x
    terms = list(camera.gates(row, data))
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None]
    period = len(row["layers"])
    assert period == survey["period"]
    pos = np.where(data[0] == 2)[1]
    assert set(pos[np.any(v != 0, axis=1)]) == {home}

    def advance(u, k):
        u = u * phase
        for j in row["layers"][k % period]:
            a, b, s = terms[j]
            u = a * u + (b * u)[s]
        return u

    samples = {0: v}
    reports = {}
    first = {}
    for k in range(max(COUNTS) + 1):
        if k > 0:
            v = advance(v, k - 1)
        for j in set(pos[np.any(v != 0, axis=1)]):
            if int(j) not in first:
                first[int(j)] = k
                samples[k] = v
        if k in COUNTS:
            reports[k] = v
    joint = []
    radius = [0] * 10
    for a, b, t, r, _, _ in survey["records"]:
        if a != home:
            continue
        assert first[b] == t
        u = (
            (samples[t][:, ::2] + samples[t][:, 1::2])
            * (pos == b)[:, None]
            / np.sqrt(2)
        )
        received = (abs(u) ** 2).sum(axis=0)
        for k in range(t, r):
            assert not np.any(u[pos == home])
            u = advance(u, k)
        together = (abs(u[pos == home]) ** 2).sum(axis=0)
        assert np.all(together > 0) and np.all(together <= received)
        radius[b] = (r - 1) // period
        joint.append(
            dict(
                target=row["keys"][b],
                arrival=t,
                returned=r,
                range=radius[b],
                first_weight=received.tolist(),
                joint_weight=together.tolist(),
            )
        )
    assert len(joint) == 9 and radius[:9] == row["distances"]
    # Read the original sites on fresh launches, without intervening clicks.
    assess = camera.readout(dict(row, distances=radius[:9]), data)
    comparison = []
    for old in baseline["readings"]:
        k = old["count"]
        arms = assess(reports[k])
        result = dict(count=k)
        for key in ("N", "P"):
            result[key] = {
                metric: [old[key][metric], arms[key][metric]]
                for metric in ("enclosed", "matched_enclosed", "matched_one_weak_each")
            }
        comparison.append(result)
    return dict(
        source=row["keys"][home], period=period, joint=joint, profile=comparison
    )


def read(mounted=False):
    owners, panel, c = charts(mounted)
    echo = json.loads(Path(__file__).with_name("echo.json").read_bytes())
    baseline = json.loads(Path(camera.__file__).with_suffix(".json").read_bytes())
    assert (
        echo["camera_manifest"] == c["manifest_sha256"] == baseline["manifest_sha256"]
    )
    panels = [
        run(*args)
        for args in zip(
            c["layouts"],
            [owners] * 2,
            panel["witnesses"],
            echo["layouts"],
            baseline["layouts"],
            strict=True,
        )
    ]
    return dict(
        manifest=c["manifest_sha256"],
        joint_order=["N", "P"],
        profile_order=["original", "tagged"],
        layouts=panels,
    )


if __name__ == "__main__":
    cli(read, __file__)
