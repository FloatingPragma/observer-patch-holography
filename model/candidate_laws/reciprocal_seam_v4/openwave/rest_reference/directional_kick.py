"""Directional charge responses from fresh, terminal reads on guide 1235."""

from argparse import ArgumentParser
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ..row_27 import guide_scale
from . import blind_gap as b

OUT = Path(__file__).with_suffix(".json")
PORTS = OUT.with_name("directional_ports.json")
CUTS = np.array([2, 3, 4])
AXES = np.eye(3, dtype=int)
RESERVED = np.array([[1, 0, -1], [1, 1, 1]])
ANGLE = 0.02
TEST_ANGLE = 0.13


def extract():
    """Take eight port triads per guide, after checking the release and slots."""
    sources = json.loads(b.sg.INPUT.read_bytes())["sources"]
    b.sg.mounted(sources)
    meta = json.loads((guide_scale.ROOT / "manifest.json").read_bytes())
    path = guide_scale.ROOT / "material" / "ports.u8"
    item = meta["files"]["level202-r13952/material/ports.u8"]
    assert path.stat().st_size == item["bytes"] == 3 * meta["owners"]
    raw = np.memmap(path, mode="r", dtype="u1", shape=(meta["owners"], 3))
    sites = [
        dict(
            group=s["group"],
            entry=s["entry"],
            owners=s["path"][-8:],
            ports=raw[s["path_rows"][-8:]].tolist(),
        )
        for s in sources
    ]
    return dict(manifest=b.sg.PIN, port_file_sha256=item["sha256"], sites=sites)


def directions():
    return {
        p: sign * e
        for sign, triad in zip([1, -1], guide_scale.AXES, strict=True)
        for p, e in zip(triad, AXES, strict=True)
    }


def signed_steps(sources, port_data):
    assert port_data["manifest"] == b.sg.PIN
    axes = directions()
    result = []
    for s, row in zip(sources, port_data["sites"], strict=True):
        assert (row["group"], row["entry"], row["owners"]) == (
            s["group"],
            s["entry"],
            s["path"][-8:],
        )
        steps = []
        for (a, c), (j, k) in zip(
            pairwise(row["ports"]), s["path_slots"][-7:], strict=True
        ):
            assert np.array_equal(axes[a[j]], -axes[c[k]])
            steps.append(axes[a[j]])
        steps = np.array(steps)
        signs = steps.sum(axis=1)
        assert np.all(abs(signs) == 1) and np.all(signs[1:] == -signs[:-1])
        result.append(
            dict(
                group=s["group"],
                entry=s["entry"],
                steps=steps.tolist(),
                central_four=steps[1:5].sum(axis=0).tolist(),
            )
        )
    return result


def survey(src):
    """Use the signed port convention only. No length or angle fit."""
    archive = json.loads(guide_scale.OUT.read_bytes())
    assert archive["manifest"] == b.sg.PIN
    rows = {r[0]: r for r in archive["rows"][str(src["entry"])]}
    path = [rows[i] for i in src["path_rows"][-8:]]
    assert [r[1] for r in path] == src["path"][-8:]
    axes = directions()
    ports = []
    for (r, s), (j, k) in zip(pairwise(path), src["path_slots"][-7:], strict=True):
        assert (r[6 + j], s[6 + k], r[9 + j], s[9 + k]) == (s[0], r[0], k, j)
        assert np.array_equal(axes[r[3 + j]], -axes[s[3 + k]])
        ports.append(r[3 + j])
    x = np.cumsum([np.zeros(3, dtype=int), *(axes[p] for p in ports)], axis=0)
    return ports, x - x[1]


def modes(raw):
    repeat = b.repeat(2)
    vals, modes = np.linalg.eig((b.reconstruct(raw) @ repeat)[:2])
    j = int(np.angle(vals[0] / vals[1]) > 0)
    return [repeat @ modes[:, i] / 2 for i in (j, 1 - j)]


def rates(guide, w, n):
    sector, order = guide
    initial = np.empty_like(w, dtype=complex)
    initial[order] = w
    return abs(sector.evolve(n, initial)[order]) ** 2


def compare(guide, v, x, q, angle):
    """Two signs. A separate copy for each stop, with no intermediate read."""
    assert np.ptp(x[2:6] @ q) == 1
    records = []
    for sign in (1, -1):
        w = v * np.exp(1j * sign * angle * (x @ q))
        initial, mid, end = (rates(guide, w, n) for n in (0, 1, 2))

        def right(p):
            return np.array([p[j + 1 :].sum() for j in CUTS])

        current = 4 * (right(end) - right(initial))
        assert abs(current[1] - 4 * (end[4] - mid[4])) < 2e-13
        records.append(
            dict(
                sign=sign,
                before=right(initial).tolist(),
                after=right(end).tolist(),
                seat4=[float(mid[4]), float(end[4])],
                current=current.tolist(),
            )
        )
    odd = (np.array(records[0]["current"]) - records[1]["current"]) / (
        2 * np.sin(angle)
    )
    return dict(kick=q.tolist(), angle=angle, stops=records, odd=odd.tolist())


def panel(guide, v, x):
    runs = [compare(guide, v, x, e, ANGLE) for e in AXES]
    j = np.array([row["odd"] for row in runs]).T
    d = np.diff(x, axis=0)[CUTS]
    matrix = d.T @ j
    reserved = []
    for q in RESERVED:
        row = compare(guide, v, x, q, TEST_ANGLE)
        row["expected"] = (j @ q).tolist()
        reserved.append(row)
    return dict(
        quarter_turn=compare(guide, v, x, AXES[1], np.pi / 2),
        axes=runs,
        controls=reserved,
        response=matrix.tolist(),
        singular=np.linalg.svd(matrix, compute_uv=False).tolist(),
    )


def read(arm, src, x, raw):
    guide = b.sg.guide(src, arm)
    sharp = np.eye(8)[3]
    a = float(rates(guide, sharp, 1)[3])
    c = float(rates(guide, sharp, 2)[4])
    two_hops = float(rates(guide, np.eye(8)[2], 2)[4])
    transfer = np.sqrt(two_hops)
    assert abs(transfer - c / a) < 1e-13
    branches = [panel(guide, v, x) for v in modes(raw)]
    # Single-holder inversion, independent of the reserved four temporal ports.
    answers = []
    for branch in branches:
        plus, minus = branch["quarter_turn"]["stops"]
        t = 2 * (plus["seat4"][1] - minus["seat4"][1])
        answers.append(
            dict(
                slope=float(t),
                half_gap=float(2 * np.arctan(t / transfer)),
                curvature=float((transfer**2 + t**2) / (2 * t)),
            )
        )
    u, v, r, s = arm["ports"]
    held = abs(float(np.arctan2(r - s, u - v))) / 2
    return dict(
        f=arm["f"],
        branches=branches,
        sharp=[a, c],
        two_hops=two_hops,
        transfer=float(transfer),
        forecasts=answers,
        held_half_gap=held,
    )


def report():
    archive = json.loads(b.sg.INPUT.read_bytes())
    probes = json.loads(b.OUT.read_bytes())
    assert archive["manifest"] == probes["manifest"] == b.sg.PIN
    src = archive["sources"][0]
    assert (src["group"], src["entry"]) == (2, 1235)
    ports, x = survey(src)
    steps = signed_steps(archive["sources"], json.loads(PORTS.read_bytes()))
    assert steps[0]["steps"] == np.diff(x, axis=0).tolist()
    cases = [
        read(arm, src, x, probes["panels"][f"uniform_{arm['f']}"]["raw"])
        for arm in src["settings"]
        if arm["pattern"] == "uniform"
    ]
    return dict(
        manifest=archive["manifest"],
        group=2,
        entry=1235,
        owners=src["path"][-8:],
        ports=ports,
        slots=x.tolist(),
        cuts=CUTS.tolist(),
        paths=steps,
        panels=cases,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    if parser.parse_args().mounted:
        PORTS.write_text(json.dumps(extract(), indent=2) + "\n")
    result = report()
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for case in result["panels"]:
        print(case["f"], case["forecasts"][0], case["branches"][0]["singular"])
