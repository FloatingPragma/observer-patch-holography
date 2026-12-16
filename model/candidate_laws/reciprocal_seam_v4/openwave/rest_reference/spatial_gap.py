"""Read an inverse length from finite profiles and predict a reserved time beat."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import pairwise
import json
from math import acos, acosh, cos, cosh, sinh, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics
from ..row_27.guide_scale import ROOT

INPUT = Path(__file__).with_name("spatial_inputs.json")
OUT = Path(__file__).with_suffix(".json")
SOURCE = "aa7c06474db62d280877a5aaf43ad75ffc2694228290f2b88f2907a71526094c"
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
RAYS = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [1, 1j], [1, -1j]], complex)
RAYS[2:] /= sqrt(2)
TILTS = (0.16, 0.32, -0.24, 0.18j, 0.0)
EPS = 1e-8


def extract(packet):
    raw = packet.read_bytes()
    if sha256(raw).hexdigest() != SOURCE:
        raise ValueError("Unexpected return packet")
    data = json.loads(raw)
    assert data["manifest_sha256"] == PIN
    records = []
    for src in data["sources"]:
        record = {
            k: src[k]
            for k in (
                "group",
                "lower_at",
                "entry",
                "path",
                "path_rows",
                "path_slots",
                "path_priorities",
            )
        }
        record["settings"] = [
            {k: x[k] for k in ("f", "pattern", "wire", "ports", "beat_error")}
            for x in src["settings"]
        ]
        records.append(record)
    return dict(
        packet_sha256=SOURCE,
        manifest=PIN,
        dynamics=data["dynamics_sha256"],
        sources=records,
    )


def mounted(records):
    raw = (ROOT / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    size = json.loads(raw)["owners"]

    def table(name, kind, n):
        return np.memmap(
            ROOT / "material" / name, mode="r", dtype=kind, shape=(size, n)
        )

    keys = table("keys.u64", "<u8", 1)
    adj = table("neighbors.u32", "<u4", 3)
    rev = table("reverse.u8", "u1", 3)
    priority = table("rows.u8", "<u2", 24)
    for src in records:
        rows = src["path_rows"]
        assert keys[rows, 0].tolist() == src["path"]
        for (a, b), (i, j), p in zip(
            pairwise(rows), src["path_slots"], src["path_priorities"], strict=True
        ):
            assert (
                adj[a, i] == b and adj[b, j] == a and rev[a, i] == j and rev[b, j] == i
            )
            assert priority[a, 4 + i] == priority[b, 4 + j] == p > 0


def guide(src, setting):
    sites = src["path"][-8:]
    edges = list(pairwise(sites))
    order = sorted(range(7), key=src["path_priorities"][-7:].__getitem__)
    fields = setting["wire"]["segment_fields"][-7:]
    sector = dynamics.Sector(
        [edges[j] for j in order],
        {s: 5 if i == 0 else 0 for i, s in enumerate(sites)},
        [fields[j] for j in order],
    )
    assert [set(order[j] for j in layer) for layer in sector.layers] == [
        {0, 2, 4, 6},
        {1, 3, 5},
    ]
    ix = np.argsort([sites.index(sector.owners[w.index(5)]) for w in sector.words])
    wire = setting["wire"]
    fixed = Counter()
    for s, label in wire["labels"]:
        fixed[s] += dynamics.CHARGE_THIRDS[label]
    # Frozen prefix once the lower is at the head of the eight-site segment.
    for a, b, f, _ in wire["held_links"]:
        fixed[a] -= f
        fixed[b] += f
    for (a, b), f in zip(
        pairwise(src["path"][:-7]), wire["segment_fields"][:-7], strict=True
    ):
        value = f if a == src["path"][0] and src["lower_at"] == "A" else f + 3
        fixed[a] -= value
        fixed[b] += value
    for i, j in enumerate(ix):
        charges = fixed.copy()
        charges[sites[i]] -= 3
        for (a, b), f in zip(sector.edges, sector.fluxes[j], strict=True):
            charges[a] -= f
            charges[b] += f
        assert not any(charges.values())
    return sector, ix


def step(sector, ix):
    a, b = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    return (b @ a)[np.ix_(ix, ix)]


def shoot(u, s):
    v = (-1.0) ** np.arange(4) * np.exp(-s * np.arange(4))
    v /= np.linalg.norm(v)
    launch = np.kron(v, RAYS)
    end = (launch @ u.T).reshape(6, 4, 2)[:, 1:3]
    hit = abs(np.einsum("rci,ri->rc", end, RAYS.conj())) ** 2
    total = np.sum(abs(end[:2]) ** 2, axis=2)
    return abs(v[1:3]) ** 2, np.concatenate((hit, total)).T


def trace_interval(w, obs):
    # Known launch weight w. Six projections minus two total populations.
    middle = (sum(obs[:6]) - sum(obs[6:])) / (4 * w)
    error = 2 * (EPS + 1e-12) / w
    if middle <= error:
        raise ValueError("trace sign unresolved")
    return np.sqrt([middle - error, middle, middle + error])


def infer(a, b):
    x, y = [cosh(t) - 1 for t in TILTS[:2]]
    spread = b - a[::-1]
    p = spread / (y - x)
    c = a - p[::-1] * x
    if p[0] <= 0 or min(c) <= 0 or max(c) >= 1 or p[2] >= 1:
        return None

    def result(u, v):
        pole = acosh(1 + (1 - u) / v)
        return [v, u, pole, 1 / pole, sqrt(2 * (1 - u)), acos(u), sqrt(1 - u * u) / v]

    return np.array([result(u, v) for u, v in zip(c, p, strict=True)])


def judge(records):
    rows = [
        [trace_interval(w, r) for w, r in zip(*arm, strict=True)] for arm in records
    ]
    grid = infer(rows[0][0], rows[1][0])
    if grid is None:
        return dict(accepted=False, reason="outside positive branch")
    p, c = grid[:, 0], grid[:, 1]
    missed = []
    for i, (s, row) in enumerate(zip(TILTS, rows, strict=True)):
        x = cos(s.imag) - 1 if isinstance(s, complex) else cosh(s) - 1
        pred = c + (p if x >= 0 else p[::-1]) * x
        for cell, t in enumerate(row):
            if i < 2 and cell == 0:
                continue
            missed.append(max(0.0, t[0] - pred[2], pred[0] - t[2]))
    if max(missed) > 0:
        return dict(
            accepted=False,
            reason="missed reserved traces",
            largest_miss=float(max(missed)),
        )
    names = (
        "transfer",
        "intercept",
        "kappa",
        "length",
        "mass_term",
        "half_gap",
        "inertia",
    )

    # v_screen = delta/kappa, v_kinetic^2 = delta/inertia.
    # Use the joint identity to retain correlations in the ratio.
    def ratio(delta, pole):
        h = delta / 2
        return sqrt(h / tan(h)) * sinh(pole / 2) / (pole / 2)

    delta, pole = grid[:, 5], grid[:, 2]
    return dict(
        speed_ratio=[ratio(max(delta), min(pole)), ratio(min(delta), max(pole))],
        accepted=True,
        bounds={
            k: [float(min(r)), float(max(r))]
            for k, r in zip(names, grid.T, strict=True)
        },
    )


def report(data):
    assert data["manifest"] == PIN and data["packet_sha256"] == SOURCE
    assert sha256(Path(dynamics.__file__).read_bytes()).hexdigest() == data["dynamics"]
    profiles = {}
    tests = []
    for src in data["sources"]:
        for row in src["settings"]:
            u = step(*guide(src, row))
            records = [shoot(u, s) for s in TILTS]
            predicted = judge(records)
            key = f"{row['pattern']}_{row['f']}"
            obs = [(w.tolist(), x.tolist()) for w, x in records]
            if key in profiles:
                for (_, x), (_, y) in zip(profiles[key]["data"], obs, strict=True):
                    np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)
            else:
                profiles[key] = dict(data=obs, **predicted)
            a, b, c, d = row["ports"]
            beat = abs(float(np.arctan2(c - d, a - b)))
            inside = None
            if predicted["accepted"]:
                lo, hi = predicted["bounds"]["half_gap"]
                inside = (
                    2 * lo - row["beat_error"] <= beat <= 2 * hi + row["beat_error"]
                )
            tests.append(
                dict(
                    group=src["group"],
                    entry=src["entry"],
                    key=key,
                    accepted=predicted["accepted"],
                    held_beat=beat,
                    inside=inside,
                )
            )
    return dict(
        manifest=PIN, packet_sha256=SOURCE, profiles=profiles, comparisons=tests
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--packet", type=Path)
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    if args.packet:
        INPUT.write_text(json.dumps(extract(args.packet), separators=(",", ":")) + "\n")
    data = json.loads(INPUT.read_text())
    if args.mounted:
        mounted(data["sources"])
    OUT.write_text(json.dumps(report(data), indent=2, allow_nan=False) + "\n")
