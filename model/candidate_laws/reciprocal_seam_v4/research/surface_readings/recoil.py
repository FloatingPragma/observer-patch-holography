"""Common recoil scale test from transfer probes, with laboratory targets read last."""

from pathlib import Path
import sys
from itertools import permutations
from math import pi, prod, sqrt, atan2
import json
import csv
from hashlib import sha256
import numpy as np
import networkx as nx
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference import (  # noqa: E402
    blind_gap as bg,
    spatial_gap as sg,
    mass_table,
)

EPS = 1e-8 + 1e-12


def radius(n, raw):
    # A common unknown phase can be aligned at ANY vertex of the measurement tree.
    graph = nx.Graph()
    for i, cols in enumerate(bg.SUPPORT):
        for j in cols[1:]:
            graph.add_edge((i, j - 1), (i, j))
        if i:
            graph.add_edge((i - 1, cols[0]), (i, cols[0]))
    assert nx.is_tree(graph) and len(graph) == 24
    lower = min(min(v) for v in raw["sharp"])
    upper = max(max(v) for v in raw["sharp"])
    assert lower - EPS > 0.49**2 and upper + EPS < 0.51**2
    impact = np.arcsin(2 * sqrt(2) * EPS / 0.49**2)

    def frobenius(root):
        d = nx.single_source_shortest_path_length(graph, root)
        return sqrt(
            sum((EPS / 0.98 + 0.51 * d[i, j] * impact) ** 2 for i, j in graph if i < n)
        )

    return min(map(frobenius, graph)) * sqrt((8 + n - 1) // n) + 1e-10


def local_replay(raw):
    t = bg.reconstruct(raw)
    ob = bg.read(t)
    n = ob["period"]
    # Product of hop magnitudes on disjoint two-hop paths, from sharp probabilities only.
    two = [raw["sharp"][j][3] for j in range(0, n, 2)]
    scale = [2 * prod(sqrt(x + sign * EPS) for x in two) for sign in [-1, 0, 1]]
    shift = 2 * radius(n, raw)
    out = []
    for edge, q in enumerate([0, pi]):
        u = t[:n] @ bg.repeat(n, q)
        a, sv, b = np.linalg.svd(u)
        assert max(abs(sv - 1)) < 1e-11
        w = np.linalg.eigvals(a @ b)
        w = w[np.argsort(np.angle(w))]
        for i, z in enumerate(w):
            gaps = [abs(z - v) for j, v in enumerate(w) if j != i]
            if min(gaps) < shift:
                assert n == 4 and edge == 0
                continue
            cell = [
                prod(x + s * shift for x in gaps) / scale[1 - s] for s in [-1, 0, 1]
            ]
            out.append(
                dict(
                    edge=edge,
                    band=i,
                    phase=float(np.angle(z)),
                    cell=cell,
                    seat=[x / n**2 for x in cell],
                )
            )
    assert len(out) == 2 * n - (2 if n == 4 else 0)
    return out, ob


def independent(seed, setting, recovered, n):
    # Separate direct eight-seat propagation from the actual link fields. No use of the inverted transfer.
    sector, order = sg.guide(seed, setting)
    u = sg.step(sector, order)

    def eig(q):
        k = np.arange(-1, 7)
        rot = np.exp(1j * (pi * (n // 2) + q) * (k // n))
        return np.linalg.eigvals(u[1 : n + 1] @ (np.eye(n)[k % n] * rot[:, None]))

    # Match overall phase with an observed sharp estimate from a single amplitude.
    gauge = u[1, 0] / abs(u[1, 0])
    result = []
    for row in recovered:
        q = row["edge"] * pi
        z = np.exp(1j * row["phase"]) * gauge

        def follow(t):
            waves = eig(t)
            return np.angle(waves[np.argmin(abs(waves - z))] / z)

        centre = follow(q)
        assert abs(centre) < 1e-11

        def diff(h):
            return (2 * centre - follow(q + h) - follow(q - h)) / h**2

        curvature = (4 * diff(0.0005) - diff(0.001)) / 3
        inverse = 1 / abs(curvature)
        lo, ref, hi = row["cell"]
        result.append(abs(inverse / ref - 1))
        assert lo < inverse < hi
        row["direct_signed"] = 1 / curvature / n**2
    return max(result)


def collect():
    src = json.loads(sg.INPUT.read_bytes())
    if sg.ROOT.exists():
        sg.mounted(src["sources"])
    assert mass_table.OUT.read_text() == mass_table.render()
    with mass_table.OUT.open() as f:
        table = list(csv.DictReader(f))
    assert len(table) == 108 and all(
        not row["mass_kg"] and not row["mass_eV"] for row in table
    )
    data = json.loads(bg.OUT.read_bytes())
    assert data["manifest"] == src["manifest"] == sg.PIN
    assert data["packet"] == src["packet_sha256"] == sg.SOURCE
    groups = {}
    radii = {}
    errors = []
    uniform = []
    beats = []
    for name, panel in data["panels"].items():
        rows, read = local_replay(panel["raw"])
        n = read["period"]
        radii[n] = radius(n, panel["raw"])
        p = [r for r in table if r["profile"] == name]
        assert len(p) == 9
        seed = src["sources"][0]
        arm = next(x for x in seed["settings"] if f"{x['pattern']}_{x['f']}" == name)
        errors.append(independent(seed, arm, rows, n))
        for registration in src["sources"]:
            original = next(
                t
                for t in registration["settings"]
                if f"{t['pattern']}_{t['f']}" == name
            )
            raw = bg.observations(sg.step(*sg.guide(registration, original)))
            for label, value in raw.items():
                assert np.max(abs(np.array(value) - panel["raw"][label])) < 1e-12
        for j, r in enumerate(p):
            assert n == int(r["period_seats"])
            phase = abs(
                atan2(
                    float(r["port_c"]) - float(r["port_d"]),
                    float(r["port_a"]) - float(r["port_b"]),
                )
            )
            assert abs(phase - read["forecast"]) < read["angle_tolerance"] + float(
                r["port_tolerance"]
            )
            if n == 2:
                for row in rows:
                    if row["edge"] == 0:
                        lo, ref, hi = row["cell"]
                        assert lo <= float(r["return_inverse_curvature"]) <= hi
                        assert (
                            float(r["spatial_inertia_lo"])
                            <= ref
                            <= float(r["spatial_inertia_hi"])
                        )
                uniform.append(
                    abs(float(r["return_inverse_curvature"]) - rows[0]["cell"][1])
                )
            if n == 4:
                assert (
                    float(r["mode1_current"]) < -0.35
                    and float(r["mode2_current"]) > 0.35
                )
                assert phase < float(r["port_tolerance"])
            if n != 4 and j == 0:
                err = float(r["port_tolerance"])
                beats.append(dict(profile=name, beat=[phase - err, phase, phase + err]))
        for r in rows:
            r.update(profile=name, period=n, setting=arm["f"])
        groups[name] = rows
    return dict(
        manifest=sg.PIN,
        packet=sg.SOURCE,
        mounted_check=sg.ROOT.exists(),
        records=len(table),
        radii=radii,
        panels=groups,
        max_relative_pitch_error=max(errors),
        max_absolute_uniform_error=max(uniform),
        beats=beats,
        files={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in [sg.INPUT, bg.OUT, mass_table.OUT]
        },
    )


def comparison(rows, mode, targets, group="any"):
    def same(a, b):
        if group == "profile":
            return a["profile"] == b["profile"]
        if group == "field":
            return a["setting"] == b["setting"]
        if group == "positive":
            return a["direct_signed"] > 0 and b["direct_signed"] > 0
        return True

    def label(x):
        return [x["profile"], x.get("edge"), x.get("band")]

    rec = []
    for a, b in permutations(rows, 2):
        if not same(a, b):
            continue
        al, ac, ah = a[mode]
        bl, bc, bh = b[mode]
        if al > bh:
            continue
        rec.append(
            dict(light=label(a), heavy=label(b), ratio=[bl / ah, bc / ac, bh / al])
        )

    def hit(r, target):
        v, e = target
        return r["ratio"][0] <= v + 3 * e and r["ratio"][2] >= v - 3 * e

    def bracket(target):
        below = [r["ratio"][2] for r in rec if r["ratio"][2] < target[0]]
        above = [r["ratio"][0] for r in rec if r["ratio"][0] > target[0]]
        return [max(below, default=None), min(above, default=None)]

    return dict(
        brackets={k: bracket(v) for k, v in targets.items()},
        pairs=len(rec),
        maximum=max(rec, key=lambda r: r["ratio"][2]),
        matches={k: int(sum(hit(r, t) for r in rec)) for k, t in targets.items()},
        nearest={
            k: min(rec, key=lambda r: abs(r["ratio"][1] - t[0]))
            for k, t in targets.items()
        },
    )


def instrument_control(target):
    # Foreign calibration signals, never included in the native roster. Recover both a planted
    # high ratio and a changed one without letting the reconstruction see these input values.
    def fake(d):
        step = np.eye(8, dtype=complex)
        for first in [0, 1]:
            h = np.diag(np.tile([0, d], 4))
            for left in range(first, 7, 2):
                h[left : left + 2, left : left + 2] += (
                    pi / 4 * np.array([[1.0, -1.0], [-1.0, 1.0]])
                )
            step = expm(-1j * h) @ step
        return bg.observations(step)

    def analytic(d):
        g = pi / 4
        w = np.hypot(g, d / 2)
        p = (g * np.sin(w) / w) ** 2
        delta = 2 * np.arcsin(d * np.sin(w) / (2 * w))
        return np.sin(delta) / p

    base = 3 / 108
    d = brentq(
        lambda d: analytic(base) / analytic(d) - target,
        base / 500,
        base / 100,
        xtol=1e-15,
    )

    def invert(d):
        rows, ob = local_replay(fake(d))
        assert ob["period"] == 2
        return rows[0]["cell"]

    def test(d):
        x, y = invert(base), invert(d)
        interval = [x[0] / y[2], x[1] / y[1], x[2] / y[0]]
        assert interval[0] < analytic(base) / analytic(d) < interval[2]
        return interval

    planted, changed = test(d), test(1.2 * d)
    assert planted[0] < target < planted[2] and changed[2] < target
    return dict(foreign_detuning=d, planted=planted, changed=changed)


def main():
    data = collect()
    targets = json.loads((HERE / "targets.json").read_bytes())
    rows = [r for p in data["panels"].values() for r in p]
    data["stationary"] = len(rows)
    tests = {"nearest_beat": comparison(data["beats"], "beat", targets)}
    for mode in ["seat", "cell"]:
        for restriction in ["any", "field", "profile", "positive"]:
            tests[f"{mode}_{restriction}"] = comparison(
                rows, mode, targets, restriction
            )
    data["tests"] = tests
    assert all(not any(r["matches"].values()) for r in tests.values())
    data["detector_control"] = instrument_control(targets["muon_electron"][0])
    data["muon_energy_bound_mev"] = tests["seat_any"]["maximum"]["ratio"][2] * (
        0.51099895069 + 3 * 0.00000000016
    )
    data["held_muon_energy_mev"] = [105.6583755, 0.0000023]
    print(data["detector_control"], data["muon_energy_bound_mev"])
    for k, r in tests.items():
        print(k, r["maximum"]["ratio"], r["matches"])
    print(
        data["stationary"],
        data["max_relative_pitch_error"],
        data["max_absolute_uniform_error"],
    )
    (HERE / "recoil.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
