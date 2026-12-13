"""Measure a waiting link's phase relative to the same link on an active visit."""

import argparse
import cmath
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from . import long

HERE = Path(__file__).parent


def trial(label, flux):
    s = Sector(((0, 1),), {0: 5, 1: label}, (flux,))
    v = s.evolve(1)
    p = float(abs(v[1]) ** 2)
    o = float(abs(v[0] - v[1]) ** 2 / 2)
    a = (1 - 2 * o) / (2 * p)
    g = math.asin(math.sqrt(p * (1 + a * a))) / math.sqrt(1 + a * a)
    return dict(transfer=p, odd=o, g=g, gap=2 * g * a)


def column(g, gap):
    d = gap / 2
    r = math.hypot(d, g)
    phase = cmath.exp(-1j * (g + d))
    z = math.sin(r) / r
    return (
        phase * (math.cos(r) + 1j * d * z),
        phase * 1j * g * z,
        phase * (math.cos(r) - 1j * d * z),
    )


def model(gate, birth):
    a, b, c = column(gate["g"], gate["gap"])
    h, _, _ = column(birth["g"], birth["gap"])
    v, f, _ = column(birth["g"], 0)
    x, y, z = a * h, b * v, b * f
    r = x.conjugate() * y
    t = (x * b).conjugate() * y * c
    base = abs(x * b) ** 2 + abs(y * c) ** 2 + abs(z * c) ** 2
    return r, t, base


def measure(write, ref, paid):
    s = Sector(((0, 2), (0, 1)), {0: 5, 1: 4, 2: 0}, (ref, write))
    gates = []
    for j, layer in enumerate(s.layers):
        h = s._generator(layer)
        if not paid:
            # Retain the exchange and the price of the active link alone.
            h = h - np.diag(np.asarray(s.fluxes)[:, 1 - j] ** 2 / 108)
        gates.append(expm(-1j * h))
    v = gates[1] @ gates[0] @ s.launch()
    u = gates[0] @ v
    lower = np.asarray(s.words)[:, 2] == 5
    return float(sum(abs(v - v[s.swaps[0]]) ** 2) / 4), float(sum(abs(u[lower]) ** 2))


def recover(o, p, r, t, base):
    a, b = (0.5 - o), (p - base) / 2
    det = r.imag * t.real - r.real * t.imag
    return complex((b * r.imag - a * t.imag) / det, (b * r.real - a * t.real) / det)


def experiment(write, ref):
    gate, birth = trial(0, ref), trial(4, write)
    r, t, base = model(gate, birth)
    d = gate["gap"]
    observations = {}
    det = r.imag * t.real - r.real * t.imag
    assert det > 0.031
    for paid, label in [(True, "registered"), (False, "active_only")]:
        o, p = measure(write, ref, paid)
        inferred = (cmath.phase(r) - math.acos((0.5 - o) / abs(r))) / d
        independent = (cmath.phase(t) + math.acos((p - base) / (2 * abs(t)))) / d
        predicted = base + 2 * (t * cmath.exp(-1j * d * inferred)).real
        assert abs(inferred - paid) < 2e-11 and abs(independent - paid) < 2e-11
        assert abs(predicted - p) < 1e-12
        z = recover(o, p, r, t, base)
        assert abs(z - cmath.exp(-1j * paid * d)) < 1e-12
        observations[label] = dict(
            coherence=[z.real, z.imag],
            odd2=o,
            lower3=p,
            wait_from_odd=inferred,
            wait_from_lower=independent,
            predicted_lower3=predicted,
        )
    copied = long.history(-3, write, False, ref, 3)
    o, p = float(copied[2, 7]), float(copied[3, 5])
    z = recover(o, p, r, t, base)
    assert abs(z) < 1e-12
    observations["marked"] = dict(odd2=o, lower3=p, coherence=[z.real, z.imag])
    return dict(
        det=det,
        write_AH=write,
        reference_AB=ref,
        active_AB=gate,
        active_AH=birth,
        **observations,
    )


def read(paths):
    trials = {f"{w},{b}": experiment(w, b) for w in (-3, 0) for b in (0, -1)}
    matched = []
    for path in paths:
        raw = path.read_bytes()
        data = json.loads(raw)
        cases = []
        for row in data["examples"]:
            first = data["panels"][row["panels"][0]]
            if first["charge_A"] != -3 or first["birth_first"]:
                continue
            labels = []
            for key, ref in zip(row["panels"], (0, -1), strict=True):
                profile = data["panels"][key]
                w = profile["write_AH"]
                code = f"{w},{ref}"
                assert profile["gate_reference"] == ref
                assert row["booked"] == [3, -3]
                assert (
                    abs(
                        profile["stops"][data["stops"].index(2)][4]
                        - trials[code]["registered"]["odd2"]
                    )
                    < 1e-12
                )
                t = long.history(-3, w, False, ref, 3)
                assert abs(t[3, 2] - trials[code]["registered"]["lower3"]) < 1e-12
                labels.append(code)
            cases.append(
                dict(
                    group=row.get("group", row.get("level")),
                    owners=row["owners"],
                    experiments=labels,
                )
            )
        matched.append(
            dict(file=path.name, source_sha256=sha256(raw).hexdigest(), cases=cases)
        )
    return dict(matched=matched, experiments=trials)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument(
        "--input",
        type=Path,
        nargs="+",
        default=[
            HERE / name
            for name in ("long.json", "complete_clock.json", "long_13952.json")
        ],
    )
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    data = read(args.input)
    out = HERE / "calibrate.json"
    if args.write:
        out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data, json.loads(out.read_bytes()))
    for source in data["matched"]:
        print(source["file"], len(source["cases"]), "matched triples")
