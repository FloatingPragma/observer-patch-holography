"""Recover separate ready phases from the next holder's ordinary admission."""

from math import atan2, sqrt
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from . import carrier, price_calibration, witness

RECEIPT = Path(__file__).with_suffix(".json")
B = carrier.BETA
# Extra rotation immediately before the corresponding turn, with filters fixed.
CONTROLS = {
    "native": {},
    "signed": {"out": B, "back": -B},
    "moving": {"out": B, "back": B},
    "separate": {
        "hold": -0.11,
        "out": 0.17,
        "back": -0.21,
        "face0": 0.12,
        "face4": -0.18,
    },
}


def calibration():
    responses = {}
    sim = price_calibration.opening(1)
    for q in (6, 7):
        sim.reserve2[0] = q
        sim.energy2 = sim.total()
        p = []
        for level in (0, 1, 2):
            sim.hands[0] = np.eye(5)[level]
            p.append(price_calibration.next_ready(sim, 0))
        assert p[0] < p[1] and abs(p[1] - p[2]) < 1e-12
        responses[str(q)] = p
    return responses


def reading(s, word, offsets):
    sim = price_calibration.opening(s)
    pairs, faces, ports = carrier.apparatus()
    h = 0
    joint = 0.0
    for action in word:
        key = "hold" if action == "prepare" else action
        if key.startswith("face"):
            op = law.Opportunity("face", 5 if h == 0 else 10, 0)
            assert key == f"face{h}" and h in faces[op.index]
            tail = []
            expected = "stable"
            end = h
        else:
            other = 6 if action == "prepare" else 4
            k = pairs.index((0, other))
            assert ports[k] == (0 if other == 6 else 5)
            move = key != "hold"
            choice = int((s > 0) != (key == "out"))
            op = law.Opportunity("load", k, choice)
            tail = [3, 4] if move else []
            expected = "odd"
            end = 4 - h if move else h
        # This diagonal control commutes with the ready filter.
        # Only forecasts on the specified all-ready branches are computed.
        if key in offsets:
            sim.hands[h, 1:3] *= np.exp(-1j * offsets[key])
        mass, _ = witness.ask(sim, op, tail, expected)
        joint += mass
        h = end
        assert sim.load[h] == 1 + s
    # Read the holder's next local probability before any response is selected.
    # It is the same on every offered question touching that holder.
    return dict(
        word=word,
        holder=h,
        price=sim.reserve2[h].item() / 2,
        ready=price_calibration.next_ready(sim, h),
        log10_prefix=joint,
    )


def invert(rows, inputs, turn, responses, delta):
    # g = |a + b exp(-i theta)|^2 / norm. The last answer reads g.
    matrix = []
    rhs = []
    for row, v in zip(rows, inputs, strict=True):
        p0, p1, _ = responses[str(int(2 * row["price"]))]
        g = (p1 - row["ready"]) / (p1 - p0)
        n = delta**2 * abs(v[0]) ** 2 + sum(abs(v[1:]) ** 2)
        a = turn[0, 0] * delta * v[0]
        b = turn[0, 1:] @ v[1:]
        z = 2 * a.conjugate() * b
        matrix.append([z.real, z.imag])
        rhs.append(n * g - abs(a) ** 2 - abs(b) ** 2)
    cosine, sine = np.linalg.solve(matrix, rhs)
    assert abs(cosine**2 + sine**2 - 1) < 1e-11
    return dict(
        rows=rows,
        phase=atan2(sine, cosine),
        condition=float(np.linalg.cond(matrix)),
        determinant=float(np.linalg.det(matrix)),
    )


def recover(responses, s, offsets):
    p, r = responses["6"], responses["7"]
    delta = sqrt(p[0] / p[1])
    assert abs(delta - sqrt(r[0] / r[1])) < 1e-12
    first = [carrier.mix(port, s)[:, 0] for port in (0, 5)]
    outward = carrier.mix(5, -s)
    blank = np.array([1.0, 0.0, 0.0])
    angles = {}
    panels = {}
    for key in ("hold", "out", "back"):
        if key == "back":
            starts = [["out"], ["prepare", "out"]]
            e = np.exp(-1j * angles["out"])
            inputs = [outward @ (v * [delta, e, e]) for v in (blank, first[0])]
        else:
            starts = [["prepare"], ["hold"]]
            inputs = first
        turn = carrier.mix(5, s) if key == "hold" else outward
        face = "face4" if key == "back" else "face0"
        for extra in range(3):
            words = [pre + [face] * extra + [key] for pre in starts]
            rows = [reading(s, w, offsets) for w in words]
            panel = invert(
                rows, [v * [delta**extra, 1, 1] for v in inputs], turn, responses, delta
            )
            panels[f"{key}_{extra}"] = panel
            theta = panel["phase"]
            if not extra:
                angles[key] = theta
            elif extra == 1 and key != "out":
                angles[face] = theta - angles[key]
            else:
                assert abs(theta - angles[key] - extra * angles[face]) < 1e-11
    assert all(abs(a - B - offsets.get(k, 0)) < 1e-11 for k, a in angles.items())
    return dict(angles=angles, panels=panels)


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    responses = calibration()
    cases = {
        name: {
            label: recover(responses, s, offsets)
            for s, label in ((1, "double"), (-1, "vacancy"))
        }
        for name, offsets in CONTROLS.items()
    }
    return dict(sharp=responses, cases=cases)


if __name__ == "__main__":
    result = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    for key, res in result["cases"].items():
        print(key, res["double"]["angles"])
