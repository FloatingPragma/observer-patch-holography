"""Read directional motion and two frequency lines from three electric contacts."""

import argparse
from hashlib import sha256
import json
from math import acos, exp, sin, sqrt
from pathlib import Path
import subprocess

import sympy as sp

from ..light_balance.support import measure as support

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
BASE = 1553752000
CONTACTS = [(BASE + 664, BASE + 688), (BASE + 665, BASE + 998)]
TAPS = [(BASE + 968, BASE + 644), (BASE + 998, BASE + 999), (BASE + 691, BASE + 689)]
DESIGNS = {
    "forward": (0, [0, 1], False),
    "backward": (0, [1, 0], False),
    "together": (0, [0, 0], False),
    "arrival_at_A": (0, [0, 1], True),
    "four_faces": (3, [0, 1], False),
}
P = sp.ones(3, 3) / 3
HIGH = sp.eye(3) - P


def prepare(data, chart, ages, reverse):
    faces = data["charts"][chart]["faces"]
    source = data["source"]
    enrolled = source["faces"] + [
        entry["face"] for entry in source["neighbours"] if not entry["abstentions"]
    ]
    assert faces[:3] == source["faces"] and all(f in enrolled for f in faces)
    for f, tap in enumerate(TAPS):
        assert [
            i
            for i, face in enumerate(faces)
            if tap in list(support.walk(face)) or tap[::-1] in list(support.walk(face))
        ] == [f]
        assert tap in list(support.walk(faces[f]))
    labels = {x: 4 for f in faces for x in f}
    labels.update({BASE + x: 1 for x in (644, 666, 691, 996, 999, 1016)})
    for i, (x, y) in enumerate(CONTACTS):
        labels[x], labels[y] = (0, 6) if reverse and i == 0 else (6, 0)
    lattice = support.chart(
        faces, {x: {6: -3, 1: 1}.get(s, 0) for x, s in labels.items()}
    )
    return dict(labels=labels, ages=ages, faces=faces, links=lattice["links"])


def series(trace):
    e = sp.Matrix(trace).applyfunc(sp.Rational)
    return 3 * (e[1:, :] - e[:-1, :])


def turn(x, y):
    return sum(x[i] * (y[(i + 1) % 3] - y[(i - 1) % 3]) for i in range(3))


def lines(b):
    """Infer both recurrences from ages 1–3. Check ages 4 and 5 independently."""
    result = {}
    mean = 0.0
    for label, projection in (("uniform", P), ("plane", HIGH)):
        x, y, z, t, u = (projection * b[i, :].T for i in range(5))
        r = y.dot(x + z) / y.dot(y)
        assert x + z == r * y and t == r * z - y and u == r * t - z
        lam = 9 * (2 - r)
        theta = acos(float(r / 2))
        work = (x.dot(x) + y.dot(y) - r * x.dot(y)) / (4 * lam)
        spacing = 3 * sin(theta)
        occupation = float(work) / spacing
        mean += occupation
        result[label] = dict(
            recurrence=str(r),
            eigenvalue=str(lam),
            work=str(work),
            angle=round(theta, 13),
            work_per_quantum=round(spacing, 13),
            generator_per_quantum=round(3 * theta, 13),
            mean_number=round(occupation, 13),
            mean_generator=round(3 * theta * occupation, 13),
        )
        if label == "plane":
            delta = float(turn(x, y)) / (6 * float(lam) * sqrt(3))
            result[label]["mean_plus_minus"] = [
                round((occupation + d) / 2, 13) for d in (delta, -delta)
            ]
    result["one_quantum_probability"] = round(mean * exp(-mean), 12)
    return result


def reduce_plan(plan, trials):
    areas = {}
    for bits, trial in sorted(trials.items()):
        rec = trial["record"]
        assert trial["count"] == 4
        for (x, y), bit, change, lower in zip(
            CONTACTS, bits, rec["moves"], rec["lower"], strict=True
        ):
            left_double = plan["labels"][x] == 6
            assert change == (3 if left_double else -3) * int(bit)
            assert lower == (x if left_double != bool(int(bit)) else y)
        b = series(rec["trace"])
        areas[bits] = [turn(b[i, :], b[i + 1, :]) for i in range(4)]
    raw = {
        k: sp.Matrix(v["record"]["trace"]).applyfunc(sp.Rational)
        for k, v in trials.items()
    }
    blank = raw["00"]
    assert blank == sp.ones(6, 1) * blank[0, :]
    assert raw["10"] + raw["01"] == raw["11"] + blank
    mean = sp.Matrix(list(areas.values())).T * sp.ones(4, 1) / 4
    return dict(
        face_count=len(plan["faces"]),
        ages=plan["ages"],
        initial_labels=[plan["labels"][x] for c in CONTACTS for x in c],
        opening=list(map(str, blank[0, :])),
        both_changes=[
            [str(v) for v in row] for row in (raw["11"] - blank).tolist()[1:]
        ],
        both_turns=list(map(str, areas["11"])),
        mean_turns=list(map(str, mean)),
        single_turns={k: list(map(str, areas[k])) for k in ("10", "01")},
        lower_after_both=trials["11"]["record"]["lower"],
    )


def run(collider):
    raw = support.OUT.read_bytes()
    data = json.loads(raw)
    assert data["source"] == support.archive(collider)
    assert data["manifest_sha256"] == support.l.MANIFEST
    plans = [prepare(data, *settings) for settings in DESIGNS.values()]
    request = dict(plans=plans, taps=TAPS, contacts=CONTACTS)
    records = json.loads(
        subprocess.check_output(
            ["node", HERE / "meter.mjs", collider], input=json.dumps(request).encode()
        )
    )
    reduced = {
        k: reduce_plan(p, r) for k, p, r in zip(DESIGNS, plans, records, strict=True)
    }
    b = series(records[0]["11"]["record"]["trace"])
    for rec in records[1:4]:
        control = lines(series(rec["11"]["record"]["trace"]))
        assert [control[k]["work"] for k in ("uniform", "plane")] == ["1/48", "2/21"]
    return dict(
        **{k: data[k] for k in ("release", "run", "lead", "manifest_sha256")},
        source_sha256=sha256(raw).hexdigest(),
        scope="Prepared replicas. Conditional mean readings and calculated energies on the declared face schedule.",
        faces_with_extra=plans[-1]["faces"],
        contacts=CONTACTS,
        taps=TAPS,
        probability_per_bit_pair="1/4",
        trials=reduced,
        forward_both=lines(b),
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
