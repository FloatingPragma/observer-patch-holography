"""Check a closed energy moment against both rings and all six contact positions."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import sympy as sp

from .. import measure as copies

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
FACES = [copies.LEFT, copies.RIGHT[:1] + copies.RIGHT[:0:-1]]
SETTINGS = [[i, None] for i in range(6)] + [[None, i] for i in range(6)] + [[0, 0]]
R = sp.Rational


def collider_records(collider, source):
    request = dict(
        faces=FACES,
        bridge=copies.BRIDGE,
        initial=source["separated"]["initial"],
        settings=SETTINGS,
    )
    return json.loads(
        subprocess.check_output(
            ["node", HERE / "meter.mjs", collider], input=json.dumps(request).encode()
        )
    )


def compress(records):
    """Keep the entire signed data via rotation, with both joint movements held out."""
    reference = {}
    for shifts, outcomes in zip(SETTINGS, records, strict=True):
        active = sum(i is not None for i in shifts)
        assert len(outcomes) == 2**active
        for bits, result in outcomes.items():
            assert len(bits) == active and set(bits) <= {"0", "1"}
            assert result["multiplicity"] == 2**active
            key = iter(bits)
            for f, shift in enumerate(shifts):
                bit = "0" if shift is None else next(key)
                i = shift or 0
                trace = [row[f][i:] + row[f][:i] for row in result["series"]]
                assert len(trace) == 4 and all(len(e) == 6 for e in trace)
                assert reference.setdefault(bit, trace) == trace
    return dict(sorted(reference.items()))


def terms(trace):
    """Infer magnetic means from consecutive electric means. Remove common c5 noise."""
    signals = []
    previous = None
    for row in trace:
        e = list(map(R, row))
        b = R(0) if previous is None else 3 * (e[0] - previous[0])
        if previous is not None:
            assert all(3 * (x - y) == b for x, y in zip(e, previous, strict=True))
        previous = e
        t = [x - b / 6 for x in e]
        q = [x * x for x in e] + [-b * x / 3 for x in e] + [b * b]
        assert sum(q) == sum(x * x for x in t) + 5 * b * b / 6 == R(19, 2)
        signals.append(q)
    return sp.Matrix(signals)


def response(trace):
    # Square the means separately in the two branches before averaging.
    mean = (terms(trace["0"]) + terms(trace["1"])) / 2
    second = sp.Matrix([[1, -2, 1, 0], [0, 1, -2, 1]])
    rows = []
    for i in range(6):
        order = [(j - i) % 6 for j in range(6)]
        rows.append(second * mean[:, order + [6 + j for j in order] + [12]])
    return mean, sp.Matrix.vstack(*rows)


def analyse(trace):
    mean, a = response(trace)
    assert a * sp.ones(13, 1) == sp.zeros(12, 1)
    anchor = a[:, :12]
    inv = 36 * anchor.inv()
    bound = max(sum(map(abs, inv.row(i))) for i in range(12))
    # Unit regular hexagon projected along the first opening.
    x = sp.Matrix([-1, 1, 2, 1, -1, -2]) / 2
    midpoint = sp.Matrix(6, 6, lambda i, j: R(int(j in (i, (i + 1) % 6)), 2))
    projection = sp.Matrix.vstack(midpoint, midpoint, sp.ones(1, 6) / 6)
    pos = projection * x
    moment = mean * pos / 36
    curve = a * pos / 36
    assert curve[0] == moment[0] - 2 * moment[1] + moment[2]
    return dict(
        normalization="A = 36 times second differences of mean work coefficients",
        rank=a.rank(),
        drop_B_squared_determinant=str(anchor.det()),
        max_row_sum_inverse_work=str(bound),
        midpoint_rank=(a * projection).rank(),
        example_x=list(map(str, x)),
        moment_change=[str(v - moment[0]) for v in moment],
        curvature_by_rotation=[
            list(map(str, curve[i : i + 2])) for i in range(0, 12, 2)
        ],
    )


def run(collider):
    raw = copies.OUT.read_bytes()
    source = json.loads(raw)
    assert source == json.loads(json.dumps(copies.run(collider)))
    traces = compress(collider_records(collider, source))
    assert [tuple(f[:2]) for f in FACES] == copies.CONTACTS
    for bits, trial in source["separated"]["trials"].items():
        for bit, change in zip(bits, trial["change"], strict=True):
            assert [R(r[0]) + R(3, 2) for r in traces[bit]] == list(map(R, change[:4]))
    return dict(
        **{k: source[k] for k in ("release", "run", "lead", "manifest_sha256")},
        copies_sha256=sha256(raw).hexdigest(),
        scope="Calculated on prepared copies. No physical distances or support work measured.",
        faces=FACES,
        bridge=list(copies.BRIDGE),
        settings=SETTINGS,
        compression="Each active ring starts at the shifted slot. Null uses trace 0 in slot 0. Each active bit is independently fair.",
        oriented_electric_means=traces,
        **analyse(traces),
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
        assert body == OUT.read_text()
    else:
        OUT.write_text(body)
