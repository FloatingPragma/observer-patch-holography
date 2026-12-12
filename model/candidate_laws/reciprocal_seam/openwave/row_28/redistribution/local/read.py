"""An exact Level 202 first-step test using three local circuits."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

import sympy as sp

from ...operational_endpoint import read as pulse
from ...quantum_words import survey


HERE = Path(__file__).resolve().parent
PORTS = survey.HERE / "ports.json"


def certify(rows, cols, corners, indices):
    """Trace backwards, independently of the survey's forward walk."""
    reached = {survey.START}
    todo = [survey.START]
    while todo:
        for v, _, status in rows[todo.pop()]:
            if status != 3 and v in rows and v not in reached:
                reached.add(v)
                todo.append(v)

    def mate(u, s):
        v, t, status = rows[u][s]
        assert u in reached and v in reached and status in (0, 1, 3)
        assert rows[v][t] == [u, s, status]
        return v, t

    used = set()
    for j in indices:
        edge, sign = min(cols[j].items())
        u, v = edge[::sign]
        pending = [(u, next(s for s, r in enumerate(rows[u]) if r[0] == v))]
        seen, rim = set(), Counter()
        while pending:
            u, s = pending.pop()
            if (u, s) in seen:
                continue
            seen.add((u, s))
            v, t = mate(u, s)
            pending.append(mate(u, (s - 1) % 3))
            if rows[u][s][2] == 3:
                pending.append((v, t))
            else:
                rim[min(u, v), max(u, v)] += 1 if u < v else -1
        assert not seen & used and len(seen) == corners[j]
        assert {k: v for k, v in rim.items() if v} == cols[j]
        used.update(seen)
    assert all((survey.START, s) in used for s in range(3))


def observe(cols, areas, front, indices):
    """Pick independent differences on exterior seams in address order."""
    bank, stations = sp.zeros(0, 3), []
    for edge in sorted(set().union(*(cols[j] for j in indices))):
        sides = [(j, cols[j][edge]) for j in indices if edge in cols[j]]
        if any(j in front for j, _ in sides):
            assert len(sides) == 2 and sum(t for _, t in sides) == 0
            continue
        if len(sides) != 2:
            continue
        assert sum(t for _, t in sides) == 0
        # Signed differences after one step. Uniform exterior gives zero.
        row = [
            -sum(
                s
                * sum(t * cols[i].get(e, 0) for e, t in cols[j].items())
                / (9 * areas[j])
                for j, s in sides
            )
            for i in front
        ]
        trial = bank.col_join(sp.Matrix([row]))
        if trial.rank() > bank.rows:
            stations.append(dict(seam=list(edge), faces=[j for j, _ in sides]))
            bank = trial
    assert bank.rows == 3
    return stations, bank


def show(matrix):
    return [list(map(str, row)) for row in matrix.tolist()]


def measure(mounted=None):
    data = json.loads(PORTS.read_bytes())
    if mounted:
        for name in data["manifests"]:
            assert survey.acquire(mounted / name) == data["rows"]
    cols, corners, depth = survey.restore()
    areas = [Fraction(c, 6) for c in corners]
    front = [i for i, col in enumerate(cols) if any(survey.START in e for e in col)]
    assert len(front) == 3
    cross = sp.Matrix(
        [
            [sum(t * col.get(e, 0) for e, t in cols[i].items()) for col in cols]
            for i in front
        ]
    )
    outside = [j for j in range(len(cols)) if j not in front and any(cross[:, j])]
    witness = next(j for j in range(len(cols)) if not any(cross[:, j]))
    indices = front + outside + [witness]
    certify(dict(data["rows"]), cols, corners, indices)
    stations, bank = observe(cols, areas, front, indices)
    bound = 1 / max(sum(map(abs, row)) for row in bank.inv().tolist())

    # Replay the original staggered-step reader on all surveyed columns.
    signals = [pulse.readbacks(cols, areas, {i: 1}, front, 1) for i in front]
    g, h = (sp.Matrix([s[k] for s in signals]).T for k in (0, 1))
    assert g == cross[:, front] and h == h.T
    b = g * sp.ones(3, 1)
    assert cross[:, outside] * sp.ones(len(outside), 1) == -b
    t = (
        cross[:, outside]
        * sp.diag(*[1 / areas[j] for j in outside])
        * cross[:, outside].T
    )
    assert 9 * (g - h) == g * sp.diag(*[1 / areas[j] for j in front]) * g + t
    w = sum(areas[j] for j in outside + [witness])
    lower = t - b * b.T / w
    minors = [lower[:k, :k].det() for k in range(1, 4)]
    assert min(minors) > 0
    return dict(
        release=survey.PRIOR["release"],
        manifests_sha256=data["manifests"],
        inputs_sha256={
            str(p.relative_to(HERE.parents[1])): survey.digest(p)
            for p in (survey.LAUNCH, PORTS, Path(survey.__file__), Path(pulse.__file__))
        },
        observer_0=survey.START,
        front=front,
        contacts=outside,
        zero_contact=witness,
        columns=[
            dict(
                face=j,
                depth=depth[j],
                corners=corners[j],
                seams=len(cols[j]),
                cross=list(map(int, cross[:, j])),
            )
            for j in indices
        ],
        launch=show(g),
        first_return=show(h),
        exterior_seams=stations,
        signed_returns=show(bank),
        determinant=str(bank.det()),
        unit_maximum_norm_lower_bound=str(bound),
        minimum_exterior_weight=str(w),
        exterior_form=show(t),
        b=list(map(int, b)),
        excess_form_lower_bound=show(lower),
        leading_minors=list(map(str, minors)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    record = measure(args.mounted)
    path = HERE / "record.json"
    if args.create:
        with path.open("x") as f:
            f.write(json.dumps(record, indent=2) + "\n")
    assert record == json.loads(path.read_text())
    print(
        record["determinant"],
        record["unit_maximum_norm_lower_bound"],
        record["leading_minors"],
    )
