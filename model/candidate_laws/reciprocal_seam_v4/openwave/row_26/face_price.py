"""Recover field coefficients from six local ratios. Reserve two links and all joint pulses."""

from fractions import Fraction as F
import json
from pathlib import Path

from sympy import Matrix

from . import rail_flux, return_work as pulse

OUT = Path(__file__).with_suffix(".json")
SELECT = ("AB", "BC", "BK", "AJ", "DE", "EF")


def direct():
    """Forward contact readings. This side alone needs the simulation geometry."""
    record = json.loads(pulse.SETTLED.read_text())
    chart = rail_flux.Chart(
        {h: row for h, *row in json.loads(rail_flux.OUT.read_text())["adjacency"]}
    )
    ids = dict(zip(record["order"], record["guide"], strict=True))
    links = {d["name"]: (ids[d["name"][0]], ids[d["name"][1]]) for d in record["edges"]}
    ids = set()
    for a, b in links.values():
        ids.update((chart.face(a, b), chart.face(b, a)))
    assert len(ids) == 6

    def run(j):
        # On-minus-off at the outgoing jump.
        E = dict(zip(links.values(), map(int, j), strict=True))
        E.update({(v, u): -s for (u, v), s in list(E.items())})
        b = {k: -F(sum(E.get(edge, 0) for edge in chart.boundary[k]), 3) for k in ids}
        for k, y in b.items():
            for edge in chart.boundary[k]:
                if edge in E:
                    E[edge] += y / (3 * chart.area[k])
                    E[edge[::-1]] -= y / (3 * chart.area[k])
        # Opposite matched jump on the same links.
        return {
            name: E[key] - int(z)
            for (name, key), z in zip(links.items(), j, strict=True)
        }

    return {s: run(j) for s, j in pulse.launches()}


def incidence():
    """Receiver knows only which of the six face teams see each oriented edge."""
    faces, data = pulse.field.survey()
    guide = [faces["homes"][i] for i in pulse.field.rm.NAMES]
    rows = {v: t[:3] for v, *t in data["local_rows"]}
    ix = pulse.field.rm.indices(faces)
    result = {}
    for i, j, *_ in data["edges"]:
        x, y = guide[i], guide[j]
        a, b = ix[x, rows[x].index(y)], ix[y, rows[y].index(x)]
        result[pulse.field.rm.NAMES[i] + pulse.field.rm.NAMES[j]] = [
            int(s == a) - int(s == b) for s in pulse.FACES
        ]
    return result


def infer(columns, readings):
    """Pairs (jump, returned minus blank). One unknown affine gain per link is fine."""
    H = Matrix([[abs(v) for v in columns[s]] for s in SELECT])
    r = Matrix([-F(readings[s][1], readings[s][0]) for s in SELECT])
    assert abs(H.det()) == 2
    return list(map(F, H.inv() * r))


def report():
    cols = incidence()
    currents = dict(pulse.launches())
    observations = direct()
    answers = {s: (int(sum(currents[s])), observations[s][s]) for s in SELECT}
    coeff = infer(cols, answers)
    assert coeff == [F(1, 18) if i == 6 else F(1, 9) for i in pulse.FACES]
    # Test the signed cross terms, including zero-current links.
    measured = 0
    for setting, j in currents.items():
        f = Matrix(list(cols.values())).T * Matrix(j.tolist())
        v = Matrix(list(cols.values())) * Matrix.diag(*coeff) * f
        assert list(map(F, -v)) == list(observations[setting].values())
        measured += len(v)
    return dict(
        faces=pulse.FACES,
        calibration={s: [d, str(z)] for s, (d, z) in answers.items()},
        coefficients=list(map(str, coeff)),
        reserved={s: str(observations[s][s]) for s in ["CD", "DL"]},
        entries=measured,
        matched=len(currents),
        joint=len([key for key in currents if " " in key]),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
