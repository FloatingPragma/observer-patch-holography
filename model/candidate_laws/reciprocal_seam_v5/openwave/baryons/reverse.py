"""A return on the central paths predicts one reversed charge transfer."""

import json
from math import ceil, floor

from flint import ctx

from ..action import hidden_price as source
from . import reaction

UNIT = 10**9
ERROR = 1e-9


def settings():
    """Read only charge-four inputs and field registration. Match controls by prefix."""
    data = json.loads(source.OUT.read_bytes())
    assert data["manifest"] == reaction.guide.stream.PIN
    j = data["C_deficits"].index(4)
    for path in data["panels"]:
        cells = {tuple(row["outward"]): row for row in path["cases"] if row["profiles"]}
        for fields, record in cells.items():
            if fields[2] == -1:
                control = cells[fields[:2] + (0,)]
                yield path, record, control, j


def estimate(inputs):
    """Half the third transmission, in billionths per quartet attempt."""
    with ctx.workprec(128):
        half = source.kernel.peel(inputs)[2] / 2
        box = source.kernel.peel(inputs, ERROR)[2] / 2
        return [
            round(float(half) * UNIT),
            floor(float(box.lower()) * UNIT),
            ceil(float(box.upper()) * UNIT),
        ]


def report():
    rows = []
    for path, record, control, j in settings():
        rows.append(
            {
                "contacts": path["contacts"],
                "fields": record["outward"],
                "profiles": [record["profiles"], control["profiles"]],
                "reverse": estimate(record["C_inputs"][j]),
                "wrong_field": estimate(control["C_inputs"][j]),
            }
        )
    links, _, _ = reaction.guide.registration()
    assert [links[k, k + 1] for k in range(6, 9)] == [4, 5, 43]
    terminal = reaction.v.distribution(reaction.quartet())
    colour = [
        sum(v for (word, _), v in terminal.items() if word[-1] == c) for c in (1, 2, 3)
    ]
    return {
        "manifest": reaction.guide.stream.PIN,
        "input_tolerance": ERROR,
        "unit": UNIT,
        "columns": ["nominal", "lower", "upper"],
        "routes": rows,
        "quartet": list(reaction.ROUTE),
        "terminal_positive": round(UNIT * sum(colour)),
        "terminal_each": [round(UNIT * p) for p in colour],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
