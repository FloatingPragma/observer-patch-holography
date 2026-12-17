"""Read one off-diagonal price by changing a cut and a parked supply separately."""

import json
from itertools import pairwise
from math import sqrt
from pathlib import Path

from ... import dynamics as law
from . import cut_modes as line

OUT = Path(__file__).with_suffix(".json")
MOVES = (-1, 0, 1)


def banks(e, x):
    """Physical supply at A,B,C,D before restricting the released tree."""
    n = (e, 3 - e + x, 1 - x, 2)
    assert sum(n) == 6 and all(
        0 <= k <= len(a) for k, a in zip(n, line.ARMS, strict=True)
    )
    return n


def launch(e, x, size, strict):
    n = banks(e, x)
    assert size in (2, 4)
    slots = [sorted(line.LINE[:size]).index(h) for h in line.LINE[:size]]
    edges = list(pairwise(slots))
    labels = ([0, 6] if strict else [4, 5]) + [5, 4]
    order = [labels[slots.index(i)] for i in range(size)]
    fields = (e, x, -2)[: size - 1]
    state = law.primary(order, edges, fields)
    assert len(state) == (4 if strict else 1)
    for w, f, _ in state:
        sector = law.Sector(edges, dict(enumerate(w)), f)
        actual = tuple(-sector.exterior[i] for i in slots)
        assert actual == (n if size == 4 else (e, 3 - e))
        assert sector.layers[0] == (0,)
        assert f[0] == e + law.Q[w[slots[0]]] and f[1:] == fields[1:]
    return state, edges, slots[0]


def rate(e, x, size, strict, copy=False):
    state, edges, a = launch(e, x, size, strict)
    if copy:
        state = {(w, f, t + (f[0],)): z for (w, f, t), z in state.items()}
    out = law.distribution(law.release(state, edges, 1))
    return float(sum(p for (w, _), p in out.items() if w[a] == 5))


def ratios(readings):
    return [(s - 0.5) / p for p, s in readings]


def infer(rows):
    """Input rows for x = -1,0,1 with first-hit rates for sharp and strict."""
    pair, line4 = (ratios(rows[k]) for k in ("pair", "line"))
    difference = [u - v for u, v in zip(line4, pair, strict=True)]
    entry = (difference[0] - difference[2]) / 6
    return {
        "line_minus_pair": difference,
        "entry": entry,
        "mode_spread_signed": -2 * sqrt(2) * entry,
        "held_middle_line": pair[1] + (difference[0] + difference[2]) / 2,
        "middle_line": line4[1],
    }


def report():
    out = line.registration()
    for e in (1, 2):
        record = {
            key: [[rate(e, x, size, s) for s in (False, True)] for x in MOVES]
            for key, size in (("pair", 2), ("line", 4))
        }
        out[f"E_{e}"] = {"rates": record, "inverse": infer(record)}
    out["unread_line"] = rate(1, 0, 4, True, copy=True)
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
