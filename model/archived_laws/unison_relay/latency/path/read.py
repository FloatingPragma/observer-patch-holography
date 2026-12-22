"""Compare sealed paired records. Only the local contact triple feeds the decision."""

import json

import numpy as np

from ....unison_reply import front, packet
from . import circuit, runs


def local(triple):
    if len(triple) != 3:
        raise ValueError("one home record")
    return int(triple[2] == 68)


def read():
    cases = dict(runs.load())
    archive = dict(runs.random_runs.load())
    a, b = cases["A"], cases["B"]
    old = archive[str(runs.SEED)]
    if a[0] != old[0]:
        raise ValueError("changed archive")
    np.testing.assert_array_equal(a[2], old[2], strict=True)
    for field in a[1]:
        np.testing.assert_array_equal(a[1][field], old[1][field], strict=True)
    original = json.loads(runs.random_runs.BOOK.read_bytes())["cases"][str(runs.SEED)]
    receipts = json.loads(runs.BOOK.read_bytes())["cases"]
    if original != receipts["A"]:
        raise ValueError("different full settlement")
    (i, t, h), (j, u, g) = a, b
    for key in ("initial_loads", "faces", "neighbors", "partners", "ballots"):
        if i[key] != j[key]:
            raise ValueError("changed preparation")
    w, v = front._words(i), front._words(j)
    np.testing.assert_array_equal(w[:38], v[:38])
    np.testing.assert_array_equal(h[:38], g[:38], strict=True)
    for field in t:
        np.testing.assert_array_equal(t[field][:38], u[field][:38], strict=True)
    for field in ("lab", "rate", "hi"):
        np.testing.assert_array_equal(t[field][38], u[field][38], strict=True)
    low = t["lo"][38] - u["lo"][38]
    np.testing.assert_array_equal(np.flatnonzero(low), [24])
    np.testing.assert_allclose(low[24], 2 * np.sqrt(6), rtol=0, atol=1e-12)
    mesh = front.field.layout(i)
    np.testing.assert_array_equal(
        mesh.pair[[24, 15, 11, 12]], [[13, 18], [12, 13], [12, 17], [7, 17]]
    )
    result = {}
    for key, (info, tape, hand) in cases.items():
        word = front._words(info)[38]
        route = circuit.walk(word, tape["lab"][38], 17, 2)[1]
        nodes = [17] + [r[1] for r in route]
        if nodes[:3] != [17, 8, 18]:
            raise ValueError("departure changed")
        result[key] = dict(
            writes=len(hand),
            at_24=[float(tape[k][38, 24]) for k in ("lo", "hi")],
            route=nodes,
            witnesses={
                str(k): dict(slots=tape["lab"][38, k].tolist(), words=word[k].tolist())
                for k in (17, 8, 18, 13, 12, 7)
            },
            local=local(word[17]),
            close_12=float(tape["close"][38, 12]),
        )
    gains = [
        front._gains(mesh, front._words(info), tape["lab"])[38]
        for info, tape, _ in cases.values()
    ]
    delta = t["close"][38] - u["close"][38]
    np.testing.assert_allclose(delta, gains[0] - gains[1], rtol=0, atol=1e-12)
    return dict(
        receipt=packet.digest(runs.BOOK),
        archive=packet.digest(runs.random_runs.BOOK),
        cases=result,
        shift_at_12=float(delta[12]),
        changed_closes=np.flatnonzero(abs(delta) > 1e-10).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=1, allow_nan=False))
