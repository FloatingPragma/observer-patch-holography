"""Three colour tags on OW-14's initially independent uniform layouts."""

import json
from pathlib import Path

import numpy as np

from ..row_14 import uniform as u
from . import colour_guard as guard

K = (guard.WORDS[:, ::2] == guard.WORDS[:, 1::2]).sum(1)
SCORE = 1 - 3 * K + 12 * (K == 3)
FIELDS = ["layout", "tags", "matches", "score", "unrestricted"]
STOPS = (0, 1, 2, 8, 16, 32, 64, 128)


def observables(frame):
    return np.array([frame.T @ (mask[:, None] * frame) for mask in (K == 3, K, SCORE)])


def values(columns, selected, forms):
    """One column per preparation or phase. Keep the entire denominator."""
    a = columns.reshape(252, 5, -1)
    mass = np.sum(abs(a) ** 2, axis=1)
    parts = np.einsum("lci,rcd,ldi->rli", a.conj(), forms, a, optimize=True).real
    return np.vstack(
        (mass[selected].sum(0), parts[:, selected].sum(1), parts[2].sum(0))
    ), mass


def interrupt(g, ids, w, ket, b, selected, forms):
    """Copy the even sign only on a positive-positive contact 2 at A."""
    both = np.repeat((w[:, 2] == 1) & (w[:, 3] == 1), 5)
    swap = g.gates[2][0][ids][:, ids]
    yes = ((ket + swap @ ket) / 2) * both[:, None]
    marked = np.column_stack((yes, ket - yes))

    def odds(x):
        return np.array(
            [
                ((np.vdot(x, x) - np.vdot(x, g.gates[j][0][ids][:, ids] @ x)) / 2).real
                for j in u.split_cost.LAYERS[1]
            ]
        )

    odds_b = odds(ket)
    np.testing.assert_allclose(odds(marked), odds_b, rtol=0, atol=1e-12)
    stats = []
    for x in (ket, marked):
        y, mass = values(b @ x, selected, forms)
        # Sum both sign answers separately for each incoming sharp layout.
        assert np.max(abs(mass.sum(0).reshape(-1, 252).sum(0) - 1 / 252)) < 1e-13
        stats.append((y.sum(1), mass.reshape(252, -1, 252).sum(1)))
    np.testing.assert_allclose(stats[0][1], stats[1][1], rtol=0, atol=1e-13)
    return {
        "odds_b": u.record(odds_b),
        "free": u.record(stats[0][0]),
        "marked": u.record(stats[1][0]),
    }


def trial(g, arm, held, frame, ref):
    use = g.data[0][:, 9] == held
    ids = np.repeat(use, 5)
    w = g.data[0][use, :9]
    q = np.array(u.profile.v5.Q)[w] / 3
    selected = ((w == 1).reshape(252, 3, 3).sum(2) == 2).all(1)
    forms = observables(frame)
    gates = [g.layer(layer)[ids][:, ids] for layer in u.split_cost.LAYERS]
    a, b, c, d = gates
    v = u.bounds(d @ c @ b @ a)
    split = u.split_cost.split(g, held)[ids]
    coeff = split.conj().T @ v
    weights = np.stack(
        [
            (abs(coeff) ** 2).mean(0),
            abs(coeff.sum(0)) ** 2 / 252,
            np.full(1260, 1 / 1260),
        ]
    )
    delayed = []
    for gate in gates:
        y, mass = values(v, selected, forms)
        np.testing.assert_allclose(
            weights @ mass.T @ q,
            np.array(ref[arm]["sites"]) / u.UNIT,
            atol=2e-8,
            rtol=0,
        )
        delayed.append(u.record(weights @ y.T))
        v = gate @ v

    x = split.toarray().astype(complex) / np.sqrt(252)
    control = interrupt(g, ids, w, a @ x, b, selected, forms)
    visits = {}
    window = []
    for t in range(129):
        if t in STOPS or t >= 27:
            y, mass = values(x, selected, forms)
            if t in STOPS:
                visits[str(t)] = u.record(y.sum(1))
            if t >= 27:
                window.append(y.sum(1))
                # The same attempts give the OW-14 five shell signs.
                charges = mass.sum(1) @ q
                shell = np.bincount(abs(np.arange(9) - 4), weights=charges)
                assert (
                    min(shell * ([1, 1, 1, -1, -1] if arm == "N" else np.ones(5)))
                    > 0.002
                )
        if t < 128:
            x = gates[t % 4] @ x
    return {
        "delayed": delayed,
        "direct": visits,
        "minima_27_128": u.record(np.min(window, axis=0)),
        "sign_at_a": control,
    }


def report():
    ref = json.loads(Path(u.__file__).with_suffix(".json").read_bytes())
    reg = u.chart()
    assert reg["manifest"] == ref["manifest"] and reg["holders"] == ref["homes"]
    assert (ref["draws"], ref["width"]) == (u.DRAWS, u.WIDTH)
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    frame = u.embedding(g)
    return {
        k: ref[k] for k in ("manifest", "homes", "draws", "width", "unit", "rows")
    } | {
        "columns": FIELDS,
        "N": trial(g, "N", 4, frame, ref),
        "P": trial(g, "P", 5, frame, ref),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
